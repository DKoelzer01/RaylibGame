"""Tests for the merge bot's train and ancestor evidence (#2297). Run: python3 -m unittest tools/mergebot/test_mergebot.py
(from the repo root; no network: `req` and `gql` are replaced)."""
import os, sys, tempfile, unittest

os.environ.setdefault("GITHUB_MERGE_TOKEN", "test")
sys.path.insert(0, os.path.dirname(os.path.abspath(globals().get("__file__", "."))))
import mergebot as mb  # noqa: E402


class Fake:
    """Routes req(method, path) by the first matching (method, substring) rule; records every call."""
    def __init__(self, rules):
        self.rules, self.calls = rules, []

    def req(self, method, path, body=None):
        self.calls.append((method, path, body))
        for (m, sub), out in self.rules:
            if m == method and sub in path:
                return out(path, body) if callable(out) else out
        raise AssertionError("unexpected %s %s" % (method, path))

    def gql(self, query, variables):
        self.calls.append(("GQL", query[:40], variables))
        return {"revertPullRequest": {"revertPullRequest": {"number": 900, "url": "u900"}}}

    def made(self, method, sub):
        return [c for c in self.calls if c[0] == method and sub in c[1]]


def install(fake):
    mb.req, mb.gql = fake.req, fake.gql
    mb.log = lambda *a: None


def run(id, sha, status="completed", conclusion="success", created="2026-11-29T01:00:00Z", branch="staging"):
    return {"id": id, "head_sha": sha, "status": status, "conclusion": conclusion, "created_at": created,
            "head_branch": branch, "html_url": "https://run/%s" % id}


class Evidence(unittest.TestCase):
    def test_walks_merges_of_the_base_only(self):
        # head h3 = merge(h2, base commit b9); h2 = merge(h1, b5); h1 has one parent: stops there
        commits = {"h3": ["h2", "b9"], "h2": ["h1", "b5"], "h1": ["h0"]}
        f = Fake([(("GET", "/commits/"), lambda p, b: {"parents": [{"sha": s} for s in commits[p.rsplit("/", 1)[1]]]}),
                  (("GET", "/compare/"), lambda p, b: {"status": "behind" if p.endswith(("b9", "b5")) else "ahead"})])
        install(f)
        self.assertEqual(mb.evidence_shas("h3", "staging"), ["h3", "h2", "h1"])

    def test_a_merge_of_a_feature_branch_stops_the_walk(self):
        f = Fake([(("GET", "/commits/"), {"parents": [{"sha": "p1"}, {"sha": "other"}]}),
                  (("GET", "/compare/"), {"status": "ahead"})])
        install(f)
        self.assertEqual(mb.evidence_shas("h", "staging"), ["h"])

    def test_runner_state_uses_the_ancestor_run(self):
        runs = {"h2": [], "h1": [{"id": 5, "status": "completed", "conclusion": "success", "created_at": "t"}]}
        f = Fake([(("GET", "/actions/workflows/selfhosted.yml/runs"), lambda p, b: {"workflow_runs": runs[p.split("head_sha=")[1].split("&")[0]]}),
                  (("GET", "/commits/"), {"parents": [{"sha": "h1"}, {"sha": "b1"}]}),
                  (("GET", "/compare/"), {"status": "behind"})])
        install(f)
        # h2's parents are h1 and b1; h1 has the run. (The walk asks for h1's parents too: same fake, so it continues; fine.)
        st, why = mb.runner_state("h2", "staging", 7)
        self.assertEqual(st, "pass")
        self.assertIn("ancestor head h1", why)


class Culprit(unittest.TestCase):
    def test_single_pr(self):
        self.assertEqual(mb.pick_culprit([4], lambda n: False)[0], 4)

    def test_one_code_pr_among_several(self):
        self.assertEqual(mb.pick_culprit([4, 5, 6], lambda n: n == 5)[0], 5)

    def test_several_code_prs_are_suspects(self):
        c, suspects, why = mb.pick_culprit([4, 5, 6], lambda n: n != 4)
        self.assertIsNone(c)
        self.assertEqual(suspects, [5, 6])

    def test_no_code_pr_is_a_flake(self):
        c, suspects, why = mb.pick_culprit([4, 5], lambda n: False)
        self.assertIsNone(c)
        self.assertIn("flake", why)


class BatchPrs(unittest.TestCase):
    def cm(self, sha, parents, msg):
        return {"sha": sha, "parents": [{"sha": p} for p in parents], "commit": {"message": msg}}

    def test_first_parent_only_and_dedupe(self):
        # f1: Fix a (#10)
        # m1: Merge pull request #11 from x/a\n\nbody (parents: h, f1)
        # f2: Fix b (#10)
        # m2: Merge pull request #12 from x/b (parents: m1, f2)
        # s3: Squash thing (#13) (parents: m2)
        # m4: Merge pull request #12 from x/b (parents: s3, f2)
        commits = [
            self.cm("f1", ["h"], "Fix a (#10)"),
            self.cm("m1", ["h", "f1"], "Merge pull request #11 from x/a\n\nbody"),
            self.cm("f2", ["m1"], "Fix b (#10)"),
            self.cm("m2", ["m1", "f2"], "Merge pull request #12 from x/b"),
            self.cm("s3", ["m2"], "Squash thing (#13)"),
            self.cm("m4", ["s3", "f2"], "Merge pull request #12 from x/b"),
        ]
        f = Fake([(("GET", "/compare/"), {"commits": commits})])
        install(f)
        self.assertEqual(mb.batch_prs("h", "m4"), [11, 12, 13])

    def test_red_not_in_compare(self):
        f = Fake([(("GET", "/compare/"), {"commits": []})])
        install(f)
        self.assertEqual(mb.batch_prs("h", "m4"), [])


class Train(unittest.TestCase):
    def setUp(self):
        mb.DRY = False
        mb.TRAIN_REVERT = False
        mb.BOARD_DB = "/nonexistent"
        self.posted = []
        mb.board_post = lambda s, b: self.posted.append((s, b))

    def fake(self, runs, extra=()):
        return Fake([(("GET", "/branches/staging"), {"commit": {"sha": "tip"}}),
                     (("GET", "/actions/workflows/selfhosted.yml/runs"), {"workflow_runs": runs}),
                     (("POST", "/dispatches"), None)] + list(extra))

    def test_dispatches_one_batch_on_a_new_tip(self):
        f = self.fake([run(1, "old")])
        install(f)
        mb.train({"posted": []})
        d = f.made("POST", "/dispatches")
        self.assertEqual(len(d), 1)
        self.assertEqual(d[0][2], {"ref": "staging", "inputs": {"tier": "batch"}})

    def test_no_second_batch_while_one_runs_or_exists_on_the_tip(self):
        for runs in ([run(1, "old", status="in_progress", conclusion=None)], [run(1, "tip")]):
            f = self.fake(runs)
            install(f)
            mb.train({"posted": [], "train": {"staging": {"judged": [1]}}})
            self.assertEqual(f.made("POST", "/dispatches"), [])

    def test_a_cancelled_batch_on_the_tip_is_dispatched_again(self):
        f = self.fake([run(1, "tip", conclusion="cancelled")])
        install(f)
        mb.train({"posted": []})
        self.assertEqual(len(f.made("POST", "/dispatches")), 1)

    def test_green_batch_moves_the_baseline(self):
        f = self.fake([run(1, "tip")])
        install(f)
        st = {"posted": []}
        mb.train(st)
        self.assertEqual(st["train"]["staging"]["green"], "tip")
        self.assertEqual(f.made("POST", "/dispatches"), [])

    def red(self, revert, prs_touching_code):
        mb.TRAIN_REVERT = revert
        mb.ci_known_ok = lambda rid, base=None, pr=None: (False, [])
        mb.summary_saved = lambda rid: True
        mb.pr_touches_code = lambda n: n in prs_touching_code
        f = self.fake([run(2, "tip", conclusion="failure")], [
            (("GET", "/compare/green...tip"), {"commits": [{"sha": "tip", "commit": {"message": "Merge pull request #11 from a/b\n\nx"}}]}),
            (("GET", "/pulls/11"), {"node_id": "N11", "title": "Thing"}),
            (("POST", "/labels"), None), (("POST", "/comments"), None)])
        install(f)
        st = {"posted": [], "train": {"staging": {"judged": [], "green": "green"}}}
        mb.train(st)
        return f, st

    def test_red_batch_with_one_pr_reverts_it_when_enabled(self):
        f, st = self.red(True, {11})
        self.assertEqual(len(f.made("GQL", "mutation")), 1)
        self.assertEqual(f.made("POST", "/labels")[0][2], {"labels": ["ready"]})
        self.assertEqual(st["train"]["staging"]["reverted"], [11])
        self.assertIn("reverted", self.posted[0][1])

    def test_red_batch_only_reports_when_revert_is_off(self):
        f, st = self.red(False, {11})
        self.assertEqual(f.made("GQL", "mutation"), [])
        self.assertIn("Probable culprit #11", self.posted[0][1])

    def test_red_batch_without_a_saved_summary_waits(self):
        mb.summary_saved = lambda rid: False
        f = self.fake([run(2, "tip", conclusion="failure")])
        install(f)
        st = {"posted": [], "train": {"staging": {"judged": [], "green": "green"}}}
        mb.train(st)
        self.assertEqual(st["train"]["staging"]["judged"], [])
        self.assertEqual(self.posted, [])


class StepTimeout(unittest.TestCase):
    """(#5452) a step ended by its time limit is reported with what never ran, not as a likely flake."""
    LIMIT = " -> FAIL: did not finish, its step's timeout ended it"
    KILLED = ["step: scenarios-1.log" + LIMIT + " (ran 87 of 108 planned; 2 left RUNNING - killed mid-run by the step timeout; the rest never ran)",
              "step: scenarios-2.log" + LIMIT + " (ran 40 of 197 planned; the rest never ran)"]

    def setUp(self):
        mb.DRY, mb.TRAIN_REVERT = False, False
        self.posted = []
        self.saved = mb.board_post, mb.glob.glob, mb.ci_known_ok, mb.pr_touches_code
        mb.board_post = lambda s, b, to="dewey": self.posted.append(b)
        mb.ci_known_ok = lambda rid, base=None, pr=None: (False, [])
        mb.pr_touches_code = lambda n: False
        self.dir = tempfile.TemporaryDirectory()

    def tearDown(self):
        mb.board_post, mb.glob.glob, mb.ci_known_ok, mb.pr_touches_code = self.saved
        self.dir.cleanup()

    def judge(self, lines, green="green"):
        """The notice for a red batch of two PRs without src/ changes whose saved fail_lines.txt holds `lines`."""
        path = os.path.join(self.dir.name, "fail_lines.txt")
        with open(path, "wb") as f:
            f.write(b"".join(x if isinstance(x, bytes) else x.encode() + b"\n" for x in lines))
        mb.glob.glob = lambda pattern: [path if pattern.endswith("fail_lines.txt") else self.dir.name]
        commits = [{"sha": "m1", "parents": [{"sha": "green"}], "commit": {"message": "Merge pull request #11 from a/b"}},
                   {"sha": "tip", "parents": [{"sha": "m1"}], "commit": {"message": "Merge pull request #12 from a/c"}}]
        install(Fake([(("GET", "/compare/"), {"commits": commits})]))
        mb.judge_batch("staging", run(2, "tip", conclusion="failure"), {"green": green} if green else {}, {"posted": []})
        return self.posted[0]

    def test_a_killed_step_reports_what_never_ran(self):
        body = self.judge(self.KILLED)
        self.assertIn("Timed out: scenarios-1.log: ran 87 of 108, 21 never ran; scenarios-2.log: ran 40 of 197, 157 never ran.", body)
        self.assertNotIn("flake", body)

    def test_a_killed_step_without_a_plan_says_the_count_is_unknown(self):
        body = self.judge(["step: scenarios-pose.log" + self.LIMIT])
        self.assertIn("Timed out: scenarios-pose.log: count of scenarios that never ran unknown.", body)
        self.assertNotIn("flake", body)

    def test_a_flake_is_still_called_a_flake(self):
        body = self.judge(["scenario: audio/directions -> FAIL: still RUNNING when the job ended (hung: its step timed out or was cancelled)"])
        self.assertIn("a flake is likelier", body)
        self.assertNotIn("Timed out", body)

    def test_a_normal_failure_with_a_split_character_has_no_timeout_note(self):
        body = self.judge(["scenario: a/b -> FAIL: expected 1", b"scenario: c/d -> FAIL: cut \xe2\x80\n"])
        self.assertNotIn("Timed out", body)

    def test_a_split_character_does_not_stop_the_real_ci_known_ok(self):
        mb.ci_known_ok = self.saved[2]
        for name, data in (("meta.json", b"{}"), ("known_failures.txt", b"# cut \xe2\x80\n")):
            with open(os.path.join(self.dir.name, name), "wb") as f:
                f.write(data)
        body = self.judge([b"scenario: c/d -> FAIL: cut \xe2\x80\n"])
        self.assertIn("is red with a new failure", body)

    def test_no_green_baseline_still_reports_the_timeout(self):
        self.assertIn("157 never ran", self.judge(self.KILLED, green=None))


class EvidenceGuard(unittest.TestCase):
    """(#2542) auto-merge on a runner-evidence PR is turned off while its runner run is queued or running."""
    def guard(self, runs, labels=("ready", "runner-evidence")):
        mb.TRAIN, mb.DRY = False, False
        f = Fake([(("GET", "/actions/workflows/selfhosted.yml/runs"), {"workflow_runs": runs}),
                  (("GET", "/commits/"), {"parents": [{"sha": "p"}]})])
        install(f)
        pr = {"number": 7, "node_id": "N7", "base": {"ref": "staging"}, "head": {"sha": "h"}, "auto_merge": {"merge_method": "SQUASH"}}
        mb.guard_evidence(pr, set(labels))
        return f, pr

    def test_a_queued_run_turns_auto_merge_off(self):
        f, pr = self.guard([run(1, "h", status="queued", conclusion=None)])
        self.assertEqual([c for c in f.calls if c[0] == "GQL"][0][2], {"id": "N7"})
        self.assertIsNone(pr["auto_merge"])

    def test_a_running_run_turns_auto_merge_off(self):
        f, _ = self.guard([run(1, "h", status="in_progress", conclusion=None)])
        self.assertEqual(len([c for c in f.calls if c[0] == "GQL"]), 1)

    def test_a_passing_run_leaves_it_on(self):
        f, pr = self.guard([run(1, "h")])
        self.assertEqual([c for c in f.calls if c[0] == "GQL"], [])
        self.assertIsNotNone(pr["auto_merge"])

    def test_no_run_at_all_turns_it_off(self):
        f, _ = self.guard([])
        self.assertEqual(len([c for c in f.calls if c[0] == "GQL"]), 1)

    def test_a_pr_without_the_label_is_left_alone(self):
        f, pr = self.guard([run(1, "h", status="queued", conclusion=None)], labels=("ready",))
        self.assertEqual(f.calls, [])
        self.assertIsNotNone(pr["auto_merge"])


class ManualCi(unittest.TestCase):
    """(#5559) "CI ok (manual)" is not GitHub's required check: the bot holds the merge while it is red."""

    def cycle(self, checks, auto_merge=None, labels=("ready",), refuse=False, head="h"):
        """One cycle over one PR at `head`; commit h has these check runs (name, conclusion, started_at)."""
        mb.DRY, mb.TRAIN, mb.BOARD_DB = False, False, "/nonexistent"
        self.posted = []
        mb.board_post = lambda s, b, to="dewey": self.posted.append(s)
        cr = [{"name": n, "conclusion": c, "status": "completed", "started_at": t} for n, c, t in checks]

        def named(path, body):
            want = path.split("check_name=")[1].split("&")[0]
            want = want.replace("%20", " ").replace("%28", "(").replace("%29", ")")
            return {"check_runs": [c for c in cr if c["name"] == want and "/commits/h/" in path]}

        def unnamed(path, body):
            return {"check_runs": cr if "/commits/h/" in path else []}

        pr ={"number": 7, "node_id": "N7", "title": "t", "html_url": "u", "draft": False, "auto_merge": auto_merge,
              "base": {"ref": "staging"}, "head": {"sha": head, "ref": "b"}, "labels": [{"name": x} for x in labels]}
        f = Fake([(("GET", "/pulls?state=open"), [pr]), (("GET", "check_name="), named),
                  (("GET", "/check-runs"), unnamed),(("GET", "/pulls/7"), {}),
                  (("PUT", "/pulls/7/merge"), {}), (("GET", "/actions/workflows/selfhosted.yml/runs"), {"workflow_runs": []})])
        install(f)
        if refuse:  # GitHub refuses auto-merge when the required checks already passed
            def gql(query, variables):
                f.calls.append(("GQL", query[:40], variables))
                raise RuntimeError("Pull request is in clean status")
            mb.gql = gql
        mb.cycle("MERGE", {"posted": [], "retargeted": []})
        return f

    GREEN = ("CI ok", "success", "1")
    RED_MANUAL = ("CI ok (manual)", "failure", "2")

    def test_red_manual_holds_a_green_pr(self):
        for refuse in (False, True):
            f = self.cycle([self.GREEN, self.RED_MANUAL], refuse=refuse)
            self.assertEqual(f.made("GQL", "mutation") + f.made("PUT", "/merge"), [])
            self.assertEqual(len(self.posted), 1)

    def test_red_manual_turns_auto_merge_off(self):
        f = self.cycle([self.RED_MANUAL], auto_merge={"merge_method": "MERGE"})
        self.assertEqual(len(f.made("GQL", "disablePullRequest")), 1)  # (Fake.gql keeps 40 characters)

    def test_red_manual_with_auto_merge_off_sends_no_mutation(self):
        for auto_merge in ({}, None):
            f = self.cycle([self.RED_MANUAL], auto_merge=auto_merge)
            self.assertEqual(f.made("GQL", "mutation") + f.made("PUT", "/merge"), [])  # no disable, enable or merge

    def test_a_pr_without_ready_is_left_alone(self):
        f = self.cycle([self.RED_MANUAL], auto_merge={"merge_method": "MERGE"}, labels=())
        self.assertEqual(f.made("GQL", "disablePullRequest") + f.made("GET", "check_name="), [])

    def test_green_manual_without_a_pr_run_does_not_merge(self):
        f = self.cycle([("CI ok (manual)", "success", "2")], refuse=True)
        self.assertEqual(f.made("PUT", "/merge"), [])

    def test_no_manual_run_merges_as_before(self):
        f = self.cycle([self.GREEN], refuse=True)
        self.assertEqual(len(f.made("PUT", "/pulls/7/merge")), 1)
        self.assertEqual(self.posted, [])

    def test_a_newer_green_manual_run_clears_the_red_one(self):
        # GitHub lists the newest first
        f = self.cycle([self.GREEN, ("CI ok (manual)", "success", "3"), self.RED_MANUAL])
        self.assertEqual(len(f.made("GQL", "PullRequestMergeMeth")), 1)  # the enable mutation

    def test_a_new_head_without_a_manual_run_is_not_held(self):
        f = self.cycle([self.GREEN, self.RED_MANUAL], head="h2")
        self.assertEqual(len(f.made("GQL", "PullRequestMergeMeth")), 1)
        self.assertEqual(self.posted, [])


class ReadyRemoved(unittest.TestCase):
    """(#5983) removing `ready` turns off the auto-merge the bot turned on, and only that one."""
    ON = {"merge_method": "MERGE"}

    def setUp(self):
        mb.DRY, mb.TRAIN, mb.BOARD_DB = False, False, "/nonexistent"

    def cycle(self, state, auto_merge=None, labels=(), draft=False, fail=False):
        pr = {"number": 7, "node_id": "N7", "title": "t", "html_url": "u", "draft": draft, "auto_merge": auto_merge,
              "base": {"ref": "staging"}, "head": {"sha": "h", "ref": "b"}, "labels": [{"name": x} for x in labels]}
        f = Fake([(("GET", "/pulls?state=open"), [pr]), (("GET", "/check-runs"), {"check_runs": []}),
                  (("GET", "/pulls/7"), {})])
        install(f)
        if fail:
            def gql(query, variables):
                f.calls.append(("GQL", query[:40], variables))
                raise RuntimeError("boom")
            mb.gql = gql
        mb.cycle("MERGE", state)
        return f

    @staticmethod
    def state(*mine):
        return {"posted": [], "retargeted": [], "automerged": list(mine)}

    def test_turns_off_what_the_bot_turned_on(self):
        state = {"posted": [], "retargeted": []}
        self.cycle(state, labels=("ready",))
        self.assertEqual(state["automerged"], [7])
        f = self.cycle(state, auto_merge=self.ON)
        self.assertEqual([c[2] for c in f.made("GQL", "disablePullRequest")], [{"id": "N7"}])
        self.assertEqual(len(f.calls), 2)  # the list and the mutation
        self.assertEqual(state["automerged"], [])

    def test_leaves_what_a_person_turned_on(self):
        for labels in ((), ("ready",)):
            state = self.state()
            f = self.cycle(state, auto_merge=self.ON, labels=labels)
            self.assertEqual(f.made("GQL", "mutation"), [])
            self.assertEqual(state["automerged"], [])

    def test_keeps_it_while_ready_is_set(self):
        state = self.state(7)
        f = self.cycle(state, auto_merge=self.ON, labels=("ready",))
        self.assertEqual(f.made("GQL", "mutation"), [])
        self.assertEqual(state["automerged"], [7])

    def test_forgets_a_pr_whose_auto_merge_is_already_off(self):
        state = self.state(7)
        self.cycle(state)
        self.assertEqual(state["automerged"], [])
        f = self.cycle(state, auto_merge=self.ON)  # turned on again by hand
        self.assertEqual(f.made("GQL", "mutation"), [])

    def test_a_failed_disable_is_tried_again(self):
        state = self.state(7)
        self.cycle(state, auto_merge=self.ON, fail=True)
        self.assertEqual(state["automerged"], [7])
        f = self.cycle(state, auto_merge=self.ON)
        self.assertEqual(len(f.made("GQL", "disablePullRequest")), 1)

    def test_dry_run_sends_nothing_and_keeps_the_record(self):
        mb.DRY = True
        self.addCleanup(setattr, mb, "DRY", False)
        state = self.state(7)
        f = self.cycle(state, auto_merge=self.ON)
        self.assertEqual(f.made("GQL", "mutation"), [])
        self.assertEqual(state["automerged"], [7])


class LabelMerged(unittest.TestCase):
    """(#2951) issues of a PR merged into staging get `fixed in open PR`."""
    NOW = 1764650000  # 2025-12-02T04:33:20Z

    def setUp(self):
        mb.DRY = False

    def fake(self, prs, issues):
        def pulls(p, b):
            return prs if "base=staging" in p else []
        return Fake([(("GET", "/pulls?state=closed"), pulls),
                     (("GET", "/issues/"), lambda p, b: issues[int(p.rsplit("/", 1)[1])]),
                     (("POST", "/labels"), None)])

    @staticmethod
    def pr(n, title, merged="2025-12-02T01:00:00Z", body=""):
        return {"number": n, "title": title, "merged_at": merged, "body": body}

    @staticmethod
    def issue(state="open", labels=(), subs=0, pull=False):
        i = {"state": state, "labels": [{"name": x} for x in labels], "sub_issues_summary": {"total": subs}}
        if pull:
            i["pull_request"] = {}
        return i

    def labelled(self, f):
        return sorted(int(c[1].split("/issues/")[1].split("/")[0]) for c in f.made("POST", "/labels"))

    def test_labels_issues_named_with_a_closing_keyword_once(self):
        f = self.fake([self.pr(10, "Fix the sky (#5, #6)", body="Fixes #5. Closes #6. Completes #8.")],
                      {5: self.issue(), 6: self.issue(), 8: self.issue()})
        install(f)
        state = {}
        mb.label_merged(state, self.NOW)
        self.assertEqual(self.labelled(f), [5, 6, 8])  # (user 2026-12-04) "Completes #N" is the non-closing form
        self.assertEqual(f.made("POST", "/labels")[0][2], {"labels": ["fixed in open PR"]})
        mb.label_merged(state, self.NOW)
        self.assertEqual(len(f.made("POST", "/labels")), 3)  # PR 10 is remembered

    def test_leaves_closed_labelled_tracking_and_pr_numbers(self):
        f = self.fake([self.pr(11, "Many (#1, #2, #3, #4, #7)", body="Fixes #1. Fixes #2. Fixes #3. Fixes #4. Fixes #7.")],
                      {1: self.issue(state="closed"), 2: self.issue(labels=["fixed in open PR"]), 3: self.issue(subs=2),
                       4: self.issue(pull=True), 7: self.issue(labels=["tracking"])})
        install(f)
        mb.label_merged({}, self.NOW)
        self.assertEqual(self.labelled(f), [])

    def test_bare_numbers_unmerged_and_old_prs_are_skipped(self):
        f = self.fake([self.pr(12, "Proj_PreviewPath sampler (#5)", body="Slice 1 of #5, see #9."), self.pr(13, "Thing (#5)", merged=None, body="Fixes #5"),
                       self.pr(14, "Old (#5)", merged="2025-11-20T01:00:00Z", body="Fixes #5")],
                      {5: self.issue(), 9: self.issue()})
        install(f)
        mb.label_merged({}, self.NOW)
        self.assertEqual(self.labelled(f), [])


class Paging(unittest.TestCase):
    """(#5323) the pulls lists are read past their first page."""
    def setUp(self):
        mb.DRY, mb.TRAIN = False, False
        mb.BOARD_DB = "/nonexistent"

    @staticmethod
    def page(path):
        return int(path.split("&page=")[1]) if "&page=" in path else 1

    def test_a_ready_pr_on_page_2_of_the_open_list_is_handled_once(self):
        def pr(n, labels=()):
            return {"number": n, "node_id": "N%d" % n, "title": "t", "draft": False, "base": {"ref": "staging"},
                    "head": {"sha": "s%d" % n, "ref": "b"}, "labels": [{"name": x} for x in labels]}
        first = [pr(n) for n in range(300, 201, -1)] + [pr(201, ["ready"])]  # 100 entries
        pages = {1: first, 2: [first[-1], pr(150), pr(149, ["ready"])]}  # 201 again: the list moved
        f = Fake([(("GET", "/pulls?state=open"), lambda p, b: pages[self.page(p)]),
                  (("GET", "/check-runs"), {"check_runs": []}),
                  (("GET", "/pulls/"), {"mergeable_state": "clean"})])
        install(f)
        mb.cycle("MERGE", {"posted": [], "retargeted": []})
        self.assertEqual([c[2]["id"] for c in f.calls if c[0] == "GQL"], ["N201", "N149"])
        self.assertEqual(len(f.made("GET", "/pulls?state=open")), 2)

    def test_the_closed_list_is_paged_until_2_days_back(self):
        def pr(n, updated="2025-12-02T02:00:00Z", merged=None, body=""):
            return {"number": n, "title": "t", "body": body, "merged_at": merged, "updated_at": updated}
        pages = {1: [pr(n) for n in range(100, 130)],  # 30 closed without a merge
                 2: [pr(n) for n in range(130, 158)] + [pr(158, merged="2025-12-02T01:00:00Z", body="Completes #5"),
                                                         pr(159, updated="2025-11-20T01:00:00Z")]}
        f = Fake([(("GET", "/pulls?state=closed"), lambda p, b: pages[self.page(p)] if "base=staging" in p else []),
                  (("GET", "/issues/5"), {"state": "open", "labels": []}),
                  (("POST", "/labels"), None)])
        install(f)
        mb.label_merged({}, LabelMerged.NOW)
        self.assertEqual(len(f.made("POST", "/issues/5/labels")), 1)
        self.assertEqual(len(f.made("GET", "base=staging")), 2)  # no page 3: page 2 ends 2 days back


class PcStopRerun(unittest.TestCase):
    """(#3648) A run killed by a gaming stop: rerun once, hold, never red, never counted."""
    def setUp(self):
        mb.DRY = False
        self.killed = set()
        mb.pc_stop_killed = lambda rid: rid in self.killed
        self.posted = []
        mb.board_post = lambda s, b: self.posted.append((s, b))

    def fake(self, rid, conclusion, extra=()):
        # head_sha "tip": train dispatches nothing
        return Fake([(("GET", "/actions/workflows/selfhosted.yml/runs"),
                      {"workflow_runs": [run(rid, "tip", conclusion=conclusion)]}),
                     (("POST", "/rerun-failed-jobs"), None)] + list(extra))

    def test_a_killed_run_is_rerun_once_and_holds(self):
        self.killed.add(9)
        f = self.fake(9, "cancelled")
        install(f)
        st = {"posted": []}
        s, why = mb.runner_state_sha("h", "staging", 7, st)
        self.assertEqual(s, "wait")
        self.assertIn("pc stop", why)
        self.assertEqual(len(f.made("POST", "/rerun-failed-jobs")), 1)
        mb.runner_state_sha("h", "staging", 7, st)  # no more rerun
        self.assertEqual(len(f.made("POST", "/rerun-failed-jobs")), 1)
        self.assertTrue(st.get("reruns"))

    def test_a_killed_run_without_state_still_holds(self):
        self.killed.add(9)
        f = self.fake(9, "failure")
        install(f)
        s, why = mb.runner_state_sha("h", "staging", 7)
        self.assertEqual(s, "wait")
        self.assertIn("pc stop", why)
        self.assertEqual(f.made("POST", "/rerun-failed-jobs"), [])

    def test_train_does_not_judge_a_killed_batch(self):
        self.killed.add(3)
        f = self.fake(3, "failure", [(("GET", "/branches/staging"), {"commit": {"sha": "tip"}})])
        install(f)
        st = {"posted": [], "train": {"staging": {"judged": [], "green": "tip"}}}
        mb.train(st)
        self.assertEqual(st["train"]["staging"]["judged"], [])
        self.assertEqual(self.posted, [])
        self.assertEqual(len(f.made("POST", "/rerun-failed-jobs")), 1)


class LaneOwner(unittest.TestCase):
    """(#4055) A notice goes to the lane that owns the PR, not "dewey"."""
    def test_resolution_order(self):
        self.assertEqual(mb.lane_owner({"number": 7, "head": {"ref": "p2-7"}}, ["coordinator-3"]), "coordinator-3")
        self.assertEqual(mb.lane_owner({"number": 8, "head": {"ref": "p2-8-batch2"}}), "coordinator-2")
        self.assertEqual(mb.lane_owner({"number": 9, "head": {"ref": "delegate-p2-9"}}), "coordinator-2")
        self.assertEqual(mb.lane_owner({"number": 10, "head": {"ref": "fix-widget"}}), "dewey")

    def test_task_lanes_for(self):
        import sqlite3, tempfile
        fd, path = tempfile.mkstemp(suffix=".db"); os.close(fd)
        saved = mb.BOARD_DB
        try:
            c = sqlite3.connect(path)
            c.execute("CREATE TABLE lane_tasks(id INTEGER, lane TEXT, links TEXT, done TEXT)")
            c.executemany("INSERT INTO lane_tasks(id, lane, links, done) VALUES (?,?,?,NULL)",
                          [(1, "coordinator-4", '{"pr": 7}'), (2, "coordinator-1", '{"pr": 8}'),
                           (3, "coordinator-2", "not json"), (4, "coordinator-3", '{"pr": 7}')])
            c.commit(); c.close()
            mb.BOARD_DB = path
            self.assertEqual(mb.task_lanes_for(7), ["coordinator-3", "coordinator-4"])
            self.assertEqual(mb.task_lanes_for(9), [])
        finally:
            mb.BOARD_DB = saved; os.remove(path)

    def test_task_lanes_for_accepts_string_pr(self):
        import sqlite3, tempfile
        fd, path = tempfile.mkstemp(suffix=".db"); os.close(fd)
        saved = mb.BOARD_DB
        try:
            c = sqlite3.connect(path)
            c.execute("CREATE TABLE lane_tasks(id INTEGER, lane TEXT, links TEXT, done TEXT)")
            c.executemany("INSERT INTO lane_tasks(id, lane, links, done) VALUES (?,?,?,NULL)",
                          [(1, "coordinator-5", '{"pr": "7"}')])
            c.commit(); c.close()
            mb.BOARD_DB = path
            self.assertEqual(mb.task_lanes_for(7), ["coordinator-5"])
        finally:
            mb.BOARD_DB = saved; os.remove(path)

    def test_task_lanes_for_link_shapes(self):
        import sqlite3, tempfile
        fd, path = tempfile.mkstemp(suffix=".db"); os.close(fd)
        saved = mb.BOARD_DB
        try:
            c = sqlite3.connect(path)
            c.execute("CREATE TABLE lane_tasks(id INTEGER, lane TEXT, links TEXT, done TEXT)")
            c.executemany("INSERT INTO lane_tasks(id, lane, links, done) VALUES (?,?,?,NULL)",
                          [(1, "coordinator-1", '{"pr": 4095}'),
                           (2, "coordinator-2", '{"pr": "#4035"}'),
                           (3, "coordinator-3", '{"pr": "https://github.com/DKoelzer01/RaylibGame/pull/4099"}'),
                           (4, "coordinator-4", '{"pr": 8, "prs": [9, "10"]}'),
                           (5, "coordinator-5", "not json")])
            c.commit(); c.close()
            mb.BOARD_DB = path
            self.assertEqual(mb.task_lanes_for(4095), ["coordinator-1"])
            self.assertEqual(mb.task_lanes_for(4035), ["coordinator-2"])
            self.assertEqual(mb.task_lanes_for(4099), ["coordinator-3"])
            self.assertEqual(mb.task_lanes_for(9), ["coordinator-4"])
            self.assertEqual(mb.task_lanes_for(10), ["coordinator-4"])
            self.assertEqual(mb.task_lanes_for(77), [])
        finally:
            mb.BOARD_DB = saved; os.remove(path)

    def test_task_lanes_for_done_task_orders_last(self):
        import sqlite3, tempfile
        fd, path = tempfile.mkstemp(suffix=".db"); os.close(fd)
        saved = mb.BOARD_DB
        try:
            c = sqlite3.connect(path)
            c.execute("CREATE TABLE lane_tasks(id INTEGER, lane TEXT, links TEXT, done TEXT)")
            c.execute("INSERT INTO lane_tasks VALUES (1, 'coordinator-8', '{\"pr\": 7}', '2026-12-01T00:00:00Z')")
            c.execute("INSERT INTO lane_tasks VALUES (2, 'coordinator-7', '{\"pr\": 7}', NULL)")
            c.execute("INSERT INTO lane_tasks VALUES (3, 'coordinator-6', '{\"pr\": 7}', NULL)")
            c.commit(); c.close()
            mb.BOARD_DB = path
            self.assertEqual(mb.task_lanes_for(7), ["coordinator-6", "coordinator-7", "coordinator-8"])
        finally:
            mb.BOARD_DB = saved; os.remove(path)

    def test_post_once_routes(self):
        posts, saved = [], mb.board_post
        mb.board_post = lambda s, b, t="dewey": posts.append(t)
        try:
            mb.post_once({"posted": []}, "7:abc:conflict", "subj", "body", "coordinator-2")
            self.assertEqual(posts, ["coordinator-2"])
        finally:
            mb.board_post = saved

    def test_board_post_logs_the_recipient(self):
        lines, saved_dry, saved_log = [], mb.DRY, mb.log
        mb.DRY = True
        mb.log = lambda *a: lines.append(" ".join(str(x) for x in a))
        try:
            mb.board_post("subj", "body", "coordinator-2")
        finally:
            mb.DRY, mb.log = saved_dry, saved_log
        self.assertEqual(len(lines), 1)
        self.assertIn("coordinator-2", lines[0])


class PushRed(unittest.TestCase):
    def setUp(self):
        self._saved = (mb.board_post, mb.task_lanes_for, mb.DRY)
        mb.DRY = False
        self.posted = []
        mb.board_post = lambda s, b, to="dewey": self.posted.append((to, s, b))
        mb.task_lanes_for = lambda n: []

    def tearDown(self):
        mb.board_post, mb.task_lanes_for, mb.DRY = self._saved

    def fake(self, runs, jobs=None, prs=(), pr=None):
        rules = [(("GET", "/actions/workflows/pr-checks.yml/runs"), {"workflow_runs": runs})]
        if jobs is not None:
            rules.append((("GET", "/actions/runs/"), {"jobs": jobs}))
        if prs:
            _commits, _parent = [], "green"
            for _i, _n in enumerate(prs):
                _sha = "red" if _i == len(prs) - 1 else "m%d" % _i
                _commits.append({"sha": _sha, "parents": [{"sha": _parent}],
                                 "commit": {"message": "Merge pull request #%s from x/y" % _n}})
                _parent = _sha
            rules.append((("GET", "/compare/"), {"commits": _commits}))
 
        if pr is not None:
            rules.append((("GET", "/pulls/"), pr))
        return Fake(rules)

    def test_failure_posts_once_to_lane_and_planner(self):
        runs = [run(2, "red", conclusion="failure", created="2026-11-29T02:00:00Z"),
                run(1, "green", conclusion="success", created="2026-11-29T01:00:00Z")]
        jobs = [{"name": "Windows", "conclusion": "failure"}, {"name": "static", "conclusion": "timed_out"},
                {"name": "CI ok", "conclusion": "success"}]
        pr = {"number": 11, "head": {"ref": "p2-foo"}, "html_url": "https://pr/11"}
        f = self.fake(runs, jobs, prs=[11], pr=pr)
        install(f)
        st = {"posted": []}
        mb.push_red(st)
        self.assertEqual([p[0] for p in self.posted], ["coordinator-2", "planner"])
        self.assertIn("Windows, static", self.posted[0][1])
        mb.push_red(st)
        self.assertEqual(len(self.posted), 2)

    def test_cancelled_newest_skipped_older_red_posts(self):
        runs = [run(3, "new", status="completed", conclusion="cancelled", created="2026-11-29T03:00:00Z"),
                run(2, "red", conclusion="failure", created="2026-11-29T02:00:00Z"),
                run(1, "green", conclusion="success", created="2026-11-29T01:00:00Z")]
        pr = {"number": 11, "head": {"ref": "p2-foo"}, "html_url": "https://pr/11"}
        f = self.fake(runs, jobs=[{"name": "Windows", "conclusion": "failure"}], prs=[11], pr=pr)
        install(f)
        mb.push_red({"posted": []})
        self.assertEqual([p[0] for p in self.posted], ["coordinator-2", "planner"])

    def test_only_cancelled_does_nothing(self):
        f = self.fake([run(3, "new", status="completed", conclusion="cancelled", created="2026-11-29T03:00:00Z")])
        install(f)
        st = {"posted": ["pushred:staging:Windows"]}
        mb.push_red(st)
        self.assertEqual(self.posted, [])
        self.assertEqual(st["posted"], ["pushred:staging:Windows"])

    def test_success_clears_signature(self):
        f = self.fake([run(1, "green", conclusion="success")])
        install(f)
        st = {"posted": ["pushred:staging:Windows", "other"]}
        mb.push_red(st)
        self.assertEqual(st["pushred"], {"green": "green"})
        self.assertEqual(st["posted"], ["other"])
        f2 = self.fake([run(2, "red", conclusion="failure", created="2026-11-29T02:00:00Z")],
                       jobs=[{"name": "Windows", "conclusion": "failure"}], prs=[11],
                       pr={"number": 11, "head": {"ref": "p2-foo"}, "html_url": "https://pr/11"})
        install(f2)
        mb.push_red(st)
        self.assertEqual(len(self.posted), 2)

    def test_second_cause_in_same_job_posts_again_same_cause_does_not(self):
        runs = [run(2, "red", conclusion="failure", created="2026-11-29T02:00:00Z"),
                run(1, "green", conclusion="success", created="2026-11-29T01:00:00Z")]
        pr = {"number": 11, "head": {"ref": "p2-foo"}, "html_url": "https://pr/11"}
        jobs = [{"name": "Windows", "conclusion": "failure",
                 "steps": [{"name": "Build", "conclusion": "success"}, {"name": "Test", "conclusion": "failure"}]}]
        install(self.fake(runs, jobs, prs=[11], pr=pr))
        st = {"posted": []}
        mb.push_red(st)
        self.assertEqual(len(self.posted), 2)
        self.assertIn("Windows: Test", self.posted[0][1])
        self.assertIn("Windows: Test", self.posted[0][2])
        mb.push_red(st)
        self.assertEqual(len(self.posted), 2)
        jobs2 = [{"name": "Windows", "conclusion": "failure",
                  "steps": [{"name": "Lint", "conclusion": "failure"}]}]
        install(self.fake(runs, jobs2, prs=[11], pr=pr))
        mb.push_red(st)
        self.assertEqual(len(self.posted), 4)
        self.assertIn("Windows: Lint", self.posted[2][1])
        jobs3 = [{"name": "Windows", "conclusion": "timed_out", "steps": [{"name": "Build", "conclusion": "success"}]}]
        install(self.fake(runs, jobs3, prs=[11], pr=pr))
        mb.push_red(st)
        self.assertEqual(len(self.posted), 6)
        self.assertIn("Windows: timed out", self.posted[4][1])

    def test_multiple_prs_go_to_dewey_and_planner(self):
        runs = [run(2, "red", conclusion="failure", created="2026-11-29T02:00:00Z"),
                run(1, "green", conclusion="success", created="2026-11-29T01:00:00Z")]
        pr = {"number": 11, "head": {"ref": "p2-foo"}, "html_url": "https://pr/11"}
        f = self.fake(runs, jobs=[{"name": "Windows", "conclusion": "failure"}], prs=[11, 12], pr=pr)
        install(f)
        mb.push_red({"posted": []})
        self.assertEqual([p[0] for p in self.posted], ["dewey", "planner"])
        self.assertIn("#11", self.posted[0][2])
        self.assertIn("#12", self.posted[0][2])


if __name__ == "__main__":
    unittest.main()
