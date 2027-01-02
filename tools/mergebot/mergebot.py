#!/usr/bin/env python3
"""RaylibGame merge bot (#1744 piece 1). Polls open PRs into managed bases; no model involved."""
import base64
import calendar, json, os, re, sqlite3, time, urllib.request, urllib.error, glob

REPO = os.environ.get("REPO", "DKoelzer01/RaylibGame")
TOKEN = os.environ["GITHUB_MERGE_TOKEN"]
MANAGED = {'staging', 'ladder'}
PROTECTED = MANAGED | {'develop', 'main'}  # long-lived: never a stacked PR's base to retarget (#2135)
DRY = os.environ.get("DRY_RUN", "0").lower() not in ("", "0", "false", "off")
def flag(name):
    return os.environ.get(name, "0").lower() not in ("", "0", "false", "off")


# (#2297 merge train, user 2026-11-28) TRAIN=1: a PR merges on hosted "CI ok" alone (runner-evidence stays on the PR as
# advice only), and the bot itself dispatches one runner batch on the new tip of TRAIN_BASES whenever none is running; a
# red batch with a new failure names its culprit and, with TRAIN_REVERT=1, reverts it. All off by default: the file
# behaves as the bot deployed before the train until the deploy sets them.
TRAIN = flag("TRAIN")
TRAIN_REVERT = flag("TRAIN_REVERT")
PLANNER = "planner"
TRAIN_BASES = set(os.environ.get("TRAIN_BASES", "staging").split(","))
INTERVAL = int(os.environ.get("INTERVAL", "120"))
CYCLES = int(os.environ.get("CYCLES", "0"))  # 0 = forever
STATE = os.environ.get("STATE_FILE", "/state/state.json")
BOARD_DB = os.environ.get("BOARD_DB", "/data/mcp.db")
API = "https://api.github.com"


def log(*a):
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "[dry]" if DRY else "[live]", *a, flush=True)


def req(method, path, body=None):
    url = path if path.startswith("http") else API + path
    data = json.dumps(body).encode() if body is not None else None
    r = urllib.request.Request(url, data=data, method=method, headers={
        "Authorization": "Bearer " + TOKEN, "Accept": "application/vnd.github+json",
        "X-GitHub-Api-Version": "2022-11-28", "User-Agent": "mergebot"})
    try:
        with urllib.request.urlopen(r, timeout=30) as f:
            raw = f.read()
            return json.loads(raw) if raw else None
    except urllib.error.HTTPError as e:
        raise RuntimeError("%s %s -> %s %r" % (method, path, e.code, e.read()[:300]))


def gql(query, variables):
    out = req("POST", "/graphql", {"query": query, "variables": variables})
    if out.get("errors"):
        raise RuntimeError("graphql: " + json.dumps(out["errors"])[:300])
    return out["data"]


def load_state():
    try:
        with open(STATE) as f:
            return json.load(f)
    except (OSError, ValueError):
        return {"posted": [], "retargeted": []}


def save_state(s):
    os.makedirs(os.path.dirname(STATE), exist_ok=True)
    with open(STATE + ".tmp", "w") as f:
        json.dump(s, f)
    os.replace(STATE + ".tmp", STATE)


def board_post(subject, body, to="dewey"):
    """Same store board_post in server.py writes: messages + message_reads in the MCP sqlite db."""
    if DRY:
        log("would post to board:", subject, "->", to)
        return
    c = sqlite3.connect(BOARD_DB, timeout=10)
    try:
        with c:
            now = time.time()
            cur = c.execute("INSERT INTO messages(sender,recipient,subject,body,reply_to,created) VALUES (?,?,?,?,?,?)",
                            ("mergebot", to, subject, body, None, now))
            c.execute("INSERT OR IGNORE INTO message_reads VALUES (?,?,?)", (cur.lastrowid, "mergebot", now))
    finally:
        c.close()
    log("posted to board:", subject, "->", to)


def merge_method():
    r = req("GET", "/repos/" + REPO)
    return "MERGE" if r.get("allow_merge_commit") else ("SQUASH" if r.get("allow_squash_merge") else "REBASE")


def base_known_patterns(base):
    """known_failures.txt patterns on the PR's base branch now: a flake listed there after the PR branched (e.g. #1760)
    is known for the PR too, without merging the base in and running the runner again."""
    pats = []
    try:
        r = req("GET", "/repos/%s/contents/tools/ci/known_failures.txt?ref=%s" % (REPO, base))
        for line in base64.b64decode(r["content"]).decode("utf-8", "replace").splitlines():
            if line.strip() and not line.lstrip().startswith("#"):
                p = [x.strip() for x in line.split("|")]
                if len(p) >= 2:
                    pats.append(p[0])
    except Exception as e:
        log("base known_failures (%s) not read: %s" % (base, e))
    return pats


# (#1871 follow-up, user 2026-11-27) "known-flaky": in a PR that touches no src/ or resources/ (CI, tools, docs), a
# NEW scenario failure counts as known when that scenario passed at least FLAKY_RATE of its newest runner results on the
# integration branch (at least FLAKY_MIN results). Such a PR can't have made a scenario fail, and without the rule each
# flake on staging costs a CI-only PR another ~2 h runner round. .github/CI.md describes it.
FLAKY_RATE = float(os.environ.get("FLAKY_RATE", "0.6"))
FLAKY_MIN = int(os.environ.get("FLAKY_MIN", "5"))
FLAKY_LAST = 20
# the integration branch's runs; m84-integration is its name before 2026-11-26 (#1870), kept for the history
FLAKY_BRANCHES = set(os.environ.get("FLAKY_BRANCHES", "staging,m84-integration").split(","))
SCENARIO_RE = re.compile(r"scenario: (\S+) -> FAIL")


def pr_touches_code(n):
    """True when PR #n changes anything under src/ or resources/ (or its file list can't be read: then no exemption)."""
    try:
        for page in range(1, 31):
            files = req("GET", "/repos/%s/pulls/%s/files?per_page=100&page=%d" % (REPO, n, page))
            if any(f["filename"].startswith(("src/", "resources/")) for f in files):
                return True
            if len(files) < 100:
                return False
    except Exception as e:
        log("#%s: files not read (%s): no known-flaky exemption" % (n, e))
    return True


def branch_pass_rate(scenario):
    """(passes, results) over the scenario's newest FLAKY_LAST runner results on the integration branch, from the saved
    summaries (the data the MCP scenario_history tool reads)."""
    rows = []
    for jd in glob.glob("/ci/*/*/*"):
        try:
            with open(os.path.join(jd, "meta.json")) as f:
                m = json.load(f)
            if m.get("branch") not in FLAKY_BRANCHES:
                continue
            if m.get("pc_stop"):
                continue  # (#3648) killed by the PC game guard: not a scenario result
            with open(os.path.join(jd, "scenarios.tsv")) as f:
                for l in f:
                    s = l.rstrip("\n").split("\t")
                    if len(s) > 1 and s[0] == scenario:
                        rows.append((s[3] if len(s) > 3 else "", s[1]))
        except (OSError, ValueError):
            continue
    rows.sort(reverse=True)
    rows = rows[:FLAKY_LAST]
    return sum(1 for _, v in rows if v == "PASS"), len(rows)


def known_flaky(line):
    """Why a NEW failure line counts as known-flaky, or None. Only scenario lines qualify (bench/join lines don't)."""
    m = SCENARIO_RE.search(line)
    if not m:
        return None
    ok, total = branch_pass_rate(m.group(1))
    if total >= FLAKY_MIN and ok >= FLAKY_RATE * total:
        return "%s %d/%d on staging" % (m.group(1), ok, total)
    return None


def ci_known_ok(run_id, base=None, pr=None):
    """(ok, flaky): ok when the run has saved summaries and every failure line matches known_failures.txt (the run's
    own copy, plus the base branch's current one) or, for PR #pr touching no src/ or resources/, is known-flaky.
    flaky lists the known-flaky reasons used."""
    found = False
    flaky = []
    code = None  # whether the PR touches src/resources: read only when a line needs the exemption
    extra = base_known_patterns(base) if base else []
    for jd in glob.glob("/ci/*/%s/*" % run_id):
        if not os.path.exists(os.path.join(jd, "meta.json")):
            continue
        found = True
        pats = list(extra)
        try:
            for line in open(os.path.join(jd, "known_failures.txt"), errors="replace"):
                if line.strip() and not line.lstrip().startswith("#"):
                    p = [x.strip() for x in line.split("|")]
                    if len(p) >= 2:
                        pats.append(p[0])
        except OSError:
            pass
        try:
            for line in open(os.path.join(jd, "fail_lines.txt"), errors="replace"):  # lines are cut by bytes
                if "-> FAIL" in line and not any(re.search(p, line) for p in pats):
                    if pr is None:
                        return False, flaky
                    if code is None:
                        code = pr_touches_code(pr)
                    why = None if code else known_flaky(line)
                    if not why:
                        return False, flaky
                    flaky.append(why)
        except OSError:
            pass
    return found, flaky


NO_RUN = "no selfhosted run for head SHA"


def in_base(sha, base):
    """True when commit sha is already part of branch base (it is behind or level with it)."""
    return req("GET", "/repos/%s/compare/%s...%s" % (REPO, base, sha)).get("status") in ("behind", "identical")


def evidence_shas(sha, base, depth=12):
    """[sha, then its ancestors] whose runner runs still count as evidence for sha (#2297): walk first parents while the
    commit is a merge whose other parents are already in the base, i.e. the only commits since that run are merges of
    the base into the PR branch (a conflict fix or an update-branch invalidated a good run by changing the head SHA)."""
    out = [sha]
    for _ in range(depth):
        parents = [p["sha"] for p in req("GET", "/repos/%s/commits/%s" % (REPO, out[-1]))["parents"]]
        if len(parents) < 2 or not all(in_base(p, base) for p in parents[1:]):
            break
        out.append(parents[0])
    return out


def runner_state(sha, base=None, pr=None, state=None):
    """('pass'|'wait', why) for the newest selfhosted.yml run on this head SHA, else on the newest ancestor head that has
    one when only merges of the base came after it."""
    st, why = runner_state_sha(sha, base, pr, state)
    if why != NO_RUN or not base:
        return st, why
    for s in evidence_shas(sha, base)[1:]:
        st, why = runner_state_sha(s, base, pr, state)
        if why != NO_RUN:
            return st, "%s (ancestor head %s: only merges of %s since)" % (why, s[:8], base)
    return "wait", NO_RUN


def runner_state_sha(sha, base=None, pr=None, state=None):
    runs = req("GET", "/repos/%s/actions/workflows/selfhosted.yml/runs?head_sha=%s&per_page=20" % (REPO, sha))["workflow_runs"]
    if not runs:
        return "wait", NO_RUN
    runs.sort(key=lambda r: r["created_at"], reverse=True)
    newest = runs[0]
    if newest["status"] != "completed":
        return "wait", "run %s %s" % (newest["id"], newest["status"])
    if newest["conclusion"] == "success":
        return "pass", "run %s success" % newest["id"]
    if newest["conclusion"] in ("cancelled", "failure") and pc_stop_killed(newest["id"]):
        if state is not None:
            rerun_pc_stop(newest["id"], state)
        return "wait", "run %s %s killed by pc stop (#3648)" % (newest["id"], newest["conclusion"])
    ok, flaky = ci_known_ok(newest["id"], base, pr)
    if ok:
        return "pass", "run %s only known failures%s" % (
            newest["id"], (" (known-flaky, no src/resources changes: %s)" % "; ".join(sorted(set(flaky)))) if flaky else "")
    return "wait", "run %s %s (new failures or no summary)" % (newest["id"], newest["conclusion"])


# (#5559) a workflow_dispatch run of pr-checks.yml reports this name, not "CI ok": GitHub's required check does not see
# it, so the bot holds the merge itself while it is red.
MANUAL_CI = "CI ok (manual)"


def manual_red(check_runs):
    """True when the newest "CI ok (manual)" among check_runs that has a verdict is red: a later green one clears it."""
    done = [c for c in check_runs if c["name"] == MANUAL_CI and c["conclusion"] in ("success", "failure", "timed_out")]
    return bool(done) and max(done, key=lambda c: c.get("started_at") or "")["conclusion"] != "success"


def manual_ci_red(sha):
    path = "/repos/%s/commits/%s/check-runs?check_name=CI%%20ok%%20%%28manual%%29&filter=all&per_page=100"
    return manual_red(req("GET", path % (REPO, sha))["check_runs"])


def disable_auto_merge(pr):
    if not DRY:
        gql("mutation($id:ID!){disablePullRequestAutoMerge(input:{pullRequestId:$id}){clientMutationId}}", {"id": pr["node_id"]})
    pr["auto_merge"] = None


def release_auto_merge(pr, labels, state):
    """(#5983) Turn auto-merge off again when `ready` was removed from a PR the bot turned it on for (state "automerged").
    The API's auto_merge.enabled_by is only an account, which the bot's token may share with a person, so the bot's own
    record decides: auto-merge a person turned on is not in it. No API call unless there is something to turn off."""
    n, mine = pr["number"], state.setdefault("automerged", [])
    if n not in mine:
        return
    if pr.get("auto_merge"):
        if pr["draft"] or "ready" in labels:
            return
        log("#%s: auto-merge is on but 'ready' was removed: turning it off" % n)
        disable_auto_merge(pr)
    if not DRY:
        mine.remove(n)  # off now: if someone turns it on again, that one is not the bot's


def failing_checks(sha):
    cr = req("GET", "/repos/%s/commits/%s/check-runs?per_page=100" % (REPO, sha))["check_runs"]
    names = [c["name"] for c in cr if c["conclusion"] in ("failure", "timed_out")]
    return names, any(c["name"] == "CI ok" and c["conclusion"] == "failure" for c in cr) or manual_red(cr)


def ci_ok_green(sha):
    """True when the newest "CI ok" check run on sha succeeded (the one required check)."""
    cr = req("GET", "/repos/%s/commits/%s/check-runs?check_name=CI%%20ok&per_page=20" % (REPO, sha))["check_runs"]
    cr.sort(key=lambda c: c.get("started_at") or "", reverse=True)
    return bool(cr) and cr[0]["status"] == "completed" and cr[0]["conclusion"] == "success"


def handle_stack(pr, state):
    """A PR stacked on a feature branch: once that branch merged into staging/ladder, point the PR at staging/ladder.
    (#2135) Only that: the old rule took any base that had once been the head of a merged PR, so release PR #2129 into
    develop went to main (develop -> main merged as #3 long ago). Now the base must be a feature branch (never main,
    develop, staging or ladder), merged into a managed base, with no commits on it after that merge (its tip is the merged
    head, or it was deleted). The repo doesn't delete merged branches, so "deleted" alone would end every retarget."""
    n, base = pr["number"], pr["base"]["ref"]
    if base in PROTECTED:
        return
    owner = REPO.split("/")[0]
    closed = req("GET", "/repos/%s/pulls?state=closed&head=%s:%s&per_page=5" % (REPO, owner, base))
    merged = [p for p in closed if p.get("merged_at") and p["base"]["ref"] in MANAGED]
    if not merged:
        return
    last = max(merged, key=lambda p: p["merged_at"])
    new_base = last["base"]["ref"]
    key = "%s:%s->%s" % (n, base, new_base)
    if key in state["retargeted"]:
        return
    try:
        tip = req("GET", "/repos/%s/branches/%s" % (REPO, base))["commit"]["sha"]
    except RuntimeError as e:
        if "-> 404" not in str(e):
            raise
        tip = None  # deleted after the merge
    if tip is not None and tip != last["head"]["sha"]:
        return  # the branch moved on after #last merged: still someone's base, not a finished stack step
    if DRY:
        log("#%s: would retarget %s -> %s (#%s merged) and update-branch" % (n, base, new_base, last["number"]))
        return
    req("PATCH", "/repos/%s/pulls/%s" % (REPO, n), {"base": new_base})
    state["retargeted"].append(key)  # (before update-branch: a conflict there must not repeat the retarget)
    log("#%s: retargeted %s -> %s (#%s merged)" % (n, base, new_base, last["number"]))
    req("PUT", "/repos/%s/pulls/%s/update-branch" % (REPO, n), {})
    log("#%s: update-branch done" % n)


# (#4055) a lane post wakes that lane's coordinator (sessions.md "Board delivery"); "dewey" wakes nobody.
LANE_RE = re.compile(r"(?:^|-)p([1-4])-")  # e.g. "p2-122", "delegate-p2-3893"


def lane_owner(pr, task_lanes=()):
    """Recipient of a notice about pr (#4055): 1. a lane task linking it; 2. branch prefix p1-..p4- -> coordinator-N; 3. else "dewey"."""
    for lane in task_lanes:
        if lane:
            return lane
    m = LANE_RE.search((pr.get("head") or {}).get("ref") or "")
    return "coordinator-" + m.group(1) if m else "dewey"


def task_lanes_for(pr_number):
    """Lanes of the BOARD_DB lane_tasks rows whose links carry pr=pr_number (#4055); open tasks first, then newest (id DESC); [] when none or unreadable (read-only: never creates it)."""
    try:
        c = sqlite3.connect("file:%s?mode=ro" % BOARD_DB, uri=True, timeout=10)
        try:
            rows = c.execute("SELECT lane, links FROM lane_tasks ORDER BY done IS NOT NULL, id DESC").fetchall()
        finally:
            c.close()
    except sqlite3.Error:
        return []
    lanes = []
    for lane, links in rows:
        try:
            d = json.loads(links) if isinstance(links, str) else (links or {})
        except (ValueError, TypeError, AttributeError):
            continue
        prs = d.get("prs") if isinstance(d.get("prs"), list) else [d.get("prs")]
        nums = {m[-1] for v in [d.get("pr")] + prs if v for m in [re.findall(r"\d+", str(v))] if m}
        if lane and str(pr_number) in nums and lane not in lanes:
            lanes.append(lane)
    return lanes


def post_once(state, key, subject, body, to=None):
    if key in state["posted"]:
        return
    if to is None:  # existing tests patch a 2-arg board_post
        board_post(subject, body)
    else:
        board_post(subject, body, to)
    if not DRY:
        state["posted"].append(key)


def guard_evidence(pr, labels):
    """(#2542) Auto-merge already on a runner-evidence PR whose runner run is not a pass (queued, running, red): turn it
    off. The bot enabled it when no run for this head existed yet (an ancestor's run counted, or the label came after the
    enable), the session then dispatched the run, and GitHub merged on "CI ok" while the run was still queued (#2446, #2539).
    The next cycle enables it again once the run passes."""
    n, base, sha = pr["number"], pr["base"]["ref"], pr["head"]["sha"]
    if "runner-evidence" not in labels or (TRAIN and base in TRAIN_BASES):
        return
    st, why = runner_state(sha, base, n)
    if st == "pass":
        return
    log("#%s: auto-merge is on but the runner evidence is not (%s): turning it off" % (n, why))
    disable_auto_merge(pr)


def list_pulls(query, per_page, done=None):
    """(#5323) The pulls list over all its pages, each PR once (a list that moves between two requests can repeat one).
    Stops after a short page, or after a page done(page) accepts."""
    out, page = {}, 1
    while True:
        prs = req("GET", "/repos/%s/pulls?%s&per_page=%d&page=%d" % (REPO, query, per_page, page))
        for pr in prs:
            out.setdefault(pr["number"], pr)
        if len(prs) < per_page or (done and done(prs)):
            return list(out.values())
        page += 1


def cycle(method, state):
    for pr in list_pulls("state=open", 100):  # (#5323) all pages are read before anything is merged
        n, base, sha = pr["number"], pr["base"]["ref"], pr["head"]["sha"]
        labels = {l["name"] for l in pr["labels"]}
        try:
            if base not in MANAGED:
                handle_stack(pr, state)
                continue
            release_auto_merge(pr, labels, state)  # (#5983)
            if pr["draft"] or "ready" not in labels:
                continue
            held = manual_ci_red(sha)  # (#5559)
            if held and pr.get("auto_merge"):
                log("#%s: auto-merge is on but '%s' is red at %s: turning it off" % (n, MANUAL_CI, sha[:8]))
                disable_auto_merge(pr)
            if held:
                log("#%s: hold, '%s' is red at %s" % (n, MANUAL_CI, sha[:8]))
            if pr.get("auto_merge"):
                guard_evidence(pr, labels)
            if not held and not pr.get("auto_merge"):
                ok = True
                if "runner-evidence" in labels and TRAIN and base in TRAIN_BASES:
                    log("#%s: runner-evidence is advice on a train base: the batch run tests it after the merge" % n)
                elif "runner-evidence" in labels:
                    st, why = runner_state(sha, base, n, state)
                    if st != "pass":
                        log("#%s: hold, runner evidence: %s" % (n, why))
                        ok = False
                    else:
                        log("#%s: runner evidence ok (%s)" % (n, why))
                if ok:
                    if DRY:
                        log("#%s: would enable auto-merge (%s) into %s" % (n, method, base))
                    else:
                        try:
                            gql("mutation($id:ID!,$m:PullRequestMergeMethod!){enablePullRequestAutoMerge(input:{pullRequestId:$id,mergeMethod:$m}){clientMutationId}}",
                                {"id": pr["node_id"], "m": method})
                            mine = state.setdefault("automerged", [])  # (#5983)
                            mine.append(n)
                            del mine[:-500]
                            log("#%s: enabled auto-merge (%s) into %s" % (n, method, base))
                        except Exception as e:
                            # GitHub refuses auto-merge on a PR whose required checks already passed: "clean status",
                            # or "unstable status" when a check that isn't required failed (#2241: a base regression
                            # in the Null-GL shards made the bot retry forever). Merge it now instead, pinned to the
                            # head SHA, but only once "CI ok" itself is green on that SHA.
                            st = next((s for s in ("clean status", "unstable status") if s in str(e)), None)
                            if not st:
                                raise
                            if not ci_ok_green(sha):
                                log("#%s: hold, %s but 'CI ok' is not green at %s" % (n, st, sha[:8]))
                            else:
                                req("PUT", "/repos/%s/pulls/%s/merge" % (REPO, n), {"merge_method": method.lower(), "sha": sha})
                                log("#%s: merged now (%s, %s, CI ok green) into %s" % (n, method, st, base))
            owner = lane_owner(pr, task_lanes_for(n))  # (#4055)
            names, ci_failed = failing_checks(sha)
            if ci_failed:
                rs = req("GET", "/repos/%s/actions/workflows/selfhosted.yml/runs?head_sha=%s&per_page=1" % (REPO, sha))["workflow_runs"]
                if rs and rs[0]["status"] == "completed" and rs[0]["conclusion"] in ("cancelled", "failure") and pc_stop_killed(rs[0]["id"]):
                    rerun_pc_stop(rs[0]["id"], state)
                    log("#%s: pc stop kill: rerun issued, no red post (#3648)" % n)
                    ci_failed = False
            if ci_failed:
                post_once(state, "%s:%s:ci" % (n, sha), "mergebot: #%s %s: CI red (%s)" % (n, pr["title"], ", ".join(names)),
                          "PR #%s (%s) has a failing '%s' at %s. Failing checks: %s." % (
                              n, pr["html_url"], MANUAL_CI if held else "CI ok", sha[:8], ", ".join(names)), owner)
            if req("GET", "/repos/%s/pulls/%s" % (REPO, n)).get("mergeable_state") == "dirty":
                post_once(state, "%s:%s:conflict" % (n, sha), "mergebot: #%s %s: conflicts with %s" % (n, pr["title"], base),
                          "PR #%s (%s) cannot merge cleanly into %s at %s." % (n, pr["html_url"], base, sha[:8]), owner)
        except Exception as e:
            log("#%s: error %s" % (n, e))


FIXED_LABEL = "fixed in open PR"
# "Completes #N" is the form PRs use (user, 2026-12-04): GitHub does not close on it, so the issue stays open until its
# fix reaches develop. The closing keywords still count for PRs written before the ruling.
CLOSES_RE = re.compile(r"(?i)\b(?:complete[sd]?|fix(?:es|ed)?|close[sd]?|resolve[sd]?)\s*:?\s+#(\d+)")


def label_merged(state, now=None):
    """(#2951) merge-pr step 4, which the bot skipped: after a PR merges into staging/ladder, its issues get
    `fixed in open PR` until the fix reaches develop. The stop guard and my_queue skip items with that label; without it
    a session's queue kept naming finished work (#2578, #2423 on 2026-12-01), and the session had to declare it blocked.
    The issues are the ones the PR names with "Completes #N" (or a closing keyword: "Fixes #N", "Closes #N", "Resolves #N"), in its title
    or body); a bare "#N" is a piece or a mention (PR #2952's title named #2918, but it was one slice of it). Left alone: closed issues, pull
    requests, and tracking issues (sub-issues or a tracking label). Only PRs merged in the last 2 days; each PR once (state "labelled")."""
    now = now or time.time()

    def old(stamp):
        return now - calendar.timegm(time.strptime(stamp, "%Y-%m-%dT%H:%M:%SZ")) > 2 * 86400

    done = state.setdefault("labelled", [])
    for base in sorted(MANAGED):
        # (#5323) newest update first, and merged_at <= updated_at: no page after one that ends 2 days back is needed
        for pr in list_pulls("state=closed&base=%s&sort=updated&direction=desc" % base, 30,
                             lambda page: old(page[-1]["updated_at"])):
            n, merged = pr["number"], pr.get("merged_at")
            if not merged or n in done:
                continue
            if old(merged):
                continue
            text = (pr.get("title") or "") + "\n" + (pr.get("body") or "")
            for num in sorted(set(int(x) for x in CLOSES_RE.findall(text))):
                try:
                    iss = req("GET", "/repos/%s/issues/%s" % (REPO, num))
                except RuntimeError as e:
                    log("#%s: issue #%s: %s" % (n, num, e))
                    continue
                names = {l["name"] for l in iss.get("labels", [])}
                if ("pull_request" in iss or iss.get("state") != "open" or FIXED_LABEL in names
                        or any("tracking" in x.lower() for x in names)
                        or (iss.get("sub_issues_summary") or {}).get("total", 0) > 0):
                    continue
                if DRY:
                    log("#%s merged: would label #%s '%s'" % (n, num, FIXED_LABEL))
                else:
                    req("POST", "/repos/%s/issues/%s/labels" % (REPO, num), {"labels": [FIXED_LABEL]})
                    log("#%s merged: labelled #%s '%s'" % (n, num, FIXED_LABEL))
            if not DRY:
                done.append(n)
    del done[:-500]


BATCH_WORKFLOW = "selfhosted.yml"


def batch_prs(green, red):
    """PR numbers merged between two commits of a base, oldest first, from the merge commit subjects."""
    commits = req("GET", "/repos/%s/compare/%s...%s?per_page=250" % (REPO, green, red))["commits"]
    by_sha = {c["sha"]: c for c in commits}
    chain = []
    sha = red
    while sha in by_sha:
        c = by_sha[sha]
        chain.append(c)
        sha = c["parents"][0]["sha"] if c.get("parents") else None
    chain.reverse()
    out = []
    for c in chain:
        first = c["commit"]["message"].split("\n", 1)[0]
        m = re.match(r"Merge pull request #(\d+) ", first) or re.search(r"\(#(\d+)\)$", first)
        if m:
            n = int(m.group(1))
            if n not in out:
                out.append(n)
    return out


def pick_culprit(prs, touches_code):
    """(culprit PR or None, suspects, why): one PR in the batch is the culprit; else the one PR that touched src/ or
    resources/. Several code PRs are only suspects (bisecting runs is the next phase), none means a flake is likelier."""
    if len(prs) == 1:
        return prs[0], prs, "the only PR in the batch"
    code = [n for n in prs if touches_code(n)]
    if len(code) == 1:
        return code[0], code, "the only PR in the batch that touches src/ or resources/"
    return None, code, ("no PR in the batch touches src/ or resources/: a flake is likelier" if not code else
                        "%d PRs in the batch touch src/ or resources/" % len(code))


def summary_saved(run_id):
    return any(os.path.exists(os.path.join(jd, "meta.json")) for jd in glob.glob("/ci/*/%s/*" % run_id))


def pc_stop_killed(run_id):
    """(#3648) True when a saved summary job of the run was killed during a gaming stop (its meta.json has "pc_stop": true)."""
    for jd in glob.glob("/ci/*/%s/*" % run_id):
        try:
            with open(os.path.join(jd, "meta.json")) as f:
                if json.load(f).get("pc_stop") is True:
                    return True
        except (OSError, ValueError):
            pass
    return False


def rerun_pc_stop(run_id, state):
    """(#3648) Rerun a pc-stop-killed run's failed jobs at most once per run (state key "reruns"). True when issued."""
    seen = state.setdefault("reruns", {})
    if seen.get(str(run_id)):
        return False
    seen[str(run_id)] = 1
    if DRY:
        log("would rerun failed jobs of run %s (pc stop)" % run_id)
        return True
    try:
        req("POST", "/repos/%s/actions/runs/%s/rerun-failed-jobs" % (REPO, run_id))
    except RuntimeError as e:
        log("rerun of run %s failed (%s): leaving it pending" % (run_id, e))
        return False
    log("reran failed jobs of run %s (pc stop)" % run_id)
    return True


def revert_pr(n, base, run):
    pr = req("GET", "/repos/%s/pulls/%s" % (REPO, n))
    out = gql("mutation($id:ID!,$t:String!){revertPullRequest(input:{pullRequestId:$id,title:$t}){revertPullRequest{number url}}}",
              {"id": pr["node_id"], "t": "Revert \"%s\" (batch red on %s, run %s)" % (pr["title"], base, run["id"])})
    rn = out["revertPullRequest"]["revertPullRequest"]
    req("POST", "/repos/%s/issues/%s/labels" % (REPO, rn["number"]), {"labels": ["ready"]})
    return rn


def step_timeouts(run_id):
    """(#5452) ["scenarios-1.log: ran 87 of 108, 21 never ran", ...] for the scenario steps of the run that their time limit ended
    (save_summary.sh writes one "did not finish, its step's timeout ended it" line per step)."""
    out = []
    for f in sorted(glob.glob("/ci/*/%s/*/fail_lines.txt" % run_id)):
        try:
            with open(f, errors="replace") as fh:  # save_summary.sh cuts lines by bytes: a character can be split
                lines = fh.read().splitlines()
        except OSError:
            continue
        for line in lines:
            m = re.match(r"step: (\S+) -> FAIL: did not finish, its step's timeout ended it(?: \(ran (\d+) of (\d+) planned)?", line)
            if m and m.group(2):
                ran, planned = int(m.group(2)), int(m.group(3))
                out.append("%s: ran %d of %d, %d never ran" % (m.group(1), ran, planned, max(planned - ran, 0)))
            elif m:
                out.append("%s: count of scenarios that never ran unknown" % m.group(1))
    return out


def judge_batch(base, run, ts, state):
    """One completed batch run on base: green moves the baseline; red with a NEW failure names the culprit."""
    ok, _ = (True, []) if run["conclusion"] == "success" else ci_known_ok(run["id"], base)
    if ok:
        ts["green"] = run["head_sha"]
        log("train %s: batch run %s green at %s" % (base, run["id"], run["head_sha"][:8]))
        return
    cut = step_timeouts(run["id"])  # (#5452) a killed step is not a flake: say what never ran
    timed_out = "Timed out: %s. " % "; ".join(cut) if cut else ""
    green = ts.get("green")
    if not green:
        post_once(state, "train:%s:%s" % (base, run["id"]), "mergebot: %s batch red, no green baseline" % base,
                  "Batch run %s on %s (%s) has a new failure and no earlier green batch is known: %s. %s" % (
                      run["id"], base, run["html_url"], run["head_sha"][:8], timed_out))
        return
    prs = batch_prs(green, run["head_sha"])
    culprit, suspects, why = pick_culprit(prs, pr_touches_code)
    if cut:
        why = why.replace(": a flake is likelier", "")
    body = "Batch run %s on %s (%s) is red with a new failure. PRs since the last green batch (%s): %s. " % (
        run["id"], base, run["html_url"], green[:8], ", ".join("#%s" % n for n in prs) or "none")
    body += timed_out
    if culprit and TRAIN_REVERT and culprit not in ts.setdefault("reverted", []):
        if DRY:
            log("train %s: would revert #%s (%s)" % (base, culprit, why))
        else:
            rn = revert_pr(culprit, base, run)
            ts["reverted"].append(culprit)
            body += "Culprit #%s (%s): reverted in %s, labelled ready." % (culprit, why, rn["url"])
            req("POST", "/repos/%s/issues/%s/comments" % (REPO, culprit),
                {"body": "The batch run %s on %s went red after this PR merged (%s). The merge bot opened the revert %s." % (run["id"], base, why, rn["url"])})
    elif culprit:
        body += "Probable culprit #%s (%s); TRAIN_REVERT is off, nothing reverted." % (culprit, why)
    else:
        body += "No single culprit: %s. Suspects: %s." % (why, ", ".join("#%s" % n for n in suspects) or "none")
    post_once(state, "train:%s:%s" % (base, run["id"]), "mergebot: %s batch red" % base, body)




def push_red(state):
    """Newest completed pr-checks push run on staging: green clears prior red posts, red posts once per failure set."""
    runs = req("GET", "/repos/%s/actions/workflows/pr-checks.yml/runs?branch=staging&event=push&per_page=20" % REPO)["workflow_runs"]
    runs.sort(key=lambda r: r["created_at"], reverse=True)
    run = next((r for r in runs if r["status"] == "completed" and r.get("conclusion") != "cancelled"), None)
    if run is None:
        return
    if run.get("conclusion") == "success":
        state["pushred"] = {"green": run["head_sha"]}
        state["posted"] = [k for k in state.get("posted", []) if not str(k).startswith("pushred:staging:")]
        return
    if run.get("conclusion") not in ("failure", "timed_out"):
        return
    try:
        jobs = req("GET", "/repos/%s/actions/runs/%s/jobs?per_page=100" % (REPO, run["id"]))["jobs"]
    except Exception as e:
        log("push_red jobs error", e)
        return
    failing_jobs = sorted((j for j in jobs if j.get("conclusion") in ("failure", "timed_out")), key=lambda j: j["name"])
    failing = [j["name"] for j in failing_jobs]
    causes = []
    for j in failing_jobs:
        steps = [s["name"] for s in j.get("steps") or [] if s.get("conclusion") in ("failure", "timed_out")]
        if steps:
            causes.append("%s: %s" % (j["name"], ", ".join(steps)))
        elif j.get("conclusion") == "timed_out":
            causes.append("%s: timed out" % j["name"])
        else:
            causes.append(j["name"])
    if not causes:
        causes = ["CI ok"]
    failing = causes
    signature = ",".join(failing)
    green = state.get("pushred", {}).get("green") or next((r["head_sha"] for r in runs[1:] if r.get("conclusion") == "success"), None)
    try:
        prs = batch_prs(green, run["head_sha"]) if green else []
    except Exception as e:
        log("push_red batch_prs error", e)
        return
    recipient = "dewey"
    if len(prs) == 1:
        try:
            pr = req("GET", "/repos/%s/pulls/%s" % (REPO, prs[0]))
            recipient = lane_owner(pr, task_lanes_for(prs[0]))
        except Exception as e:
            log("push_red pull error", e)
            return
    subject = "mergebot: staging push run %s red (%s)" % (run["id"], ", ".join(failing))
    body = "Staging push run %s (%s) is red at %s. Failing jobs: %s. Merged PRs: %s." % (
        run["id"], run.get("html_url", ""), run["head_sha"], ", ".join(failing),
        ", ".join("#%s" % n for n in prs) or "none")
    post_once(state, "pushred:staging:" + signature, subject, body, to=recipient)
    post_once(state, "pushred:staging:planner:" + signature, subject, body, to=PLANNER)


def train(state):
    """(#2297) Per train base: judge each completed unjudged batch run, then dispatch one batch on the new tip when no batch
    is queued or running. A batch = every merge since the previous batch started, so a busy runner never queues more than one."""
    for base in sorted(TRAIN_BASES & MANAGED):
        ts = state.setdefault("train", {}).setdefault(base, {"judged": []})
        head = req("GET", "/repos/%s/branches/%s" % (REPO, base))["commit"]["sha"]
        runs = [r for r in req("GET", "/repos/%s/actions/workflows/%s/runs?branch=%s&event=workflow_dispatch&per_page=30" % (REPO, BATCH_WORKFLOW, base))["workflow_runs"]
                if r["head_branch"] == base]
        runs.sort(key=lambda r: r["created_at"])
        for r in runs:
            if r["status"] != "completed":
                continue
            if r["conclusion"] in ("failure", "cancelled") and pc_stop_killed(r["id"]):
                rerun_pc_stop(r["id"], state)  # (#3648) once per run; a second kill leaves it pending, not red
                continue
            if r["conclusion"] in ("success", "failure") and r["id"] not in ts["judged"]:
                if r["conclusion"] == "failure" and not summary_saved(r["id"]):
                    continue  # the runner saves its summary a little after the run ends: judge it next cycle
                judge_batch(base, r, ts, state)
                ts["judged"].append(r["id"])
        busy = [r for r in runs if r["status"] != "completed"]
        if busy or any(r["head_sha"] == head and r["conclusion"] != "cancelled" for r in runs):
            continue
        if DRY:
            log("train %s: would dispatch a batch at %s" % (base, head[:8]))
            continue
        req("POST", "/repos/%s/actions/workflows/%s/dispatches" % (REPO, BATCH_WORKFLOW), {"ref": base, "inputs": {"tier": "batch"}})
        log("train %s: dispatched a batch at %s" % (base, head[:8]))


def main():
    method = merge_method()
    log("start repo=%s method=%s interval=%s" % (REPO, method, INTERVAL))
    i = 0
    while True:
        state = load_state()
        try:
            cycle(method, state)
            try:
                label_merged(state)
            except Exception as e:
                log("label_merged error", e)
            if TRAIN:
                train(state)
            try:
                push_red(state)
            except Exception as e:
                log("push_red error", e)
        except Exception as e:
            log("cycle error", e)
        if not DRY:
            save_state(state)
        i += 1
        log("cycle %d done" % i)
        if CYCLES and i >= CYCLES:
            break
        time.sleep(INTERVAL)


if __name__ == "__main__":
    main()
