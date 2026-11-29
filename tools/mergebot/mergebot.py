#!/usr/bin/env python3
"""RaylibGame merge bot (#1744 piece 1). Polls open PRs into managed bases; no model involved."""
import base64
import json, os, re, sqlite3, time, urllib.request, urllib.error, glob

REPO = os.environ.get("REPO", "DKoelzer01/RaylibGame")
TOKEN = os.environ["GITHUB_MERGE_TOKEN"]
MANAGED = {'staging', 'ladder'}
PROTECTED = MANAGED | {'develop', 'main'}  # long-lived: never a stacked PR's base to retarget (#2135)
DRY = os.environ.get("DRY_RUN", "0").lower() not in ("", "0", "false", "off")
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


def board_post(subject, body):
    """Same store board_post in server.py writes: messages + message_reads in the MCP sqlite db."""
    if DRY:
        log("would post to board:", subject)
        return
    c = sqlite3.connect(BOARD_DB, timeout=10)
    try:
        with c:
            now = time.time()
            cur = c.execute("INSERT INTO messages(sender,recipient,subject,body,reply_to,created) VALUES (?,?,?,?,?,?)",
                            ("mergebot", "dewey", subject, body, None, now))
            c.execute("INSERT OR IGNORE INTO message_reads VALUES (?,?,?)", (cur.lastrowid, "mergebot", now))
    finally:
        c.close()
    log("posted to board:", subject)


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
                if json.load(f).get("branch") not in FLAKY_BRANCHES:
                    continue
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
            for line in open(os.path.join(jd, "known_failures.txt")):
                if line.strip() and not line.lstrip().startswith("#"):
                    p = [x.strip() for x in line.split("|")]
                    if len(p) >= 2:
                        pats.append(p[0])
        except OSError:
            pass
        try:
            for line in open(os.path.join(jd, "fail_lines.txt")):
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


def runner_state(sha, base=None, pr=None):
    """('pass'|'wait', why) for the newest selfhosted.yml run on this head SHA."""
    runs = req("GET", "/repos/%s/actions/workflows/selfhosted.yml/runs?head_sha=%s&per_page=20" % (REPO, sha))["workflow_runs"]
    if not runs:
        return "wait", "no selfhosted run for head SHA"
    runs.sort(key=lambda r: r["created_at"], reverse=True)
    newest = runs[0]
    if newest["status"] != "completed":
        return "wait", "run %s %s" % (newest["id"], newest["status"])
    if newest["conclusion"] == "success":
        return "pass", "run %s success" % newest["id"]
    ok, flaky = ci_known_ok(newest["id"], base, pr)
    if ok:
        return "pass", "run %s only known failures%s" % (
            newest["id"], (" (known-flaky, no src/resources changes: %s)" % "; ".join(sorted(set(flaky)))) if flaky else "")
    return "wait", "run %s %s (new failures or no summary)" % (newest["id"], newest["conclusion"])


def failing_checks(sha):
    cr = req("GET", "/repos/%s/commits/%s/check-runs?per_page=100" % (REPO, sha))["check_runs"]
    names = [c["name"] for c in cr if c["conclusion"] in ("failure", "timed_out")]
    return names, any(c["name"] == "CI ok" and c["conclusion"] == "failure" for c in cr)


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


def post_once(state, key, subject, body):
    if key in state["posted"]:
        return
    board_post(subject, body)
    if not DRY:
        state["posted"].append(key)


def cycle(method, state):
    for pr in req("GET", "/repos/%s/pulls?state=open&per_page=100" % REPO):
        n, base, sha = pr["number"], pr["base"]["ref"], pr["head"]["sha"]
        labels = {l["name"] for l in pr["labels"]}
        try:
            if base not in MANAGED:
                handle_stack(pr, state)
                continue
            if pr["draft"] or "ready" not in labels:
                continue
            if not pr.get("auto_merge"):
                ok = True
                if "runner-evidence" in labels:
                    st, why = runner_state(sha, base, n)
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
            names, ci_failed = failing_checks(sha)
            if ci_failed:
                post_once(state, "%s:%s:ci" % (n, sha), "mergebot: #%s %s: CI red (%s)" % (n, pr["title"], ", ".join(names)),
                          "PR #%s (%s) has a failing 'CI ok' at %s. Failing checks: %s." % (n, pr["html_url"], sha[:8], ", ".join(names)))
            if req("GET", "/repos/%s/pulls/%s" % (REPO, n)).get("mergeable_state") == "dirty":
                post_once(state, "%s:%s:conflict" % (n, sha), "mergebot: #%s %s: conflicts with %s" % (n, pr["title"], base),
                          "PR #%s (%s) cannot merge cleanly into %s at %s." % (n, pr["html_url"], base, sha[:8]))
        except Exception as e:
            log("#%s: error %s" % (n, e))


def main():
    method = merge_method()
    log("start repo=%s method=%s interval=%s" % (REPO, method, INTERVAL))
    i = 0
    while True:
        state = load_state()
        try:
            cycle(method, state)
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
