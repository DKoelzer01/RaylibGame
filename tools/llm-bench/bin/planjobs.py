"""code_worker plan mode (#2935): gate a request by size, split it with planner.py into a batch of child jobs, build the parent's result from the batch."""

import json
import os
import subprocess
import sys


def gate(spec, files, mode, max_chars=2500, max_files=2):
    """Gate a request by size, return 'split' or 'single'."""
    if mode == "force":
        return "split"
    elif mode == "off":
        return "single"
    elif mode == "auto":
        if len(spec) > max_chars or len(files) > max_files:
            return "split"
        else:
            return "single"
    else:
        return "single"


def child_jobs(parent, chunks):
    """Build child job dicts from a parent and chunks."""
    n = len(chunks)
    result = []
    for i, c in enumerate(chunks):
        child = {
            "id": f"{parent['id']}-p{i+1}",
            "session": parent.get("session", ""),
            "user": parent.get("user", ""),
            "name": f"{parent['name']}-{c['name']}"[:60],
            "base": parent["base"],
            "base_sha": parent["base_sha"],
            "spec": c["spec"],
            "files": c["files"],
            "test_cmd": c["test_cmd"],
            "batch": f"plan-{parent['id']}",
            "plan": "off",
            "parent": parent["id"],
            "must_fail": bool(parent.get("must_fail")) if i == n - 1 else False,
            "created": parent.get("created", "")
        }
        result.append(child)
    return result


def parent_result(parent, children, results, check):
    """Build parent result from children results and batch check."""
    # Not finished: any results[i] is None, or any result has status "tests_pass" and (check is None or check.get("state") != "done").
    if any(r is None for r in results):
        return None
    if any(r["status"] == "tests_pass" and (check is None or check.get("state") != "done") for r in results):
        return None

    b = f"plan-{parent['id']}"
    sts = [r["status"] for r in results]
    ok = all(s == "tests_pass" for s in sts) and bool(check and check.get("pass"))
    status = "tests_pass" if ok else next((s for s in sts if s != "tests_pass"), "tests_fail")
    failed = next((i for i, s in enumerate(sts) if s != "tests_pass"), None)
    return {"id": parent["id"], "status": status, "base": parent["base_sha"],
        "summary": f"planned into {len(children)} chunks (batch {b}): " + "; ".join(f"{c['name']}: {s}" for c, s in zip(children, sts)),
        "diff": "\n".join(r.get("diff", "") for r in results if r["status"] == "tests_pass"),
        "lines_changed": sum(r.get("lines_changed") or 0 for r in results if r["status"] == "tests_pass"),
        "test_output_tail": (check or {}).get("output_tail", "") if failed is None else results[failed].get("test_output_tail", ""),
        "plan": {"batch": b, "chunks": [{"job": c["id"], "name": c["name"], "status": s} for c, s in zip(children, sts)]},
        "apply": f"mkdir -p build && C:/Windows/System32/OpenSSH/scp.exe -q -o BatchMode=yes deweyserver:srv/raylibgame/code-worker/batch-{b}.bundle build/batch-{b}.bundle && git fetch -q build/batch-{b}.bundle batch-{b} && git cherry-pick -n {parent['base_sha']}..FETCH_HEAD",
        "next": "Review the diff (every chunk); apply stages the whole batch." if ok else f"Chunk {children[failed]['id'] if failed is not None else b} failed: code_worker_status on it gives its diff and next. Fix the request's spec and resubmit."}


def escalate_ok(job, result):
    """Escalate if plan is auto, planned is single, not escalated, and result is build_fail, no_change or too_large."""
    if job.get("plan") != "auto":
        return False
    if job.get("planned") != "single":
        return False
    if job.get("escalated"):
        return False
    if result.get("status") not in ("build_fail", "no_change", "too_large"):
        return False
    return True


def index_script(sha, repo, d, image, uid):
    """Build a bash script to index a commit with ctags."""
    return f'''[ -f "{d}/job.tags.json" ] && exit 0
mkdir -p "{d}/src-tree"
git -C "{repo}" cat-file -e "{sha}^{{commit}}" 2>/dev/null || git -C "{repo}" fetch -q origin "{sha}" || exit 1
git -C "{repo}" archive "{sha}" src tests | tar -x -C "{d}/src-tree" || exit 1
ln -sfn "{d}/src-tree" "{d}/job"
docker run --rm --user "{uid}" -v "{d}/src-tree:/w:ro" -v "{d}:/o" -w /w --entrypoint ctags "{image}" -R --languages=C,C++ --langmap=C++:+.h --kinds-C++=+p --fields=+nKSse --extras=-q --output-format=json -f /o/job.tags.json src tests > "{d}/ctags.log" 2>&1'''


def _rd(p):
    """Read JSON from p, or None if it does not exist."""
    try:
        with open(p, "r") as f:
            return json.load(f)
    except (FileNotFoundError, json.JSONDecodeError):
        return None


def _wr(p, obj):
    """Write JSON to p + ".tmp", then os.replace to p."""
    tmp = p + ".tmp"
    with open(tmp, "w") as f:
        json.dump(obj, f, indent=1)
    os.replace(tmp, p)


def _st(J, jid, state, msg):
    """Write status.json for job jid in J."""
    _wr(f"{J}/{jid}/status.json", {"state": state, "message": msg, "at": ""})


def _split(J, job, plan, why):
    """Split job into chunks and mark as running."""
    kids = child_jobs(job, plan["chunks"])
    for k in kids:
        os.makedirs(f"{J}/{k['id']}", exist_ok=True)
        _wr(f"{J}/{k['id']}/job.json", k)
        _st(J, k["id"], "queued", "plan mode: chunk of " + job["id"])
    job["planned"] = "split"
    job["children"] = [k["id"] for k in kids]
    _wr(f"{J}/{job['id']}/job.json", job)
    _st(J, job["id"], "running", f"{why}: {len(kids)} chunks in batch plan-{job['id']}")


def run_once(J, plan_fn):
    """Run one iteration of the planner on jobs in J."""
    for name in sorted(os.listdir(J)):
        jp = f"{J}/{name}/job.json"
        if not os.path.isfile(jp):
            continue
        job = _rd(jp)
        if job is None:
            continue
        st = (_rd(f"{J}/{name}/status.json") or {}).get("state", "queued")
        res = _rd(f"{J}/{name}/result.json")

        try:
            if st == "planning":
                want = gate(job["spec"], job["files"], job.get("plan", "off")) == "split"
                p = plan_fn(job, want)
                if want and not p["split"]:
                    print(f"{name}: over the size gate but the planner did not split it; running it as one job", file=sys.stderr)
                if p["split"]:
                    _split(J, job, p, "planned")
                else:
                    job["spec"] = p["spec"]
                    job["planned"] = "single"
                    _wr(jp, job)
                    _st(J, name, "queued", "plan mode: single job")

            elif st == "running" and job.get("planned") == "split":
                kids = [_rd(f"{J}/{c}/job.json") for c in job["children"]]
                results = [_rd(f"{J}/{c}/result.json") for c in job["children"]]
                r = parent_result(job, kids, results, _rd(f"{J}/batches/plan-{job['id']}/check.json"))
                if r:
                    _wr(f"{J}/{name}/result.json", r)
                    _st(J, name, "done", r["status"])

            elif st == "done" and res and escalate_ok(job, res):
                job["escalated"] = True
                _wr(jp, job)  # saved first: a planner failure must not retry the escalation every minute
                p = plan_fn(job, True)
                if not p["split"]:
                    print(f"{name}: escalation after {res['status']}: the planner did not split it", file=sys.stderr)
                if p["split"]:
                    os.replace(f"{J}/{name}/result.json", f"{J}/{name}/result-single.json")
                    _split(J, job, p, "escalated after " + res["status"])
                else:
                    _wr(jp, job)
        except Exception as e:
            print(f"{name}: {e.__class__.__name__}: {e}", file=sys.stderr)
            if st == "planning":
                _st(J, name, "queued", f"plan mode: the planner failed ({e.__class__.__name__}); running it as one job")


def plan_fn_for(J, idx, repo, image, run=subprocess.run):
    """Returns a function plan(job, want_split)."""
    def plan_fn(job, want_split):
        if not job.get("base_sha"):
            return {"split": False, "spec": job["spec"]}
        if not want_split and not any(f.endswith((".cpp", ".h", ".hpp", ".cc")) for f in job.get("files", [])):
            return {"split": False, "spec": job["spec"]}
        d = f"{idx}/{job['base_sha']}"
        if run(["bash", "-c", index_script(job["base_sha"], repo, d, image, os.getuid())]).returncode != 0:
            return {"split": False, "spec": job["spec"]}
        cmd = [sys.executable, os.path.join(os.path.dirname(os.path.abspath(__file__)), "planner.py"), f"{J}/{job['id']}/job.json", d] + ([] if want_split else ["--no-split"])
        p = run(cmd, capture_output=True, text=True, timeout=900)
        try:
            out = json.loads(p.stdout)
        except ValueError:
            return {"split": False, "spec": job["spec"]}
        return out
    return plan_fn


def main(argv):
    """Cron entry (each minute): one run_once pass over ~/llm/jobs (JOBS overrides it)."""
    J = os.environ.get("JOBS", os.path.expanduser("~/llm/jobs"))
    image = subprocess.run(["docker", "inspect", "-f", "{{.Config.Image}}", "mcp"], capture_output=True, text=True).stdout.strip()
    run_once(J, plan_fn_for(J, os.path.expanduser("~/llm/bench/plan-idx"), os.path.expanduser("~/llm/bench/repo"), image))
    try:
        import queuepage
        from datetime import datetime, timezone
        queuepage.write(J, os.path.expanduser("~/srv/raylibgame/code-worker"), datetime.now(timezone.utc))
    except Exception as e:
        print(f"queue page: {e.__class__.__name__}: {e}", file=sys.stderr)


if __name__ == "__main__":
    main(sys.argv)
