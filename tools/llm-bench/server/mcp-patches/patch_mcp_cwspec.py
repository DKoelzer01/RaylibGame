"""code_worker (#2673): specs give the exact declarations they use, a soft warning on large specs, and the sending
session recorded in job.json and shown by code_worker_status / code_worker_batch. Idempotent.
Usage: python3 patch_mcp_cwspec.py server.py"""
import sys
sp = sys.argv[1]
s = open(sp).read()
if "session: your session's name" in s:
    print("already patched")
    sys.exit(0)


def rep(old, new):
    global s
    assert s.count(old) == 1, old[:80]
    s = s.replace(old, new, 1)


rep('''test_cmd: str, ctx: Context, batch: str = "", must_fail_on_base: bool = False) -> dict:''',
    '''test_cmd: str, ctx: Context, batch: str = "", must_fail_on_base: bool = False,
                session: str = "") -> dict:''')
rep('''    - spec: the exact change: files and functions, signatures to keep or add, the behaviour, and what not to touch
      (project invariants are appended for you). No design decisions left open.''',
    '''    - spec: the exact change: files and functions, signatures to keep or add, the behaviour, and what not to touch
      (project invariants are appended for you). No design decisions left open. Paste the exact declarations the
      chunk uses (function signatures, struct fields and their types, enum values, message structs): the worker does
      not know the codebase's types and guesses wrong (most build failures: an int for an Int3, a field that doesn't
      exist, an operator Vector3 lacks). code_body(name) fetches a declaration in one call.
    - keep a spec under ~4,000 characters and 3 files: larger ones mostly fail or make no change; split them.''')
rep('''      fix); the result's `fails_on_base` says which (a build failure on the base only: check the asserts yourself).''',
    '''      fix); the result's `fails_on_base` says which (a build failure on the base only: check the asserts yourself).
    - session: your session's name (e.g. "Progression", "UI/UX and Adventure"), so reports show who sent each job.''')
rep('''    who = caller(ctx, "code_worker", {"base": base, "name": name, "files": files, "test_cmd": test_cmd, "spec_chars": len(spec)})''',
    '''    who = caller(ctx, "code_worker", {"base": base, "name": name, "files": files, "test_cmd": test_cmd, "spec_chars": len(spec),
                                      "session": session})
    session = " ".join((session or "").split())[:60]''')
rep('''    job = {"id": jid, "session": who, "name": name[:120],''',
    '''    job = {"id": jid, "session": session or who, "user": who, "name": name[:120],''')
rep('''    return {"job": jid, "base_sha": base_sha, "jobs_ahead": ahead, "next": "code_worker_status(job) in a few minutes"}''',
    '''    warn = []
    if len(spec) > 4000 or len(files) > 3:
        warn.append(f"large chunk ({len(spec)} chars, {len(files)} files): specs over ~4,000 chars or 3 files mostly fail "
                    "or make no change; if this one does, split it")
    if not session:
        warn.append("pass session=<your session name> next time, so reports show who sent the job")
    return {"job": jid, "base_sha": base_sha, "jobs_ahead": ahead, "next": "code_worker_status(job) in a few minutes",
            **({"warnings": warn} if warn else {})}''')
rep('''    st = _job_state(job)
    if st.get("state") == "done":
        try:
            return json.load(open(f"{LLM_JOBS}/{job}/result.json"))
        except (OSError, ValueError):
            return st''',
    '''    st = _job_state(job)
    try:
        sess = json.load(open(f"{LLM_JOBS}/{job}/job.json")).get("session")
    except (OSError, ValueError):
        sess = None
    if st.get("state") == "done":
        try:
            return {"session": sess, **json.load(open(f"{LLM_JOBS}/{job}/result.json"))}
        except (OSError, ValueError):
            return {"session": sess, **st}
    st["session"] = sess''')
rep('''        chunks.append({"job": d, "name": job.get("name"), "state": st.get("state"),''',
    '''        chunks.append({"job": d, "name": job.get("name"), "session": job.get("session"), "state": st.get("state"),''')
s = s.replace('version="0.13.0"', 'version="0.14.0"', 1)
open(sp, "w").write(s)
print("patched")
