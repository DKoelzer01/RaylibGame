"""MCP local_code (#2214): batches. local_code(..., batch="name") chains a chunk onto the batch's passed chunks;
local_code_batch(batch) reports every chunk, the combined check and the one-step apply command. Idempotent."""
import sys
p = sys.argv[1]; s = open(p).read()
if "def local_code_batch" in s or "def code_worker_batch" in s:
    print("already patched"); sys.exit(0)
old = 'def local_code(base: str, name: str, spec: str, files: list[str], test_cmd: str, ctx: Context) -> dict:'
assert s.count(old) == 1
s = s.replace(old, 'def local_code(base: str, name: str, spec: str, files: list[str], test_cmd: str, ctx: Context, batch: str = "") -> dict:', 1)
old = '''    Returns the job id; poll local_code_status(job)'''
assert s.count(old) == 1
s = s.replace(old, '''    - batch (optional): a name shared by independent chunks you submit together (different functions or tests). They
      run in submit order, each on top of the batch's chunks that passed so far, so they never conflict; one that fails
      is left out. When the batch's queue is empty, every passed chunk's test runs on the combined result.
      local_code_batch(batch) gives every chunk, that check, and one command that stages the whole batch.
    Returns the job id; poll local_code_status(job)''', 1)
old = '''    if not 40 <= len(spec) <= 20000:'''
assert s.count(old) == 1
s = s.replace(old, '''    if batch and not re.fullmatch(r"[\\w-]{1,40}", batch):
        raise ToolError("batch: 1-40 letters, digits, - or _")
''' + old, 1)
old = '''           **({"base_sha": base_sha} if base_sha else {}),'''
assert s.count(old) == 1
s = s.replace(old, old + '''
           **({"batch": batch} if batch else {}),''', 1)
old = "class BearerGate"
s = s.replace(old, '''@mcp.tool()
def local_code_batch(batch: str, ctx: Context) -> dict:
    """A local_code batch: each chunk's state and status (passed chunks are in the batch's result, others left out),
    the combined check (every passed chunk's test on the result: pending / running / pass / fail), and `apply`: one
    command that stages the whole batch's result in your work tree. Review each chunk's diff (local_code_status)."""
    import re
    caller(ctx, "local_code_batch", {"batch": batch})
    if not re.fullmatch(r"[\\w-]{1,40}", batch or ""):
        raise ToolError("no such batch")
    chunks = []
    for d in sorted(os.listdir(LLM_JOBS)):
        try:
            job = json.load(open(f"{LLM_JOBS}/{d}/job.json"))
        except (OSError, ValueError):
            continue
        if job.get("batch") != batch:
            continue
        st = _job_state(d)
        res = {}
        if st.get("state") == "done":
            try:
                res = json.load(open(f"{LLM_JOBS}/{d}/result.json"))
            except (OSError, ValueError):
                pass
        chunks.append({"job": d, "name": job.get("name"), "state": st.get("state"),
                       "status": res.get("status"), "in_result": res.get("status") == "tests_pass"})
    if not chunks:
        raise ToolError("no such batch")
    bd = f"{LLM_JOBS}/batches/{batch}"
    read = lambda f: open(f"{bd}/{f}").read().strip() if os.path.exists(f"{bd}/{f}") else ""
    try:
        check = json.load(open(f"{bd}/check.json"))
    except (OSError, ValueError):
        check = {"state": "pending"}
    base, head = read("base"), read("head")
    out = {"batch": batch, "base": base, "head": head, "chunks": chunks, "check": check}
    if base and head and base != head:
        out["apply"] = (f"mkdir -p build && C:/Windows/System32/OpenSSH/scp.exe -q -o BatchMode=yes "
                        f"deweyserver:srv/raylibgame/local-code/batch-{batch}.bundle build/batch-{batch}.bundle && "
                        f"git fetch -q build/batch-{batch}.bundle batch-{batch} && git cherry-pick -n {base}..FETCH_HEAD")
        out["note"] = ("Stages every passed chunk (one commit each in the bundle). Wait for check.state 'done' with "
                       "pass true; review each chunk's diff first.")
    return out


''' + old, 1)
s = s.replace('version="0.8.0"', 'version="0.9.0"', 1)
open(p, "w").write(s); print("patched")
