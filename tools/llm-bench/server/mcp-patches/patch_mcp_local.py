"""Patch ~/mcp-stack/server.py: local_summarize (#2213) and local_code / local_code_status (#2214). Idempotent."""
import sys

p = sys.argv[1]
s = open(p).read()
if "def local_summarize" in s:
    print("already patched"); sys.exit(0)

marker = "class BearerGate"
assert marker in s
code = r'''# ---------------------------------------------------------------- local model (#2213 summaries, #2214 local_code)
LOCAL_LLM = os.environ.get("MCP_LOCAL_LLM", "http://192.168.4.29:8095")
LLM_JOBS = "/llm-jobs"
SUMMARY_ROOTS = ("/ci/", "/hoststorage/files/", "/sandbox-logs/", "/llm-runs/")
SUMMARY_SYSTEM = ("You summarize build, test and CI logs for a developer who has not seen them. At most 15 lines. Start with "
                  "the outcome (passed / failed / still running) and counts. Then the FIRST error and every distinct failing "
                  "test or check, each with its exact message and file:line as printed. Quote, never paraphrase, error text. "
                  "No advice, no speculation, nothing that is not in the log.")


def _prefilter(text: str) -> str:
    """Signal lines (errors, failures, warnings, verdicts) with 2 lines of context, the first 40 and the last 120 lines."""
    import re
    sig = re.compile(r"error|FAIL|fatal|assert|panic|exception|undefined reference|warning:|Segmentation|Abort|timed? ?out|"
                     r"exit [1-9]|verdict|PASSED|FAILED|\bpassed\b|\bfailed\b", re.I)
    lines = text.splitlines()
    n = len(lines)
    keep = set(range(min(n, 40))) | set(range(max(0, n - 120), n))
    for i, l in enumerate(lines):
        if sig.search(l):
            keep.update(range(max(0, i - 2), min(n, i + 3)))
    out, last = [], -2
    for i in sorted(keep):
        if i != last + 1:
            out.append("[...]")
        out.append(lines[i][:400])
        last = i
    t = "\n".join(out)
    return t if len(t) <= 60000 else t[:30000] + "\n[...]\n" + t[-30000:]


async def _local_chat(system: str, user: str, max_tokens: int = 700, timeout: float = 120.0) -> str:
    body = {"messages": [{"role": "system", "content": system}, {"role": "user", "content": user}],
            "temperature": 0.1, "max_tokens": max_tokens, "chat_template_kwargs": {"enable_thinking": False}}
    async with httpx.AsyncClient(timeout=timeout) as cl:
        r = await cl.post(f"{LOCAL_LLM}/v1/chat/completions", json=body)
    r.raise_for_status()
    c = r.json()["choices"][0]["message"]["content"] or ""
    if "</think>" in c:
        c = c.split("</think>", 1)[1]
    if not c.strip():
        raise RuntimeError("empty answer")
    return c.strip()


def _haiku(system: str, user: str, max_tokens: int = 2000) -> str:
    r = _research_client().messages.create(model="claude-haiku-5-5", max_tokens=max_tokens, system=system,
                                           messages=[{"role": "user", "content": user}], output_config={"effort": "low"})
    if r.stop_reason == "refusal":
        raise ToolError("the fallback model declined to summarize this input")
    return "".join(b.text for b in r.content if b.type == "text").strip()


@mcp.tool()
async def local_summarize(ctx: Context, path: str = "", text: str = "", focus: str = "") -> dict:
    """Condense a build/test/CI log to <=15 lines (outcome, first error, failing tests and checks with exact messages and
    file:line) with the local model on deweyserver, before it enters your context. Give `path` for a file on deweyserver
    (/ci/1..3 runner summaries, /sandbox-logs/ build-sandbox logs, /llm-runs/ local-model runs, /hoststorage/files/ the
    share) or `text`. Falls back to Claude Haiku when the local model is busy or down. Summaries can get counts wrong:
    open the log when the detail matters. For a log on your own PC, run tools/local_summarize.sh <file> instead."""
    caller(ctx, "local_summarize", {"path": path, "chars": len(text), "focus": focus})
    if path:
        real = os.path.realpath(path)
        if not real.startswith(SUMMARY_ROOTS):
            raise ToolError(f"path must be under one of {', '.join(SUMMARY_ROOTS)}")
        try:
            with open(real, errors="replace") as f:
                raw = f.read(20_000_000)
        except OSError as e:
            raise ToolError(str(e))
    elif text:
        raw = text[:2_000_000]
    else:
        raise ToolError("give `path` or `text`")
    n = raw.count("\n") + 1
    user = (f"Focus: {focus}\n" if focus else "") + f"Log ({n} lines, prefiltered; [...] marks cut lines):\n" + _prefilter(raw)
    try:
        return {"summary": await _local_chat(SUMMARY_SYSTEM, user), "by": "local model (deweyserver)", "lines": n}
    except Exception as e:
        why = f"{type(e).__name__}: {e}"[:160]
    try:
        out = await asyncio.to_thread(_haiku, SUMMARY_SYSTEM, user)
        return {"summary": out, "by": f"claude-haiku-5-5 (fallback; local model: {why})", "lines": n}
    except ToolError:
        raise
    except Exception as e:
        raise ToolError(f"local model failed ({why}) and so did the fallback ({type(e).__name__})")


def _job_state(jid: str) -> dict:
    try:
        return json.load(open(f"{LLM_JOBS}/{jid}/status.json"))
    except (OSError, ValueError):
        return {"state": "queued"}


@mcp.tool()
def local_code(base: str, name: str, spec: str, files: list[str], test_cmd: str, ctx: Context) -> dict:
    """PILOT (#2214): queue a small, fully specified implementation chunk for the local model on deweyserver. It works
    like a Sonnet implementation subagent you must review: one function, one data change or one test; you design it.
    - base: a branch or commit on GitHub (push your branch first); the result is one commit on top of it.
    - spec: the exact change: files and functions, signatures to keep or add, the behaviour, and what not to touch
      (project invariants are appended for you). No design decisions left open.
    - files: the only files it may edit (1-6, repo-relative). test_cmd: the check that must pass, run from the repo
      root with $TESTS (unit tests) or $GAME (e.g. "$TESTS --gtest_brief=1 --gtest_filter=Suite.Name"); the test must
      already be in `base`, or the chunk is "write this test" and test_cmd runs it.
    Returns the job id; poll local_code_status(job) (a small job: ~2-10 min after it starts; builds share the CPU with
    CI). Then REVIEW the diff against your spec before applying it: passing tests do not prove the change correct."""
    import re, secrets
    who = caller(ctx, "local_code", {"base": base, "name": name, "files": files, "test_cmd": test_cmd, "spec_chars": len(spec)})
    if not re.fullmatch(r"[\w./-]{1,120}", base or ""):
        raise ToolError("base must be a branch name or a commit hash")
    if not files or len(files) > 6 or any(".." in f or f.startswith(("/", "\\")) or not re.fullmatch(r"[\w./-]+", f) for f in files):
        raise ToolError("files: 1-6 repo-relative paths")
    if not test_cmd.strip():
        raise ToolError("a test_cmd is required (the check that must pass)")
    if not 40 <= len(spec) <= 20000:
        raise ToolError("spec must be 40-20000 characters")
    jid = time.strftime("%Y%m%d-%H%M%S") + "-" + secrets.token_hex(2)
    os.makedirs(f"{LLM_JOBS}/{jid}")
    job = {"id": jid, "session": who, "name": name[:120], "base": base, "spec": spec, "files": files,
           "test_cmd": test_cmd, "created": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    with open(f"{LLM_JOBS}/{jid}/job.json", "w") as f:
        json.dump(job, f, indent=2)
    with open(f"{LLM_JOBS}/{jid}/status.json", "w") as f:
        json.dump({"state": "queued", "message": "", "at": job["created"]}, f)
    ahead = sum(1 for d in os.listdir(LLM_JOBS) if d < jid and _job_state(d).get("state") in ("queued", "running"))
    return {"job": jid, "jobs_ahead": ahead, "next": "local_code_status(job) in a few minutes"}


@mcp.tool()
def local_code_status(job: str, ctx: Context) -> dict:
    """The state of a local_code job: queued / running (with jobs ahead), error, or done with the result: status
    (tests_pass, tests_fail, build_fail, out_of_scope, too_large, no_change), test runs, time, the diff (capped),
    the test output's tail, and `apply` (a command that stages the change in your work tree without committing).
    Review the diff against your spec before applying it."""
    caller(ctx, "local_code_status", {"job": job})
    if not job or "/" in job or not os.path.isdir(f"{LLM_JOBS}/{job}"):
        raise ToolError("no such job")
    st = _job_state(job)
    if st.get("state") == "done":
        try:
            return json.load(open(f"{LLM_JOBS}/{job}/result.json"))
        except (OSError, ValueError):
            return st
    if st.get("state") in ("queued", "running"):
        st["jobs_ahead"] = sum(1 for d in os.listdir(LLM_JOBS) if d < job and _job_state(d).get("state") in ("queued", "running"))
    return st


'''
s = s.replace(marker, code + marker, 1)
s = s.replace('version="0.7.0"', 'version="0.8.0"', 1)
open(p, "w").write(s)
print("patched")
