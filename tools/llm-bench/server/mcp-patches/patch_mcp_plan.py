"""MCP code_worker (#2935): plan mode. `plan="auto"` or `"force"` queues the job as `planning`; planjobs.py (cron) attaches
the declarations the spec names and, over the size gate (auto) or always (force), splits it into a batch `plan-<id>`
whose combined result becomes the job's result. Specs may then be long (up to 20,000 characters): sessions stop trimming
and splitting by hand. `plan="off"` (the default) keeps today's behaviour and limits. Idempotent."""
import sys
p = sys.argv[1]; s = open(p).read()
if "plan mode (#2935)" in s:
    print("already patched"); sys.exit(0)


def rep(old, new):
    global s
    assert s.count(old) == 1, old[:80]
    s = s.replace(old, new, 1)


rep('''def code_worker(base: str, name: str, spec: str, files: list[str], test_cmd: str, ctx: Context, batch: str = "", must_fail_on_base: bool = False,
                session: str = "") -> dict:''',
    '''def code_worker(base: str, name: str, spec: str, files: list[str], test_cmd: str, ctx: Context, batch: str = "", must_fail_on_base: bool = False,
                session: str = "", plan: str = "off") -> dict:''')
rep('''    - session: your session's name''',
    '''    - plan (optional, plan mode (#2935), PILOT): "auto" sends the whole request in one job, spec of any size up to
      20,000 characters: a request over 2,500 characters or 2 files is split by the planner into a batch plan-<job>
      (chunks of one function or test each, the real declarations attached); a smaller one runs as one job with its
      declarations attached; one that ends build_fail/no_change is split and retried once. code_worker_status(job)
      gives the whole request's result (the combined diff, `plan` lists the chunks, `apply` stages them all). Write the
      complete request (every name, value and decision: the planner copies, it does not decide); don't split by hand.
      "force" always splits; "off" (default) is a single job with the limits above. Leave `batch` empty with plan.
    - session: your session's name''')
rep('''    MAX_SPEC_CHARS = 6000
''', '''    if plan not in ("off", "auto", "force"):
        raise ToolError('plan: "off", "auto" or "force"')
    if plan != "off" and batch:
        raise ToolError("plan mode makes its own batch (plan-<job>): leave batch empty")
    MAX_SPEC_CHARS = 6000 if plan == "off" else 20000
''')
rep('''           **({"must_fail": True} if must_fail_on_base else {}),
''', '''           **({"must_fail": True} if must_fail_on_base else {}),
           **({"plan": plan} if plan != "off" else {}),
''')
rep('''        json.dump({"state": "queued", "message": "", "at": job["created"]}, f)
''', '''        json.dump({"state": "queued" if plan == "off" else "planning",
                   "message": "" if plan == "off" else "plan mode (#2935): waiting for the planner", "at": job["created"]}, f)
''')
rep('''    if len(spec) > 2500 or len(files) > 3:
''', '''    if plan == "off" and (len(spec) > 2500 or len(files) > 3):
''')
open(p, "w").write(s); print("patched")
