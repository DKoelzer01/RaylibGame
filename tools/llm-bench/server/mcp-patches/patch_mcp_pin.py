"""MCP local_code (#2214): pin the base to a commit at submission (git ls-remote), so the job and any re-run build on
what the session pushed, not on a branch tip that moved since. Idempotent."""
import sys
p = sys.argv[1]; s = open(p).read()
if "base_sha" in s:
    print("already patched"); sys.exit(0)
old = '''    jid = time.strftime("%Y%m%d-%H%M%S") + "-" + secrets.token_hex(2)'''
assert s.count(old) == 1
s = s.replace(old, '''    base_sha = base if re.fullmatch(r"[0-9a-f]{40}", base) else None
    if not base_sha:
        import subprocess
        try:  # a branch (or tag) on GitHub: its commit now
            out = subprocess.run(["git", "ls-remote", "https://github.com/DKoelzer01/RaylibGame.git", base],
                                 capture_output=True, text=True, timeout=20).stdout.split("\\n")[0].split()
            base_sha = out[0] if out else None
        except Exception:
            base_sha = None  # a short hash, or GitHub unreachable: the worker resolves it at its first run
'''
    + old, 1)
old2 = '''    job = {"id": jid, "session": who, "name": name[:120], "base": base, "spec": spec, "files": files,'''
assert s.count(old2) == 1
s = s.replace(old2, '''    job = {"id": jid, "session": who, "name": name[:120], "base": base, "spec": spec, "files": files,
           **({"base_sha": base_sha} if base_sha else {}),''', 1)
old3 = '''    return {"job": jid, "jobs_ahead": ahead, "next": "local_code_status(job) in a few minutes"}'''
assert s.count(old3) == 1
s = s.replace(old3, '''    return {"job": jid, "base_sha": base_sha, "jobs_ahead": ahead, "next": "local_code_status(job) in a few minutes"}''', 1)
open(p, "w").write(s); print("patched")
