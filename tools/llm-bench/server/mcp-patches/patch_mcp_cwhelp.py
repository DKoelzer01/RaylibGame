"""MCP code_worker (#2777): callers (Fable leads) gave up after one failed job. The spec size becomes a hard limit
(jobs 11-28..11-30: under 2,000 characters 79% passed, 2,000-6,000 about 35%); the description says what
must_fail_on_base means (a chunk that WRITES its test; a test already in base needs no flag), that one failure is
normal (read `next`, fix the spec, resubmit once), and that results carry `next`. Idempotent."""
import sys
p = sys.argv[1]; s = open(p).read()
if "MAX_SPEC_CHARS" in s:
    print("already patched"); sys.exit(0)

old = '''    - keep a spec under ~4,000 characters and 3 files: larger ones mostly fail or make no change; split them.
'''
assert s.count(old) == 1
s = s.replace(old, '''    - keep a spec under ~2,500 characters and 3 files (over 6,000 is refused): under 2,000 most chunks pass, above
      it most fail or make no change; split them. Paste the exact declarations the chunk uses (code_body gives one).
''', 1)

old = '''    - must_fail_on_base (optional, for a chunk that adds a test with its fix): after the test passes, the worker applies
'''
assert s.count(old) == 1
s = s.replace(old, '''    - must_fail_on_base (optional, ONLY for a chunk that writes its own test together with the fix; a test already in
      `base` needs no flag): after the test passes, the worker applies
''', 1)

old = '''    Returns the job id; poll code_worker_status(job)'''
assert s.count(old) == 1
s = s.replace(old, '''    One failed job is normal: every result has `next` (what to change); fix the spec and resubmit once before doing the
    chunk another way, and pass on the cause (not "code_worker doesn't work") to anyone you delegate to.
    Returns the job id; poll code_worker_status(job)''', 1)

old = '''    if not 40 <= len(spec) <= 20000:
        raise ToolError("spec must be 40-20000 characters")
'''
assert s.count(old) == 1
s = s.replace(old, '''    MAX_SPEC_CHARS = 6000
    if len(spec) < 40:
        raise ToolError("spec must be at least 40 characters")
    if len(spec) > MAX_SPEC_CHARS:
        raise ToolError(f"spec is {len(spec)} characters, over the {MAX_SPEC_CHARS} limit (under 2,000 pass most often): "
                        "split it into chunks of one function or file each, in one batch, with the shared declarations "
                        "pasted into each spec")
''', 1)

old = '''    if len(spec) > 4000 or len(files) > 3:
        warn.append(f"large chunk ({len(spec)} chars, {len(files)} files): specs over ~4,000 chars or 3 files mostly fail "
                    "or make no change; if this one does, split it")
'''
assert s.count(old) == 1
s = s.replace(old, '''    if len(spec) > 2500 or len(files) > 3:
        warn.append(f"large chunk ({len(spec)} chars, {len(files)} files): chunks over ~2,500 chars or 3 files mostly fail "
                    "or make no change; if this one does, split it")
''', 1)

old = '''    (tests_pass, tests_fail, build_fail, out_of_scope, too_large, no_change, test_passes_on_base, skipped), test runs'''
assert s.count(old) == 1
s = s.replace(old, '''    (tests_pass, tests_fail, build_fail, out_of_scope, too_large, no_change, test_passes_on_base, skipped), `next` (what
    to do about it), `summary` (where the agent stopped), test runs''', 1)
s = s.replace('version="0.14.0"', 'version="0.15.0"', 1)
open(p, "w").write(s); print("patched")
