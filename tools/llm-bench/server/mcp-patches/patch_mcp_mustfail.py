"""MCP code_worker (#2214): must_fail_on_base. The worker applies only the chunk's test hunks to the base and runs the
test, which must fail: a test that passes without the fix comes back `test_passes_on_base`. Idempotent."""
import sys
p = sys.argv[1]; s = open(p).read()
if "must_fail_on_base" in s:
    print("already patched"); sys.exit(0)
old = 'ctx: Context, batch: str = "") -> dict:'
assert s.count(old) == 1
s = s.replace(old, 'ctx: Context, batch: str = "", must_fail_on_base: bool = False) -> dict:', 1)
old = '''    Returns the job id; poll code_worker_status(job)'''
assert s.count(old) == 1
s = s.replace(old, '''    - must_fail_on_base (optional, for a chunk that adds a test with its fix): after the test passes, the worker applies
      only the test part of the diff (files under tests/, additions inside the file's RAYLIBGAME_UNIT_TESTS block) to the
      base and runs test_cmd: it must fail. A test that passes there comes back `test_passes_on_base` (it doesn't test the
      fix); the result's `fails_on_base` says which (a build failure on the base only: check the asserts yourself).
''' + old, 1)
old = '''           **({"batch": batch} if batch else {}),'''
assert s.count(old) == 1
s = s.replace(old, old + '''
           **({"must_fail": True} if must_fail_on_base else {}),''', 1)
s = s.replace('version="0.10.0"', 'version="0.11.0"', 1)
open(p, "w").write(s); print("patched")
