"""MCP code_worker (#2926): refuse a test_cmd that runs no test. `--scenario-list` (twice in #2841's jobs), `--help` or
`--version` exit 0 with no verdict, so the worker spent 60 steps and reported tests_fail. Idempotent."""
import sys
p = sys.argv[1]; s = open(p).read()
if "runs no test (#2926)" in s:
    print("already patched"); sys.exit(0)
old = '''    if not test_cmd.strip():
        raise ToolError("a test_cmd is required (the check that must pass)")
'''
assert s.count(old) == 1
s = s.replace(old, old + '''    if re.search(r"--scenario-list\\b|--help\\b|--version\\b", test_cmd) and not re.search(r"--scenario\\s|--gtest|--test-", test_cmd):
        raise ToolError("test_cmd runs no test (#2926): --scenario-list, --help and --version give no verdict. Give the "
                        "check that must pass, e.g. '$GAME --seed 42 --scenario ui/x' or '$TESTS --gtest_filter=Suite.Name'")
''', 1)
open(p, "w").write(s); print("patched")
