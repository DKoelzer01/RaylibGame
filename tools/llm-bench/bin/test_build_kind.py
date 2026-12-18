#!/usr/bin/env python3
# (#4612) a mixed job (runs both $TESTS and $GAME --scenario) must build KIND=mixed in worker.sh and must not take
# testcmd.sh's cached-build fast path (which skips the game build): a stale $GAME then fails with "scenario: no scenario matches".
import os
import re
import subprocess
import tempfile
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # tools/llm-bench/
WORKER_SH = os.path.join(ROOT, "worker.sh")
TESTCMD_SH = os.path.join(ROOT, "bin", "testcmd.sh")


def extract(path, name):
    with open(path) as f:
        src = f.read()
    m = re.search(rf"^{name}\(\) \{{.*?^\}}", src, re.M | re.S)
    if not m:
        raise AssertionError(f"{name}() not found in {path}")
    return m.group(0)


def run_job_kind(test_cmd):
    fn = extract(WORKER_SH, "job_kind")
    return subprocess.run(["bash", "-c", f"{fn}; job_kind '{test_cmd}'"], capture_output=True, text=True)


def run_skip_fast_build(kind, test_cmd, cache_present):
    fn = extract(TESTCMD_SH, "skip_fast_build")
    with tempfile.TemporaryDirectory() as d:
        os.makedirs(os.path.join(d, "build"), exist_ok=True)
        cache = os.path.join(d, "build", "CMakeCache.txt")
        if cache_present:
            with open(cache, "w"):
                pass
        script = (
            f"{fn}\n"
            f"OUT='{d}' KIND='{kind}' TEST_CMD='{test_cmd}'\n"
            "skip_fast_build\n"
        )
        return subprocess.run(["bash", "-c", script], capture_output=True, text=True)


class TestBuildKind(unittest.TestCase):
    def test_kind_mixed_when_tests_and_scenario(self):
        r = run_job_kind("$GAME --scenario water/x --scenario-no-record && $TESTS --gtest_brief=1")
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertEqual(r.stdout.strip(), "mixed")

    def test_kind_unit_scenario_plain(self):
        cases = {
            "$TESTS --gtest_brief=1": "unit",
            "$GAME --scenario water/x --scenario-no-record": "scenario",
            "true": "plain",
        }
        for cmd, want in cases.items():
            r = run_job_kind(cmd)
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertEqual(r.stdout.strip(), want, f"job_kind '{cmd}'")

    def test_fast_build_skipped_only_without_game(self):
        # unit, pure test command, cache present -> fast path allowed (exit 0)
        r = run_skip_fast_build("unit", "$TESTS --gtest_brief=1", True)
        self.assertEqual(r.returncode, 0, f"expected fast path allowed: {r.stderr}")
        # unit, mixed command (game + tests), cache present -> must build (nonzero)
        r = run_skip_fast_build("unit", "$GAME --scenario water/x && $TESTS --gtest_brief=1", True)
        self.assertNotEqual(r.returncode, 0)
        # unit, no cache file -> must build (nonzero)
        r = run_skip_fast_build("unit", "$TESTS --gtest_brief=1", False)
        self.assertNotEqual(r.returncode, 0)
        # scenario kind -> must build (nonzero)
        r = run_skip_fast_build("scenario", "$GAME --scenario water/x", True)
        self.assertNotEqual(r.returncode, 0)


if __name__ == "__main__":
    unittest.main()
