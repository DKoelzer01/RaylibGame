"""Tests for tools/playtest_zip.py's green-run check (#5593). Run: python3 -I tools/test_playtest_zip.py

A fake `run` stands in for gh, so no network or CI access is needed."""
import importlib.util
import json
import os
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("playtest_zip", os.path.join(HERE, "playtest_zip.py"))
pz = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pz)

ALL_JOBS = (["Static checks", "Windows build + unit tests (w64devkit)", "Linux build (headless server, GNS)"]
            + [f"Windows unit tests {n}/3" for n in range(1, 4)]
            + [f"Linux unit tests {n}/3" for n in range(1, 4)]
            + [f"Null-GL scenarios {n}/8" for n in range(1, 9)])


def fake_run_factory(conclusions):
    def fake_run(*cmd):
        if "list" in cmd:
            return json.dumps([{"databaseId": 42, "status": "completed", "conclusion": "success"}]).encode()
        jobs = [{"name": name, "conclusion": conclusions.get(name, "success")} for name in ALL_JOBS
                if name not in conclusions.get("__missing__", set())]
        return json.dumps({"jobs": jobs}).encode()
    return fake_run


class NotGreen(unittest.TestCase):
    def check(self, conclusions):
        old = pz.run
        pz.run = fake_run_factory(conclusions)
        try:
            return pz.not_green("deadbeef")
        finally:
            pz.run = old

    def test_all_green_accepted(self):
        self.assertEqual(self.check({}), (42, None))

    def test_windows_shard_failure_refused(self):
        run_id, why = self.check({"Windows unit tests 2/3": "failure"})
        self.assertIsNone(run_id)
        self.assertIn("Windows unit tests 2/3: failure", why)

    def test_windows_shard_missing_refused(self):
        run_id, why = self.check({"__missing__": {"Windows unit tests 3/3"}})
        self.assertIsNone(run_id)
        self.assertIn("Windows unit tests 3/3: missing", why)

    def test_windows_shard_skipped_refused(self):
        run_id, why = self.check({"Windows unit tests 1/3": "skipped"})
        self.assertIsNone(run_id)
        self.assertIn("Windows unit tests 1/3: skipped", why)


if __name__ == "__main__":
    unittest.main()
