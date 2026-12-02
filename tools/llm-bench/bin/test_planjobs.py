import contextlib
import io
import json
import os
import sys
import tempfile
import types
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import planjobs


def _rd(p):
    """Read JSON from p, or None if it does not exist."""
    try:
        with open(p, "r") as f:
            return json.load(f)
    except (FileNotFoundError, json.JSONDecodeError):
        return None


def _wr(p, obj):
    """Write JSON to p."""
    with open(p, "w") as f:
        json.dump(obj, f, indent=1)


class Gate(unittest.TestCase):
    def test_force(self):
        self.assertEqual(planjobs.gate("x", ["a"], "force"), "split")

    def test_off(self):
        self.assertEqual(planjobs.gate("x" * 9000, ["a", "b", "c"], "off"), "single")

    def test_auto_small(self):
        self.assertEqual(planjobs.gate("x" * 2500, ["a", "b"], "auto"), "single")

    def test_auto_long(self):
        self.assertEqual(planjobs.gate("x" * 2501, ["a"], "auto"), "split")

    def test_auto_files(self):
        self.assertEqual(planjobs.gate("x", ["a", "b", "c"], "auto"), "split")


class Children(unittest.TestCase):
    def setUp(self):
        self.P = {
            "id": "J1",
            "session": "S",
            "user": "u",
            "name": "nm",
            "base": "staging",
            "base_sha": "abc",
            "test_cmd": "T",
            "created": "c",
            "must_fail": True
        }
        self.C = [
            {"name": "a", "files": ["f1"], "spec": "s1", "test_cmd": "t1"},
            {"name": "b", "files": ["f2"], "spec": "s2", "test_cmd": "T"}
        ]

    def test_ids(self):
        r = planjobs.child_jobs(self.P, self.C)
        self.assertEqual([j["id"] for j in r], ["J1-p1", "J1-p2"])
        self.assertEqual(r[0]["batch"], "plan-J1")
        self.assertEqual(r[1]["name"], "nm-b")
        self.assertEqual(r[0]["plan"], "off")
        self.assertEqual(r[0]["parent"], "J1")
        self.assertEqual(r[0]["base_sha"], "abc")

    def test_must_fail_last_only(self):
        r = planjobs.child_jobs(self.P, self.C)
        self.assertIs(r[0]["must_fail"], False)
        self.assertIs(r[1]["must_fail"], True)


class Escalate(unittest.TestCase):
    def test_yes(self):
        J = {"plan": "auto", "planned": "single"}
        self.assertTrue(planjobs.escalate_ok(J, {"status": "build_fail"}))
        self.assertTrue(planjobs.escalate_ok(J, {"status": "no_change"}))
        self.assertTrue(planjobs.escalate_ok(J, {"status": "too_large"}))

    def test_no_pass(self):
        J = {"plan": "auto", "planned": "single"}
        self.assertFalse(planjobs.escalate_ok(J, {"status": "tests_pass"}))
        self.assertFalse(planjobs.escalate_ok(J, {"status": "tests_fail"}))

    def test_no_twice(self):
        J = {"plan": "auto", "planned": "single"}
        self.assertFalse(planjobs.escalate_ok(dict(J, escalated=True), {"status": "build_fail"}))

    def test_no_force(self):
        self.assertFalse(planjobs.escalate_ok({"plan": "force", "planned": "single"}, {"status": "build_fail"}))

    def test_logs_no_split(self):
        with tempfile.TemporaryDirectory() as J:
            os.makedirs(f"{J}/a")
            planjobs._wr(f"{J}/a/job.json", {"id": "a", "name": "n", "spec": "x" * 3000, "files": ["f.py"], "plan": "auto", "base": "b", "base_sha": "s", "test_cmd": "t"})
            planjobs._wr(f"{J}/a/status.json", {"state": "planning"})
            err = io.StringIO()
            with contextlib.redirect_stderr(err):
                planjobs.run_once(J, lambda job, want: {"split": False, "spec": job["spec"]})
            self.assertIn("did not split", err.getvalue())
            self.assertEqual(planjobs._rd(f"{J}/a/status.json")["state"], "queued")


class Index(unittest.TestCase):
    def test_script(self):
        s = planjobs.index_script("abc123", "/r", "/i/abc123", "img:1", 1001)
        lines = s.split("\n")
        self.assertEqual(len(lines), 6)
        self.assertEqual(lines[0], '[ -f "/i/abc123/job.tags.json" ] && exit 0')
        self.assertIn('"abc123^{commit}"', lines[2])
        self.assertIn('--user "1001"', lines[5])
        self.assertIn('-f /o/job.tags.json src tests', lines[5])


class ParentResult(unittest.TestCase):
    def setUp(self):
        self.P = {"id": "J1", "base_sha": "abc"}
        self.K = [{"id": "J1-p1", "name": "a"}, {"id": "J1-p2", "name": "b"}]
        self.R = lambda s, d: {"status": s, "diff": d, "lines_changed": 3, "test_output_tail": "tail-" + d}

    def test_pending(self):
        self.assertIsNone(planjobs.parent_result(self.P, self.K, [self.R("tests_pass", "d1"), None], None))

    def test_wait_check(self):
        self.assertIsNone(planjobs.parent_result(self.P, self.K, [self.R("tests_pass", "d1"), self.R("tests_pass", "d2")], {"state": "running"}))

    def test_pass(self):
        r = planjobs.parent_result(self.P, self.K, [self.R("tests_pass", "d1"), self.R("tests_pass", "d2")], {"state": "done", "pass": True, "output_tail": "ok"})
        self.assertEqual(r["status"], "tests_pass")
        self.assertEqual(r["diff"], "d1\nd2")
        self.assertEqual(r["lines_changed"], 6)
        self.assertIn("batch-plan-J1.bundle", r["apply"])
        self.assertIn("abc..FETCH_HEAD", r["apply"])

    def test_fail(self):
        r = planjobs.parent_result(self.P, self.K, [self.R("tests_pass", "d1"), self.R("build_fail", "d2")], {"state": "done", "pass": True})
        self.assertEqual(r["status"], "build_fail")
        self.assertEqual(r["diff"], "d1")
        self.assertEqual(r["test_output_tail"], "tail-d2")
        self.assertIn("J1-p2", r["next"])
        self.assertEqual(r["plan"]["chunks"][1]["status"], "build_fail")


class RunOnce(unittest.TestCase):
    def setUp(self):
        self.J = tempfile.mkdtemp()
        self.J1_dir = f"{self.J}/J1"
        os.makedirs(self.J1_dir)
        self.J1 = {"id": "J1", "name": "n", "base": "b", "base_sha": "s", "spec": "x", "files": ["f"], "test_cmd": "T", "plan": "force"}
        _wr(f"{self.J1_dir}/job.json", self.J1)
        _wr(f"{self.J1_dir}/status.json", {"state": "planning"})

    def test_split(self):
        plan_fn = lambda job, want_split: {"split": True, "spec": "x", "chunks": [{"name": "a", "files": ["f"], "spec": "sa", "test_cmd": "t"}, {"name": "b", "files": ["f"], "spec": "sb", "test_cmd": "T"}]}
        planjobs.run_once(self.J, plan_fn)
        self.assertEqual(_rd(f"{self.J}/J1/status.json")["state"], "running")
        self.assertEqual(_rd(f"{self.J}/J1-p1/status.json")["state"], "queued")
        self.assertEqual(_rd(f"{self.J}/J1/job.json")["children"], ["J1-p1", "J1-p2"])

    def test_finish(self):
        plan_fn = lambda job, want_split: {"split": True, "spec": "x", "chunks": [{"name": "a", "files": ["f"], "spec": "sa", "test_cmd": "t"}, {"name": "b", "files": ["f"], "spec": "sb", "test_cmd": "T"}]}
        planjobs.run_once(self.J, plan_fn)
        _wr(f"{self.J}/J1-p1/result.json", {"status": "tests_pass", "diff": "d", "lines_changed": 1})
        _wr(f"{self.J}/J1-p2/result.json", {"status": "tests_pass", "diff": "d", "lines_changed": 1})
        os.makedirs(f"{self.J}/batches/plan-J1", exist_ok=True)
        _wr(f"{self.J}/batches/plan-J1/check.json", {"state": "done", "pass": True})
        planjobs.run_once(self.J, plan_fn)
        self.assertEqual(_rd(f"{self.J}/J1/result.json")["status"], "tests_pass")
        self.assertEqual(_rd(f"{self.J}/J1/status.json")["state"], "done")

    def test_single(self):
        plan_fn = lambda job, want_split: {"split": False, "spec": "x+decls"}
        planjobs.run_once(self.J, plan_fn)
        self.assertEqual(_rd(f"{self.J}/J1/status.json")["state"], "queued")
        self.assertEqual(_rd(f"{self.J}/J1/job.json")["spec"], "x+decls")
        self.assertEqual(_rd(f"{self.J}/J1/job.json")["planned"], "single")


class PlanFn(unittest.TestCase):
    def setUp(self):
        self.run_calls = []
        self.fake_run = lambda cmd, **kw: (self.run_calls.append(cmd), types.SimpleNamespace(returncode=0, stdout='{"split": false, "spec": "S2"}'))[1]

    def test_single(self):
        f = planjobs.plan_fn_for("/j", "/i", "/r", "img", self.fake_run)
        job = {"id": "J1", "base_sha": "abc", "spec": "S", "files": ["src/a.cpp"]}
        result = f(job, False)
        self.assertEqual(result, {"split": False, "spec": "S2"})
        self.assertEqual(len(self.run_calls), 2)
        self.assertEqual(self.run_calls[1][-1], "--no-split")

    def test_non_cpp_single(self):
        def run(cmd, **kw):
            raise AssertionError("run should not be called for non-C++")
        f = planjobs.plan_fn_for("/j", "/i", "/r", "img", run)
        self.assertEqual(f({"id": "J1", "base_sha": "abc", "spec": "S", "files": ["tools/x.py"]}, False), {"split": False, "spec": "S"})

    def test_split(self):
        f = planjobs.plan_fn_for("/j", "/i", "/r", "img", self.fake_run)
        job = {"id": "J1", "base_sha": "abc", "spec": "S", "files": ["src/a.cpp"]}
        result = f(job, True)
        self.assertEqual(result, {"split": False, "spec": "S2"})
        self.assertEqual(len(self.run_calls), 2)
        self.assertEqual(self.run_calls[1][-1], "/i/abc")

    def test_index_fails(self):
        def failing_run(cmd, **kw):
            if cmd[0] == "bash":
                return types.SimpleNamespace(returncode=1, stdout="")
            self.run_calls.append(cmd)
            return types.SimpleNamespace(returncode=0, stdout='{"split": false, "spec": "S2"}')
        f = planjobs.plan_fn_for("/j", "/i", "/r", "img", failing_run)
        job = {"id": "J1", "base_sha": "abc", "spec": "S", "files": ["src/a.cpp"]}
        result = f(job, True)
        self.assertEqual(result, {"split": False, "spec": "S"})


class Robust(unittest.TestCase):
    def test_one_bad_job(self):
        J = tempfile.mkdtemp()
        for id_, name in [("A1", "n1"), ("B1", "n2")]:
            d = f"{J}/{id_}"
            os.makedirs(d)
            job = {"id": id_, "name": name, "base": "b", "base_sha": "s", "spec": "x", "files": ["f"], "test_cmd": "T", "plan": "auto"}
            _wr(f"{d}/job.json", job)
            _wr(f"{d}/status.json", {"state": "planning"})

        def bad_plan_fn(job, want_split):
            if job["id"] == "A1":
                raise RuntimeError("boom")
            return {"split": False, "spec": "x2"}

        planjobs.run_once(J, bad_plan_fn)
        self.assertEqual(_rd(f"{J}/A1/status.json")["state"], "queued")
        self.assertIn("planner failed", _rd(f"{J}/A1/status.json")["message"])
        self.assertEqual(_rd(f"{J}/B1/status.json")["state"], "queued")
        self.assertEqual(_rd(f"{J}/B1/job.json")["spec"], "x2")

    def test_no_base_sha(self):
        f = planjobs.plan_fn_for("/j", "/i", "/r", "img", lambda cmd, **kw: types.SimpleNamespace(returncode=1, stdout=""))
        self.assertEqual(f({"id": "J1", "spec": "S"}, True), {"split": False, "spec": "S"})


if __name__ == "__main__":
    unittest.main()
