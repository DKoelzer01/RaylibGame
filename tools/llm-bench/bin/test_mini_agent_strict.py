import json, os, subprocess, sys, tempfile, types, unittest
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mini_agent

class StrictTests(unittest.TestCase):
    def setUp(self):
        self.old = os.getcwd()
        self.d = tempfile.mkdtemp()
        os.chdir(self.d)
        os.environ.pop("STRICT_TESTS", None)
        subprocess.run(["git", "init", "-q"], check=True)
        os.makedirs("src")
        with open("src/old.cpp", "w") as f:
            f.write('TEST(Old, Kept) {}\nSCENARIO("a/b") {}\n')
        subprocess.run(["git", "add", "-A"], check=True)
        subprocess.run(["git", "-c", "user.email=t@t", "-c", "user.name=t", "commit", "-qm", "base"], check=True)

    def tearDown(self):
        os.chdir(self.old)

    def agent(self, spec):
        t = tempfile.mkdtemp()
        with open(os.path.join(t, "task.json"), "w") as f:
            json.dump({"files": [], "test_cmd": ""}, f)
        with open(os.path.join(t, "spec.md"), "w") as f:
            f.write(spec)
        return mini_agent.Agent(types.SimpleNamespace(task=t, run=t, max_tests=4))

    def add(self, path, text):
        d = os.path.dirname(path)
        if d:
            os.makedirs(d, exist_ok=True)
        with open(path, "w") as f:
            f.write(text)

    def test_named_missing_then_added(self):
        g = self.agent("Add TEST(New, Thing). Keep TEST(Old, Kept).")
        self.assertEqual(g.req_tests, [("New", "Thing")])
        self.assertEqual(g.missing_tests(), ["TEST(New, Thing)"])
        self.add("src/n.cpp", "TEST(New, Thing) {}\n")
        self.assertEqual(g.missing_tests(), [])

    def test_placeholder_needs_one_new_test(self):
        g = self.agent("plain TEST(Suite, Name) tests for each case")
        self.assertEqual(g.req_tests, [])
        self.assertTrue(g.wants_new)
        self.assertEqual(len(g.missing_tests()), 1)
        self.add("src/t.cpp", "TEST(Suite, Real) {}\n")
        self.assertEqual(g.missing_tests(), [])

    def test_fix_job_scenario_in_base(self):
        g = self.agent('Fix SCENARIO("a/b") so it passes.')
        self.assertEqual(g.req_scen, [])
        self.assertFalse(g.wants_new)
        self.assertEqual(g.missing_tests(), [])

    def test_off(self):
        os.environ["STRICT_TESTS"] = "0"
        g = self.agent("Add TEST(New, Thing).")
        self.assertEqual(g.missing_tests(), [])
        os.environ.pop("STRICT_TESTS")

if __name__ == "__main__":
    unittest.main()
