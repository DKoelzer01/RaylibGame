import json, os, re, subprocess, sys, tempfile, types, unittest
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

    def test_worker_sh_docs_only_guard(self):
        src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "worker.sh"), errors="replace").read()
        m = re.search(r"^docs_only\(\) \{.*?^\}", src, re.S | re.M)
        self.assertIsNotNone(m, "worker.sh has no docs_only() function")
        script = m.group(0) + '\ndocs_only "$1" && echo yes || echo no'
        def guard(files):
            with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as f:
                json.dump({"files": files}, f)
                j = f.name
            return subprocess.run(["bash", "-c", script, "_", j], capture_output=True, text=True).stdout.strip()
        self.assertEqual(guard(["docs/kb/tools/a.md"]), "yes")
        self.assertEqual(guard(["docs/a.md", "src/b.cpp"]), "no")
        self.assertEqual(guard([]), "no")

    def test_off(self):
        os.environ["STRICT_TESTS"] = "0"
        g = self.agent("Add TEST(New, Thing).")
        self.assertEqual(g.missing_tests(), [])
        os.environ.pop("STRICT_TESTS")

    def test_docs_spec_with_rules_block(self):
        text = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "worker-rules.md"), errors="replace").read().replace("\r", "")
        block = text.split("<!-- model-rules:start -->")[1].split("<!-- model-rules:end -->")[0].strip()
        g = self.agent("Write the knowledge card docs/kb/tools/fluid-step.md.\nNo code changes.\n\n" + block)
        self.assertEqual(g.req_scen, [])
        self.assertFalse(g.wants_new)
        self.assertEqual(g.missing_tests(), [])

if __name__ == "__main__":
    unittest.main()
