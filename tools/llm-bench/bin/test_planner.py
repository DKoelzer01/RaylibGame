import json
import os
import sys
import tempfile
import types
import io
import contextlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import unittest
import planner


class Decls(unittest.TestCase):
    def test_extract(self):
        result = planner.extract_idents("Call SpellRun::Step and MpBots_Start(x) on GameUI. The tab uses DrawText(")
        self.assertEqual(result, ["SpellRun::Step", "MpBots_Start", "GameUI", "DrawText"])

    def test_cap(self):
        spec = " ".join(f"Fn{i}(" for i in range(20))
        result = planner.extract_idents(spec)
        self.assertEqual(len(result), 12)

    def test_attach(self):
        lookup = {"GameUI": "struct GameUI { int w; };"}.get
        result = planner.attach_decls("Fix GameUI width.", lookup)
        self.assertTrue(result.endswith("struct GameUI { int w; };\n```"))
        self.assertIn("// GameUI", result)

    def test_attach_nothing(self):
        result = planner.attach_decls("Fix GameUI width.", lambda s: None)
        self.assertEqual(result, "Fix GameUI width.")

    def test_attach_cap(self):
        lookup = lambda s: "x" * 1000
        spec = "A FooBar( BazQux( thing"
        result = planner.attach_decls(spec, lookup)
        self.assertIn("// FooBar", result)
        self.assertNotIn("// BazQux", result)


class Parse(unittest.TestCase):
    S = "x" * 50
    files = ["src/a.cpp", "src/a.h", "tests/t.cpp"]
    tc = "$TESTS --gtest_filter=A.B"

    def test_two_chunks(self):
        text = json.dumps({"split": True, "chunks": [{"name": "One Two", "files": ["src/a.h"], "spec": self.S}, {"name": "b", "files": ["src/a.cpp"], "spec": self.S}]})
        r = planner.parse_plan(text, self.files, self.tc)
        self.assertEqual(len(r), 2)
        self.assertEqual(r[0]["name"], "one-two")
        self.assertEqual(r[0]["test_cmd"], "$TESTS --gtest_filter=-*")
        self.assertEqual(r[1]["test_cmd"], self.tc)

    def test_game_build_only(self):
        tc2 = "$GAME --seed 42 --scenario ui/x"
        text = json.dumps({"split": True, "chunks": [{"name": "One Two", "files": ["src/a.h"], "spec": self.S}, {"name": "b", "files": ["src/a.cpp"], "spec": self.S}]})
        r = planner.parse_plan(text, self.files, tc2)
        self.assertEqual(r[0]["test_cmd"], "test -x \"$GAME\"")

    def test_no_split(self):
        self.assertIsNone(planner.parse_plan('{"split": false}', self.files, self.tc))

    def test_bad_file(self):
        text = json.dumps({"split": True, "chunks": [{"name": "One", "files": ["src/other.cpp"], "spec": self.S}]})
        self.assertIsNone(planner.parse_plan(text, self.files, self.tc))

    def test_not_json(self):
        self.assertIsNone(planner.parse_plan("no idea", self.files, self.tc))

    def test_one_chunk(self):
        text = json.dumps({"split": True, "chunks": [{"name": "One", "files": ["src/a.h"], "spec": self.S}]})
        self.assertIsNone(planner.parse_plan(text, self.files, self.tc))

    def test_eight_chunks(self):
        chunks = [{"name": f"c{i}", "files": ["src/a.cpp"], "spec": self.S} for i in range(8)]
        text = json.dumps({"split": True, "chunks": chunks})
        r = planner.parse_plan(text, self.files, self.tc)
        self.assertEqual(len(r), 8)

    def test_nine_chunks(self):
        chunks = [{"name": f"c{i}", "files": ["src/a.cpp"], "spec": self.S} for i in range(9)]
        text = json.dumps({"split": True, "chunks": chunks})
        self.assertIsNone(planner.parse_plan(text, self.files, self.tc))
class Prompt(unittest.TestCase):
    def test_prompt(self):
        assert '{"split": false}' in planner.PLAN_PROMPT
        assert "2 to 8 chunks" in planner.PLAN_PROMPT


class Run(unittest.TestCase):
    files = ["src/a.cpp", "src/a.h"]
    S = "y" * 60

    def test_split(self):
        chat_fn = lambda s: json.dumps({"split": True, "chunks": [{"name": "a", "files": ["src/a.h"], "spec": self.S}, {"name": "b", "files": ["src/a.cpp"], "spec": self.S}]})
        r = planner.plan_request("Do it.", self.files, "$GAME --scenario x", lambda s: None, chat_fn)
        self.assertTrue(r["split"])
        self.assertEqual(len(r["chunks"]), 2)
        self.assertEqual(r["chunks"][1]["test_cmd"], "$GAME --scenario x")

    def test_no_split(self):
        chat_fn = lambda s: '{"split": false}'
        r = planner.plan_request("Do it.", self.files, "$GAME --scenario x", lambda s: None, chat_fn)
        self.assertEqual(r, {"split": False, "spec": "Do it."})

    def test_prompt_sent(self):
        messages = []
        def chat_fn(m):
            messages.extend(m)
            return '{"split": false}'
        r = planner.plan_request("Do it.", self.files, "$GAME --scenario x", lambda s: None, chat_fn)
        self.assertEqual(messages[0]["content"], planner.PLAN_PROMPT)
        self.assertIn("Files: src/a.cpp, src/a.h", messages[1]["content"])

    def test_main_reads_job(self):
        d = tempfile.mkdtemp()
        path = os.path.join(d, "job.json")
        with open(path, "w") as f:
            json.dump({"spec": "Fix it now.", "files": ["src/b.cpp"], "test_cmd": "$GAME --scenario y"}, f)
        sys.modules["rglib"] = types.SimpleNamespace(code_find=lambda *a: {"matches": []})
        sent = []
        old = planner.chat
        planner.chat = lambda api, key, m: (sent.append(m), '{"split": false}')[1]
        try:
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                planner.main(["planner.py", path, d])
        finally:
            planner.chat = old
            del sys.modules["rglib"]
        assert json.loads(buf.getvalue()) == {"split": False, "spec": "Fix it now."}
        assert "Files: src/b.cpp" in sent[0][1]["content"] and "$GAME --scenario y" in sent[0][1]["content"]


if __name__ == "__main__":
    unittest.main()
