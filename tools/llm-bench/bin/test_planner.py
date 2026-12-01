import os
import sys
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


if __name__ == "__main__":
    unittest.main()
