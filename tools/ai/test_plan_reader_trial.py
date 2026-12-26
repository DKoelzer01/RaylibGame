import json
import os
import sys
import subprocess
import tempfile
import time
import re
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import plan_rule as pr
import plan_reader_trial as tr

OFFERED = {"purposes": ["house", "farm"], "sizes": ["small", "large"], "roofs": ["gable", "flat"], "windows": ["low", "high"], "decor": ["low", "high"]}


class TestPlanReaderTrial(unittest.TestCase):
    def test_missing_fields(self):
        self.assertEqual(tr.missing_fields({"purpose": "house"}, OFFERED), ["size", "storeys", "roof", "windows", "decor"])
        offered = {k: v for k, v in OFFERED.items() if k != "decor"}
        self.assertNotIn("decor", tr.missing_fields({}, offered))
        self.assertNotIn("budget", tr.missing_fields({}, OFFERED))
        self.assertNotIn("wear", tr.missing_fields({}, OFFERED))

    def test_grammar(self):
        grammar = tr.build_grammar(["roof", "windows"], OFFERED)
        self.assertIn('root ::= "roof " roof "\\n" tail1', grammar)
        self.assertIn('roof ::= "gable" | "flat" | "not said"', grammar)
        self.assertIn('tail1 ::= "" | "windows " windows "\\n" tail2', grammar)
        self.assertIn('tail2 ::= ""', grammar)
        storeys = tr.build_grammar(["storeys"], OFFERED)
        self.assertIn('"1" | "2" | "3" | "4" | "5" | "6" | "not said"', storeys)

    def test_prompt(self):
        prompt = tr.build_prompt("a house", ["size", "roof"], OFFERED, {"purpose": "house"})
        self.assertIn("request: a house", prompt)
        self.assertIn("size: small, large", prompt)
        self.assertIn("roof: gable, flat", prompt)
        self.assertIn("not said", prompt)
        self.assertNotIn("budget", prompt)
        self.assertNotIn("wear", prompt)

    def test_parse_answer(self):
        self.assertEqual(
            tr.parse_answer('size large\nroof not said\nstoreys 3\nbogus x\nroof purple\n', ["size", "roof", "storeys"], OFFERED),
            {"size": "large", "roof": "not said", "storeys": 3})
        self.assertEqual(tr.parse_answer('roof gable<|im_end|>\nroof flat\n', ["roof"], OFFERED), {"roof": "gable"})
        self.assertEqual(tr.parse_answer('roof flat\nroof gable\n', ["roof"], OFFERED), {"roof": "flat"})
        self.assertEqual(tr.parse_answer('size large\n<|endoftext|>size small\n', ["size"], OFFERED), {"size": "large"})

    def test_invalid_fields(self):
        self.assertEqual(tr.invalid_fields('roof purple\nwindows low\n', ["roof", "windows"], OFFERED), ["roof"])
        self.assertEqual(tr.invalid_fields('roof gable\nroof purple\n', ["roof"], OFFERED), [])
        self.assertEqual(tr.invalid_fields('storeys 9\n', ["storeys"], OFFERED), ["storeys"])


if __name__ == "__main__":
    unittest.main()
