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
        self.assertIn('tail1 ::= "windows " windows "\\n" tail2', grammar)
        self.assertNotIn('tail1 ::= "" |', grammar)
        self.assertIn('tail2 ::= ""', grammar)
        storeys = tr.build_grammar(["storeys"], OFFERED)
        self.assertIn('"1" | "2" | "3" | "4" | "5" | "6" | "not said"', storeys)

    def test_prompt(self):
        prompt = tr.build_prompt("a house", ["size", "roof"], OFFERED, {"purpose": "house"})
        self.assertIn('Fill one "field value" line per asked field from the request. '
                      '"not said" is the usual and correct answer: give a value only when the request\'s words state it. '
                      'Do not guess, infer from context, or fill a field because it seems likely.', prompt)
        for request in ("I want a house, that's all for now.",
                        "Build me something small with a flat roof.",
                        "Make it tall enough for two floors, with the windows high up.",
                        "a famr with a gable roof, please",
                        "I need a building."):
            self.assertIn("request: " + request, prompt)
        self.assertIn("purpose farm", prompt)
        self.assertIn("storeys 2", prompt)
        self.assertEqual(prompt.count("<|im_start|>user"), 6)
        turns = prompt.split("<|im_start|>assistant\n")
        self.assertEqual(len(turns), 7)
        for turn in turns[1:]:
            self.assertTrue(turn.startswith("<think>\n\n</think>\n\n"), turn[:40])
        self.assertEqual(prompt.count("<think>\n\n</think>\n\n"), 6)
        self.assertNotIn("<think>\n\n</think>\n\n\n", prompt)
        self.assertIn("<|im_start|>system", prompt)
        self.assertIn("<|im_start|>user", prompt)
        self.assertIn("<|im_start|>assistant", prompt)
        self.assertIn("request: a house", prompt)
        self.assertIn("size: small, large", prompt)
        self.assertIn("roof: gable, flat", prompt)
        self.assertIn("size: small, large, not said", prompt)
        self.assertIn("decor not said\n<|im_end|>", prompt)
        self.assertNotIn("size: small, large\n", prompt)
        self.assertIn("not said", prompt)
        self.assertTrue(prompt.endswith("<think>\n\n</think>\n\n"))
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


    def test_run_one_rescue(self):
        seen = {}

        def runner(argv):
            seen["argv"] = argv
            return (0, "noise\ntext: size small\nstoreys 1\nroof gable\nwindows low\ndecor low\n")

        row = {"id": 1, "sentence": "a house",
               "case": {"style": "plain", "offered": OFFERED,
                        "roof": "gable", "windows": "high"}}
        rec = tr.run_one(row, "model.rbm", runner, 4, 64)
        self.assertEqual(rec["parsed"], {"size": "small", "storeys": 1, "roof": "gable", "windows": "low", "decor": "low"})
        self.assertFalse(rec["failed"])
        argv = seen["argv"]
        self.assertEqual(argv[0:3], ["llmrun", "gen", "model.rbm"])
        self.assertIn("--special", argv)
        self.assertIn("--grammar-file", argv)
        self.assertIn("--threads", argv)
        self.assertIn("request: a house", argv[3])
        outcomes = tr.score_record(rec, row["case"])
        self.assertEqual(outcomes["roof"], "rescued")
        self.assertEqual(outcomes["windows"], "wrong")

    def test_run_one_missing_line_fails(self):
        row = {"id": 5, "sentence": "a house",
               "case": {"style": "plain", "offered": OFFERED, "roof": "gable"}}
        rec = tr.run_one(row, "model.rbm",
                         lambda argv: (0, "text: roof gable\n"), 4, 64)
        self.assertTrue(rec["failed"])
        self.assertEqual(rec["parsed"], {})

    def test_run_one_unfinished_fails(self):
        row = {"id": 6, "sentence": "a house",
               "case": {"style": "plain", "offered": OFFERED, "roof": "gable"}}
        rec = tr.run_one(row, "model.rbm",
                         lambda argv: (0, "text: size small\nstoreys 1\nroof gable\nwindows low\ndecor low\nfinished: 0\n"), 4, 64)
        self.assertTrue(rec["failed"])
        self.assertEqual(rec["parsed"], {})

    def test_run_one_no_ask(self):
        def runner(argv):
            raise AssertionError("runner must not be called")

        row = {"id": 2,
               "sentence": "a small house with a gable roof, low windows, high decor, two storeys",
               "case": {"style": "plain", "offered": OFFERED}}
        rec = tr.run_one(row, "model.rbm", runner, 4, 64)
        self.assertEqual(rec["asked"], [])
        self.assertFalse(rec["failed"])

    def test_run_one_failed(self):
        row = {"id": 3, "sentence": "a house",
               "case": {"style": "plain", "offered": OFFERED, "roof": "gable"}}
        for result in [(1, "boom"), (0, "no text here")]:
            rec = tr.run_one(row, "model.rbm", lambda argv, r=result: r, 4, 64)
            self.assertTrue(rec["failed"])
            self.assertEqual(rec["parsed"], {})

    def test_run_one_invalid_value_fails(self):
        row = {"id": 4, "sentence": "a house",
               "case": {"style": "plain", "offered": OFFERED, "roof": "gable"}}
        rec = tr.run_one(row, "model.rbm",
                         lambda argv: (0, "text: roof purple\n"), 4, 64)
        self.assertTrue(rec["failed"])
        self.assertEqual(rec["parsed"], {})

    def test_score_and_report(self):
        pairs = [
            ({"asked": ["roof", "windows"],
              "parsed": {"roof": "gable", "windows": "low"},
              "failed": False},
             {"roof": "gable", "windows": "high"}),
            ({"asked": ["roof", "size"],
              "parsed": {"roof": "not said", "size": "not said"},
              "failed": False},
             {}),
            ({"asked": ["roof", "windows", "size"],
              "parsed": {}, "failed": True},
             {}),
        ]
        overall = tr._tally(pairs)
        self.assertEqual(overall["rescued"], 1)
        self.assertEqual(overall["wrong"], 1)
        self.assertEqual(overall["missed"], 0)
        self.assertEqual(overall["failed"], 3)
        self.assertEqual(overall["asked"], 4)
        self.assertEqual(overall["with_truth"], 2)
        self.assertEqual(overall["without_truth"], 2)
        self.assertEqual(overall["not_said_correct"], 2)
        self.assertEqual(overall["fields"]["roof"]["failed"], 1)
        self.assertEqual(overall["fields"]["windows"]["failed"], 1)
        self.assertEqual(overall["fields"]["size"]["failed"], 1)

    def test_render_report_denominators(self):
        report = {
            "overall": {"rescued": 1, "wrong": 1, "missed": 1, "failed": 1,
                        "asked": 9, "with_truth": 2, "without_truth": 7,
                        "not_said_correct": 2, "fields": {}},
            "by_field": {"fields": {"roof": {"rescued": 1, "wrong": 1, "missed": 0,
                                             "failed": 0, "asked": 2,
                                             "with_truth": 1, "without_truth": 1,
                                             "not_said_correct": 1}}},
            "by_style": {"plain": {"rescued": 1, "wrong": 1, "missed": 1, "failed": 0,
                                   "asked": 9, "with_truth": 2, "without_truth": 7,
                                   "not_said_correct": 2, "fields": {}}},
            "seconds": {"mean": 0.1, "p95": 0.2, "n": 3},
        }
        rendered = tr.render_report(report)
        lines = rendered.splitlines()
        self.assertIn("with_truth", lines[0])
        self.assertIn("without_truth", lines[0])
        self.assertTrue(any(line.startswith("roof:") and "with_truth" in line
                            and "without_truth" in line for line in lines))
        self.assertTrue(any(line.startswith("plain:") and "with_truth" in line
                            and "without_truth" in line for line in lines))
        self.assertIn("rescued/with_truth 1/2", lines[0])
        self.assertIn("wrong/asked", lines[0])
        self.assertIn("not_said_correct", lines[0])


    def test_main_usage(self):
        self.assertEqual(tr.main(["only-one"]), 2)
        self.assertEqual(tr.main(["a", "b", "c", "--bogus"]), 2)

    def test_main_ok_and_failed(self):
        row = {"id": 1, "sentence": "a house",
               "case": {"style": "plain", "offered": OFFERED, "roof": "gable"}}
        with tempfile.TemporaryDirectory() as tmp:
            kept = os.path.join(tmp, "kept.jsonl")
            out = os.path.join(tmp, "out.jsonl")
            with open(kept, "w") as handle:
                handle.write(json.dumps(row) + "\n")
            self.assertEqual(
                tr.main([kept, "model.rbm", out],
                        runner=lambda argv: (0, "text: size small\nstoreys 1\nroof gable\nwindows low\ndecor low\n")), 0)
            self.assertTrue(os.path.exists(out))
            with open(out) as handle:
                lines = handle.readlines()
            self.assertEqual(len(lines), 1)
            self.assertIn('"raw"', lines[0])
            self.assertIn('"outcomes"', lines[0])
            self.assertEqual(
                tr.main([kept, "model.rbm", out],
                        runner=lambda argv: (1, "boom")), 1)


if __name__ == "__main__":
    unittest.main()
