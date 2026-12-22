#!/usr/bin/env python3
"""python3 tools/ai/test_trader_gates.py -- placeholder tokens only, no dataset text."""
import os, sys, unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import trader_gates as tg  # noqa: E402


def ex(say, line, intent="buy"):
    return {"d": f"them: «{line}»", "history": [], "parsed": {"say": [say], "act": "a", "mood": "m"},
            "meta": {"intent": intent, "adversarial": None}}


def rows(train, val, gate=("qqqq",)):
    return {r[0]: r[3] for r in tg.training_gates(train, val, list(gate))[0]}


class Gates(unittest.TestCase):
    def test_cross_split_exact_and_near(self):
        base = "alpha bravo charlie delta echo foxtrot golf hotel"
        r = rows([ex(base, "one two")], [ex(base + "x", "one two")])
        self.assertFalse(r["a) val/train reply speech: near"])
        self.assertTrue(r["a) val/train reply speech: exact"])
        self.assertFalse(r["a) val/train player line: exact"])

    def test_gate_set_hit_in_history(self):
        e = ex("alpha", "one")
        e["history"] = [{"d": "them: «zulu yankee»"}]
        r = rows([e], [ex("bravo", "two")], ["zulu yankee"])
        self.assertFalse(r["a) train/gate sets player line (turn or history): exact"])

    def test_non_latin_lines_are_compared(self):
        self.assertTrue(tg.norm("ЖЖЖ 1") == "жжж" and tg.norm("!!") == "!!")

    def test_coverage_under_half(self):
        r = rows([ex("alpha", "one")], [ex("bravo", "two")])
        self.assertTrue(r["c) kept buy"])
        self.assertFalse(r["c) kept sell"])

    def test_near_index_matches_brute_force(self):
        lines = ["abcdefghij" * 2, "abcdefghij" * 2 + "k", "mnopqrstuv", "mnopqrstuw", "zzzz"]
        for i, s in enumerate(lines):
            idx = tg.Index(lines)
            for t in lines[:i]:
                idx.add(t)
            brute = any(len(tg.grams(s) & tg.grams(t)) / len(tg.grams(s) | tg.grams(t)) >= tg.NEAR for t in lines[:i])
            self.assertEqual(idx.near(s), brute)

    def test_generator_rows_are_warnings(self):
        w = tg.generator_warnings({"reject_by_rule": {"V13": 10.4}, "exact_dup_before_dedupe": 3.9})
        self.assertEqual([x[3] for x in w], [False, False])


if __name__ == "__main__":
    unittest.main()
