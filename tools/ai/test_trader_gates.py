#!/usr/bin/env python3
"""python3 tools/ai/test_trader_gates.py -- placeholder tokens only, no dataset text."""
import json, os, sys, tempfile, unittest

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
        self.assertFalse(r["a) val/train reply speech (turn or history): near"])
        self.assertTrue(r["a) val/train reply speech (turn or history): exact"])
        self.assertFalse(r["a) val/train player line (turn or history): exact"])

    def test_cross_split_history(self):
        said, line = "alpha bravo charlie delta echo foxtrot golf", "india juliett kilo lima mike november oscar"

        def with_history(e, d, reply):
            e["history"] = [{"d": f"them: «{d}»", "reply": f"chat calm\n{reply}\n-\n"}]
            return e

        def check(train, val, name, exact, near):
            r = rows([train], [val])
            self.assertEqual((r[f"a) val/train {name} (turn or history): exact"],
                              r[f"a) val/train {name} (turn or history): near"]), (exact, near), name)

        other = ex("quebec", "romeo")
        for suffix, exact, near in (("", False, True), ("x", True, False)):
            old = with_history(ex("sierra", "tango"), line + suffix, said + suffix)
            for train, val in ((ex(said, line), old), (old, ex(said, line)),
                               (with_history(dict(other), line, said), old)):
                check(train, val, "player line", exact, near)
                check(train, val, "reply speech", exact, near)

    def test_gate_set_history_is_read(self):
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "g.jsonl")
            with open(p, "w") as f:
                f.write(json.dumps({"player": "uniform", "history": [
                    {"turn": "them: «victor whiskey»", "reply": "chat calm\nxray|yankee\n-\n"}]}) + "\n")
            players, said = tg.gate_set(p)
        self.assertEqual((players, said), (["uniform", "victor whiskey"], ["xray yankee"]))
        r = {x[0]: x[3] for x in tg.training_gates([ex("xray yankee", "one")], [ex("bravo", "two")], players, said)[0]}
        self.assertFalse(r["a) train/gate sets reply speech (turn or history): exact"])

    def test_each_gate_file_must_have_lines(self):
        with tempfile.TemporaryDirectory() as d:
            for split in ("train", "val"):
                with open(os.path.join(d, split + ".jsonl"), "w") as f:
                    f.write(json.dumps(ex(split, split)) + "\n")
            good = os.path.join(d, "good.jsonl")
            with open(good, "w") as f:
                f.write(json.dumps({"player": "uniform"}) + "\n")
            for i, text in enumerate(("", '{"text": "uniform"}\n', '{"player": ""}\n')):
                bad = os.path.join(d, f"bad{i}.jsonl")
                with open(bad, "w") as f:
                    f.write(text)
                with self.assertRaises(SystemExit) as c:
                    tg.main([d, "--gate-set", good, "--gate-set", bad])
                self.assertIn(bad, str(c.exception.code))

    def test_gate_set_hit_in_history(self):
        e = ex("alpha", "one")
        e["history"] = [{"d": "them: «zulu yankee»", "reply": "chat calm\nxray\n-\n"}]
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
