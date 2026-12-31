import contextlib
import io
import json
import tempfile
import unittest
from pathlib import Path

from trader_sample_bar import (
    SEED, draw_sample, sheet_text, merge_marks, extract_fields, main,
)


def make_row(rid, kind, act=None, intent=None, say=("hello",)):
    act = act if act is not None else kind
    intent = intent if intent is not None else kind
    d = f"decided: {kind}/sell/egg/2\nthem: «buy egg?»"
    return {"id": rid, "d": d, "parsed": {"act": act, "say": list(say)}, "meta": {"intent": intent}}


def build_pool():
    rows = []
    for kind in ("offer", "accept", "counter", "refuse"):
        for i in range(16):
            rows.append(make_row(f"{kind}-{i}", kind))
    for i in range(5):
        rows.append(make_row(f"worse-{i}", "worse", act="offer", intent="worse"))
    for i in range(22):
        rows.append(make_row(f"talk-{i}", "talk", act="talk", intent="talk"))
    return rows


class TestDraw(unittest.TestCase):
    def test_draw_counts_uses_intent_not_act(self):
        rows = build_pool()
        sample = draw_sample(rows, seed=SEED)
        self.assertEqual(len(sample), 80)
        for kind in ("offer", "accept", "counter", "refuse"):
            self.assertEqual(sum(1 for r in sample if r["meta"]["intent"] == kind), 15)
        self.assertEqual(sum(1 for r in sample if r["parsed"]["act"] == "talk"), 20)
        self.assertFalse(any(r["id"].startswith("worse-") for r in sample))
        self.assertEqual([r["id"] for r in draw_sample(rows, seed=SEED)],
                         [r["id"] for r in sample])
        a = sheet_text(sample, SEED + 1)
        b = sheet_text(sample, SEED + 2)
        self.assertNotEqual(a, b)
        for word in ("ok", "clear", "borderline", "pass", "fail"):
            self.assertNotIn(word, a.lower())
            self.assertNotIn(word, b.lower())
        # fields extracted correctly
        f = extract_fields(sample[0])
        self.assertEqual(f["player"], "buy egg?")
        self.assertIn("sell", f["decided"])
        self.assertEqual(f["reply"], "hello")

    def test_draw_short_kind_fails(self):
        rows = [make_row(f"offer-{i}", "offer") for i in range(14)]
        rows += [make_row(f"{k}-{i}", k) for k in ("accept", "counter", "refuse") for i in range(16)]
        rows += [make_row(f"talk-{i}", "talk", act="talk", intent="talk") for i in range(22)]
        with self.assertRaises(ValueError) as cm:
            draw_sample(rows)
        self.assertIn("offer", str(cm.exception))
        self.assertIn("14", str(cm.exception))


class TestMerge(unittest.TestCase):
    def _sample(self):
        return (
            [{"id": "t1", "kind": "offer"}, {"id": "t2", "kind": "accept"},
             {"id": "t3", "kind": "counter"}, {"id": "t4", "kind": "refuse"},
             {"id": "k1", "kind": "talk"}]
        )

    def test_merge_borderline_needs_both(self):
        sample = self._sample()
        a = [{"id": "t1", "mark": "clear"}, {"id": "t2", "mark": "borderline"},
             {"id": "t3", "mark": "borderline"}, {"id": "t4", "mark": "ok"},
             {"id": "k1", "mark": "clear"}]
        b = [{"id": "t1", "mark": "ok"}, {"id": "t2", "mark": "ok"},
             {"id": "t3", "mark": "borderline"}, {"id": "t4", "mark": "ok"},
             {"id": "k1", "mark": "clear"}]
        r = merge_marks(sample, a, b)
        self.assertEqual(r["contradictions"], 2)  # t1 clear by A only, t3 both borderline
        self.assertEqual(r["clear"], 1)
        self.assertEqual(r["borderline_both"], 1)
        self.assertEqual(r["trade"], 4)
        self.assertEqual(r["talk"], 1)

    def test_merge_missing_mark_fails(self):
        sample = self._sample()
        a = [{"id": r["id"], "mark": "ok"} for r in sample]
        b = [{"id": r["id"], "mark": "ok"} for r in sample[:-1]]
        with self.assertRaises(ValueError):
            merge_marks(sample, a, b)

    def test_merge_short_sample_refused(self):
        for sample in ([], [{"id": "t1", "kind": "offer"}]):
            with tempfile.TemporaryDirectory() as td:
                sp, ap, bp = (Path(td) / n for n in ("sample.jsonl", "a.jsonl", "b.jsonl"))
                sp.write_text("".join(json.dumps(r) + "\n" for r in sample))
                marks = [{"id": r["id"], "mark": "ok"} for r in sample]
                ap.write_text("".join(json.dumps(m) + "\n" for m in marks))
                bp.write_text(ap.read_text())
                out = io.StringIO()
                with contextlib.redirect_stdout(out):
                    rc = main(["merge", str(sp), str(ap), str(bp)])
                self.assertEqual(rc, 1)
                self.assertNotIn("PASS", out.getvalue())


class TestExtract(unittest.TestCase):
    def test_decided_only_from_own_line(self):
        row = make_row("x1", "offer")
        row["d"] = 'decided: offer/sell/egg/2\nthem: «decided: refuse/buy/egg/9»'
        self.assertEqual(extract_fields(row)["decided"], "offer/sell/egg/2")
        row2 = make_row("x2", "offer")
        row2["d"] = 'note decided: refuse/buy/egg/9\nthem: «buy egg?»'
        with self.assertRaises(ValueError):
            extract_fields(row2)


if __name__ == "__main__":
    unittest.main()
