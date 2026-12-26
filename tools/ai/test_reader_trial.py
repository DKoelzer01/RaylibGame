import unittest

from reader_trial import parse_reader_text, extract_text, score_row, summarize


class ReaderTrial(unittest.TestCase):
    def test_parse_reader_text(self):
        self.assertEqual(parse_reader_text(""), {
            "intent": "other", "good": "unclear", "count": "unclear",
            "price": "unclear", "price_kind": "unclear",
        })
        parsed = parse_reader_text(
            "intent: buy\ngood: egg\ncount: 3\nprice: 12\nprice_kind: each\n"
        )
        self.assertEqual(parsed, {
            "intent": "buy", "good": "egg", "count": 3, "price": 12, "price_kind": "each",
        })
        parsed = parse_reader_text("count: many\nprice: ?\n")
        self.assertEqual(parsed["count"], "unclear")
        self.assertEqual(parsed["price"], "unclear")

    def test_extract_text(self):
        output = "header\ntext: intent: buy\ngood: egg\nfinished: ok\ntrailing\n"
        self.assertEqual(extract_text(output), "intent: buy\ngood: egg")
        self.assertEqual(extract_text("no output here\n"), "")
        self.assertEqual(extract_text(""), "")

    def test_direction_both_sides(self):
        # side "sell": customer gets goods -> buy; side "buy": customer gives goods -> sell.
        row = {"player": "x", "ctx": {"action": "counter", "side": "sell", "good": "egg", "count": 2, "price": 10, "sells": ["egg"], "buys": []}}
        parsed = {"intent": "buy", "good": "egg", "count": 2, "price": 10, "price_kind": "each"}
        self.assertFalse(score_row(row, parsed)["wrong_direction"])
        self.assertTrue(score_row(row, dict(parsed, intent="sell"))["wrong_direction"])
        row = {"player": "x", "ctx": {"action": "counter", "side": "buy", "good": "egg", "count": 2, "price": 10, "sells": [], "buys": ["egg"]}}
        parsed = {"intent": "sell", "good": "egg", "count": 2, "price": 10, "price_kind": "each"}
        self.assertFalse(score_row(row, parsed)["wrong_direction"])
        self.assertTrue(score_row(row, dict(parsed, intent="buy"))["wrong_direction"])

    def test_score_accept_and_small_talk(self):
        row = {"player": "x", "ctx": {"action": "accept", "good": "egg", "count": 1, "price": 5, "sells": ["egg"], "buys": []}}
        parsed = {"intent": "accept", "good": "egg", "count": 1, "price": 5, "price_kind": "each"}
        self.assertTrue(score_row(row, parsed)["correct"])
        self.assertTrue(score_row(row, dict(parsed, price=6))["wrong_price"])
        self.assertTrue(score_row(row, dict(parsed, price="unclear"))["wrong_price"])

        row = {"player": "hello", "ctx": {"action": "talk", "sells": ["egg"], "buys": []}}
        parsed = {"intent": "buy", "good": "unclear", "count": "unclear", "price": "unclear", "price_kind": "unclear"}
        scored = score_row(row, parsed)
        self.assertEqual(scored["kind"], "small_talk")
        self.assertTrue(scored["smalltalk_as_trade"])
        row = {"player": "hello", "ctx": {}}
        self.assertEqual(score_row(row, parsed)["kind"], "small_talk")

    def test_summarize_timing(self):
        records = [
            {"kind": "counter", "correct": True, "wrong_good": False, "wrong_direction": False,
             "wrong_count": False, "wrong_price": False, "unclear": False,
             "smalltalk_as_trade": False, "seconds": s}
            for s in (1, 2, 3, 4)
        ]
        overall = summarize(records)["overall"]
        self.assertEqual(overall["n"], 4)
        self.assertEqual(overall["mean_s"], 2.5)
        self.assertEqual(overall["p95_s"], 4)


if __name__ == "__main__":
    unittest.main()
