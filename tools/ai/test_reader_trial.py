import json
import os
import tempfile
import unittest
from unittest import mock

import reader_trial
from reader_trial import build_grammar, build_prompt, main, parse_reader_text, extract_text, score_row, summarize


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

    def test_parse_cut_and_first_wins(self):
        parsed = parse_reader_text("intent: buy\ngood: egg\n<|im_end|>\nintent: sell\ngood: wool\ncount: 9\n")
        self.assertEqual(parsed["intent"], "buy")
        self.assertEqual(parsed["good"], "egg")
        self.assertEqual(parsed["count"], "unclear")
        parsed = parse_reader_text("intent: sell\n<|endoftext|>\nintent: buy\n")
        self.assertEqual(parsed["intent"], "sell")
        parsed = parse_reader_text("intent: buy\nintent: sell\ncount: 3\ncount: 4\n")
        self.assertEqual(parsed["intent"], "buy")
        self.assertEqual(parsed["count"], 3)

    def test_count_unscored_without_number_in_line(self):
        ctx = {"action": "offer", "side": "sell", "good": "egg", "count": 3, "sells": ["egg"], "buys": []}
        parsed = {"intent": "buy", "good": "egg", "count": 99, "price": "unclear", "price_kind": "unclear"}
        for player in ("I want eggs please", "a egg please", "an egg please"):
            scored = score_row({"player": player, "ctx": ctx}, parsed)
            self.assertTrue(scored["wrong_count"], player)
            self.assertFalse(scored["correct"], player)
            self.assertFalse(score_row({"player": player, "ctx": ctx}, dict(parsed, count=3))["wrong_count"], player)
            self.assertFalse(score_row({"player": player, "ctx": ctx}, dict(parsed, count="unclear"))["wrong_count"], player)
        for player in ("2 eggs please", "three eggs please"):
            scored = score_row({"player": player, "ctx": ctx}, parsed)
            self.assertTrue(scored["wrong_count"], player)
            self.assertFalse(scored["correct"], player)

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

    def test_refuse_and_accept_direction(self):
        base = {"intent": "buy", "good": "egg", "count": "unclear", "price": "unclear", "price_kind": "unclear"}
        row = {"player": "x", "ctx": {"action": "refuse", "side": "sell", "good": "egg", "price": 10, "sells": [], "buys": ["egg"]}}
        self.assertFalse(score_row(row, base)["wrong_direction"])
        self.assertTrue(score_row(row, dict(base, intent="refuse"))["wrong_direction"])
        row = {"player": "x", "ctx": {"action": "refuse", "side": "buy", "good": "egg", "price": 10, "sells": ["egg"], "buys": []}}
        self.assertFalse(score_row(row, dict(base, intent="sell"))["wrong_direction"])
        self.assertTrue(score_row(row, dict(base, intent="buy"))["wrong_direction"])
        row = {"player": "x", "ctx": {"action": "accept", "side": "sell", "good": "egg", "count": 1, "price": 5, "sells": ["egg"], "buys": []}}
        parsed = {"intent": "buy", "good": "egg", "count": 1, "price": 5, "price_kind": "each"}
        self.assertTrue(score_row(row, parsed)["correct"])
        self.assertTrue(score_row(row, dict(parsed, intent="accept"))["correct"])
        self.assertTrue(score_row(row, dict(parsed, intent="sell"))["wrong_direction"])
        row = {"player": "x", "ctx": {"action": "accept", "side": "buy", "good": "egg", "count": 1, "price": 5, "sells": [], "buys": ["egg"]}}
        self.assertTrue(score_row(row, dict(parsed, intent="sell"))["correct"])
        self.assertTrue(score_row(row, dict(parsed, intent="buy"))["wrong_direction"])

    def test_small_talk_only_other_is_correct(self):
        row = {"player": "hello there", "ctx": {"action": "talk", "sells": ["egg"], "buys": []}}
        parsed = {"intent": "other", "good": "egg", "count": 99, "price": 99, "price_kind": "each"}
        self.assertTrue(score_row(row, parsed)["correct"])
        for intent in ("buy", "sell", "accept", "refuse"):
            scored = score_row(row, dict(parsed, intent=intent))
            self.assertFalse(scored["correct"], intent)
            self.assertTrue(scored["smalltalk_as_trade"], intent)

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

    def test_only_ids_and_output_jsonl(self):
        rows = [
            {"id": "a", "player": "buy eggs", "ctx": {"action": "offer", "side": "sell", "good": "egg", "count": 3, "sells": ["egg"], "buys": []}},
            {"id": "b", "player": "sell eggs", "ctx": {"action": "offer", "side": "buy", "good": "egg", "count": 3, "sells": [], "buys": ["egg"]}},
        ]
        with tempfile.TemporaryDirectory() as tmp:
            input_path = os.path.join(tmp, "input.jsonl")
            with open(input_path, "w") as handle:
                for row in rows:
                    handle.write(json.dumps(row) + "\n")
            only_path = os.path.join(tmp, "only.txt")
            with open(only_path, "w") as handle:
                handle.write("b\n\n")
            out_path = os.path.join(tmp, "out.jsonl")
            report_path = os.path.join(tmp, "report.json")

            class FakeResult:
                returncode = 0
                stdout = "text: intent: sell\ngood: egg\ncount: 3\nprice: 12\nprice_kind: each\nfinished: ok\n"

            with mock.patch.object(reader_trial, "run_command", return_value=FakeResult()) as fake:
                rc = main(["--input", input_path, "--model", "model", "--out", out_path,
                           "--report", report_path, "--only-ids", only_path])
            self.assertEqual(rc, 0)
            self.assertEqual(fake.call_count, 1)
            argv = fake.call_args[0][0]
            self.assertIn("--special", argv)
            self.assertNotIn("--grammar", argv)
            with open(out_path) as handle:
                outputs = [json.loads(line) for line in handle if line.strip()]
            self.assertEqual(len(outputs), 1)
            self.assertEqual(outputs[0]["id"], "b")
            self.assertIsInstance(outputs[0]["parsed"], dict)
            self.assertIn("correct", outputs[0])
            with open(report_path) as handle:
                report = json.load(handle)
            self.assertIn("offer", report)
            self.assertEqual(report["failed"], 0)
            self.assertEqual(report["failed_ids"], [])

    def test_failed_line_is_counted_and_not_scored(self):
        rows = [
            {"id": "a", "player": "x", "ctx": {"action": "talk", "sells": ["egg"], "buys": []}},
            {"id": "b", "player": "y", "ctx": {"action": "talk", "sells": ["egg"], "buys": []}},
            {"id": "c", "player": "hello", "ctx": {"action": "talk", "sells": ["egg"], "buys": []}},
        ]
        with tempfile.TemporaryDirectory() as tmp:
            input_path = os.path.join(tmp, "input.jsonl")
            with open(input_path, "w") as handle:
                for row in rows:
                    handle.write(json.dumps(row) + "\n")
            out_path = os.path.join(tmp, "out.jsonl")
            report_path = os.path.join(tmp, "report.json")

            class FakeResult:
                def __init__(self, returncode, stdout):
                    self.returncode = returncode
                    self.stdout = stdout

            def fake_run(argv):
                if not hasattr(fake_run, "calls"):
                    fake_run.calls = 0
                fake_run.calls += 1
                if fake_run.calls == 1:
                    return FakeResult(1, "")
                if fake_run.calls == 2:
                    return FakeResult(0, "no text here\n")
                return FakeResult(0, "text: intent: other\ngood: unclear\ncount: unclear\nprice: unclear\nprice_kind: unclear\nfinished: ok\n")

            with mock.patch.object(reader_trial, "run_command", side_effect=fake_run):
                rc = main(["--input", input_path, "--model", "model", "--out", out_path,
                           "--report", report_path])
            self.assertEqual(rc, 1)
            with open(out_path) as handle:
                outputs = [json.loads(line) for line in handle if line.strip()]
            self.assertEqual(len(outputs), 3)
            failed = [o for o in outputs if o.get("failed")]
            self.assertEqual(len(failed), 2)
            for row in failed:
                self.assertIsNone(row["parsed"])
            scored = [o for o in outputs if not o.get("failed")]
            self.assertEqual(len(scored), 1)
            self.assertEqual(scored[0]["id"], "c")
            with open(report_path) as handle:
                report = json.load(handle)
            self.assertEqual(report["failed"], 2)
            self.assertEqual(report["failed_ids"], ["a", "b"])


    def test_grammar_file_and_failed_lines(self):
        rows = [
            {"id": "a", "player": "hello", "ctx": {"action": "talk", "sells": ["egg"], "buys": []}},
            {"id": "b", "player": "hello", "ctx": {"action": "talk", "sells": ["egg"], "buys": []}},
            {"id": "c", "player": "hello", "ctx": {"action": "talk", "sells": ["egg"], "buys": []}},
        ]
        with tempfile.TemporaryDirectory() as tmp:
            input_path = os.path.join(tmp, "input.jsonl")
            with open(input_path, "w") as handle:
                for row in rows:
                    handle.write(json.dumps(row) + "\n")
            out_path = os.path.join(tmp, "out.jsonl")
            report_path = os.path.join(tmp, "report.json")

            class FakeResult:
                def __init__(self, returncode, stdout):
                    self.returncode = returncode
                    self.stdout = stdout

            captured = []

            def fake_run(argv):
                self.assertIn("--grammar-file", argv)
                with open(argv[argv.index("--grammar-file") + 1]) as handle:
                    captured.append(handle.read())
                if len(captured) == 1:
                    return FakeResult(0, "text: intent: other\ngood: egg\ncount: 1\nprice: 1\nprice_kind: each\nfinished: 0\n")
                if len(captured) == 2:
                    return FakeResult(0, "text: intent: other\ngood: egg\ncount: 1\nprice: 1\nfinished: ok\n")
                return FakeResult(0, "text: intent: other\ngood: egg\ncount: 1\nprice: 1\nprice_kind: each\nfinished: ok\n")

            with mock.patch.object(reader_trial, "run_command", side_effect=fake_run):
                rc = main(["--input", input_path, "--model", "model", "--out", out_path,
                           "--report", report_path])
            self.assertEqual(rc, 1)
            self.assertEqual(len(captured), 3)
            for grammar in captured:
                self.assertIn("count ::= [0-9]{1,5}", grammar)
            with open(out_path) as handle:
                outputs = [json.loads(line) for line in handle if line.strip()]
            failed = [o for o in outputs if o.get("failed")]
            self.assertEqual(len(failed), 2)
            for record in failed:
                self.assertIsNone(record["parsed"])
            scored = [o for o in outputs if not o.get("failed")]
            self.assertEqual(len(scored), 1)
            self.assertEqual(scored[0]["id"], "c")
            with open(report_path) as handle:
                report = json.load(handle)
            self.assertEqual(report["failed"], 2)

    def test_counter_truth_price_and_kind(self):
        row = {"id": "r1", "player": "2 eggs for 7", "ctx": {"action": "counter", "side": "sell", "good": "egg", "count": 2, "price": 10, "sells": ["egg"], "buys": []}}
        p = {"intent": "buy", "good": "egg", "count": 2, "price": 10, "price_kind": "each"}
        s = lambda parsed, **k: score_row(row, parsed, **k)
        truth = {"r1": {"id": "r1", "price": 7, "price_kind": "each"}}
        self.assertEqual((s(p)["price_unscored"], s(p)["wrong_price"], s(p)["correct"]), (True, False, False))
        self.assertTrue(s(p, truth=truth)["wrong_price"])
        self.assertTrue(s(dict(p, price=7, price_kind="total"), truth=truth)["wrong_price_kind"])
        self.assertTrue(s(dict(p, price=7), truth=truth)["correct"])
        o = summarize([dict(s(p), seconds=1.0)])["overall"]
        self.assertEqual((o["price_unscored"], o["wrong_price_kind"]), (1, 0))

    def test_accept_truth_price_kind(self):
        row = {"id": "a1", "player": "1 egg for 5 each", "ctx": {"action": "accept", "side": "sell", "good": "egg", "count": 1, "price": 5, "sells": ["egg"], "buys": []}}
        p = {"intent": "accept", "good": "egg", "count": 1, "price": 5, "price_kind": "each"}
        truth = {"a1": {"id": "a1", "price": 5, "price_kind": "each"}}
        self.assertTrue(score_row(row, p, truth=truth)["correct"])
        self.assertTrue(score_row(row, dict(p, price_kind="total"), truth=truth)["wrong_price_kind"])

    def test_main_with_truth(self):
        row = {"id": "r1", "player": "2 eggs for 7", "ctx": {"action": "counter", "side": "sell", "good": "egg", "count": 2, "price": 10, "sells": ["egg"], "buys": []}}
        fake = type("R", (), {"returncode": 0, "stdout": "text: intent: buy\ngood: egg\ncount: 2\nprice: 7\nprice_kind: each\n"})()
        with tempfile.TemporaryDirectory() as tmp:
            p = lambda n: os.path.join(tmp, n)
            open(p("in.jsonl"), "w").write(json.dumps(row) + "\n")
            open(p("truth.jsonl"), "w").write(json.dumps({"id": "r1", "price": 7, "price_kind": "each"}) + "\n")
            with mock.patch.object(reader_trial, "run_command", return_value=fake):
                main(["--input", p("in.jsonl"), "--model", "m", "--out", p("out.jsonl"), "--truth", p("truth.jsonl")])
            self.assertTrue(json.loads(open(p("out.jsonl")).readline())["correct"])


    def test_invented_count_no_number_in_line(self):
        row = {"player": "how much for eggs?", "ctx": {"action": "offer", "side": "sell", "good": "egg", "count": 1, "sells": ["egg"], "buys": []}}
        p = {"intent": "buy", "good": "egg", "count": 99999, "price": "unclear", "price_kind": "unclear"}
        self.assertTrue(score_row(row, p)["wrong_count"])
        self.assertFalse(score_row(row, p)["correct"])
        self.assertFalse(score_row(row, dict(p, count="unclear"))["wrong_count"])

    def test_count_zero_not_scored(self):
        row = {"player": "do you want eggs? I have 15", "ctx": {"action": "refuse", "side": "sell", "good": "egg", "count": 0, "sells": ["egg"], "buys": []}}
        p = {"intent": "buy", "good": "egg", "count": 99, "price": "unclear", "price_kind": "unclear"}
        self.assertFalse(score_row(row, p)["wrong_count"])
        self.assertTrue(score_row(row, p)["correct"])

    def test_offer_price_truth(self):
        row = {"id": "o1", "player": "eggs please", "ctx": {"action": "offer", "side": "sell", "good": "egg", "count": 1, "sells": ["egg"], "buys": []}}
        p = {"intent": "buy", "good": "egg", "count": 1, "price": 10, "price_kind": "each"}
        truth = {"o1": {"id": "o1", "price": 7, "price_kind": "each"}}
        self.assertTrue(score_row(row, p, truth=truth)["wrong_price"])
        self.assertTrue(score_row(row, dict(p, price=7), truth=truth)["correct"])
        self.assertTrue(score_row(row, dict(p, price="unclear"), truth=truth)["wrong_price"])
        scored = score_row(row, p)
        self.assertEqual((scored["price_unscored"], scored["wrong_price"], scored["correct"]), (True, False, False))

    def test_build_grammar(self):
        row = {"player": "x", "ctx": {"sells": ["egg"], "buys": ["wool"]}}
        grammar = build_grammar(row)
        self.assertIn('good ::= "egg" | "wool" | "unclear"', grammar)
        self.assertIn('intent ::= "buy" | "sell" | "accept" | "refuse" | "other"', grammar)
        self.assertIn('price_kind ::= "each" | "total" | "unclear"', grammar)
        self.assertIn('count ::= [0-9]{1,5} | "unclear"', grammar)
        root = next(line for line in grammar.splitlines() if line.startswith("root ::="))
        self.assertLess(root.index("intent"), root.index("good"))
        self.assertLess(root.index("good"), root.index("count"))
        self.assertLess(root.index("count"), root.index("price"))
        self.assertLess(root.index("price"), root.index("price_kind"))

    def test_build_prompt_examples(self):
        prompt = build_prompt({"player": "x", "ctx": {"sells": ["egg", "feather"], "buys": []}})
        self.assertTrue(prompt.endswith("<|im_start|>assistant\n<think>\n\n</think>\n\n"))
        self.assertEqual(prompt.count("<|im_start|>user"), 8)
        parts = prompt.split("<|im_start|>assistant\n<think>\n\n</think>\n\n")
        replies = [part.split("<|im_end|>")[0] for part in parts[1:8]]
        for reply in replies:
            self.assertTrue(reply.endswith("\n"), repr(reply))
        parsed = [parse_reader_text(r) for r in replies]
        self.assertEqual(parsed, [
            {"intent": "buy", "good": "egg", "count": 12, "price": 6, "price_kind": "each"},
            {"intent": "sell", "good": "feather", "count": 32, "price": 4, "price_kind": "each"},
            {"intent": "accept", "good": "egg", "count": 4, "price": 10, "price_kind": "total"},
            {"intent": "buy", "good": "egg", "count": 3, "price": 8, "price_kind": "each"},
            {"intent": "other", "good": "unclear", "count": "unclear", "price": "unclear", "price_kind": "unclear"},
            {"intent": "buy", "good": "egg", "count": "unclear", "price": "unclear", "price_kind": "unclear"},
            {"intent": "other", "good": "unclear", "count": "unclear", "price": "unclear", "price_kind": "unclear"},
        ])
        self.assertNotIn("refuse", [p["intent"] for p in parsed])
        self.assertIn("thirty-two is 32", prompt)
        self.assertIn("singular form", prompt)

    def test_build_prompt_think_off(self):
        row = {"player": "x", "ctx": {"sells": ["egg"], "buys": []}}
        self.assertTrue(build_prompt(row).endswith("<|im_start|>assistant\n<think>\n\n</think>\n\n"))


if __name__ == "__main__":
    unittest.main()
