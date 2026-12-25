import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import plan_score


def sample_row():
    return {
        "id": "case-1",
        "sentence": "Build a small barn.",
        "offered": {
            "purposes": ["barn"],
            "sizes": ["small"],
            "roofs": ["flat"],
            "windows": ["none"],
            "decor": ["plain"],
        },
        "expected": "DISTINCTIVE-EXPECTED-VALUE",
    }


class PlanScoreCases(unittest.TestCase):
    def test_prompt_and_ctx_exact(self):
        case = plan_score.build_case(sample_row())
        self.assertEqual(case["id"], "case-1")
        self.assertEqual(case["cat"], "plan-v2")
        self.assertEqual(case["schema"], "layout_hints_building")
        expected_prompt = (
            "Turn the player's building request into plan lines. "
            "Write only what the request says. Use only the offered words."
            "\npurpose: barn"
            "\nsize: small"
            "\nroof: flat"
            "\nwindows: none"
            "\ndecor: plain"
            "\nrequest: Build a small barn."
        )
        self.assertEqual(case["player"], expected_prompt)
        self.assertEqual(
            case["ctx"],
            {
                "purposes": ["barn"],
                "sizes": ["small"],
                "roofs": ["flat"],
                "windows": ["none"],
                "decor": ["plain"],
                "eras": ["A", "B", "C"],
                "buildings": ["barn", "bench", "forge", "mill", "silo", "store", "vault"],
                "slots": ["pit", "store", "door"],
                "maxStoreys": 99,
                "sizeBudget": 99999,
            },
        )

    def test_no_expected_leak(self):
        with tempfile.TemporaryDirectory() as tmp:
            src = Path(tmp) / "heldout.jsonl"
            out = Path(tmp) / "out.jsonl"
            src.write_text(json.dumps(sample_row()) + "\n", encoding="utf-8")
            result = subprocess.run(
                [sys.executable, str(Path(__file__).resolve().parent / "plan_score.py"), "cases", str(src), str(out)],
                capture_output=True,
                text=True,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            text = out.read_text(encoding="utf-8")
            self.assertNotIn("DISTINCTIVE-EXPECTED-VALUE", text)
            self.assertNotIn("expected", text)
            for line in text.splitlines():
                if line.strip():
                    self.assertNotIn("expected", json.loads(line))

    def test_cli_writes_one_case_per_row(self):
        rows = [
            sample_row(),
            {
                "id": "case-2",
                "sentence": "Make a large forge.",
                "offered": {
                    "purposes": ["forge"],
                    "sizes": ["large"],
                    "roofs": ["pitched"],
                    "windows": ["many"],
                    "decor": ["ornate"],
                },
                "expected": "other",
            },
        ]
        with tempfile.TemporaryDirectory() as tmp:
            src = Path(tmp) / "heldout.jsonl"
            out = Path(tmp) / "out.jsonl"
            src.write_text(
                "\n".join(json.dumps(r) for r in rows) + "\n\n", encoding="utf-8"
            )
            result = subprocess.run(
                [sys.executable, str(Path(__file__).resolve().parent / "plan_score.py"), "cases", str(src), str(out)],
                capture_output=True,
                text=True,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            lines = [line for line in out.read_text(encoding="utf-8").splitlines() if line.strip()]
            self.assertEqual(len(lines), 2)
            cases = [json.loads(line) for line in lines]
            self.assertEqual([c["id"] for c in cases], ["case-1", "case-2"])
            for case in cases:
                self.assertEqual(case["cat"], "plan-v2")
                self.assertEqual(case["schema"], "layout_hints_building")


def _expected(**overrides):
    base = {
        "purpose": "barn",
        "size": "small",
        "storeys": 2,
        "wear10": 5,
        "budget": 100,
        "roof": "flat",
        "windows": "none",
        "decor": "plain",
    }
    base.update(overrides)
    return base


def _reply(**overrides):
    lines = [
        "plan v1 building surface",
        "intent barn",
        "size small",
        "storeys 2",
        "wear 5",
        "budget 100",
        "roof flat",
        "windows none",
        "decor plain",
    ]
    lines.extend(overrides.pop("extra", []))
    return "\n".join(lines) + "\n"


class PlanScoreParse(unittest.TestCase):
    def test_parse_reply(self):
        reply = (
            "plan v1 building surface\n"
            "intent barn\n"
            "size small\n"
            "storeys many\n"
            "wear 5\n"
            "budget 100\n"
            "roof flat\n"
            "windows none\n"
            "decor plain\n"
            "era B\n"
            "fact @pit dig here\n"
            "intent forge\n"
            "size large"
        )
        self.assertEqual(
            plan_score.parse_reply(reply),
            {
                "purpose": "barn",
                "size": "small",
                "storeys": "many",
                "wear10": 5,
                "budget": 100,
                "roof": "flat",
                "windows": "none",
                "decor": "plain",
            },
        )
        # Wrong header: all None.
        self.assertEqual(
            plan_score.parse_reply("plan v2 building surface\nintent barn\n"),
            {name: None for name in plan_score.FIELDS},
        )


class PlanScoreScore(unittest.TestCase):
    def test_score_counts(self):
        heldout = [
            {"id": "ok", "expected": _expected()},
            {"id": "wrong-one", "expected": _expected()},
            {"id": "invented", "expected": _expected(size="", roof="", windows="", decor="")},
            {"id": "gone", "expected": _expected()},
        ]
        results = [
            {"id": "ok", "reply": _reply()},
            {"id": "wrong-one", "reply": _reply(extra=["size large"])},
            {"id": "invented", "reply": _reply()},
        ]
        # "wrong-one" reply: duplicate size line is ignored, so size stays
        # "small" -- use a distinct reply instead.
        results[1] = {
            "id": "wrong-one",
            "reply": _reply().replace("size small", "size large"),
        }
        report = plan_score.score_rows(heldout, results)
        self.assertEqual(
            report["fields"],
            {
                "purpose": (3, 4),
                "size": (1, 3),
                "storeys": (3, 4),
                "wear10": (3, 4),
                "budget": (3, 4),
                "roof": (2, 3),
                "windows": (2, 3),
                "decor": (2, 3),
            },
        )
        self.assertEqual(report["all_fields"], (1, 4))
        self.assertEqual(report["invented"], (4, 4))
        self.assertEqual(report["omitted"], (8, 28))
        self.assertEqual(report["wrong"], (1, 28))
        self.assertEqual(report["missing"], ["gone"])
        self.assertEqual(
            plan_score.render_score(report),
            "purpose: 3/4\n"
            "size: 1/3\n"
            "storeys: 3/4\n"
            "wear10: 3/4\n"
            "budget: 3/4\n"
            "roof: 2/3\n"
            "windows: 2/3\n"
            "decor: 2/3\n"
            "all-fields: 1/4\n"
            "invented: 4/4\n"
            "omitted: 8/28\n"
            "wrong: 1/28\n"
            "missing: gone\n",
        )

    def test_special_expected(self):
        heldout = [
            {"id": "range-hit", "expected": _expected(wear10=[3, 6])},
            {"id": "range-miss", "expected": _expected(wear10=[3, 4])},
            {"id": "purpose-list", "expected": _expected(purpose=["barn", "forge"])},
            {"id": "no-equiv", "expected": _expected(purpose="NO_EQUIV:barn")},
            {"id": "wear-zero", "expected": _expected(wear10=0)},
        ]
        results = [
            {"id": "range-hit", "reply": _reply()},
            {"id": "range-miss", "reply": _reply()},
            {"id": "purpose-list", "reply": _reply().replace("intent barn", "intent forge")},
            {"id": "no-equiv", "reply": _reply()},
            {"id": "wear-zero", "reply": _reply().replace("wear 5", "wear 0")},
            # Duplicate id: first wins, so the second (bad) reply is ignored.
            {"id": "range-hit", "reply": "bad\n"},
        ]
        report = plan_score.score_rows(heldout, results)
        self.assertEqual(report["fields"]["purpose"], (4, 4))
        self.assertEqual(report["fields"]["wear10"], (4, 5))
        self.assertEqual(report["all_fields"], (4, 5))
        self.assertEqual(report["invented"], (0, 0))
        self.assertEqual(report["omitted"], (0, 39))
        self.assertEqual(report["wrong"], (1, 39))
        self.assertEqual(report["missing"], [])


class PlanScoreHybrid(unittest.TestCase):
    def test_rule_value_wins(self):
        rule = {"size": "large", "wear10": 0}
        merged = plan_score.merge_rule(rule, plan_score.parse_reply(_reply()))
        self.assertEqual(merged["size"], "large")
        self.assertEqual(merged["wear10"], 0)

    def test_adapter_fills_words_only(self):
        rule = {"purpose": None, "storeys": None}
        merged = plan_score.merge_rule(rule, plan_score.parse_reply(_reply()))
        self.assertEqual(
            merged,
            {
                "purpose": "barn",
                "size": "small",
                "storeys": None,
                "wear10": None,
                "budget": None,
                "roof": "flat",
                "windows": "none",
                "decor": "plain",
            },
        )

    def test_missing_rows(self):
        heldout = [
            {"id": "no-rule", "expected": _expected()},
            {"id": "no-reply", "expected": _expected()},
        ]
        results = [{"id": "no-rule", "reply": _reply()}]
        rules = [
            {"id": "no-reply", "values": {"storeys": 2}},
            # Duplicate id: first wins.
            {"id": "no-reply", "values": {"storeys": 9, "budget": 100}},
        ]
        report = plan_score.score_rows(heldout, results, rules)
        self.assertEqual(report["fields"]["size"], (1, 2))
        self.assertEqual(report["fields"]["storeys"], (1, 2))
        self.assertEqual(report["fields"]["budget"], (0, 2))
        self.assertEqual(report["wrong"], (0, 16))
        self.assertEqual(report["missing"], ["no-reply"])

    def test_cli_rule_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            paths = [Path(tmp) / n for n in ("heldout.jsonl", "results.jsonl", "rule.jsonl")]
            rows = [
                {"id": "a", "expected": _expected()},
                {"id": "a", "reply": _reply()},
                {"id": "a", "values": {"storeys": 2}},
            ]
            for path, row in zip(paths, rows):
                path.write_text(json.dumps(row) + "\n", encoding="utf-8")
            result = subprocess.run(
                [sys.executable, str(Path(__file__).resolve().parent / "plan_score.py"), "score"]
                + [str(p) for p in paths],
                capture_output=True,
                text=True,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn("storeys: 1/1\n", result.stdout)
            self.assertIn("wear10: 0/1\n", result.stdout)


if __name__ == "__main__":
    unittest.main()
