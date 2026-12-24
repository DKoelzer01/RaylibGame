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


if __name__ == "__main__":
    unittest.main()
