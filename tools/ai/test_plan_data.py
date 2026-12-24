#!/usr/bin/env python3
import os, sys, unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import plan_data as pd
import trader_gates as tg


def _idx(lines):
    idx = tg.Index([tg.norm(s) for s in lines])
    for s in lines:
        idx.add(tg.norm(s))
    return idx


class PlanData(unittest.TestCase):
    def test_cases_shape_and_offered(self):
        a, b = pd.make_cases(100, 1), pd.make_cases(100, 1)
        self.assertEqual(a, b)  # deterministic
        self.assertEqual(len(a), 100)
        for i, case in enumerate(a):
            self.assertEqual(case["id"], "p%05d" % i)
            self.assertIn(case["purpose"], pd.PURPOSES)
            self.assertIn(case["culture"], pd.ROOFS)
            self.assertIn(case["style"], pd.STYLES)
            if "size" in case:
                self.assertIn(case["size"], pd.SIZES)
            if "storeys" in case:
                self.assertTrue(1 <= case["storeys"] <= 6)
            if "wear" in case:
                self.assertIn(case["wear"], (0, 6, 9))
            if "budget" in case:
                self.assertTrue(10 <= case["budget"] <= 5000)
            if "roof" in case:
                self.assertIn(case["roof"], pd.ROOFS[case["culture"]])
            if "windows" in case:
                self.assertIn(case["windows"], pd.WINDOWS[case["culture"]])
            if "decor" in case:
                self.assertIn(case["decor"], pd.DECOR)
            offered = case["offered"]
            self.assertIn(case["purpose"], offered["purposes"])
            self.assertTrue(3 <= len(offered["purposes"]) <= 7)
            self.assertEqual(sorted(offered["decor"]), sorted(pd.DECOR))
            full = {"sizes": pd.SIZES, "roofs": pd.ROOFS[case["culture"]],
                    "windows": pd.WINDOWS[case["culture"]]}
            missing = []
            for key, values in full.items():
                gone = set(values) - set(offered[key])
                self.assertTrue(len(gone) <= 1)
                self.assertEqual(sorted(offered[key]), sorted(set(values) - gone))
                missing.extend(gone)
            if "asked_unoffered" in case:
                self.assertEqual(missing, [case["asked_unoffered"]])
                field = {"sizes": "size", "roofs": "roof", "windows": "windows"}[
                    next(k for k, v in full.items() if case["asked_unoffered"] in v)]
                self.assertNotIn(field, case)
            else:
                self.assertEqual(missing, [])

    def test_prompt_exact(self):
        offered = {"purposes": ["house", "farm"], "sizes": ["small"],
                   "roofs": ["gable"], "windows": ["low"], "decor": ["med"]}
        self.assertEqual(pd.prompt(offered, "a house please"),
                         pd.INSTRUCTION + "\npurpose: house, farm\nsize: small\nroof: gable\n"
                         "windows: low\ndecor: med\nrequest: a house please")

    def test_render_order_and_unset(self):
        case = {"purpose": "farm", "decor": "high", "size": "large", "budget": 100, "wear": 6}
        self.assertEqual(pd.render(case),
                         "plan v1 building surface\nintent farm\nsize large\nwear 6\nbudget 100\ndecor high\n")
        self.assertEqual(pd.render({"purpose": "hall"}), "plan v1 building surface\nintent hall\n")

    def test_check_rejects(self):
        empty = _idx([])
        base = {"purpose": "house"}
        self.assertTrue(pd.check(base, "", empty, empty))
        self.assertTrue(pd.check(base, "x" * 301, empty, empty))
        self.assertTrue(pd.check(base, "two\nlines", empty, empty))
        self.assertTrue(pd.check(base, "plan v1 please", empty, empty))
        self.assertTrue(pd.check(base, "an intent here", empty, empty))
        seen = _idx(["build me a small house please"])
        self.assertTrue(pd.check(base, "build me a small house please", seen, empty))
        self.assertTrue(pd.check(base, "build me a small house please", empty, seen))
        self.assertTrue(pd.check(base, "two storeys please", empty, empty))
        self.assertTrue(pd.check(base, "2 storeys please", empty, empty))
        self.assertNotIn("one", tg.NUMBERS)
        self.assertEqual(pd.check(base, "one storey please", empty, empty), "")
        with_num = {"purpose": "house", "storeys": 2}
        self.assertEqual(pd.check(with_num, "two storeys please", empty, empty), "")
        with_budget = {"purpose": "house", "budget": 100}
        self.assertEqual(pd.check(with_budget, "two storeys please", empty, empty), "")
        self.assertEqual(pd.check(base, "a small house please", empty, empty), "")


if __name__ == "__main__":
    unittest.main()
