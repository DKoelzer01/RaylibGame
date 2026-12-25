#!/usr/bin/env python3
import os
import sys
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import plan_rule as pr

OFFERED = {"purposes": ["house", "farm"], "sizes": ["small", "large"],
           "roofs": ["gable", "flat"], "windows": ["low", "high"],
           "decor": ["low", "high"]}


class Predict(unittest.TestCase):
    def test_basic_fields(self):
        self.assertEqual(pr.predict("a small gable house with low windows and high decor", OFFERED),
                         {"purpose": "house", "size": "small", "roof": "gable",
                          "windows": "low", "decor": "high"})

    def test_last_offered_wins(self):
        self.assertEqual(pr.predict("not a farm, a house; small then large", OFFERED),
                         {"purpose": "house", "size": "large"})

    def test_storeys_digit_word_and_hyphen(self):
        self.assertEqual(pr.predict("a 4 storeys house", OFFERED), {"storeys": 4, "purpose": "house"})
        self.assertEqual(pr.predict("a two-storey house", OFFERED), {"storeys": 2, "purpose": "house"})
        self.assertEqual(pr.predict("three storeys please", OFFERED), {"storeys": 3})

    def test_bare_number_is_not_storeys_and_missing_omitted(self):
        self.assertEqual(pr.predict("two please", OFFERED), {})
        self.assertEqual(pr.predict("a house", OFFERED), {"purpose": "house"})


if __name__ == "__main__":
    unittest.main()
