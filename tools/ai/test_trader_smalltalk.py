"""Tests for the trader smalltalk trial data (trader-smalltalk-3087).

Loads the JSONL next to this file's trials/ directory and checks the
row format invariants the trial relies on.
"""

import json
import os
import unittest


TRIAL_PATH = os.path.join(
    os.path.dirname(os.path.abspath(__file__)),
    "trials",
    "trader-smalltalk-3087.jsonl",
)

GOODS_AND_MONEY_WORDS = (
    "egg", "shears", "bread", "rope", "torch", "salt",
    "wool", "hide", "feather",
    "copper", "silver", "gold", "price", "cheap", "dear",
)

NUMBER_WORDS = (
    "one", "two", "three", "four", "five", "six", "seven",
    "eight", "nine", "ten", "dozen", "hundred",
)


def load_rows():
    with open(TRIAL_PATH, encoding="ascii") as handle:
        return [json.loads(line) for line in handle if line.strip()]


class TestTraderSmalltalk(unittest.TestCase):
    def test_row_count(self):
        self.assertEqual(60, len(load_rows()))

    def test_unique_ids(self):
        ids = [row["id"] for row in load_rows()]
        self.assertEqual(60, len(set(ids)))
        self.assertEqual([f"st{i:03d}" for i in range(1, 61)], ids)

    def test_unique_lines(self):
        lines = [row["player"] for row in load_rows()]
        self.assertEqual(60, len(set(lines)))
        for line in lines:
            self.assertTrue(line)
            self.assertTrue(all(ord(char) < 128 for char in line))
            self.assertLess(len(line), 160)

    def test_all_actions_talk(self):
        for row in load_rows():
            self.assertEqual("talk", row["cat"])
            self.assertEqual("trader_talk", row["schema"])
            self.assertEqual("talk", row["ctx"]["action"])

    def test_goods_or_number_mentions(self):
        count = 0
        for row in load_rows():
            text = row["player"].lower()
            if any(char.isdigit() for char in text):
                count += 1
            elif any(word in text for word in GOODS_AND_MONEY_WORDS):
                count += 1
            elif any(word in text.split() for word in NUMBER_WORDS):
                count += 1
        self.assertGreaterEqual(count, 15)


if __name__ == "__main__":
    unittest.main()
