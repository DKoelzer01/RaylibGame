#!/usr/bin/env python3
"""Tests for the tokenizer-diff string set builder (#3721)."""
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tokstrings

# The three special tokens as written in src/engine/llm/llm_tokenizer.cpp (lines 200-210), spelled out here so the
# builder cannot quietly rename them.
END_OF_TEXT = "<|endoftext|>"
START_MESSAGE = "<|im_start|>"
END_MESSAGE = "<|im_end|>"

# The last 11 strings of the set, in order: the pinned edge cases.
EDGE = [
    "",
    "The quick brown fox jumps over the lazy dog.",
    "Zurich Straße naïve café 日本語",
    "1234567890123456789012345678901234567890",
    "1,234,567",
    "stone   bricks",
    "line one\nline two\nline three",
    "a\tb\tc",
    END_OF_TEXT,
    START_MESSAGE + "user\nhello" + END_MESSAGE,
    END_MESSAGE,
]


class TestTokStrings(unittest.TestCase):
    def test_quota_and_field_rule(self):
        with tempfile.TemporaryDirectory() as root:
            data = os.path.join(root, "resources", "data")
            os.makedirs(data)
            with open(os.path.join(data, "items.txt"), "w", encoding="utf-8") as fh:
                fh.write("# comment\n")
                for i, name in enumerate(("Stone", "Dirt", "Sand", "Gravel")):
                    # The data files pad their columns, so a field carries spaces around the name.
                    fh.write("item_%d | %s | 999 | 130,130,135 | desc\n" % (i, name.ljust(5)))
            with open(os.path.join(data, "recipes.txt"), "w", encoding="utf-8") as fh:
                fh.write("# comment\niron_plate 1 = iron_ingot 2\nwater 1 = ice 2\n")

            strings = tokstrings.build_strings(root)

        self.assertEqual(len(strings), 17)  # 4 item names + 2 recipes + 11 edge strings
        self.assertEqual(strings[0], " Stone ")  # field 1 of a 5-field line, kept as written
        self.assertEqual(strings[4:6], ["iron_plate 1 = iron_ingot 2", "water 1 = ice 2"])
        self.assertEqual(strings[6], "")  # the first edge string
        self.assertEqual(strings[-1], END_MESSAGE)

    def test_deterministic(self):
        with tempfile.TemporaryDirectory() as root:
            data = os.path.join(root, "resources", "data")
            os.makedirs(data)
            with open(os.path.join(data, "help.txt"), "w", encoding="utf-8") as fh:
                fh.write("# comment\nWASD walk, Shift run, Space jump.\n")

            self.assertEqual(tokstrings.build_strings(root), tokstrings.build_strings(root))

    def test_edge_cases(self):
        # A root with no data files: only the pinned edge strings come out.
        with tempfile.TemporaryDirectory() as root:
            self.assertEqual(tokstrings.build_strings(root), EDGE)


if __name__ == "__main__":
    unittest.main()
