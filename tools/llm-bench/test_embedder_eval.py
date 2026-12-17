#!/usr/bin/env python3
"""Tests for embedder_eval.py."""

import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import embedder_eval
from embedder_eval import (
    DIM,
    build_query_set,
    load_cards,
    mrr,
    parse_card,
    recall_at_k,
    stub_embed,
)


def write_card(root, n):
    path = os.path.join(root, "card%d.md" % n)
    content = (
        "---\n"
        "id: area.card%d\n"
        "title: Title number %d\n"
        "---\n"
        "Body line %d.\n" % (n, n, n)
    )
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(content)
    return path


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


class TestEmbedderEval(unittest.TestCase):
    def test_metrics_exact(self):
        self.assertEqual(recall_at_k(["a", "b", "c"], "c", 10), 1.0)
        self.assertEqual(recall_at_k(["a", "b", "c"], "d", 2), 0.0)
        self.assertEqual(recall_at_k(["a", "b", "c"], "c", 2), 0.0)
        self.assertAlmostEqual(mrr(["a", "b", "c"], "b"), 0.5)
        self.assertAlmostEqual(mrr(["x", "y"], "x"), 1.0)
        self.assertEqual(mrr(["x"], "z"), 0.0)

    def test_stub_embedder(self):
        v = stub_embed("the bake is deterministic")
        self.assertEqual(len(v), DIM)
        self.assertAlmostEqual(sum(x * x for x in v), 1.0, places=6)
        self.assertEqual(stub_embed("the bake is deterministic"), v)
        self.assertAlmostEqual(dot(v, v), 1.0, places=6)
        longer = stub_embed("the bake is deterministic on every machine")
        self.assertGreater(dot(v, longer), 0.0)

    def test_builder_synthetic_kb(self):
        with tempfile.TemporaryDirectory() as root:
            for n in range(6):
                write_card(root, n)
            cards = load_cards(root)
            self.assertEqual([c["id"] for c in cards],
                             ["area.card%d" % n for n in range(6)])
            for c in cards:
                self.assertTrue(c["text"].startswith(c["title"] + "\n"))
            qs = build_query_set(cards, 3)
            self.assertEqual(len(qs), 3)
            by_target = {c["id"]: c for c in cards}
            for entry in qs:
                self.assertEqual(entry["query"], by_target[entry["target"]]["title"])
            self.assertEqual(build_query_set(cards, 3), qs)

    def test_query_set_full_when_small(self):
        cards = [{"id": "area.card%d" % n, "title": "Title number %d" % n}
                 for n in range(10)]
        qs = build_query_set(cards, 100)
        self.assertEqual(len(qs), 10)
        self.assertEqual([e["target"] for e in qs],
                         ["area.card%d" % n for n in range(10)])
        for entry in qs:
            self.assertEqual(entry["query"], "Title number %s" % entry["target"][-1])


if __name__ == "__main__":
    unittest.main()
