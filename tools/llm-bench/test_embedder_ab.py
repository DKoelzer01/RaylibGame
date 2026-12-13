#!/usr/bin/env python3
"""Tests for embedder_ab.py."""

import contextlib
import io
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import embedder_ab
import embedder_eval


def write_card(root, card_id, title):
    path = os.path.join(root, "%s.md" % card_id.replace(".", "-"))
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(
            "---\n"
            "id: %s\n"
            "title: %s\n"
            "---\n"
            "Body for %s.\n" % (card_id, title, title)
        )
    return path


class TestEmbedderAb(unittest.TestCase):
    def test_cosine_rank(self):
        doc_vecs = [[1.0, 0.0], [0.0, 1.0], [1.0, 1.0]]
        q_vec = [1.0, 0.0]
        self.assertEqual(embedder_ab.cosine_rank(doc_vecs, q_vec), [0, 2, 1])

    def test_score_backend_exact(self):
        docs = [[0.5, 0.0], [1.0, 0.0], [0.0, 0.1]]
        query = [1.0, 0.0]

        def fake_embed(texts):
            return [query] if len(texts) == 1 else docs

        ids = ["area.a", "area.b", "area.c"]
        queries = [{"query": "q", "target": "area.b"}]
        recall, reciprocal_rank = embedder_ab.score_backend(
            fake_embed, ids, docs, queries
        )
        self.assertAlmostEqual(recall, 1.0)
        # area.a and area.b tie at cosine similarity 1.0. The specified
        # stable ranking keeps area.a first, so reciprocal rank is 0.5.
        self.assertAlmostEqual(reciprocal_rank, 0.5)

    def test_score_backend_stub_properties(self):
        with tempfile.TemporaryDirectory() as root:
            write_card(root, "area.a", "Alpha")
            write_card(root, "area.b", "Bravo")
            write_card(root, "area.c", "Charlie")
            cards = embedder_eval.load_cards(root)
            card_vecs = [embedder_eval.stub_embed(card["text"]) for card in cards]
            ids = [card["id"] for card in cards]
            queries = embedder_eval.build_query_set(cards, 3)

            def embed_fn(texts):
                return [embedder_eval.stub_embed(text) for text in texts]

            for target in ids:
                query = [{"query": next(
                    q["query"] for q in queries if q["target"] == target
                ), "target": target}]
                recall, reciprocal_rank = embedder_ab.score_backend(
                    embed_fn, ids, card_vecs, query
                )
                self.assertEqual(recall, 1.0)
                self.assertGreater(reciprocal_rank, 0.0)

    def test_backends_unreachable(self):
        with self.assertRaises(embedder_ab.BackendUnreachable):
            embedder_ab.embed_command(["false"], ["x"])
        with self.assertRaises(embedder_ab.BackendUnreachable):
            embedder_ab.embed_endpoint("http://127.0.0.1:1/", ["x"])

    def test_run_prints_unreachable(self):
        with tempfile.TemporaryDirectory() as root:
            write_card(root, "area.a", "Alpha")
            captured = io.StringIO()
            with contextlib.redirect_stdout(captured):
                result = embedder_ab.run([
                    "--kb", root,
                    "--backend", "bad=http://127.0.0.1:1/",
                ])
            self.assertEqual(result, 0)
            self.assertIn("BACKEND bad UNREACHABLE", captured.getvalue())


if __name__ == "__main__":
    unittest.main()
