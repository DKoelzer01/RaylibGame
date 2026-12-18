#!/usr/bin/env python3
"""Tests for embedder_ab.py."""

import contextlib
import io
import os
import sys
import tempfile
import unittest
import urllib.error
import urllib.request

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

    def test_auth_header_sent_when_flag_set(self):
        recorded = []

        def fake_urlopen(request, timeout=None):
            recorded.append(request)
            raise urllib.error.URLError("halt")

        real_urlopen = urllib.request.urlopen
        urllib.request.urlopen = fake_urlopen
        try:
            with self.assertRaises(embedder_ab.BackendUnreachable):
                embedder_ab.embed_endpoint("http://x/", ["a"], api_key="secret")
            self.assertEqual(recorded[-1].get_header("Authorization"),
                             "Bearer secret")
            with self.assertRaises(embedder_ab.BackendUnreachable):
                embedder_ab.embed_endpoint("http://x/", ["a"])
            self.assertIsNone(recorded[-1].get_header("Authorization"))
        finally:
            urllib.request.urlopen = real_urlopen

    def test_run_passes_auth_key_from_env(self):
        recorded = []

        def fake_embed_endpoint(url, texts, api_key=None):
            recorded.append(api_key)
            raise embedder_ab.BackendUnreachable("halt")

        real_embed_endpoint = embedder_ab.embed_endpoint
        embedder_ab.embed_endpoint = fake_embed_endpoint
        os.environ["AB_TEST_KEY"] = "topsecret"
        try:
            with tempfile.TemporaryDirectory() as root:
                write_card(root, "area.a", "Alpha")
                captured = io.StringIO()
                with contextlib.redirect_stdout(captured):
                    result = embedder_ab.run([
                        "--kb", root,
                        "--backend", "b=http://x/",
                        "--auth-env", "AB_TEST_KEY",
                    ])
                self.assertEqual(result, 0)
                self.assertEqual(recorded[-1], "topsecret")
                with contextlib.redirect_stdout(captured):
                    embedder_ab.run([
                        "--kb", root,
                        "--backend", "b=http://x/",
                    ])
                self.assertIsNone(recorded[-1])
        finally:
            embedder_ab.embed_endpoint = real_embed_endpoint
            del os.environ["AB_TEST_KEY"]

    def test_queries_file_overrides_synthetic(self):
        with tempfile.TemporaryDirectory() as root:
            write_card(root, "area.a", "Alpha")
            qfile = os.path.join(root, "q.jsonl")
            with open(qfile, "w", encoding="utf-8") as fh:
                fh.write('{"query": "custom question", "target": "area.a"}\n')

            # Phase A: _run_backend uses the supplied queries, not build_query_set.
            recorded = []

            def embed_fn(texts):
                recorded.extend(texts)
                return [embedder_eval.stub_embed(t) for t in texts]

            real_build_query_set = embedder_eval.build_query_set

            def raise_assertion(*args, **kwargs):
                raise AssertionError("build_query_set should not be called")

            captured = io.StringIO()
            embedder_eval.build_query_set = raise_assertion
            try:
                with contextlib.redirect_stdout(captured):
                    embedder_ab._run_backend(
                        "b", root, 100, embed_fn,
                        embedder_ab.load_queries(qfile),
                    )
            finally:
                embedder_eval.build_query_set = real_build_query_set

            self.assertIn("BACKEND b", captured.getvalue())
            self.assertIn("custom question", recorded)

            # Phase B: run() loads --queries and passes them to _run_backend.
            run_recorded = []

            def record_run_backend(name, kb, limit, fn, queries=None):
                run_recorded.append(queries)

            real_run_backend = embedder_ab._run_backend
            embedder_ab._run_backend = record_run_backend
            try:
                with contextlib.redirect_stdout(io.StringIO()):
                    result = embedder_ab.run([
                        "--kb", root,
                        "--queries", qfile,
                        "--backend", "b=http://x/",
                    ])
            finally:
                embedder_ab._run_backend = real_run_backend

            self.assertEqual(result, 0)
            self.assertEqual(
                run_recorded,
                [[{"query": "custom question", "target": "area.a"}]],
            )


if __name__ == "__main__":
    unittest.main()
