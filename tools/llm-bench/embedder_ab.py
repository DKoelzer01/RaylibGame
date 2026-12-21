#!/usr/bin/env python3
"""Compare embedding backends with the offline knowledge-base evaluation.

Stdlib-only and model-agnostic: callers can supply an HTTP embedding endpoint
or a command that writes JSON vectors to stdout.
"""

import argparse
import json
import math
import os
import subprocess
import sys
import urllib.error
import urllib.request

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import embedder_eval


class BackendUnreachable(Exception):
    """Raised when an embedding backend cannot return usable vectors."""


def _number(value):
    """Return a finite float, rejecting booleans and non-numeric JSON values."""
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError("embedding value is not a number")
    result = float(value)
    if not math.isfinite(result):
        raise ValueError("embedding value is not finite")
    return result


def _number_list(value):
    if not isinstance(value, list):
        raise ValueError("embedding is not a list")
    return [_number(item) for item in value]


def embed_endpoint(url, texts, timeout=10, api_key=None):
    """Embed texts through an OpenAI-compatible JSON endpoint."""
    headers = {"Content-Type": "application/json"}
    if api_key:
        headers["Authorization"] = "Bearer " + api_key
    payload = json.dumps({"input": texts}).encode("utf-8")
    request = urllib.request.Request(url, data=payload, headers=headers)
    try:
        with urllib.request.urlopen(request, timeout=timeout) as response:
            body = response.read()
        data = json.loads(body.decode("utf-8"))
        items = data["data"]
        if not isinstance(items, list):
            raise ValueError("embedding response data is not a list")
        indexed = []
        for item in items:
            if not isinstance(item, dict):
                raise ValueError("embedding response item is not an object")
            index = item["index"]
            if isinstance(index, bool) or not isinstance(index, int):
                raise ValueError("embedding response index is not an integer")
            indexed.append((index, _number_list(item["embedding"])))
        indexed.sort(key=lambda pair: pair[0])
        return [vec for _, vec in indexed]
    except (urllib.error.URLError, urllib.error.HTTPError, TimeoutError,
            ValueError, KeyError) as err:
        raise BackendUnreachable(str(err)) from err


def embed_command(argv, texts, timeout=30):
    """Embed texts by running a command and parsing its JSON stdout."""
    try:
        proc = subprocess.run(
            argv,
            input=json.dumps(texts),
            capture_output=True,
            text=True,
            timeout=timeout,
        )
        proc.check_returncode()
        data = json.loads(proc.stdout)
        if not isinstance(data, list):
            raise ValueError("command embedding response is not a list")
        return [[_number(x) for x in vec] for vec in data]
    except (subprocess.CalledProcessError, subprocess.TimeoutExpired,
            ValueError, json.JSONDecodeError) as err:
        raise BackendUnreachable(str(err)) from err


def load_queries(path):
    """Read a JSONL corpus: one {"query": ..., "target": ...} object per line."""
    queries = []
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            obj = json.loads(line)
            queries.append({"query": obj["query"], "target": obj["target"]})
    return queries


def cosine_rank(doc_vecs, q_vec):
    """Rank document indices by descending cosine similarity."""
    q_norm = math.sqrt(sum(x * x for x in q_vec)) or 1.0
    scored = []
    for i, doc_vec in enumerate(doc_vecs):
        doc_norm = math.sqrt(sum(x * x for x in doc_vec)) or 1.0
        dot = sum(x * y for x, y in zip(doc_vec, q_vec))
        scored.append((dot / (doc_norm * q_norm), i))
    # Sort (score, index) pairs by score descending. Explicitly retaining the
    # index in the comparison key makes tie order independent of sort stability
    # while preserving ascending indices for equal scores.
    scored.sort(key=lambda pair: (pair[0], -pair[1]), reverse=True)
    return [i for _, i in scored]


def score_backend(embed_fn, card_ids, card_vecs, queries):
    """Return mean recall@10 and MRR for one backend."""
    recall_sum = 0.0
    mrr_sum = 0.0
    for query in queries:
        q_vec = embed_fn([query["query"]])[0]
        ranked = [card_ids[i] for i in cosine_rank(card_vecs, q_vec)]
        recall_sum += embedder_eval.recall_at_k(ranked, query["target"], 10)
        mrr_sum += embedder_eval.mrr(ranked, query["target"])
    if not queries:
        return 0.0, 0.0
    return recall_sum / len(queries), mrr_sum / len(queries)


def _run_backend(name, kb, limit, embed_fn, queries=None):
    cards = embedder_eval.load_cards(kb)
    if not cards:
        return
    if queries is None:
        queries = embedder_eval.build_query_set(cards, limit)
    card_ids = [card["id"] for card in cards]
    card_vecs = embed_fn([card["text"] for card in cards])
    recall, mrr = score_backend(embed_fn, card_ids, card_vecs, queries)
    print("BACKEND %s %.3f %.3f" % (name, recall, mrr))


def run(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    default_kb = os.path.join(
        os.path.dirname(os.path.abspath(__file__)), "..", "..", "docs", "kb"
    )
    parser.add_argument("--kb", default=default_kb)
    parser.add_argument("--limit", type=int, default=100)
    parser.add_argument("--backend", action="append", default=[])
    parser.add_argument("--queries", default=None,
                        help='JSONL file of {"query": ..., "target": ...} lines')
    parser.add_argument("--auth-env", default=None,
                        help="name of an env var holding the API key")
    parser.add_argument("--api-key", default=None,
                        help="API key from the command line")
    args = parser.parse_args(argv)
    queries = load_queries(args.queries) if args.queries else None

    api_key = args.api_key or (os.environ.get(args.auth_env) if args.auth_env else None)

    print("backend recall@10 mrr")
    for backend in args.backend:
        name, _, target = backend.partition("=")
        try:
            if target.startswith("cmd:"):
                embed_fn = lambda texts, argv=target[4:].split(): embed_command(argv, texts)
            else:
                embed_fn = lambda texts, url=target: embed_endpoint(url, texts, api_key=api_key)
            _run_backend(name, args.kb, args.limit, embed_fn, queries)
        except BackendUnreachable as err:
            print("BACKEND %s UNREACHABLE: %s" % (name, err))
    return 0


if __name__ == "__main__":
    sys.exit(run())
