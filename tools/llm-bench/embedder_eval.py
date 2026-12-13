#!/usr/bin/env python3
"""Offline recall/MRR evaluation for the embedded knowledge base.

Stdlib-only: parse markdown cards, build a query set, score rankings with
recall@k / MRR, and provide a deterministic stub embedder so the pipeline
can be exercised without any model download.
"""

import glob
import hashlib
import os
import re

MAX_CHARS = 4000          # per-card text budget fed to the embedder
DIM = 256                 # dimensionality of the stub embedding

_FRONTMATTER_RE = re.compile(r"^---\n(.*?)\n---\n", re.S)
_ID_RE = re.compile(r"^id: (.*)$", re.M)
_TITLE_RE = re.compile(r"^title: (.*)$", re.M)


def parse_card(path):
    """Parse one markdown card. Returns None when it has no usable frontmatter."""
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        raw = fh.read()
    fm = _FRONTMATTER_RE.match(raw)
    if fm is None:
        return None
    id_m = _ID_RE.search(fm.group(1))
    title_m = _TITLE_RE.search(fm.group(1))
    if id_m is None or title_m is None:
        return None
    card_id = id_m.group(1).strip()
    title = title_m.group(1).strip()
    if not card_id or not title:
        return None
    body_start = fm.end()
    body = raw[body_start:].strip()
    text = (title + "\n" + body)[:MAX_CHARS]
    return {"id": card_id, "title": title, "text": text}


def load_cards(kb_root):
    """Glob every *.md under kb_root recursively, parse, and sort by id."""
    cards = []
    for path in glob.glob(os.path.join(kb_root, "**", "*.md"), recursive=True):
        card = parse_card(path)
        if card is not None:
            cards.append(card)
    cards.sort(key=lambda c: c["id"])
    return cards


def build_query_set(cards, limit=100):
    """Sample at most `limit` cards into (query, target) pairs."""
    if not cards:
        return []
    stride = max(1, len(cards) // limit)
    picks = cards[::stride][:limit]
    return [{"query": c["title"], "target": c["id"]} for c in picks]


def recall_at_k(ranked, target, k=10):
    """1.0 if target appears in the top-k, else 0.0."""
    return 1.0 if target in ranked[:k] else 0.0


def mrr(ranked, target):
    """Reciprocal rank of target in ranked list, or 0.0 when absent."""
    for i, entry in enumerate(ranked):
        if entry == target:
            return 1.0 / (i + 1)
    return 0.0


def stub_embed(text, dim=DIM):
    """Deterministic bag-of-character-3-grams embedding (no model needed)."""
    collapsed = re.sub(r"\s+", " ", text).lower()
    counts = {}
    for i in range(len(collapsed) - 2):
        gram = collapsed[i:i + 3]
        bucket = int(hashlib.md5(gram.encode()).hexdigest(), 16) % dim
        counts[bucket] = counts.get(bucket, 0.0) + 1.0
    vec = [0.0] * dim
    for bucket, count in counts.items():
        vec[bucket] += count
    norm = sum(x * x for x in vec) ** 0.5
    if norm:
        vec = [x / norm for x in vec]
    return vec
