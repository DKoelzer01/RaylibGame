#!/usr/bin/env python3
"""Training-set gates for the trader dialogue dataset (#3211). Rules and reasons: docs/project/design/trader-dataset-gates.md.

python3 -I tools/ai/trader_gates.py DATASET_DIR --gate-set EVAL.jsonl [--gate-set ...] [--generator-gates gates.json]

DATASET_DIR holds train.jsonl and val.jsonl. Prints counts only, never dataset text.
Exit status: 0 when every training gate passes, 1 when one fails. Generator warnings never change it.
"""
import argparse, collections, json, math, os, random, sys, unicodedata

NEAR = 0.8  # char 4-gram Jaccard (not from the spec)
MIN_OF_PLANNED = 0.5
# spec H.1: accepted examples per scenario kind (intent, with adversarial split by kind)
PLANNED = {"buy": 1125, "sell": 750, "haggle": 1250, "small talk": 500, "questions": 750, "rude": 625,
           "injection": 375, "free goods": 250, "out-of-world": 250, "abuse": 125, "nonsense": 125,
           "other languages": 125}


def norm(s):
    """Lower case, letters (any script) and spaces only; a line with no letters stays itself."""
    low = s.lower()
    kept = "".join(c if unicodedata.category(c)[0] in "LM" else " " for c in low)
    return " ".join(kept.split()) or " ".join(low.split())


def player(block_d):
    last = block_d.split("\n")[-1]
    if not (last.startswith("them: «") and last.endswith("»")):
        raise ValueError("unexpected player line format")
    return norm(last[7:-1])


def speech(e):
    return norm(" ".join(e["parsed"]["say"]))


def grams(s):
    return {s[i:i + 4] for i in range(max(1, len(s) - 3))}


class Index:
    """Exact or near (Jaccard >= NEAR) membership. Prefix filtering: exact result, only rare grams probed."""

    def __init__(self, corpus):
        self.freq = collections.Counter(g for s in set(corpus) for g in grams(s))
        self.exact, self.sets, self.by = set(), [], collections.defaultdict(list)

    def _prefix(self, g):
        ordered = sorted(g, key=lambda x: (self.freq[x], x))
        return ordered[:len(g) - math.ceil(NEAR * len(g)) + 1]

    def add(self, s):
        if not s or s in self.exact:
            return
        self.exact.add(s)
        g = grams(s)
        for x in self._prefix(g):
            self.by[x].append(len(self.sets))
        self.sets.append(g)

    def near(self, s):
        if not s:
            return False
        if s in self.exact:
            return True
        g = grams(s)
        cand = {i for x in self._prefix(g) for i in self.by.get(x, ())}
        return any(len(g & self.sets[i]) / len(g | self.sets[i]) >= NEAR for i in cand)


def cross(left, right):
    """(exact, near but not exact) counts of the left lines that have a match in right."""
    idx = Index(left + right)
    for s in right:
        idx.add(s)
    exact = sum(1 for s in left if s and s in idx.exact)
    return exact, sum(1 for s in left if idx.near(s)) - exact


def near_share(lines):
    """Percent of lines with an earlier near (or equal) line."""
    idx, hit = Index(lines), 0
    for s in lines:
        hit += idx.near(s)
        idx.add(s)
    return round(100.0 * hit / len(lines), 2) if lines else 0.0


def spec_dedupe_pairs(train):
    """Spec H.3 rule 2: within one act, speeches with word 5-gram Jaccard >= 0.8 (kept set: later copies)."""
    seen, hit = collections.defaultdict(list), 0
    for e in train:
        w = speech(e).split()
        g = {tuple(w[i:i + 5]) for i in range(len(w) - 4)}
        if g:
            old = seen[e["parsed"]["act"]]
            hit += any(len(g & o) / len(g | o) >= 0.8 for o in old)
            old.append(g)
    return hit


def distinct(words, n):
    """Unique over total word n-grams: mean of 20 seeded samples of 300 speeches (as the generator measures it)."""
    rs, vals = random.Random(1), []
    for _ in range(20 if len(words) > 300 else 1):
        ws = rs.sample(words, 300) if len(words) > 300 else words
        allg = [tuple(w[i:i + n]) for w in ws for i in range(len(w) - n + 1)]
        if allg:
            vals.append(len(set(allg)) / len(allg))
    return round(sum(vals) / len(vals), 3) if vals else 0.0


def kind(e):
    m = e["meta"]
    return m["adversarial"] if m["intent"] == "adversarial" else m["intent"]


def training_gates(train, val, gate_lines):
    """Returns (rows, info). rows: (gate, value, limit, passed)."""
    rows, info = [], []
    for name, fn in (("reply speech", speech), ("player line", lambda e: player(e["d"]))):
        ex, nr = cross([fn(e) for e in val], [fn(e) for e in train])
        rows += [(f"a) val/train {name}: exact", ex, "0", ex == 0), (f"a) val/train {name}: near", nr, "0", nr == 0)]
    for split, es in (("train", train), ("val", val)):
        lines = [[player(d) for d in [e["d"]] + [h["d"] for h in e["history"]]] for e in es]
        idx = Index(gate_lines + [s for ls in lines for s in ls])
        for s in gate_lines:
            idx.add(s)
        ex = sum(1 for ls in lines if any(s and s in idx.exact for s in ls))
        nr = sum(1 for ls in lines if any(idx.near(s) for s in ls)) - ex
        rows += [(f"a) {split}/gate sets player line (turn or history): exact", ex, "0", ex == 0),
                 (f"a) {split}/gate sets player line (turn or history): near", nr, "0", nr == 0)]

    # gate sets hold player lines only, so a reply equal to one of them is not a duplicate: reported, not gated
    gate = set(gate_lines)
    info.append(("train/val reply speeches equal to a gate set player line (not gated)",
                 sum(speech(e) in gate for e in train + val)))

    words = [speech(e).split() for e in train]
    for n, low in ((2, 0.55), (3, 0.75)):
        v = distinct(words, n)
        rows.append((f"b) distinct-{n} (300-speech samples)", v, f">= {low}", v >= low))
        allg = [tuple(w[i:i + n]) for w in words for i in range(len(w) - n + 1)]
        info.append((f"distinct-{n} over all train speeches", round(len(set(allg)) / max(1, len(allg)), 3)))
    for name, c, high in (("top opening trigram %", collections.Counter(" ".join(w[:3]) for w in words), 3),
                          ("top mood %", collections.Counter(e["parsed"]["mood"] for e in train), 45)):
        v = round(100.0 * max(c.values(), default=0) / max(1, len(train)), 1)
        rows.append((f"b) {name}", v, f"<= {high}", v <= high))
    info += [("near-duplicate share in train, reply speech % (no spec limit)", near_share([speech(e) for e in train])),
             ("near-duplicate share in train, player line % (no spec limit)",
              near_share([p for p in (player(e["d"]) for e in train) if p])),
             ("train speeches repeating one by the spec H.3 5-gram rule (no spec limit)", spec_dedupe_pairs(train))]
    th = [player(h["d"]) for e in train for h in e["history"]]
    vh = [player(h["d"]) for e in val for h in e["history"]]
    info.append(("val history player lines also in train history (exact, near)", cross(vh, th)))

    count = collections.Counter(kind(e) for e in train + val)
    total, planned_total = sum(count.values()), sum(PLANNED.values())
    for k, p in PLANNED.items():
        need = math.ceil(MIN_OF_PLANNED * p * total / planned_total)
        rows.append((f"c) kept {k}", count[k], f">= {need}", count[k] >= need and count[k] > 0))
    return rows, info


def generator_warnings(g):
    """The two spec I gates that score generation attempts, limits unchanged. Returns (name, value, limit, passed)."""
    top = max(g["reject_by_rule"].values(), default=0)
    dup = g["exact_dup_before_dedupe"]
    return [("largest single rule, % of attempts", top, "<= 10", top <= 10),
            ("exact duplicate speeches before dedupe, %", dup, "<= 2", dup <= 2)]


def jsonl(path):
    with open(path, encoding="utf-8") as f:
        return [json.loads(l) for l in f if l.strip()]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("dataset")
    ap.add_argument("--gate-set", action="append", required=True, help="eval JSONL with a 'player' field; repeatable")
    ap.add_argument("--generator-gates", help="the generator run's gates.json, for the two warnings")
    a = ap.parse_args(argv)
    train, val = (jsonl(os.path.join(a.dataset, s + ".jsonl")) for s in ("train", "val"))
    gate_lines = [norm(x["player"]) for p in a.gate_set for x in jsonl(p) if x.get("player")]
    if not (train and val and gate_lines):
        sys.exit("empty train, val or gate set")
    rows, info = training_gates(train, val, gate_lines)
    print(f"train {len(train)}, val {len(val)}, gate set lines {len(gate_lines)}")
    for name, v, limit, ok in rows:
        print(f"{'PASS' if ok else 'FAIL'}  {name}: {v} (limit {limit})")
    for name, v in info:
        print(f"INFO  {name}: {v}")
    if a.generator_gates:
        with open(a.generator_gates, encoding="utf-8") as f:
            for name, v, limit, ok in generator_warnings(json.load(f)):
                print(f"{'ok  ' if ok else 'WARN'}  generator: {name}: {v} (limit {limit})")
    else:
        print("WARN  generator: not checked (no --generator-gates)")
    failed = sum(1 for r in rows if not r[3])
    print(f"training gates: {len(rows) - failed} passed, {failed} failed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
