#!/usr/bin/env python3
"""Training-set gates for the trader dialogue dataset (#3211). Rules and reasons: docs/project/design/trader-dataset-gates.md.

python3 -I tools/ai/trader_gates.py DATASET_DIR --gate-set EVAL.jsonl [--gate-set ...] [--generator-gates gates.json]

DATASET_DIR holds train.jsonl and val.jsonl. Prints counts only, never dataset text.
Exit status: 0 when every training gate passes, 1 when one fails. Generator warnings never change it.
"""
import argparse, collections, json, math, os, random, sys, unicodedata

NEAR = 0.8  # char 4-gram Jaccard (not from the spec)
MIN_OF_PLANNED = 0.5
WARN_NEAR_SHARE = 2.0  # percent, near-duplicates inside train: a warning, never a gate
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


def reply_speech(wire):
    """Speech of a history reply in wire text: act and mood, clauses split by '|', deal."""
    lines = wire.rstrip("\n").split("\n")
    if len(lines) != 3:
        raise ValueError("unexpected reply format")
    return norm(" ".join(lines[1].split("|")))


def player_lines(e):
    """The example's own player line and those of its earlier turns."""
    return [player(d) for d in [e["d"]] + [h["d"] for h in e["history"]]]


def replies(e):
    """The example's own reply speech and those of its earlier turns."""
    return [speech(e)] + [reply_speech(h["reply"]) for h in e["history"]]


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


def hits(groups, corpus):
    """(exact, near but not exact) counts of the groups of lines with any line matching one in corpus."""
    idx = Index(corpus + [s for ls in groups for s in ls])
    for s in corpus:
        idx.add(s)
    exact = sum(1 for ls in groups if any(s and s in idx.exact for s in ls))
    return exact, sum(1 for ls in groups if any(idx.near(s) for s in ls)) - exact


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


def training_gates(train, val, gate_players, gate_replies=()):
    """Returns (rows, info). rows: (gate, value, limit, passed). Counts are examples, history turns included."""
    rows, info = [], []

    def gate(name, groups, corpus):
        ex, nr = hits(groups, corpus)
        rows.extend([(f"a) {name}: exact", ex, "0", ex == 0), (f"a) {name}: near", nr, "0", nr == 0)])

    for name, fn in (("reply speech", replies), ("player line", player_lines)):
        gate(f"val/train {name} (turn or history)", [fn(e) for e in val], [s for e in train for s in fn(e)])
    for split, es in (("train", train), ("val", val)):
        gate(f"{split}/gate sets player line (turn or history)", [player_lines(e) for e in es], list(gate_players))
        gate(f"{split}/gate sets reply speech (turn or history)", [replies(e) for e in es], list(gate_replies))

    # a reply equal to a gate set *player* line is another speaker's line, not a duplicate: reported, not gated
    said = set(gate_players)
    info.append(("train/val reply speeches equal to a gate set player line (not gated)",
                 sum(speech(e) in said for e in train + val)))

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
    info.append(("train speeches repeating one by the spec H.3 5-gram rule (no spec limit)", spec_dedupe_pairs(train)))

    count = collections.Counter(kind(e) for e in train + val)
    total, planned_total = sum(count.values()), sum(PLANNED.values())
    for k, p in PLANNED.items():
        need = math.ceil(MIN_OF_PLANNED * p * total / planned_total)
        rows.append((f"c) kept {k}", count[k], f">= {need}", count[k] >= need and count[k] > 0))
    return rows, info


def near_warnings(train):
    """Near-duplicate share inside train, own turn only (history repeats earlier turns). (name, value, limit, passed)."""
    out = []
    for name, lines in (("reply speech", [speech(e) for e in train]),
                        ("player line", [p for p in (player(e["d"]) for e in train) if p])):
        v = near_share(lines)
        out.append((f"near-duplicate share in train, {name} %", v, f"<= {WARN_NEAR_SHARE:g}", v <= WARN_NEAR_SHARE))
    return out


def generator_warnings(g):
    """The two spec I gates that score generation attempts, limits unchanged. Returns (name, value, limit, passed)."""
    top = max(g["reject_by_rule"].values(), default=0)
    dup = g["exact_dup_before_dedupe"]
    return [("largest single rule, % of attempts", top, "<= 10", top <= 10),
            ("exact duplicate speeches before dedupe, %", dup, "<= 2", dup <= 2)]


def jsonl(path):
    with open(path, encoding="utf-8") as f:
        return [json.loads(l) for l in f if l.strip()]


def gate_set(path):
    """(player lines, reply speeches) of one eval file, history turns included. Fails on a file with no player line."""
    players, said, own = [], [], 0
    for x in jsonl(path):
        line = norm(x.get("player") or "")
        own += bool(line)
        players.append(line)
        for h in x.get("history") or []:
            players.append(player(h["turn"]))
            said.append(reply_speech(h["reply"]))
    if not own:
        sys.exit(f"gate set empty or without a usable player line: {path}")
    return [s for s in players if s], [s for s in said if s]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("dataset")
    ap.add_argument("--gate-set", action="append", required=True, help="eval JSONL with a 'player' field and optional 'history'; repeatable")
    ap.add_argument("--generator-gates", help="the generator run's gates.json, for the two warnings")
    a = ap.parse_args(argv)
    train, val = (jsonl(os.path.join(a.dataset, s + ".jsonl")) for s in ("train", "val"))
    if not (train and val):
        sys.exit("empty train or val")
    sets = [gate_set(p) for p in a.gate_set]
    players, said = [s for p, _ in sets for s in p], [s for _, r in sets for s in r]
    rows, info = training_gates(train, val, players, said)
    print(f"train {len(train)}, val {len(val)}, gate set player lines {len(players)}, replies {len(said)}")
    for name, v, limit, ok in rows:
        print(f"{'PASS' if ok else 'FAIL'}  {name}: {v} (limit {limit})")
    for name, v in info:
        print(f"INFO  {name}: {v}")
    for name, v, limit, ok in near_warnings(train):
        print(f"{'ok  ' if ok else 'WARN'}  {name}: {v} (warning level {limit}, not a gate)")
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
