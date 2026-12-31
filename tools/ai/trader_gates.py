#!/usr/bin/env python3
"""Training-set gates for the trader dialogue dataset (#3211). Rules and reasons: docs/project/design/trader-dataset-gates.md.

python3 -I tools/ai/trader_gates.py DATASET_DIR --prompts PROMPTS.jsonl --gate-set EVAL.jsonl [--gate-set ...]
    [--generator-gates gates.json]

DATASET_DIR holds train.jsonl and val.jsonl. PROMPTS.jsonl is what the game's own builder wrote for the same ids
(TraderTalkData.Build, #3087), made again for this check. Prints counts only, never dataset text.
Exit status: 0 when every training gate passes, 1 when one fails. Generator warnings never change it.
"""
import argparse, collections, json, math, os, random, re, sys, unicodedata

NEAR = 0.8  # char 4-gram Jaccard (not from the spec)
MIN_OF_PLANNED = 0.5
WARN_NEAR_SHARE = 2.0  # percent, near-duplicates inside train: a warning, never a gate
# accepted examples per kind (#3087): half trading, half talk
PLANNED = {"offer": 1200, "accept": 600, "counter": 700, "refuse": 500,
           "question": 1200, "chat": 800, "offworld": 500, "insult": 500}

# The reply the adapter is trained on: a mood line and a speech line (the game's talk grammar, kept tighter).
MOODS = ("warm", "flat", "wry", "stern", "wary", "glad")
MAX_CLAUSE = 55   # the game drops a clause of 60 bytes or more without end punctuation; its grammar stops at 70
MAX_SPEECH = 110  # all clauses together; the game's reply budget is 44 tokens
MAX_CLAUSES = 2   # beside code's price sentence the game shows two
CLAUSE = re.compile(r"[A-Za-z'][A-Za-z ,.;!?'-]*[.!?]\Z")
COINS = set("copper coppers silver silvers gold coin coins platinum penny pennies".split())
PER_UNIT = {"each", "apiece", "per"}
NUMBERS = ("two three four five six seven eight nine ten eleven twelve thirteen fourteen fifteen sixteen seventeen "
           "eighteen nineteen twenty thirty forty fifty sixty seventy eighty ninety hundred thousand dozen").split()
GOODS = ("egg", "shears", "bread", "rope", "torch", "salt", "wool", "hide", "feather")


# the word that says a count: NUMBERS skips from twenty to the tens
COUNT_WORD = dict(zip([*range(2, 21), *range(30, 101, 10)], NUMBERS))


def words(s):
    return re.findall(r"[a-z0-9]+", s.lower())


def good_base(word):
    """The GOODS name of a lower-case word (plurals too; loaf and loaves are bread), or None."""
    if word in ("loaf", "loaves"):
        return "bread"
    for g in GOODS:
        if word in (g, g + "s", g + "es"):
            return g
    return None


def goods_in(text):
    return {good_base(w) for w in words(text)} - {None}


def unallowed_goods(row):
    """Goods an assembled row's reply names that its prompt does not show (#3087).

    Allowed: a good in this turn's user block or in an earlier turn's user block held in history, player lines
    included. The system prompt and earlier trader replies allow nothing.
    """
    say = " ".join(row["parsed"]["say"])
    shown = [row["d"]] + [h["d"] for h in row.get("history") or []]
    unallowed = goods_in(say) - goods_in(" ".join(shown))
    unallowed.discard("hide")  # hide/hides as a verb, not the good
    if "salt flats" in say.lower():
        unallowed.discard("salt")  # the place phrase, not the good
    return sorted(unallowed)


def turn_parts(user):
    """(action, count, player line) of the game's user turn."""
    m = re.search(r"^decided: (\S+)$", user, re.M)
    last = user.split("\n")[-1]
    if not (m and last.startswith("them: «") and last.endswith("»")):
        raise ValueError("unexpected user turn")
    parts = m.group(1).split("/")
    return parts[0], int(parts[3]) if len(parts) > 3 else 0, last[7:-1]


def reply_faults(user, mood, say):
    """Why (mood, clauses) must not be a training target for this user turn; empty when it may."""
    action, count, line = turn_parts(user)
    out = []
    if mood not in MOODS:
        out.append("mood")
    if not 1 <= len(say) <= MAX_CLAUSES:
        out.append("clause count")
    if any(len(c) > MAX_CLAUSE for c in say) or len("|".join(say)) > MAX_SPEECH:
        out.append("too long")
    if not all(CLAUSE.match(c) for c in say):
        out.append("clause shape or no end punctuation")
    said = words(" ".join(say))
    cw_all = [words(c) for c in say]
    yours = lambda cw: any((cw[j] in ("is", "are", "s") and j + 1 < len(cw) and cw[j + 1] == "yours")
                           for j in range(len(cw)))
    takes = lambda cw: any(cw[i] == "take" and i + 1 < len(cw) and cw[i + 1] in ("them", "it")
                           for i in range(len(cw)))
    if action != "accept":
        done_close = any(cw and (cw[0] == "done" or (cw[-1] == "done" and cw[-2:] != ["well", "done"])
                                 or any(cw[i] == "done" and i > 0 and cw[i - 1] == "deal"
                                        for i in range(len(cw)))) for cw in cw_all)
        # A conditional counter ("meet me nearer and it is yours") is not a close,
        # but only on a counter and only when the clause before the last "and"/"if"
        # before "yours" starts with an explicit ask phrase. Other actions close.
        def is_ask(clause):
            if clause[:5] == ["make", "it", "worth", "my", "while"]:
                return True
            if len(clause) >= 3 and clause[0] == "a" and clause[1] in ("touch", "bit", "little") and clause[2] == "more":
                return True
            if len(clause) >= 3 and clause[0] == "a" and clause[1] in ("little", "bit") and clause[2] in ("nearer", "closer"):
                return True
            if clause[:2] == ["meet", "me"] and len(clause) >= 3:
                if clause[2] == "halfway":
                    return True
                if clause[2] == "a" and len(clause) >= 4 and clause[3] in ("little", "bit") and clause[4:5] and clause[4] in ("nearer", "closer"):
                    return True
            if clause[:1] == ["come"]:
                rest = clause[1:]
                if rest[:1] == ["up"]:
                    rest = rest[1:]
                return len(rest) >= 3 and rest[0] == "a" and rest[1] in ("bit", "little", "touch") and rest[2] in ("nearer", "closer", "higher")
            if len(clause) >= 4 and clause[:2] == ["add", "a"] and clause[2] in ("bit", "little") and clause[3] == "more":
                return True
            if len(clause) >= 4 and clause[:2] == ["give", "me"] and (clause[2].isdigit() or clause[2] in NUMBERS) and "more" in clause[3:]:
                return True
            return False

        def yours_unconditional(cw):
            for j in range(len(cw)):
                if cw[j] not in ("is", "are", "s") or j + 1 >= len(cw) or cw[j + 1] != "yours":
                    continue
                if action != "counter":
                    return True
                prefix = cw[:j]
                cuts = [i for i, w in enumerate(prefix) if w in ("and", "if")]
                if cuts and is_ask(prefix[:cuts[-1]]):
                    continue
                return True
            return False
        if done_close or any(takes(cw) for cw in cw_all) or any(yours_unconditional(cw) for cw in cw_all):
            out.append("closes the deal")
    parts = re.search(r"^decided: (\S+)$", user, re.M).group(1).split("/")
    if len(parts) >= 3 and parts[1] in ("sell", "buy"):
        side, good = parts[1], parts[2]
        forms = {good, good + "s", good + "es"} | ({"loaf", "loaves"} if good == "bread" else set())

        def says(verbs):  # trader as subject: "I buy", "I'll sell", "I will give"
            return any(said[i] == "i" and ((i + 1 < len(said) and said[i + 1] in verbs)
                                           or (i + 2 < len(said) and said[i + 1] in ("ll", "will")
                                               and said[i + 2] in verbs)) for i in range(len(said)))

        def trader_takes(ws):  # trader taking: "I would take", "We will take", "I want to take", "I am going to take", "I will very happily take", "let me take", "glad to take"; not "take care" or "take good care"
            for i, w in enumerate(ws):
                if w != "take":
                    continue
                if i + 1 < len(ws) and ws[i + 1] == "care":
                    continue
                if i + 2 < len(ws) and ws[i + 2] == "care":
                    continue
                if i >= 1 and ws[i - 1] in ("i", "we"):
                    return True
                j = i - 1
                while j >= 0 and (ws[j] == "very" or ws[j].endswith("ly")):
                    j -= 1
                if j >= 1 and ws[j] in ("ll", "d", "will", "can", "would") and ws[j - 1] in ("i", "we"):
                    return True
                if j >= 1 and ws[j - 1:j + 1] == ["let", "me"]:
                    return True
                if i >= 3 and ws[i - 3] in ("i", "we") and ws[i - 2] == "want" and ws[i - 1] == "to":
                    return True
                if i >= 4 and ws[i - 4] in ("i", "we") and ws[i - 3] in ("am", "are") and ws[i - 2] == "going" and ws[i - 1] == "to":
                    return True
                if i >= 2 and ws[i - 1] == "to" and ws[i - 2] in ("glad", "happy"):
                    return True
            return False

        def yours_not_to_sell(cw):  # "yours to sell" is the right way round on a buy
            return any(cw[j] in ("is", "are", "s") and j + 1 < len(cw) and cw[j + 1] == "yours"
                       and not (j + 3 < len(cw) and cw[j + 2] == "to"
                                and cw[j + 3] in ("sell", "sells", "sold"))
                       for j in range(len(cw)))

        if side == "sell":
            swapped = says({"buy", "buys", "bought"}) or trader_takes(said)
        else:
            swapped = (says({"sell", "sells", "sold"})
                       or any(said[i] == "i" and ((i + 2 < len(said) and said[i + 1] in ("give", "gives", "gave")
                                                   and said[i + 2] in (forms | {"them", "it"}))
                                               or (i + 3 < len(said) and said[i + 1] in ("ll", "will")
                                                   and said[i + 2] in ("give", "gives", "gave")
                                                   and said[i + 3] in (forms | {"them", "it"})))
                       for i in range(len(said)))
                       or any(said[i] in forms and i + 2 < len(said) and said[i + 1] == "for"
                              and said[i + 2] == "you" for i in range(len(said)))
                       or any(said[i] == "here" and i + 2 < len(said) and said[i + 1] in ("are", "is")
                              and said[i + 2] == "your"
                              and ((i + 3 < len(said) and said[i + 3] in forms)
                                   or (i + 4 < len(said) and said[i + 3] in NUMBERS and said[i + 4] in forms))
                              for i in range(len(said)))
                       or (action == "accept" and (any(yours_not_to_sell(cw) for cw in cw_all)
                                                   or any(cw[i] == "take" and i + 1 < len(cw)
                                                          and cw[i + 1] in ("them", "it")
                                                          and not trader_takes(cw)
                                                          for cw in cw_all for i in range(len(cw))))))
        if swapped:
            out.append("swapped direction")
    if COINS & set(said) or PER_UNIT & set(said):
        out.append("coin or price word")
    own = COUNT_WORD.get(count)
    if any(w in NUMBERS and w != own for w in said):
        out.append("number not the decided count")
    goods = {g + e for g in GOODS for e in ("", "s", "es")}
    mine = [w for w in said if w not in goods]
    theirs = [w for w in words(line) if w not in goods]
    runs = {tuple(theirs[i:i + 4]) for i in range(len(theirs) - 3)}
    if any(tuple(mine[i:i + 4]) in runs for i in range(len(mine) - 3)) or (said and said == words(line)) \
            or any(words(c) == words(line) for c in say if words(c)):  # the game drops such a clause on its own
        out.append("copies the player line")
    return out


def prompt_differences(examples, prompts):
    """Examples whose system, user or history is not, byte for byte, what the game's builder wrote for their id.

    Prompt values may be (system, user) or (system, user, history) tuples (len 2 means history []),
    or dicts with system/user/history."""
    n = 0
    for e in examples:
        p = prompts.get(e.get("id"))
        if isinstance(p, dict):
            expected = (p.get("system"), p.get("user"), p.get("history") or [])
        elif isinstance(p, (tuple, list)) and len(p) == 3:
            expected = (p[0], p[1], p[2])
        elif isinstance(p, (tuple, list)) and len(p) == 2:
            expected = (p[0], p[1], [])
        else:
            expected = None
        if expected != (e.get("system"), e.get("d"), e.get("history") or []):
            n += 1
    return n


def rule_breaks(examples):
    """Examples whose target breaks a reply rule or is not the mood and clauses in `parsed`."""
    n = 0
    for e in examples:
        mood, say = e["parsed"]["mood"], e["parsed"]["say"]
        n += bool(e.get("target") != f"{mood}\n{'|'.join(say)}\n" or reply_faults(e["d"], mood, say))
    return n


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


def training_gates(train, val, gate_players, gate_replies=(), prompts=None):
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
    if prompts is not None:
        v = prompt_differences(train + val, prompts)
        rows.append(("d) prompts that differ from the game's, bytes", v, "0", v == 0))
        v = rule_breaks(train + val)
        rows.append(("e) targets breaking a reply rule", v, "0", v == 0))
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
    ap.add_argument("--prompts", required=True, help="rows of TraderTalkData.Build for the dataset's ids (id, system, user)")
    ap.add_argument("--generator-gates", help="the generator run's gates.json, for the two warnings")
    a = ap.parse_args(argv)
    train, val = (jsonl(os.path.join(a.dataset, s + ".jsonl")) for s in ("train", "val"))
    if not (train and val):
        sys.exit("empty train or val")
    sets = [gate_set(p) for p in a.gate_set]
    players, said = [s for p, _ in sets for s in p], [s for _, r in sets for s in r]
    prompts = {r["id"]: (r["system"], r["user"], r.get("history") or []) for r in jsonl(a.prompts)}
    rows, info = training_gates(train, val, players, said, prompts)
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
