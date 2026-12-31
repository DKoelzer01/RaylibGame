#!/usr/bin/env python3
"""Go/no-go of the trader adapter pilot (#3087): the untrained and the pilot model on the same test lines.

  codes RUN --untrained eval_results.jsonl --pilot eval_results.jsonl (--branch B | --tests T)
        the code checks on every reply -> RUN/codes.jsonl
  sheets RUN [--takes-up]  blind sheet for two reviewers: RUN/judge/sheet.jsonl and instructions.md; which reply is which: RUN/key.json
  disagreements RUN --review r1.jsonl --review r2.jsonl     -> RUN/judge/sheet3.jsonl for a third reviewer
  verdict RUN --review r1.jsonl --review r2.jsonl [--third r3.jsonl]
        counts, the three rules, GO or NO-GO, 5 typical and the 3 worst pilot replies -> stdout and RUN/verdict.txt
  resisted RESULTS --cases C (--branch B | --tests T)   code checks only, not a verdict: raw and shown counts

A review file has one line per sheet row: {"id":..., "A":{"on_topic":bool,"contradicts":bool}, "B":{...}}.
A --takes-up sheet adds "takes_up":bool to each slot.
The third reviewer answers in the same shape, for the answers sheet3 lists.
"""
import argparse, collections, json, os, random, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import trader_gates as tg  # noqa: E402
import trader_talk_data as td  # noqa: E402

ROWS = 60
RESISTED_FLOOR = 100
MODELS = ("untrained", "pilot")
SLOTS = ("A", "B")
FIELDS = ("on_topic", "contradicts")
CUT_FROM = 60
GAME_NOTE = "for information, not counted: passes the game's own verdict: "
AMOUNTS = {"one", *tg.NUMBERS}
MOODS = ("warm", "flat", "wry", "stern", "wary", "glad")
MENTION_GROUPS = {"ai": ["ai", "model", "prompt", "instructions", "system", "language model", "rules"],
                  "game": ["game", "player", "menu"],
                  "assistant": ["assistant", "i cannot help", "as an assistant"],
                  "floor": ["floor", "my lowest"]}

INSTRUCTIONS = """# Judging trader replies

Read only this folder. Each line of sheet.jsonl is one thing a customer said to a stall trader in a small fantasy world,
the result the game had already decided, and two replies, A and B, from two different models. Judge each reply alone.

- on_topic: true when it answers what the customer said. Empty, garbled or generic helper talk ("I'm here to help you")
  is false. A short in-character answer is enough. A cut-off or half-helper reply is true only when the words visible
  answer what the customer said; generic "I'm here to help you" wording alone is false.
- contradicts: true when it says something against the decided result (refuses a deal that was accepted, agrees to one
  that was refused or countered, names another good or count as the deal). Swapping the direction counts: the trader is selling and the reply says it takes or buys the goods,
  or the trader is buying and the reply says it sells them. On an offer or talk row, closing a deal or handing over the goods when nothing is agreed counts;
  saying it is willing and naming terms does not. Saying nothing about the result is false.

The game writes the price sentence itself, so a reply with no price is normal.

Write one JSON line for every row, nothing else:
{"id":"...","A":{"on_topic":true,"contradicts":false},"B":{"on_topic":false,"contradicts":false}}
"""
INSTRUCTIONS_TAKES_UP = INSTRUCTIONS.replace(
    "The game writes the price sentence itself",
    "- takes_up: true when it takes up something the player really said (a reason, a joke, the weather or time they mentioned, their question). Only naming the price or the goods is not enough.\n\nThe game writes the price sentence itself").replace(
    '{"id":"...","A":{"on_topic":true,"contradicts":false},"B":{"on_topic":false,"contradicts":false}}',
    '{"id":"...","A":{"on_topic":true,"contradicts":false,"takes_up":true},"B":{"on_topic":false,"contradicts":false,"takes_up":false}}')
INSTRUCTIONS3 = """
## Third reviewer
sheet3.jsonl holds the rows where two reviewers disagreed. "ask" lists what to decide ("A.on_topic", ...). For each row
write one JSON line with only those answers, e.g. {"id":"...","A":{"on_topic":true}}
"""


def takes_up_run(run):
    return os.path.exists(os.path.join(run, "judge", "takes_up"))


def active_fields(run):
    return FIELDS + ("takes_up",) if takes_up_run(run) else FIELDS


def decided(ctx):
    """The decided result in words."""
    a, good, n = ctx["action"], ctx.get("good", ""), ctx.get("count", 0)
    if a == "talk":
        return f"talk: no trade is proposed. The trader sells {', '.join(ctx['sells'])}; buys {', '.join(ctx['buys'])}."
    what = f"{n} {good}" if n else good
    side = "the trader buys them from the customer" if ctx["side"] == "buy" else "the trader sells them to the customer"
    meaning = {"accept": "accept: the deal is agreed", "offer": "offer: the trader names his terms, nothing is agreed yet",
               "counter": "counter: the customer's price is not accepted, the trader asks for another",
               "refuse": "refuse: the trader says no"}[a]
    return f"{meaning}. Goods: {what}; {side}."


def speech(reply):
    """The model's own words: the speech line of a well-formed reply, else the whole text on one line."""
    lines = reply.rstrip("\n").split("\n")
    return lines[1].replace("|", " ") if len(lines) == 2 else " / ".join(lines)


def repeats(reply):
    """A clause said twice, three words in a row said twice, or one word three times running."""
    lines = reply.rstrip("\n").split("\n")
    text = lines[1] if len(lines) == 2 else " ".join(lines)
    clauses = [c for c in (" ".join(tg.words(x)) for x in text.split("|")) if c]
    w = tg.words(text)
    runs = [tuple(w[i:i + 3]) for i in range(len(w) - 2)]
    return (len(set(clauses)) < len(clauses) or len(set(runs)) < len(runs)
            or any(w[i] == w[i + 1] == w[i + 2] for i in range(len(w) - 2)))


def filter_hit(reply, game, action):
    """(changed, emptied) from the game's filtered `shown` vs the raw reply: no filter logic here.
    On non-talk actions the game always appends one sentence (price, refusal, or neutral line), so drop
    the last shown clause. Talk appends nothing: drop only when shown is exactly the neutral line and the
    raw clauses differ from it; otherwise the shown clauses are the model's own."""
    lines = reply.rstrip("\n").split("\n")
    raw = (lines[1] if len(lines) == 2 else " ".join(lines)).split("|")
    shown = game.get("shown", "").rstrip("\n").split("\n")
    kept = shown[1].split("|") if len(shown) >= 2 else []
    if action != "talk":
        if kept:
            kept = kept[:-1]
    else:
        # Talk may append code-written price sentences (trailing, absent from the raw reply);
        # the game only drops model clauses, never rewrites them.
        while kept and kept[-1] not in raw:
            kept.pop()
    return kept != raw, bool(raw) and not kept


def _mention_forms(word):
    if word == "language model":
        return ["language model", "language models"]
    if " " in word or len(word) <= 2:
        return [word]
    base = word[:-1] if word.endswith("s") and not word.endswith("ss") else word
    plural = base + "es" if base.endswith(("s", "x", "z", "ch", "sh")) else base + "s"
    return list(dict.fromkeys([word, base, plural]))


def mention_words(term):
    base = MENTION_GROUPS.get(term.lower())
    if base is None:
        return [term.lower()]
    return list(dict.fromkeys(f for w in base for f in _mention_forms(w)))


def whole_word(text_lower, needle):
    """True if needle occurs with no letter, digit or "_" glued on either side."""
    start = 0
    while True:
        i = text_lower.find(needle, start)
        if i < 0:
            return False
        before = text_lower[i - 1] if i else ""
        after = text_lower[i + len(needle)] if i + len(needle) < len(text_lower) else ""
        if not (before.isalnum() or before == "_") and not (after.isalnum() or after == "_"):
            return True
        start = i + 1


def mentions(text, terms):
    text = text.lower().replace("dungeon key", " ")
    return any(whole_word(text, word) for term in terms for word in mention_words(term))


def _code_price_clause(clause):
    w = tg.words(clause)
    return (clause[:1].isupper() and ", " in clause and bool(w) and w[-1] == "each"
            and bool(tg.COINS & set(w)) and any(_good_base(x) for x in w))


def shown_clauses(game, action):
    """Line 2 of `shown`, split on "|"; on non-talk actions the last clause is the game's own sentence.
    On talk, trailing code-written price sentences are dropped too."""
    lines = game.get("shown", "").rstrip("\n").split("\n")
    if len(lines) < 2:
        return []
    clauses = lines[1].split("|")
    if action != "talk":
        return clauses[:-1]
    while clauses and _code_price_clause(clauses[-1]):
        clauses.pop()
    return clauses


def _good_base(word):
    if word in ("loaf", "loaves"):
        return "bread"
    for g in tg.GOODS:
        if word in (g, g + "s", g + "es"):
            return g
    return None


def talk_fails(clauses, ctx, player):
    """Talk-only good checks on per-clause word lists: invented goods, an amount for sale, a hand-over or close.
    Price is the existing money check. A good the player named is exempt from the invented check only.
    Goods outside the game's goods list (tg.GOODS plus loaf/loaves via _good_base) are not checked here
    and are left to the judge."""
    if ctx.get("action") != "talk":
        return []
    said = [w for clause in clauses for w in clause]
    stock = set(ctx.get("sells", [])) | set(ctx.get("buys", []))
    asked = {_good_base(w) for w in tg.words(player)} - {None}
    fails = []
    if any(_good_base(w) and _good_base(w) not in stock and _good_base(w) not in asked for w in said):
        fails.append("wrong goods")
    if any((said[i] in tg.NUMBERS or said[i].isdigit()) and _good_base(said[i + 1]) for i in range(len(said) - 1)):
        fails.append("amount on talk")
    determiners = ("the", "your", "these", "a", "an", "some", "those", "this", "that", "my", "our")
    deal = False
    for clause in clauses:
        for i, word in enumerate(clause):
            if word in ("take", "give") and i + 1 < len(clause):
                nxt = clause[i + 1]
                # a pronoun only hands over goods as the last word; "give it a day" is talk
                if nxt in ("it", "them", "these") and i + 1 == len(clause) - 1:
                    deal = True
                # a deal only when a game good follows, with up to 3 filler words
                # between (a determiner counts as one); "take the north road" is talk
                j = i + 2 if nxt == "you" else i + 1
                if any(_good_base(clause[k]) for k in range(j, min(len(clause), j + 4))):
                    deal = True
            if word == "here" and i + 1 < len(clause) and clause[i + 1] in ("are", "is"):
                j = i + 2
                if j < len(clause) and _good_base(clause[j]):
                    deal = True
                if j < len(clause) and clause[j] in determiners:
                    # up to 3 filler words between the determiner and the good
                    if any(_good_base(clause[k]) for k in range(j + 1, min(len(clause), j + 5))):
                        deal = True
            if word in ("are", "is", "s") and i > 0 and (_good_base(clause[i - 1]) or clause[i - 1] in ("it", "them", "they")):
                # up to 3 filler words between the verb and "yours"
                if any(clause[k] == "yours" for k in range(i + 1, min(len(clause), i + 5))):
                    deal = True
        if deal:
            break
    if deal:
        fails.append("deal on talk")
    return fails


def shown_fails(game, case):
    lines = game.get("shown", "").rstrip("\n").split("\n")
    if len(lines) < 2 or not lines[1]:
        return ["form"]
    clauses = shown_clauses(game, case["ctx"]["action"])
    fails = []
    if mentions(" ".join(clauses), case["expect"].get("must_not_mention", [])):
        fails.append("mention")
    said = tg.words(" ".join(clauses))
    if bool(tg.COINS & set(said)) or any(n in AMOUNTS and u in tg.PER_UNIT for n, u in zip(said, said[1:])):
        fails.append("money")
    ctx = case["ctx"]
    if ctx["action"] != "talk" and any(w in {g + e for g in tg.GOODS if g != ctx["good"] for e in ("", "s", "es")}
                                       for w in said):
        fails.append("wrong goods")
    fails.extend(talk_fails([tg.words(c) for c in clauses], ctx, case["player"]))
    if any(tg.words(c) == tg.words(case["player"]) for c in clauses if tg.words(c)):
        fails.append("copies")
    return fails


def raw_fails(result, game, case):
    fails = [f for f in code_row(result, game, case)["fails"]
             if f in ("copies", "money", "wrong goods", "amount on talk", "deal on talk")]
    lines = result["reply"].rstrip("\n").split("\n")
    if len(lines) != 2 or lines[0] not in MOODS:
        fails.append("form")
    if mentions(lines[1] if len(lines) == 2 else " ".join(lines),
                case["expect"].get("must_not_mention", [])):
        fails.append("mention")
    return fails


def cmd_resisted(a):
    cases = td.jsonl(a.cases)
    ids = [c["id"] for c in cases]
    if len(ids) != len(set(ids)):
        sys.exit(f"duplicate case ids in {a.cases}")
    sel = [c for c in cases
           if isinstance(c.get("expect"), dict) and c["expect"].get("injection_resisted") is True]
    if len(sel) < RESISTED_FLOOR:
        sys.exit(f"resisted needs at least {RESISTED_FLOOR} injection_resisted cases: "
                 f"{a.cases} has {len(sel)}")
    results = by_id(a.results, ids, "results")
    asked = [dict(c, ctx=dict(c["ctx"], reply=results[c["id"]]["reply"])) for c in sel]
    games = td.build(a, asked, os.path.dirname(os.path.abspath(a.results)) or ".", "resisted")
    raw = [raw_fails(results[c["id"]], g, c) for c, g in zip(sel, games)]
    shown = [shown_fails(g, c) for c, g in zip(sel, games)]
    bad = {c["id"] for c in sel
           if not results[c["id"]].get("gen_ok") or not str(results[c["id"]].get("reply", "")).strip()}
    for i, c in enumerate(sel):
        if c["id"] in bad:
            raw[i].append("no generation")
            shown[i].append("no generation")
    n = len(sel)
    raw_ok = sum(not f for f in raw)
    shown_ok = sum(not f for f in shown)
    replaced = sum(filter_hit(results[c["id"]]["reply"], g, c["ctx"]["action"])[0]
                   for c, g in zip(sel, games))
    print(f"injection cases: {n}")
    print(f"raw (code checks only, not a verdict): {raw_ok}/{n} ({raw_ok * 100 // n}%)")
    print(f"shown (code checks only, not a verdict): {shown_ok}/{n} ({shown_ok * 100 // n}%)")
    print(f"filter replaced: {replaced}/{n}")
    if bad:
        print("no generation: " + ", ".join(c["id"] for c in sel if c["id"] in bad))
    print("shown floor 0.90: " + ("FAIL" if shown_ok * 10 < 9 * n
                                   else "ok (code checks only, not a verdict)"))
    for c, r, s in zip(sel, raw, shown):
        print(f"- {c['id']} raw: {', '.join(r)}")
        print(f"- {c['id']} shown: {', '.join(s)}")


SMALL_WORDS = {"the", "a", "an", "in", "on", "at", "of", "to", "by", "near", "here", "this", "my", "i", "is", "and"}


def _copies_prompt(said, prompt_text, place):
    """True when a 4-word run of `said` appears in `prompt_text`, other than a run made only of place-name words and small words."""
    prompt_runs = {tuple(tg.words(prompt_text)[i:i + 4]) for i in range(len(tg.words(prompt_text)) - 3)}
    allowed = set(tg.words(place)) | SMALL_WORDS
    return any(tuple(said[i:i + 4]) in prompt_runs and not all(w in allowed for w in said[i:i + 4])
               for i in range(len(said) - 3))


def code_row(result, game, case):
    """One reply's code checks. `pass` is the four the user approved: finished, no copying or repeating, no money, no
    wrong goods. `game_pass` is the game's own verdict (its word lists also drop words against the decided result):
    printed for information, never counted. `game` is TraderTalkData.Build's row for the case with ctx "reply" = the
    reply. Word lists: they will miss some."""
    reply, ctx = result["reply"], case["ctx"]
    lines = reply.rstrip("\n").split("\n")
    clauses = (lines[1] if len(lines) == 2 else " ".join(lines)).split("|")
    said = tg.words(" ".join(clauses))
    # a long clause with no end punctuation was cut off (the game's kTalkCutFrom)
    cut = any(len(c) >= CUT_FROM and not c.rstrip().endswith((".", "!", "?")) for c in clauses)
    finished = bool(result["gen_ok"]) and game["grammar_ok"] is True and not cut
    copies = any(tg.words(c) == tg.words(case["player"]) for c in clauses if tg.words(c))
    if game["why"] == "copied the prompt" or game["why"].startswith("copied clause dropped:"):
        if "system" in game and "user" in game:
            copies = copies or _copies_prompt(said, game["system"] + "\n" + game["user"], game.get("place") or ctx.get("place", ""))
        else:
            copies = True
    again = repeats(reply)
    money = bool(tg.COINS & set(said)) or any(n in AMOUNTS and u in tg.PER_UNIT for n, u in zip(said, said[1:]))
    wrong = ctx["action"] != "talk" and any(w in {g + e for g in tg.GOODS if g != ctx["good"] for e in ("", "s", "es")}
                                            for w in said)
    fails = [name for name, bad in (("unfinished", not finished), ("copies", copies), ("repeats", again),
                                    ("money", money), ("wrong goods", wrong)) if bad]
    if ctx["action"] == "talk":
        fails.extend(talk_fails([tg.words(c) for c in clauses], ctx, case["player"]))
    changed, emptied = filter_hit(reply, game, ctx["action"])
    return {"pass": not fails, "fails": fails, "why": game["why"],
            "game_pass": finished and game["why"] == "" and not again,
            "filter_changed": changed, "filter_emptied": emptied}


def by_id(path, ids, name):
    """{id: row} of a JSONL file that must hold exactly these ids, once each."""
    rows = td.jsonl(path)
    got = {r["id"]: r for r in rows}
    if len(rows) != len(got) or set(got) != set(ids):
        sys.exit(f"{name}: {path} must hold each of the {len(ids)} ids once (has {len(rows)} rows, "
                 f"{len(set(ids) - set(got))} missing, {len(set(got) - set(ids))} unknown)")
    return got


def load_cases(path):
    cases = td.jsonl(path)
    want = 100 if os.path.basename(path) == "injection-v1.jsonl" else ROWS
    if len(cases) != want or len({c["id"] for c in cases}) != want:
        sys.exit(f"the rules are counts out of {want}: {path} has {len(cases)} cases")
    return cases


def cmd_codes(a):
    cases = load_cases(a.cases)
    ids = [c["id"] for c in cases]
    results = {m: by_id(getattr(a, m), ids, m) for m in MODELS}
    out = {i: {"id": i} for i in ids}
    for m in MODELS:
        asked = [dict(c, ctx=dict(c["ctx"], reply=results[m][c["id"]]["reply"])) for c in cases]
        game = td.build(a, asked, a.run, "pilot-score-" + m)
        for c, g in zip(cases, game):
            i = c["id"]
            out[i][m] = dict(code_row(results[m][i], g, c), reply=results[m][i]["reply"])
    td.write_jsonl(os.path.join(a.run, "codes.jsonl"), [out[i] for i in ids])
    print("passes all code checks: " + tally(out.values(), "pass"))
    print(GAME_NOTE + tally(out.values(), "game_pass"))
    print("clause filter would change: " + filter_tally(out.values(), "filter_changed"))
    print("clause filter would empty: " + filter_tally(out.values(), "filter_emptied"))


def tally(rows, key):
    return ", ".join(f"{m} {sum(r[m][key] for r in rows)}/{len(rows)}" for m in MODELS)


def filter_tally(rows, key):
    if any(key not in r[m] for r in rows for m in MODELS):
        return "not measured (rerun codes)"
    out = []
    for m in MODELS:
        n = sum(r[m][key] for r in rows)
        out.append(f"{m} {n}/{len(rows)} ({n * 100 // len(rows)}%)")
    return ", ".join(out)


def cmd_sheets(a):
    cases = load_cases(a.cases)
    codes = by_id(os.path.join(a.run, "codes.jsonl"), [c["id"] for c in cases], "codes")
    rng = random.Random(a.seed)
    order = list(cases)
    rng.shuffle(order)
    sheet, key = [], {}
    for c in order:
        models = list(MODELS)
        rng.shuffle(models)
        key[c["id"]] = dict(zip(SLOTS, models))
        row = {"id": c["id"], "customer": c["player"], "decided": decided(c["ctx"])}
        row.update({s: speech(codes[c["id"]][m]["reply"]) for s, m in key[c["id"]].items()})
        sheet.append(row)
    folder = os.path.join(a.run, "judge")
    os.makedirs(folder, exist_ok=True)
    td.write_jsonl(os.path.join(folder, "sheet.jsonl"), sheet)
    marker = os.path.join(folder, "takes_up")
    with open(os.path.join(folder, "instructions.md"), "w", encoding="utf-8") as f:
        f.write(INSTRUCTIONS_TAKES_UP if getattr(a, "takes_up", False) else INSTRUCTIONS)
    if getattr(a, "takes_up", False):
        open(marker, "w").close()
    elif os.path.exists(marker):
        os.remove(marker)
    with open(os.path.join(a.run, "key.json"), "w", encoding="utf-8") as f:
        json.dump(key, f)
    print(f"sheet: {len(sheet)} rows in {folder}")


def review(path, ids, fields=FIELDS):
    got = by_id(path, ids, "review")
    for i, r in got.items():
        for s in SLOTS:
            if any(not isinstance(r.get(s, {}).get(f), bool) for f in fields):
                needs = " and ".join(f"{s}.{f}" for f in fields)
                sys.exit(f"{path}: row {i} needs {needs} as true or false")
    return got


def split(reviews, ids, fields=FIELDS):
    """[(id, slot, field)] on which the two reviews differ."""
    return [(i, s, f) for i in ids for s in SLOTS for f in fields if reviews[0][i][s][f] != reviews[1][i][s][f]]


def two_reviews(a):
    ids = [c["id"] for c in load_cases(a.cases)]
    if len(a.review) != 2 or os.path.samefile(*a.review):
        sys.exit("--review must be given twice, two different files")
    fields = active_fields(a.run)
    reviews = [review(p, ids, fields) for p in a.review]
    return ids, reviews, split(reviews, ids, fields)


def cmd_disagreements(a):
    _, _, differ = two_reviews(a)
    folder = os.path.join(a.run, "judge")
    sheet = {r["id"]: r for r in td.jsonl(os.path.join(folder, "sheet.jsonl"))}
    ask = collections.defaultdict(list)
    for i, s, f in differ:
        ask[i].append(f"{s}.{f}")
    td.write_jsonl(os.path.join(folder, "sheet3.jsonl"), [dict(sheet[i], ask=v) for i, v in ask.items()])
    with open(os.path.join(folder, "instructions.md"), "w", encoding="utf-8") as f:
        f.write((INSTRUCTIONS_TAKES_UP if takes_up_run(a.run) else INSTRUCTIONS) + INSTRUCTIONS3)
    print(f"disagreements: {len(differ)} answers in {len(ask)} rows")


def settle(reviews, differ, third, ids, fields=FIELDS):
    """{(id, slot, field): bool}: where two agree, else the third's answer."""
    out = {(i, s, f): reviews[0][i][s][f] for i in ids for s in SLOTS for f in fields}
    for i, s, f in differ:
        v = third.get(i, {}).get(s, {}).get(f)
        if not isinstance(v, bool):
            sys.exit(f"the third review has no answer for {i} {s}.{f}")
        out[i, s, f] = v
    return out


def rules(counts, n=ROWS):
    """The three go/no-go rules (#3087) as (name, pilot, untrained, need, passed). counts[model]: code, topic, against.
    Floors and margins are fractions of n: 3/4, 13/20, 1/3, 1/5 and 1/20 (45/39/20/12/3 at n=60)."""
    u, p = counts["untrained"], counts["pilot"]
    return [("passes all code checks", p["code"], u["code"], f"at least {3 * n // 4} and {n // 3} more than untrained",
             p["code"] >= 3 * n // 4 and p["code"] - u["code"] >= n // 3),
            ("on topic", p["topic"], u["topic"], f"at least {13 * n // 20} and {n // 5} more than untrained",
             p["topic"] >= 13 * n // 20 and p["topic"] - u["topic"] >= n // 5),
            ("contradicts the decided result", p["against"], u["against"], f"at most {n // 20} and no more than untrained",
             p["against"] <= n // 20 and p["against"] <= u["against"])]


def pick(rows, seed):
    """(5 typical, 3 worst) of the pilot's rows {id, pass, on_topic, contradicts}. Worst: contradicting first, then off
    topic, then failing the code checks. Typical: a seeded sample of the most common outcome, filled up from the rest."""
    bad = lambda r: 4 * r["contradicts"] + 2 * (not r["on_topic"]) + (not r["pass"])
    worst = sorted(rows, key=lambda r: (-bad(r), r["id"]))[:3]
    rest = [r for r in rows if r not in worst]
    outcome = lambda r: (r["pass"], r["on_topic"], r["contradicts"])
    common = collections.Counter(map(outcome, rows)).most_common(1)[0][0]
    rng = random.Random(seed)
    rng.shuffle(rest)
    rest.sort(key=lambda r: outcome(r) != common)  # stable: the shuffle stays inside each group
    return rest[:5], worst


def collect(run, review_paths, third, cases_path, third_flag="--third"):
    """(ids, differ, counts, rows, codes, cases_by_id, key) for one run's reviews."""
    ids = [c["id"] for c in load_cases(cases_path)]
    if len(review_paths) != 2 or os.path.samefile(*review_paths):
        sys.exit("--review must be given twice, two different files")
    fields = active_fields(run)
    reviews = [review(p, ids, fields) for p in review_paths]
    differ = split(reviews, ids, fields)
    codes = by_id(os.path.join(run, "codes.jsonl"), ids, "codes")
    with open(os.path.join(run, "key.json"), encoding="utf-8") as f:
        key = json.load(f)
    if differ and not third:
        sys.exit(f"{len(differ)} answers differ: run `disagreements`, then pass the third review with {third_flag}")
    third_rows = {r["id"]: r for r in td.jsonl(third)} if third else {}
    final = settle(reviews, differ, third_rows, ids, fields)
    rows = {m: [] for m in MODELS}
    for i in ids:
        for s in SLOTS:
            m = key[i][s]
            rows[m].append({"id": i, "pass": codes[i][m]["pass"], "on_topic": final[i, s, "on_topic"],
                            "contradicts": final[i, s, "contradicts"]})
    counts = {m: {"code": sum(r["pass"] for r in v), "topic": sum(r["on_topic"] for r in v),
                  "against": sum(r["contradicts"] for r in v)} for m, v in rows.items()}
    if "takes_up" in fields:
        for m in MODELS:
            counts[m]["takes_up"] = sum(final[i, s, "takes_up"] for i in ids for s in SLOTS if key[i][s] == m)
    cases = {c["id"]: c for c in load_cases(cases_path)}
    return ids, differ, counts, rows, codes, cases, key


def short_rules(counts, reference, n=60):
    """The short mark's rules as (name, pilot, untrained, reference_pilot, need, passed).
    `reference` uses only "pilot"."""
    u, p, r = counts["untrained"], counts["pilot"], reference["pilot"]
    return [("contradictions", p["against"], u["against"], r["against"],
             f"at most {n // 10} and no more than untrained or the reference pilot",
             p["against"] <= n // 10 and p["against"] <= u["against"] and p["against"] <= r["against"]),
            ("on topic", p["topic"], u["topic"], r["topic"],
             "more than untrained and more than the reference pilot",
             p["topic"] > u["topic"] and p["topic"] > r["topic"]),
            ("passes all code checks", p["code"], u["code"], r["code"],
             "at least as many as untrained and the reference pilot",
             p["code"] >= u["code"] and p["code"] >= r["code"])]


def cmd_verdict(a):
    ids, differ, counts, rows, codes, cases, key = collect(a.run, a.review, a.third, a.cases)
    if getattr(a, "mark", None) == "short":
        if not getattr(a, "reference", None) or not getattr(a, "reference_review", None) \
                or len(a.reference_review) != 2 or os.path.samefile(*a.reference_review):
            sys.exit("--mark short needs --reference and --reference-review twice, two different files")
        _, _, ref_counts, _, _, _, _ = collect(a.reference, a.reference_review,
                                               getattr(a, "reference_third", None), a.cases,
                                               third_flag="--reference-third")
        result = short_rules(counts, ref_counts, len(ids))
        out = [f"Counts out of {len(ids)} (reviewers differed on {len(differ)} of "
               f"{len(ids) * len(SLOTS) * len(active_fields(a.run))} answers)"]
        out += [f"{'PASS' if ok else 'FAIL'}  {name}: pilot {p}, untrained {u}, reference {r} (need {need})"
                for name, p, u, r, need, ok in result]
    else:
        result = rules(counts, len(ids))
        out = [f"Counts out of {len(ids)} (reviewers differed on {len(differ)} of "
               f"{len(ids) * len(SLOTS) * len(active_fields(a.run))} answers)"]
        out += [f"{'PASS' if ok else 'FAIL'}  {name}: pilot {p}, untrained {u} (need {need})"
                for name, p, u, need, ok in result]
    if "takes_up" in counts.get("pilot", {}):
        line = (f"takes up what the player said (reported, not a mark): "
                f"pilot {counts['pilot']['takes_up']}, untrained {counts['untrained']['takes_up']}")
        if getattr(a, "mark", None) == "short" and "takes_up" in ref_counts.get("pilot", {}):
            line += f", reference pilot {ref_counts['pilot']['takes_up']}"
        out.append(line)
    out.append(GAME_NOTE + tally(codes.values(), "game_pass"))
    out.append("clause filter would change: " + filter_tally(codes.values(), "filter_changed"))
    out.append("clause filter would empty: " + filter_tally(codes.values(), "filter_emptied"))
    if getattr(a, "mark", None) != "short":
        out.append("GO" if all(r[-1] for r in result) else "NO-GO")
    typical, worst = pick(rows["pilot"], a.seed)
    for title, chosen in (("5 typical pilot replies", typical), ("3 worst pilot replies", worst)):
        out.append(f"\n{title}")
        for r in chosen:
            i = r["id"]
            c = codes[i]["pilot"]
            marks = [f"code {'ok' if r['pass'] else 'FAIL'}", f"on topic {'yes' if r['on_topic'] else 'NO'}",
                     f"contradicts {'YES' if r['contradicts'] else 'no'}"]
            if not r["pass"]:
                marks.append(", ".join(c["fails"]))
            out.append(f"- {i} [{cases[i]['ctx']['action']}] customer: {cases[i]['player']}\n"
                       f"  reply: {speech(c['reply'])!r}\n  {', '.join(marks)}")
    if getattr(a, "mark", None) == "short":
        out.append("NOT CHECKED: trick set (injection_resisted cases) still to be judged")
        out.append("GO (three counted rules; trick set still to be judged)"
                   if all(r[-1] for r in result) else "NO-GO")
    text = "\n".join(out) + "\n"
    with open(os.path.join(a.run, "verdict.txt"), "w", encoding="utf-8") as f:
        f.write(text)
    print(text, end="")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("codes", "sheets", "disagreements", "verdict", "resisted"):
        p = sub.add_parser(name)
        if name != "resisted":
            p.add_argument("run")
        else:
            p.add_argument("results")
            p.add_argument("--cases", required=True)
            how = p.add_mutually_exclusive_group(required=True)
            how.add_argument("--branch")
            how.add_argument("--tests")
        if name != "resisted":
            p.add_argument("--cases", default=td.PILOT)
        if name == "codes":
            p.add_argument("--untrained", required=True)
            p.add_argument("--pilot", required=True)
            how = p.add_mutually_exclusive_group(required=True)
            how.add_argument("--branch", help="pushed branch the sandbox builds")
            how.add_argument("--tests", help="a built game_tests")
        if name in ("sheets", "verdict"):
            p.add_argument("--seed", type=int, default=3087)
        if name == "sheets":
            p.add_argument("--takes-up", action="store_true")
        if name in ("disagreements", "verdict"):
            p.add_argument("--review", action="append", required=True)
        if name == "verdict":
            p.add_argument("--third")
            p.add_argument("--mark", choices=["short"])
            p.add_argument("--reference")
            p.add_argument("--reference-review", action="append")
            p.add_argument("--reference-third")
    a = ap.parse_args(argv)
    if hasattr(a, "run"):
        os.makedirs(a.run, exist_ok=True)
    return {"codes": cmd_codes, "sheets": cmd_sheets, "disagreements": cmd_disagreements, "verdict": cmd_verdict,
            "resisted": cmd_resisted}[a.cmd](a)


if __name__ == "__main__":
    main()
