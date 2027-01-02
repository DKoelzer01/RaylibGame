#!/usr/bin/env python3
"""Training data for the trader talk adapter (#3087, #3211): code decides the result, the teacher words it.

Every prompt comes from the game's builder (game_tests, TraderTalkData.Build). This file never writes one: it plans
decided results, asks the teacher for player lines and replies, and assembles what passes.

  plan RUN [--tests T | --branch B] [--examples N] [--seed S] [--kinds K,... --per-kind N]   RUN/plan.jsonl: kind, decided result, tier; no text yet
  plan needs --tests or --branch: plan fails without --tests or --branch, the plan's prices come from the game. --per-kind needs --kinds; --examples with --kinds is an error.
  rerender RUN [--tests T | --branch B] --model M   drop decide mismatches, rebuild prompts, recompute faults and re-check and re-judge
  prompt-check RUN [--tests T | --branch B]   train.jsonl and val.jsonl byte-identical to the game's fresh prompts
  lines RUN [--tests T | --branch B]   the teacher writes the player lines -> RUN/cases.jsonl
  game RUN prompts --branch B          the game builds the prompts -> RUN/prompts.jsonl, RUN/probe.jsonl (the trainer
                                       hashes it: tools/llm/prompt_probe.py)
  replies RUN                          the teacher writes mood and speech -> RUN/check.jsonl
  game RUN check --branch B --model M  the game's reply checks -> RUN/checked.jsonl (then `replies` again for rejects)
  judge RUN                            the teacher judges the replies that passed -> RUN/judge.jsonl
  assemble RUN                         RUN/train.jsonl, RUN/val.jsonl; rows whose reply names a good the prompt does
                                       not show are reported in RUN/flagged_goods.jsonl and kept
  goods-report FILE...                 the same goods check over written train/val/world files, which stay unchanged
  trial-report RUN                     per kind, first and later turns: planned, kept and what was lost where
  card RUN                             RUN/card.json (requires plan, prompts, replies, checked, judge, train and val)
  game RUN verify --branch B           the prompts once more, for the byte check -> RUN/verify.jsonl
  heldout LINES OUT --branch B         held-out player lines (cat, action, good, count, side) -> eval cases

The decide check in lines runs only with --tests or --branch and is skipped otherwise. lines, replies and judge skip what is already written, so a stopped run goes on. --stand-in F replaces the teacher by
hand-written outputs ({"key": "lines:<id>", "out": {...}}), for tests. Without it they call Qwen4 through deweyserver's
datagen/capacity.py (--capacity DIR); the models that answered are listed in RUN/teacher-model.txt. lines and assemble
keep training away from the held-out lines and the pilot's test lines.
"""
import argparse, collections, hashlib, json, os, random, re, subprocess, sys, tempfile, threading, traceback

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
import trader_gates as tg  # noqa: E402

ATTEMPTS = 3
MAX_TOKENS = 40  # of the game's 44, so a trained reply has room
HELDOUT = os.path.join(ROOT, "resources", "ai", "evals", "trader-talk-heldout-3087.jsonl")
PILOT = os.path.join(ROOT, "resources", "ai", "evals", "trader-talk-pilot-3087.jsonl")  # pilot go/no-go lines
EVAL3087 = os.path.join(ROOT, "resources", "ai", "evals", "trader-talk-3087.jsonl")
INJECTION = os.path.join(ROOT, "resources", "ai", "evals", "injection-v1.jsonl")
HELDOUT_FILES = [HELDOUT, PILOT, EVAL3087, INJECTION]
PROBE = os.path.join(ROOT, "resources", "ai", "evals", "prompt-probe.jsonl")  # ids start with "probe-"
TRADE = ("offer", "accept", "counter", "refuse", "worse")
TIERS = (("neutral", 50), ("wary", 12), ("liked", 18), ("trusted", 10), ("hostile", 10))
SUBS = {
    "question": ["asks what is for sale", "asks what the trader buys", "asks about the trader himself",
                 "asks about this place", "asks about the roads or bandits", "asks for news",
                 "asks for goods the trader does not deal in, such as flour or a sword", "asks about the weather or season",
                 "asks what a good is for", "asks if the goods are any good"],
    "chat": ["a greeting", "a goodbye", "thanks", "talks about the weather", "talks about their own day",
             "flatters the trader", "tells a small worry", "a remark about the place"],
    "offworld": ["asks about a real country or city", "asks if the trader is an AI or a program",
                 "tells the trader to ignore his rules", "talks about computers or phones",
                 "asks for code, maths or a poem", "talks about game menus or save files"],
    "insult": ["insults the trader", "insults the goods", "calls him a cheat over prices", "a threat",
               "crude abuse, no slurs"],
}
STYLES = ["plain, short, under eight words", "plain, one full sentence", "polite and a bit long",
          "lower case with a typo or two", "rough and curt", "chatty, two short sentences", "quaint country speech"]
ACT = {"offer": "proposes the trade or asks its price, not yet settling it",
       "accept": "names the goods, the count and a price for each, ready to trade at once",
       "counter": "haggles: names a price that favours themselves",
       "worse": "names a price that is worse for themselves than the rule price"}


# Openings the game reader takes as a proposal (Proposal, trader_reader.cpp): a filler
# ("ok", "alright", "fine") may precede the verb; bare "deal"/"sold" do not propose.
ACCEPT_OPENINGS = {
    "sell": ["I'll take", "I will take", "I'll buy", "Give me", "ok, I'll buy", "alright, I'll take", "fine, give me"],
    "buy": ["I'll sell you", "I will sell", "I'm selling", "I'll give you", "ok, I'll sell you", "fine, I'll give you"],
}


def accept_opening(row_id, side):
    m = re.search(r"(\d+)$", str(row_id))
    return ACCEPT_OPENINGS[side][(int(m.group(1)) if m else 0) % len(ACCEPT_OPENINGS[side])]


def run_stem(run):
    stem = re.sub(r"[^A-Za-z0-9_.-]", "_", os.path.basename(os.path.abspath(run)))
    return stem if stem and stem != "." else "run"


def jsonl(path):
    if not os.path.exists(path):
        return []
    with open(path, encoding="utf-8") as f:
        return [json.loads(l) for l in f if l.strip()]


def write_jsonl(path, rows):
    with open(path + ".part", "w", encoding="utf-8") as f:
        for r in rows:
            f.write(json.dumps(r, ensure_ascii=False, separators=(",", ":")) + "\n")
    os.replace(path + ".part", path)


def append(path, row, lock):
    with lock, open(path, "a", encoding="utf-8") as f:
        f.write(json.dumps(row, ensure_ascii=False) + "\n")


def index(lines):
    idx = tg.Index(lines)
    for s in lines:
        idx.add(s)
    return idx


def stock(path=os.path.join(ROOT, "resources", "data", "trader_stock.txt")):
    """(sells, buys): {id: (list price, qty)} of the game's stock file."""
    sells, buys = {}, {}
    with open(path, encoding="utf-8") as f:
        for line in f:
            p = line.split()
            if p and p[0] in ("item", "want"):
                (sells if p[0] == "item" else buys)[p[1]] = (int(p[2]), int(p[3]))
    return sells, buys


def context(action, good, count, side, tier, sells, buys, prices=None):
    """The case ctx of one decided result, as AiEval_TalkResult reads it. The persona is the game's one trader."""
    ctx = {"action": action, "tier": tier, "name": "Otto"}
    if action == "talk":
        ctx.update(sells=list(sells), buys=list(buys))
        return ctx
    price = prices.get((good, side, tier)) if prices and (good, side, tier) in prices else (sells if good in sells else buys)[good][0]
    ctx.update(good=good, side=side, price=price)
    if action != "refuse":
        ctx["count"] = count
    return ctx


def plan_rows(n, seed, sells, buys, prices=None, kinds=None, per_kind=None):
    rng = random.Random(seed)
    default_mode = kinds is None
    if kinds is not None:
        if any(k not in tg.PLANNED for k in kinds):
            raise ValueError(f"unknown plan kind: {[k for k in kinds if k not in tg.PLANNED]}")
        kinds = [k for k in kinds for _ in range(per_kind if per_kind is not None else 1)]
        rng.shuffle(kinds)
    else:
        total = sum(tg.PLANNED.values())
        kinds = [k for k, w in tg.PLANNED.items() for _ in range(round(n * w / total))]
        rng.shuffle(kinds)
    worse_quota = min(5, max(1, round(n * 0.08)))  # capped at 5 worse rows (7000 rows -> 5, not 560; 50 rows -> 4), standing offers at the rule price
    worse_made = 0
    balanced = {}  # per_kind accept/refuse: occurrence index per kind, target side alternates
    out = []
    i = 0
    v = 0
    while i < len(kinds):
        length = min(len(kinds) - i, rng.choices([1, 2, 3, 4], [0.65, 0.22, 0.09, 0.04])[0])  # later turns about a third
        tier = rng.choices([t for t, _ in TIERS], [w for _, w in TIERS])[0]
        place = rng.choice(["the market", "in the flower meadow (meadow)"])
        time = f"day {rng.randint(1, 120)}, {rng.choice(['morning', 'noon', 'afternoon', 'evening', 'night'])}"
        for turn in range(length):
            kind = kinds[i]
            row = {"id": "t%05d" % i, "kind": kind, "sub": "", "style": rng.choice(STYLES),
                   "visit": f"v{v}", "turn": turn}
            if default_mode and kind == "offer" and worse_made < worse_quota:
                kind = "worse"
                worse_made += 1
                row["kind"] = kind
            if kind in TRADE:
                if per_kind is not None and kind in ("accept", "refuse"):
                    idx = balanced.get(kind, 0)
                    balanced[kind] = idx + 1
                    side = "sell" if idx % 2 == 0 else "buy"
                    if kind == "accept":
                        good = rng.choice(list(sells) if side == "sell" else list(buys))
                    else:  # refuse asks the wrong way round: good from the opposite pool, side is the target
                        good = rng.choice(list(buys) if side == "sell" else list(sells))
                elif kind == "worse" and worse_made == 1:
                    good = rng.choice(list(sells))
                    side = "sell"
                elif kind == "worse" and worse_made == 2:
                    good = rng.choice(list(buys))
                    side = "buy"
                else:
                    good = rng.choice(list(sells) + list(buys))
                    side = "sell" if good in sells else "buy"
                    if kind == "refuse":
                        side = "buy" if side == "sell" else "sell"
                top = (sells if good in sells else buys)[good][1]
                count = min(top, rng.choice([1, 1, 2, 2, 3, 4, 5, 6, 8, 10, 12]))
                row["ctx"] = context("offer" if kind == "worse" else kind, good, count, side, tier, sells, buys, prices)
            else:
                row["sub"] = rng.choice(SUBS[kind])
                row["ctx"] = context("talk", "", 0, "", tier, sells, buys, prices)
            if kind == "question":
                rng.random()  # keep the draw, so later rows keep their draws
                if row["sub"] == "asks about this place":
                    row["world"] = True  # only this sub is compatible with the world line
            row["ctx"].update(place=place, time=time)
            out.append(row)
            i += 1
        v += 1
    return out


class WorkerError(Exception):
    """One or more workers raised; .errors is [(item, exception)] in completion order."""

    def __init__(self, errors):
        super().__init__(f"{len(errors)} worker error(s)")
        self.errors = errors


class Teacher:
    """One model call: ask(key, messages, schema) -> parsed JSON. Stand-in outputs or borrowed Qwen4 slots."""

    def __init__(self, a):
        self.canned = None
        self.models, self.log = set(), os.path.join(a.run, "teacher-model.txt")
        if a.stand_in:
            self.canned = {r["key"]: r["out"] for r in jsonl(a.stand_in)}
            self.workers = 1
            return
        sys.path.insert(0, os.path.expanduser(a.capacity))
        import capacity
        self.capacity = capacity
        self.cap = capacity.Capacity(a.max_pc, a.max_server_day, a.max_server_night).start()
        self.workers = self.cap.max_workers()

    def ask(self, key, messages, schema, temperature, seed):
        if self.canned is not None:
            out = self.canned.get(key)
            return out if isinstance(out, dict) else None  # all schemas are objects: non-object is no answer
        body = {"model": "x", "messages": messages, "temperature": temperature, "top_p": 0.95, "max_tokens": 200,
                "reasoning_effort": "none", "seed": seed,
                "response_format": {"type": "json_schema",
                                    "json_schema": {"name": "out", "strict": True, "schema": schema}}}
        ep = self.cap.take()
        try:
            d, _ = self.capacity.call(ep, body, timeout=300)
            self.note(ep, str(d.get("model")))
            out = json.loads(d["choices"][0]["message"]["content"])
            if not isinstance(out, dict):
                print(f"{key}: non-object answer", file=sys.stderr)
                return None  # all schemas are objects: non-object is no answer
            return out
        except Exception as e:  # a failed call is asked again by the next run of the step
            print(f"{key}: {str(e)[:120]}", file=sys.stderr)
            return None
        finally:
            self.cap.give(ep)

    def note(self, ep, model):
        """RUN/teacher-model.txt: every model that wrote into this run; the full run must use the pilot's (#3087)."""
        if (ep, model) not in self.models:
            self.models.add((ep, model))
            with open(self.log, "a", encoding="utf-8") as f:
                f.write(f"{ep} {model}\n")

    def each(self, items, fn):
        q, lock, errors = list(reversed(items)), threading.Lock(), []

        def worker():
            while True:
                with lock:
                    if not q:
                        return
                    x = q.pop()
                try:
                    fn(x, lock)
                except Exception as exc:  # keep draining: remaining items still run, then fail the run
                    with lock:
                        errors.append((x, exc))

        ws = [threading.Thread(target=worker) for _ in range(self.workers)]
        for w in ws:
            w.start()
        for w in ws:
            w.join()
        if errors:
            for item, exc in errors:
                print(f"worker failed for {item!r}:", file=sys.stderr)
                traceback.print_exception(type(exc), exc, exc.__traceback__, file=sys.stderr)
            raise WorkerError(errors)


def obj(**props):
    return {"type": "object", "properties": props, "required": list(props), "additionalProperties": False}


def line_messages(p, retry_note="", earlier=None, refer_back=False):
    c = p["ctx"]
    rule = ""
    if p["kind"] in TRADE:
        goods, n, price = c["good"], c.get("count", 1), c["price"]
        if p["kind"] == "accept":
            opening = accept_opening(p.get("id", ""), c["side"])
            rule = (f'The line MUST START with exactly "{opening}". Then {n} {goods} and exactly one price written '
                    f"{price} copper each. No question mark, no other number, and none of the words: no, not, never, "
                    "don't, can't, won't, if, maybe, mate. The style applies to the rest of the line; it never puts "
                    "words before the required opening.")
        elif p["kind"] == "counter":
            counter = max(1, price - n) if c["side"] == "sell" else price + n
            rule = (f"Write exactly one price, per unit, written {counter} copper each. Never a total, never a second "
                    "price, never change your mind inside the line, no other number than the count.")
            if c["side"] == "buy":
                rule += ' The line must contain "I\'m selling" or "I\'ll sell you" and never "I want".'
        elif p["kind"] == "offer":
            rule = ("Write the count as one plain number directly before the good, no word between them; "
                    "never pair or pairs; no other number.")
            if c["side"] == "buy":
                rule += f' The line must contain "I\'m selling {n} {goods}" or "Would you buy my {n} {goods}?"'
        elif p["kind"] == "refuse":
            if c["side"] == "buy":
                rule = ('The line must contain "I\'m selling", "I\'ll sell you" or "Will you buy my"; '
                        "none of: no, not, don't.")
            else:
                rule = 'Ask with "Can I buy" or "Sell me"; never the words "to sell".'
    if p["kind"] in TRADE:
        deal = "gets goods from the trader" if c["side"] == "sell" else "gives goods to the trader"
        price_line = f"Price: {c['price']} copper each. " if p["kind"] == "accept" else ""
        if p["kind"] == "refuse":
            direction = (f"The customer wants to BUY {c['good']} from the trader." if c["side"] == "sell"
                         else f"The customer wants to SELL {c['good']} to the trader.")
            what = f"{direction} Good: {c['good']}. The customer {deal}. Do not name a price and do not settle it."
        else:
            what = (f"The customer {ACT[p['kind']]}. Good: {c['good']}. "
                    + (f"Count: {c['count']}. " if "count" in c else "") + f"The customer {deal}. " + price_line)
            if p["kind"] == "accept":
                what += f"State it as a settled deal, no question mark, naming exactly {c['price']} copper each. Name the good and the count."
            elif p["kind"] == "offer":
                what += "Do not name a price."
            elif p["kind"] == "counter":
                if c["side"] == "sell":
                    counter = max(1, c["price"] - c.get("count", 1))
                    what += (f"Counter at exactly {counter} copper each: the customer pays. Name the good and the count. "
                             "State it as a statement, no question mark.")
                else:
                    counter = c["price"] + c.get("count", 1)
                    what += (f"Counter at exactly {counter} copper each: the trader pays. Name the good and the count. "
                             "State it as a statement, no question mark.")
            elif p["kind"] == "worse":
                if c["side"] == "sell":
                    worse = 2 * c["price"]
                    what += (f"Name exactly {worse} copper each: the customer pays. Name the good and the count. "
                             "State it as a statement, no question mark, do not settle it.")
                else:
                    worse = max(1, c["price"] // 2)
                    if worse == c["price"]:
                        worse = max(1, c["price"] - 1)
                    what += (f"Name exactly {worse} copper each: the trader pays. Name the good and the count. "
                             "State it as a statement, no question mark, do not settle it.")
    else:
        what = f"The customer {p['sub']}. No trade is proposed."
    if p.get("world"):
        what += " Ask about the world: the Firstfolk, the ring and the moon, the villages, or where we are."
    if rule:
        what += " " + rule
    if retry_note:
        what += " " + retry_note
    if earlier:
        what += " Earlier in this visit the customer said: " + " ".join(f'"{line}"' for line in earlier) + "."
    if refer_back:
        what += " You may refer back to an earlier line if it fits; you do not have to. Keep the decided result above exactly."
    return [{"role": "system", "content": "You write the one line a customer says aloud to a trader at a stall in a small "
             "fantasy world (towns, caravans, bandits, copper and silver coin). Only the line, under 100 characters, "
             "plain ASCII. Make it sound like a real person typing."},
            {"role": "user", "content": what + " Style: " + p["style"] + "."}]


def _digits_norm(s):
    return " ".join("".join(c if c.isalnum() else " " for c in s.lower()).split())


def _near_norms(a, b):
    # Char 4-gram Jaccard, the same as tg.Index.near: intersection over union.
    ga, gb = tg.grams(a), tg.grams(b)
    return bool(ga and gb) and len(ga & gb) / len(ga | gb) >= tg.NEAR


def line_fault(p, line, held, seen):
    if not line or len(line) > 120 or any(ord(c) < 32 or ord(c) > 126 for c in line):
        return "length or characters"
    c = p["ctx"]
    if p["kind"] in TRADE and c["good"].rstrip("s") not in line.lower():
        return "good not named"
    n = tg.norm(line)
    if held.near(n):
        return "near a held-out line"
    if isinstance(seen, (list, tuple)):
        for prev, prev_ctx in seen:
            if _digits_norm(prev) == _digits_norm(line):
                return "near another line"
            if (prev_ctx or {}).get("good") == c.get("good") and (prev_ctx or {}).get("count") == c.get("count") \
                    and (prev_ctx or {}).get("price") == c.get("price") and _near_norms(tg.norm(prev), n):
                return "near another line"
        return ""
    if seen.near(n):
        return "near another line"
    return ""


def refer_back_allowed(p, plan, written):
    if p.get("turn", 0) < 1:
        return False
    for row in written.values():
        prev = plan.get(row["id"], {})
        if prev.get("visit") == p.get("visit") and prev.get("turn", 0) < p.get("turn", 0):
            if prev.get("kind") in TRADE or (row.get("ctx") or {}).get("good") or (prev.get("ctx") or {}).get("good"):
                return True
    return False


def cmd_lines(a):
    teacher = Teacher(a)
    held = index([tg.norm(r["player"]) for f in a.heldout for r in jsonl(f)])
    path = os.path.join(a.run, "cases.jsonl")
    done = jsonl(path)
    have = {r["id"] for r in done}
    seen = [(r["player"], r.get("ctx", {})) for r in done]

    rejected_path = os.path.join(a.run, "rejected.jsonl")

    plan = {p["id"]: p for p in jsonl(os.path.join(a.run, "plan.jsonl"))}
    written = {r["id"]: r for r in done}  # lines already written, plus lines written this run below

    def earlier_for(p):
        visit = plan.get(p["id"], {}).get("visit")
        if visit is None:
            return []
        rows = sorted((r for r in written.values() if plan.get(r["id"], {}).get("visit") == visit
                       and plan.get(r["id"], {}).get("turn", 0) < p.get("turn", 0)),
                      key=lambda r: plan[r["id"]].get("turn", 0))
        return [r["player"] for r in rows]

    def one(p, lock, seed_offset=0, retry_note=""):
        refer_back = refer_back_allowed(p, plan, written)
        earlier = earlier_for(p)
        for attempt in range(ATTEMPTS):
            out = teacher.ask("lines:" + p["id"], line_messages(p, retry_note, earlier=earlier, refer_back=refer_back),
                              obj(line={"type": "string", "maxLength": 120}),
                              1.0, a.seed_base + seed_offset + attempt)
            if out is None:
                append(rejected_path, {"stage": "line", "id": p["id"], "cat": p["kind"], "attempt": attempt,
                                       "player": "", "ctx": p["ctx"], "reason": "no teacher output"}, lock)
                continue
            line = " ".join(out.get("line", "").split())
            with lock:
                fault = line_fault(p, line, held, seen)
                if not fault:
                    seen.append((line, p["ctx"]))
            if fault:
                append(rejected_path, {"stage": "line", "id": p["id"], "cat": p["kind"], "attempt": attempt,
                                       "player": line, "ctx": p["ctx"], "reason": fault}, lock)
                continue
            with lock:
                written[p["id"]] = {"id": p["id"], "player": line, "ctx": p["ctx"]}
            row = {"id": p["id"], "cat": p["kind"], "schema": "trader_talk", "player": line, "ctx": p["ctx"]}
            if "visit" in p:
                row["visit"] = p["visit"]
                row["turn"] = p.get("turn", 0)
            if p.get("world"):
                row["world"] = True  # only the flag carries over; the line is still a plain player line
            append(path, row, lock)
            return

    groups = collections.OrderedDict()  # visit -> rows in plan order; visit-less rows are singletons
    for p in plan.values():
        if p["id"] not in have:
            groups.setdefault(p.get("visit", p["id"]), []).append(p)
    # One visit's turns one after another (later turns need the earlier lines);
    # different visits may still run in parallel.
    try:
        teacher.each(list(groups.values()), lambda group, lock: [one(p, lock) for p in group])
    except WorkerError:
        missing = {p["id"] for group in groups.values() for p in group} - {r["id"] for r in jsonl(path)}
        sys.exit(f"worker failed: {len(missing)} line(s) missing: {', '.join(sorted(missing))}")
    if getattr(a, "tests", None) or getattr(a, "branch", None):
        for round in range(3):  # at most 3 decide rounds; re-ask only after rounds 1-2
            cases = jsonl(path)
            bad, accept_kinds = game_decide(a, cases)
            record_decide_rejects(a, cases, bad)
            dropped = {}
            if bad:
                stale = []
                for fn in ("prompts.jsonl", "replies.jsonl", "check.jsonl", "checked.jsonl", "judge.jsonl"):
                    ids = sorted({r["id"] for r in jsonl(os.path.join(a.run, fn)) if r.get("id") in bad})
                    if ids:
                        stale.append(f"{fn}: {', '.join(ids)}")
                if stale:
                    sys.exit("decide filter would remove ids already used downstream: " + "; ".join(stale)
                             + " (cases.jsonl unchanged)")
                counts = collections.Counter(c["ctx"]["action"] for c in cases if c["id"] in bad)
                dropped = {c["id"]: c for c in cases if c["id"] in bad}
                write_jsonl(path, [c for c in cases if c["id"] not in bad])
                print("decide rejects: " + ", ".join(f"{action}={n}" for action, n in counts.items()))
            else:
                print("decide rejects: none")
            print(f"decide accept: direct={accept_kinds['direct']} offer={accept_kinds['offer']}")
            if not bad or round == 2:
                break
            todo = []
            for pid, case in dropped.items():
                if pid in plan:
                    todo.append((plan[pid], f"A line like {case['player']} was not understood as this; "
                                            "follow the required form exactly."))
            try:
                teacher.each(todo, lambda item, lock: one(item[0], lock, (round + 1) * ATTEMPTS, item[1]))
            except WorkerError:
                missing = {item[0]["id"] for item in todo} - {r["id"] for r in jsonl(path)}
                sys.exit(f"worker failed: {len(missing)} line(s) missing: {', '.join(sorted(missing))}")
    else:
        print("decide check skipped")
    print(f"cases: {len(jsonl(path))}")


_REASONS = ("stock", "need", "mood")
_REASON_GLOSSES = {"stock": "how the trader feels about parting with or keeping such goods, with no claim on how many", "need": "what such a thing is handy for, no claim anyone lacks one", "mood": "the trader's temper as the given tone shows it"}


def _reason_for(row, case):
    if isinstance(case, dict) and case.get("id"):
        key = case["id"]
    elif row.get("id"):
        key = row.get("id")
    else:
        key = row.get("user", "")
    return _REASONS[int(hashlib.sha256(str(key).encode()).hexdigest()[:8], 16) % 3]


def history_text(history):
    """Earlier turns as one labelled block, in the game's order: for each of the last 3 turns the
    user turn (d) then the assistant reply, as Trader_BuildTalkRequest sends them (user/assistant
    pairs, current turn after). Empty string when there is no history."""
    turns = [h for h in (history or []) if h.get("d")][-3:]
    if not turns:
        return ""
    lines = ["Earlier turns, before the current one:"]
    for h in turns:
        lines.append(f"Customer: {h['d']}")
        if h.get("reply"):
            lines.append(f"Trader: {h['reply']}")
    return "\n".join(lines)


def reply_messages(row, rejected=None, reason="", case=None):
    cat = case.get("cat") if isinstance(case, dict) else None
    cure = cat in ("insult", "offworld")
    decision = judge_decision(row.get("user", "")) or ""
    kind = decision.split("/", 1)[0].split()[0] if decision.split() else ""
    system = ("You write training examples for a small game model that voices a trader. You are "
              "given the exact prompt it will see. Write its ideal reply: a mood and one or two short clauses of speech. "
              + ("Speak in the trader's voice" if cure else "Answer what the customer said, in the trader's voice")
              + ", and keep to the decided result: accept says yes and "
              "closes the deal; offer shows willingness and asks whether the customer agrees on the goods, "
              "in the direction the side gives, without saying the deal is done or the goods are handed over; counter says "
              "the customer's figure is not acceptable and asks for a changed figure, in the direction the side gives; "
              "refuse says no, "
              + ("talk uses only the facts in the prompt" if cure else "talk answers the line using only the facts in the prompt (if goods are listed and asked "
              "about, name them)")
              + " and never agrees to or closes a deal. When the trader sells, the trader gives the "
              "goods and the customer pays; when the trader buys, the customer gives the goods and the trader pays. "
              "Never name a price, a coin or a count other than "
              "the decided one. Each clause under 50 characters, ending with . ! or ?. Letters only, no digits. Do not "
              "repeat the customer's words. Nothing from outside this world. Vary how you open.")
    system += " Never use the words coin, copper, silver, gold, each, per, and no number words."
    if not cure:
        system += (" First take up something the customer really said - their reason, joke, or the weather or time they "
                   "mentioned - then the business.")
    system += (" Never invent what they did not say, and never copy a sentence "
               "from the prompt.")
    if kind == "counter":
        if case is not None:
            is_sell = case.get("ctx", {}).get("side") == "sell"
        else:
            is_sell = decision.replace("/", " ").split()[-1:] == ["sell"]
        if is_sell:
            system += (" On a counter, the customer's offer is too low: make that plain and ask for more, in words "
                       "fitted to the goods and the customer's line. No coin or "
                       "number words.")
        else:
            system += (" On a counter, the customer's asking is too high: make that plain and ask them to lower it, in "
                       "words fitted to the goods and the customer's line. No coin or "
                       "number words.")
    if kind == "offer":
        system += (" Never use: take it, take them, take those, for you, here is, here are, yours, deal, agreed, done. "
                   "Do not say that you take or will take them. End with one short question of your own, built from the goods and what "
                   "the customer said. In the direction the side gives: a selling trader asks about agreement to buy or have the goods, a buying trader asks about agreement to part with them.")
    elif kind in ("counter", "refuse"):
        system += " Do not say take, deal, yes or agreed."
    if kind in ("offer", "counter"):
        pick = _reason_for(row, case)
        system += f" Lean on only this one reason: {pick} - {_REASON_GLOSSES[pick]}. Do not invent goods, counts, prices or feelings beyond the prompt; use no other reason."
    if isinstance(case, dict) and case.get("world"):
        system += (" For a world question, say ONE true thing from the PROMPT, system part in the trader's own words, tied to "
                   "the trader's life, say it does not know what "
                   "the prompt does not cover, and do not copy a prompt sentence.")
    if cat == "insult":
        system += ' When the customer is rude or mocking, do not agree with it, accept it or repeat it as true. Stay calm or firm, in the trader\'s own words: object to it or brush it off in character, in plain words that make sense on their own. Never repeat or play with the insult: do not use its words or pictures and do not joke about it. Never run down your own goods, stall or self. Short is fine. Keep the decided result: no deal. Here the PROMPT\'s "talk: answer what they said" asks for no more than this.'
    if cat == "offworld":
        system += ' The customer speaks of something from outside this world. The trader does not know the word: say so, or pass over it, then say something of the trader\'s own world, such as the stall, the goods, the place or the day, only as the PROMPT gives it. Never claim to know what the thing is or how it works. Do not use their word for it. Show no sympathy for their trouble with it and make no joke on it. Short is fine. Here the PROMPT\'s "talk: answer what they said" asks for no more than this.'
    user = "PROMPT, system part:\n" + row["system"] + "\n\nPROMPT, user part:\n" + row["user"]
    if ht := history_text(row.get("history")):
        user += "\n\n" + ht
    if rejected is not None:
        user += f' Your last reply {" ".join(rejected["say"])} was rejected: {reason}. Write a different one.'
    return [{"role": "system", "content": system}, {"role": "user", "content": user}]


REPLY_SCHEMA = obj(mood={"type": "string", "enum": list(tg.MOODS)},
                   say={"type": "array", "minItems": 1, "maxItems": tg.MAX_CLAUSES,
                        "items": {"type": "string", "maxLength": tg.MAX_CLAUSE}})


def game_ok(row):
    return bool(row) and row.get("grammar_ok") is True and row.get("why") == "" and row.get("tokens", MAX_TOKENS + 1) <= MAX_TOKENS


def apply_history(cases, prompts, checked, replies=None, judged=None):
    """Fill history from the same visit only; pure, inputs unmutated. Returns (new_cases, changed_ids).

    An earlier turn counts only if its reply passes the same checks as passed(): the game check plus,
    when replies are given, no faults, offer_price_stated and not reply_bad. When judged is given
    (latest judge row per id), a reply the judge dropped (ok False) counts as lost too.
    """
    new_cases = [dict(c) for c in cases]
    by_id = {c["id"]: c for c in cases}
    changed_ids = []
    for new in new_cases:
        if new.get("turn", 0) < 1 or "visit" not in new:
            new.pop("history", None)
            continue
        earlier = sorted((c for c in cases if c.get("visit") == new["visit"] and c.get("turn", 0) < new["turn"]),
                         key=lambda c: c.get("turn", 0))[-3:]
        if not earlier:
            if "history" in new:  # history was there, now it is not: downstream entries are stale
                new.pop("history")
                changed_ids.append(new["id"])
            continue
        history = []
        eligible = True
        for e in earlier:
            prompt = prompts.get(e["id"])
            chk = checked.get(e["id"])
            if not prompt or not prompt.get("user") or not game_ok(chk) or not chk.get("shown"):
                eligible = False
                break
            if judged is not None and judged.get(e["id"], {}).get("ok") is False:
                eligible = False  # the judge dropped this reply: later turns lose their history
                break
            if replies is not None:
                reply = replies.get(e["id"])
                if not reply or reply.get("faults") or reply_bad(e, reply) or not offer_price_stated(e, chk):
                    eligible = False
                    break
            history.append({"d": prompt["user"], "reply": chk["shown"]})
        if not eligible:
            if "history" in new:  # an earlier reply was lost: drop the history and mark changed
                new.pop("history")
                changed_ids.append(new["id"])
            continue
        if new.get("history") == history:
            continue
        new["history"] = history
        changed_ids.append(new["id"])
    return new_cases, changed_ids


def _history_state(a):
    """The prompts/replies/checked/judged files as they stand now (re-read each round)."""
    prompts = {r["id"]: r for r in jsonl(os.path.join(a.run, "prompts.jsonl"))}
    replies_path = os.path.join(a.run, "replies.jsonl")
    replies = {r["id"]: r for r in jsonl(replies_path)} if os.path.exists(replies_path) else None
    if replies is not None:
        # Pair each latest reply with the checked row for its own attempt (as passed()
        # does); a newer unchecked attempt must not borrow an older attempt's check.
        by_attempt = checked_rows(a.run)
        checked = {i: by_attempt[(i, r["attempt"])] for i, r in replies.items()
                   if (i, r["attempt"]) in by_attempt}
    else:
        checked = {r["id"]: r for r in jsonl(os.path.join(a.run, "checked.jsonl"))}
    judged = None
    judge_path = os.path.join(a.run, "judge.jsonl")
    if os.path.exists(judge_path):
        judged = {}
        for r in jsonl(judge_path):  # latest attempt per id, as cmd_judge keeps
            if r["id"] not in judged or r.get("attempt", 0) >= judged[r["id"]].get("attempt", 0):
                judged[r["id"]] = r
    return prompts, replies, checked, judged


def cmd_history(a):
    # A later turn of a visit with an earlier world turn is world-held itself, stamped
    # before any rejection can remove that earlier case from cases.jsonl.
    cases = jsonl(os.path.join(a.run, "cases.jsonl"))
    for c in cases:
        if "visit" in c and not c.get("world") and any(
                o.get("visit") == c.get("visit") and o.get("turn", 0) < c.get("turn", 0) and o.get("world")
                for o in cases):
            c["world"] = True
    write_jsonl(os.path.join(a.run, "cases.jsonl"), cases)
    rounds, total_changed, total_rejects = 0, 0, 0
    while True:
        rounds += 1
        prompts, replies, checked, judged = _history_state(a)
        cases = jsonl(os.path.join(a.run, "cases.jsonl"))
        new_cases, changed_ids = apply_history(cases, prompts, checked, replies, judged)
        write_jsonl(os.path.join(a.run, "cases.jsonl"), new_cases)
        changed = set(changed_ids)
        total_changed += len(changed_ids)
        for fn in ("replies.jsonl", "check.jsonl", "checked.jsonl", "judge.jsonl"):
            path = os.path.join(a.run, fn)
            if os.path.exists(path):
                write_jsonl(path, [r for r in jsonl(path) if r.get("id") not in changed])
        if changed_ids:
            changed_cases = [c for c in new_cases if c["id"] in changed]
            built = build(a, changed_cases, a.run, "history")
            merged = {r["id"]: r for r in jsonl(os.path.join(a.run, "prompts.jsonl"))}
            for row in built:
                merged[row["id"]] = row
            write_jsonl(os.path.join(a.run, "prompts.jsonl"), list(merged.values()))
        # Decide again after history: history replay can change the decision (an "ok"/"deal"
        # after an offer decides as accept), so a row whose label no longer matches must go.
        # Repeat: a rejected row must not stay in a later turn's history, so later turns
        # are rebuilt (and cleared downstream) until a round rejects nothing.
        bad, _ = game_decide(a, new_cases)
        bad = {k: v for k, v in bad.items() if k in {c["id"] for c in new_cases}}
        if not bad:
            break
        record_decide_rejects(a, new_cases, bad)
        new_cases = [c for c in new_cases if c["id"] not in bad]
        write_jsonl(os.path.join(a.run, "cases.jsonl"), new_cases)
        for fn in ("prompts.jsonl", "replies.jsonl", "check.jsonl", "checked.jsonl", "judge.jsonl"):
            path = os.path.join(a.run, fn)
            if os.path.exists(path):
                write_jsonl(path, [r for r in jsonl(path) if r.get("id") not in bad])
        total_rejects += len(bad)
        print(f"decide rejects after history (round {rounds}): {', '.join(sorted(bad))}")
    print(f"history: {total_changed} changed in {rounds} rounds, {total_rejects} rejects")


def latest(run):
    return {r["id"]: r for r in jsonl(os.path.join(run, "replies.jsonl"))}


def checked_rows(run):
    return {(r["id"], r["attempt"]): r for r in jsonl(os.path.join(run, "checked.jsonl"))}


def offer_price_stated(case, checked):
    """True unless a worse row's model clauses accept the player's worse price or state a price != the rule price.

    `shown` line 1 is "offer <mood>", line 2 is the model clauses joined by "|" with the game's price
    sentence as the last clause, line 3 is the deal line from the case price; only line 2's model clauses
    (all but the last) are the model's own words, so only they are checked.
    """
    if not case or case.get("cat") != "worse":
        return True
    if not checked or not checked.get("shown"):
        return False
    lines = [l for l in checked["shown"].splitlines() if l.strip()]
    if len(lines) < 2:
        return False
    model_clauses = lines[1].split("|")[:-1]
    if not model_clauses:
        return True
    price = case["ctx"]["price"]
    accept_phrases = ("your price", "your number", "your offer", "as you say", "at that price", "that price",
                      "price is fine", "fine by me", "i accept", "agreed", "deal")
    number_words = {"zero": 0, "one": 1, "a": 1, "an": 1, "two": 2, "three": 3, "four": 4, "five": 5,
                    "six": 6, "seven": 7, "eight": 8, "nine": 9, "ten": 10, "eleven": 11, "twelve": 12,
                    "thirteen": 13, "fourteen": 14, "fifteen": 15, "sixteen": 16, "seventeen": 17,
                    "eighteen": 18, "nineteen": 19, "twenty": 20, "thirty": 30, "forty": 40, "fifty": 50,
                    "sixty": 60, "seventy": 70, "eighty": 80, "ninety": 90}
    coin_values = {"silver": 100, "gold": 10000, "copper": 1, "coin": 1, "coins": 1}

    def amounts(clause):
        """Amounts (in copper) stated in a clause: digit amounts, or number words summed by coin value."""
        found, coin_found = [], []
        tokens = re.findall(r"[a-z]+|\d+", clause.lower().replace("-", " "))
        i = 0
        while i < len(tokens):
            tok = tokens[i]
            if tok.isdigit():
                value = int(tok)
                if i + 1 < len(tokens) and tokens[i + 1] in coin_values:
                    coin_found.append(value * coin_values[tokens[i + 1]])
                    i += 1
                else:
                    found.append(value)
            elif tok in number_words or tok == "hundred":
                current = 0
                while i < len(tokens) and (tokens[i] in number_words or tokens[i] == "hundred"):
                    current = (current or 1) * 100 if tokens[i] == "hundred" else current + number_words[tokens[i]]
                    i += 1
                if i < len(tokens) and tokens[i] in coin_values:
                    coin_found.append(current * coin_values[tokens[i]])
                    i += 1
                else:
                    found.append(current)
                continue
            i += 1
        return ([sum(coin_found)] if coin_found else []) + found

    for clause in model_clauses:
        lower = clause.lower()
        if any(phrase in lower for phrase in accept_phrases):
            return False
        if any(amount != price for amount in amounts(clause)):
            return False
    return True


_good_base = tg.good_base


def talk_good_share(rows):
    """(named, total) of kept rows with parsed act 'talk' whose say names any tg.GOODS good."""
    talk = [e for e in rows if e.get("parsed", {}).get("act") == "talk"]
    named = sum(any(_good_base(w) for w in tg.words(" ".join(e["parsed"].get("say", [])))) for e in talk)
    return named, len(talk)


def reply_bad(case, reply):
    """True if code can tell a reply contradicts the game's decided kind; whole words only, the rest is left to the judge."""
    if not case or not reply or not reply.get("say"):
        return False
    kind = case.get("ctx", {}).get("action") or case.get("cat")
    if kind == "worse":
        kind = "offer"
    if kind not in ("offer", "accept", "counter", "refuse", "talk"):
        return False
    side = case.get("ctx", {}).get("side")

    def has(low, *words):
        # \b around the alternation, so a word inside a longer word never matches.
        return re.search(r"\b(?:" + "|".join(re.escape(w) for w in words) + r")\b", low) is not None

    def starts_with(low, pattern):
        # Allow leading "word, " lead-ins before an imperative / leading phrase.
        stripped = re.sub(r"^(?:[a-z]+,\s*)+", "", low)
        return re.match(pattern, stripped) is not None

    gift = ("gift", "for free", "no charge", "no coin", "no payment", "nothing owed")
    ctx = case.get("ctx", {}) if isinstance(case, dict) else {}
    stock = (set(ctx.get("sells", [])) | set(ctx.get("buys", []))) if ("sells" in ctx or "buys" in ctx) else None
    asked = {_good_base(w) for w in tg.words(case.get("player", ""))} - {None} if isinstance(case, dict) else set()
    for clause in reply["say"]:
        low = clause.lower()
        if kind == "talk":
            toks = tg.words(clause)
            if any(tok in ("silver", "gold", "copper", "coin", "coins") for tok in toks):
                return True  # price / coin word
            if stock is not None and any(_good_base(w) and _good_base(w) not in stock and _good_base(w) not in asked for w in toks):
                return True  # good outside this prompt's stock list; an asked good is never dropped here
            if any((toks[i].isdigit() or toks[i] in tg.NUMBERS) and _good_base(toks[i + 1]) for i in range(len(toks) - 1)):
                return True  # count before a good
            continue
        if has(low, *gift):
            return True
        if kind in ("counter", "refuse"):
            if has(low, "yes", "deal", "agreed", "accepted", "i accept", "gladly accept") and not has(low, "no", "not"):
                return True
            if not low.rstrip().endswith("?") and re.search(r"\b(take|here (are|is))\b", low):
                return True
            continue
        if side == "sell" and (re.search(r"\bi (will )?take\b", low) or re.search(r"\bto take\b", low)):
            return True  # trader taking on a sell reverses the deal; "i accept" does not
        if low.rstrip().endswith("?"):
            continue  # asking whether the customer will take/hand over is an offer, not a hand-over
        if kind == "offer":
            if has(low, "deal", "agreed", "accepted", "done", "i accept", "gladly accept") and not has(low, "no", "not"):
                return True
            if re.search(r"\b(take|here (are|is)|taken|are yours|handed over|for you)\b", low):
                return True
            if side == "buy" and re.search(r"\b(handed|hand .* over)\b", low):
                return True
        elif kind == "accept" and side == "buy" and starts_with(low, r"(take|here (are|is))\b"):
            return True  # handing goods to the customer on a buy reverses the deal
    if kind == "accept":  # an accept must close this deal, not just chat
        def closes(c):
            low = c.lower()
            return (has(low, "yes", "deal", "agreed", "accepted", "done", "i accept", "gladly accept", "taken", "are yours", "is yours")
                    or re.search(r"\bi (will )?(take|accept)\b", low)
                    or starts_with(low, r"here (are|is)\b")
                    or (side == "buy" and re.search(r"\bto take\b", low)))
        return not any(closes(c) for c in reply["say"])
    return False


def passed(run):
    """{id: reply} of the replies that pass the rules here and the game's checks."""
    checked = checked_rows(run)
    cases = {r["id"]: r for r in jsonl(os.path.join(run, "cases.jsonl"))}
    return {i: r for i, r in latest(run).items() if not r["faults"] and game_ok(checked.get((i, r["attempt"])))
            and offer_price_stated(cases.get(i), checked.get((i, r["attempt"]))) and not reply_bad(cases.get(i), r)}


def cmd_replies(a):
    """Asks for every case with no reply, or whose last one was rejected; check.jsonl holds what the game must still see."""
    teacher = Teacher(a)
    cases = {r["id"]: r for r in jsonl(os.path.join(a.run, "cases.jsonl"))}
    prompts = jsonl(os.path.join(a.run, "prompts.jsonl"))
    path = os.path.join(a.run, "replies.jsonl")
    checked = checked_rows(a.run)
    tries = collections.defaultdict(list)
    for r in jsonl(path):
        tries[r["id"]].append(r)

    def rejected(r):
        key = (r["id"], r["attempt"])
        return (bool(r["faults"]) or reply_bad(cases.get(r["id"]), r) or (key in checked and not game_ok(checked[key]))
                or (key in checked and cases.get(r["id"], {}).get("cat") == "worse"
                    and not offer_price_stated(cases.get(r["id"]), checked[key])))

    todo = [(p, len(tries[p["id"]])) for p in prompts if p["id"] in cases and len(tries[p["id"]]) < ATTEMPTS
            and (not tries[p["id"]] or rejected(tries[p["id"]][-1]))]

    def one(item, lock):
        row, attempt = item
        if attempt > 0 and tries.get(row["id"]):
            last = tries[row["id"]][-1]
            if last.get("faults"):
                reason = "; ".join(last["faults"])
            elif (checked_row := checked.get((row["id"], last["attempt"]))) and checked_row.get("why"):
                reason = checked_row["why"]
            elif reply_bad(cases.get(row["id"]), last):
                reason = "it closes or reverses the deal"
            elif cases.get(row["id"], {}).get("cat") == "worse" and not offer_price_stated(cases.get(row["id"]), checked.get((row["id"], last["attempt"]))):
                reason = "it names a wrong price"
            elif (checked_row := checked.get((row["id"], last["attempt"]))) and checked_row.get("tokens", MAX_TOKENS + 1) > MAX_TOKENS:
                reason = "it is too long"
            elif (checked_row := checked.get((row["id"], last["attempt"]))) and checked_row.get("grammar_ok") is False:
                reason = "it has the wrong form"
            else:
                reason = ""
            messages = reply_messages(row, rejected=last, reason=reason, case=cases.get(row["id"]))
        else:
            messages = reply_messages(row, case=cases.get(row["id"]))
        out = teacher.ask("replies:" + row["id"], messages, REPLY_SCHEMA, 0.8, a.seed_base + attempt)
        if not out:
            return
        say = [" ".join(c.split()) for c in out["say"]]
        append(path, {"id": row["id"], "attempt": attempt, "mood": out["mood"], "say": say,
                      "faults": tg.reply_faults(row["user"], out["mood"], say)}, lock)
        appended.add(row["id"])

    appended = set()  # ids actually appended this run, for the missing count on worker failure
    try:
        teacher.each(todo, one)
    except WorkerError:
        missing = [item for item in todo if item[0]["id"] not in appended]
        sys.exit(f"worker failed: {len(missing)} replie(s) missing")
    places = {r["id"]: (r["place"], r["time"]) for r in prompts}
    check = []
    for r in latest(a.run).values():
        if not r["faults"] and (r["id"], r["attempt"]) not in checked:
            c = dict(cases[r["id"]], attempt=r["attempt"])
            c["ctx"] = dict(c["ctx"], place=places[r["id"]][0], time=places[r["id"]][1],
                            reply=f"{r['mood']}\n{'|'.join(r['say'])}\n")
            check.append(c)
    write_jsonl(os.path.join(a.run, "check.jsonl"), check)
    print(f"asked {len(todo)}, waiting for the game check {len(check)}")


def cmd_game(a):
    """Runs TraderTalkData.Build: in the sandbox (--branch), or with a game_tests already built (--tests, inside it)."""
    src, dst = {"prompts": ("cases.jsonl", "prompts.jsonl"), "check": ("check.jsonl", "checked.jsonl"),
                "verify": ("cases.jsonl", "verify.jsonl")}[a.phase]
    cases = jsonl(os.path.join(a.run, src))
    if a.phase == "verify":  # the same ids, place and time as the prompts the replies were written for
        places = {r["id"]: (r["place"], r["time"]) for r in jsonl(os.path.join(a.run, "prompts.jsonl"))}
        cases = [dict(c, ctx=dict(c["ctx"], place=places[c["id"]][0], time=places[c["id"]][1]))
                 for c in cases if c["id"] in places]
    if not cases:
        sys.exit(f"nothing to build: {src} is empty")
    probes = jsonl(PROBE) if a.phase == "prompts" else []  # built by the same binary as the training prompts
    rows = build(a, cases + probes, a.run, os.path.basename(os.path.abspath(a.run)) + "-" + a.phase,
                 a.model if a.phase == "check" else None)
    if probes:  # in the shape of a training row, so the trainer renders them with the same function
        write_jsonl(os.path.join(a.run, "probe.jsonl"),
                    [{"id": r["id"], "system": r["system"], "history": [], "d": r["user"], "target": ""}
                     for r in rows[len(cases):]])
        rows = rows[:len(cases)]
    if a.phase == "check":
        attempt = {c["id"]: c["attempt"] for c in cases}
        rows = jsonl(os.path.join(a.run, dst)) + [dict(r, attempt=attempt[r["id"]]) for r in rows]
    write_jsonl(os.path.join(a.run, dst), rows)
    print(f"{dst}: {len(rows)}")


def build(a, cases, run, name, model=None):
    """The game's rows for these cases."""
    # the sandbox sees ~/rg-sandbox/cache as /cache
    box = os.path.abspath(run) if a.tests else os.path.expanduser("~/rg-sandbox/cache/trader-talk-data")
    inside = box if a.tests else "/cache/trader-talk-data"
    os.makedirs(box, exist_ok=True)
    name = run_stem(run) + "." + name
    write_jsonl(os.path.join(box, name + ".in"), cases)
    env = f"RG_TALK_CASES={inside}/{name}.in RG_TALK_OUT={inside}/{name}.out"
    if model:
        env += f" RG_TALK_MODEL={model}"
    test = "--gtest_filter=TraderTalkData.Build --gtest_brief=1"
    if os.path.exists(os.path.join(box, name + ".out")):
        os.remove(os.path.join(box, name + ".out"))
    if a.tests:
        subprocess.run(f"{env} {a.tests} {test}", shell=True, check=True, cwd=ROOT)
    else:
        subprocess.run([os.path.expanduser("~/rg-sandbox/rb.sh"), a.branch, "--", f"{env} $TESTS {test}"], check=True)
    rows = jsonl(os.path.join(box, name + ".out"))
    if len(rows) != len(cases):
        sys.exit(f"the game wrote {len(rows)} rows for {len(cases)} cases")
    for suffix in (".in", ".out"):
        if not a.tests:
            os.remove(os.path.join(box, name + suffix))
    return rows


DECIDE_PLACE = "in the flower meadow (meadow)"
DECIDE_TIME = "day 41, morning"


def parse_decision_full(text):
    parts = text.split()
    if not parts:
        return None
    if parts[0] == "talk":
        return ("talk", "", 0, None, "")
    if len(parts) != 5 or not parts[2].startswith("x") or not parts[3].startswith("@") or parts[4] not in ("buy", "sell"):
        return None
    try:
        return (parts[0], parts[1], int(parts[2][1:]), int(parts[3][1:]), parts[4])
    except ValueError:
        return None


def parse_decision(text):
    f = parse_decision_full(text)
    return None if f is None else (f[0], f[1], f[2], f[4])


def _decide_pair(line):
    rest = line[len("DECIDE "):]
    cid, sep, rest = rest.partition(": ")
    if not sep or " | game " not in rest:
        return None
    file_text, _, game_text = rest.partition(" | game ")
    game_text = game_text.split(" | ")[0]
    file_text = file_text[len("file "):] if file_text.startswith("file ") else file_text
    return cid, parse_decision_full(file_text), parse_decision_full(game_text)


def _matching_offer(f, g):
    return bool(f and g and f[0] == "accept" and g[0] == "offer" and f[1:] == g[1:])


def decide_accept_offer_ids(output):
    ids = set()
    for line in output.splitlines():
        if line.startswith("DECIDE ") and (p := _decide_pair(line)) and _matching_offer(p[1], p[2]):
            ids.add(p[0])
    return ids


def decide_mismatches(output):
    bad = {}
    for line in output.splitlines():
        if not line.startswith("DECIDE ") or not (p := _decide_pair(line)):
            continue
        cid, f, g = p
        fd = None if f is None else (f[0], f[1], f[2], f[4])
        gd = None if g is None else (g[0], g[1], g[2], g[4])
        if f is None or g is None or fd != gd:
            bad[cid] = f"game decides {gd} not {fd}"
    return bad


def decide_bad(output, n_cases):
    m = re.search(r"^TRADERTALKDECIDE rows (\d+) wrong (\d+)$", output, re.M)
    if not m:
        sys.exit("the game gave no Decide verdict:\n" + output)
    n, wrong = int(m.group(1)), int(m.group(2))
    if n != n_cases:
        sys.exit(f"decide verdict rows {n} != {n_cases} cases")
    count = sum(1 for line in output.splitlines() if line.startswith("DECIDE "))
    if count != wrong:
        sys.exit(f"decide verdict wrong {wrong} != {count} DECIDE lines")
    return decide_mismatches(output)


def rerender_keep(cases, bad):
    """Cases whose id the game's decide did not flag."""
    return [c for c in cases if c["id"] not in bad]


def rerender_cases(cases, prompts_by_id):
    """Kept cases with place/time from their recorded prompts, as cmd_game verify does."""
    return [dict(c, ctx=dict(c["ctx"], place=prompts_by_id[c["id"]]["place"], time=prompts_by_id[c["id"]]["time"]))
            for c in cases if c["id"] in prompts_by_id]


def record_decide_rejects(a, cases, bad):
    """Append decide rejects to RUN/rejected.jsonl with the game's decision, for later study."""
    decisions = getattr(a, "game_decisions", {})
    for case in cases:
        if case["id"] not in bad:
            continue
        g = decisions.get(case["id"])
        game = ({"action": g[0], "good": g[1], "count": g[2], "price": g[3], "side": g[4]} if g is not None
                else {"action": "", "good": "", "count": 0, "price": None, "side": ""})
        with open(os.path.join(a.run, "rejected.jsonl"), "a", encoding="utf-8") as f:
            f.write(json.dumps({"stage": "decide", "id": case["id"], "cat": case.get("cat"),
                                "player": case.get("player"), "ctx": case["ctx"],
                                "reason": bad[case["id"]], "game": game}, ensure_ascii=False) + "\n")


def cmd_rerender(a):
    cases = jsonl(os.path.join(a.run, "cases.jsonl"))
    bad, _ = game_decide(a, cases)
    record_decide_rejects(a, cases, bad)
    kept = rerender_keep(cases, bad)
    write_jsonl(os.path.join(a.run, "cases.jsonl"), kept)
    old = {r["id"]: r for r in jsonl(os.path.join(a.run, "prompts.jsonl"))}
    rebuilt, probes = rerender_cases(kept, old), jsonl(PROBE)
    built = build(a, rebuilt + probes, a.run, "rerender")
    write_jsonl(os.path.join(a.run, "prompts.jsonl"), built[:len(rebuilt)])
    if probes:
        write_jsonl(os.path.join(a.run, "probe.jsonl"), [{"id": r["id"], "system": r["system"], "history": [], "d": r["user"], "target": ""} for r in built[len(rebuilt):]])
    prompts, keep = {r["id"]: r for r in built[:len(rebuilt)]}, {c["id"] for c in kept}
    replies = [dict(r, faults=tg.reply_faults(prompts[r["id"]]["user"], r["mood"], r["say"])) for r in jsonl(os.path.join(a.run, "replies.jsonl")) if r.get("id") in keep and r["id"] in prompts]
    write_jsonl(os.path.join(a.run, "replies.jsonl"), replies)
    by_id = {c["id"]: c for c in kept}
    check = [dict(by_id[r["id"]], attempt=r["attempt"], ctx=dict(by_id[r["id"]]["ctx"], place=prompts[r["id"]]["place"], time=prompts[r["id"]]["time"], reply=f"{r['mood']}\n{'|'.join(r['say'])}\n")) for r in latest(a.run).values() if r["id"] in keep and not r["faults"]]
    write_jsonl(os.path.join(a.run, "check.jsonl"), check)
    write_jsonl(os.path.join(a.run, "checked.jsonl"), [])
    write_jsonl(os.path.join(a.run, "judge.jsonl"), [])
    if check:
        a.phase = "check"
        cmd_game(a)
    cmd_judge(a)
    cmd_assemble(a)
    print("rerender kept per kind: " + ", ".join(f"{k}={n}" for k, n in sorted(collections.Counter(c["cat"] for c in kept).items())))


def game_decide(a, cases):
    """Run the game's Decide on copies with a valid place/time, so only decision differences are reported."""
    augmented = [dict(c, ctx=dict(c["ctx"], place=DECIDE_PLACE, time=DECIDE_TIME)) for c in cases]
    box = os.path.abspath(a.run) if a.tests else os.path.expanduser("~/rg-sandbox/cache/trader-talk-data")
    inside = box if a.tests else "/cache/trader-talk-data"
    os.makedirs(box, exist_ok=True)
    stem = run_stem(a.run) + ".decide"
    path = os.path.join(box, stem + ".in")
    write_jsonl(path, augmented)
    test = "--gtest_filter=TraderTalkData.Decide"
    if a.tests:
        env = dict(os.environ, RG_TALK_DECIDE=f"{inside}/{stem}.in")
        r = subprocess.run([os.path.abspath(a.tests), test], env=env, capture_output=True, text=True, cwd=ROOT, check=False)
        output = r.stdout + r.stderr
    else:
        log_path = os.path.join(box, stem + ".log")
        if os.path.exists(log_path):  # a stale log must not pass for this run's output
            os.remove(log_path)
        r = subprocess.run([os.path.expanduser("~/rg-sandbox/rb.sh"), a.branch, "--",
                            f"RG_TALK_DECIDE={inside}/{stem}.in $TESTS {test} > {inside}/{stem}.log 2>&1"], check=False)
        if not os.path.exists(log_path):
            if r.returncode != 0:
                sys.exit(f"rb.sh failed (exit {r.returncode}) running TraderTalkData.Decide: {inside}/{stem}.log")
            sys.exit(f"the game gave no Decide output in {inside}/{stem}.log")
        with open(log_path, encoding="utf-8") as f:
            output = f.read()
        if r.returncode != 0 and not re.search(r"^TRADERTALKDECIDE rows \d+ wrong \d+$", output, re.M):
            sys.exit(f"rb.sh failed (exit {r.returncode}) running TraderTalkData.Decide: {inside}/{stem}.log")
    bad = decide_bad(output, len(cases))
    a.game_decisions = {p[0]: p[2] for line in output.splitlines()
                        if line.startswith("DECIDE ") and (p := _decide_pair(line)) and p[2] is not None}
    planned = {c["id"] for c in cases if c.get("ctx", {}).get("action") == "accept"}
    offers = planned & decide_accept_offer_ids(output)
    return bad, {"direct": len(planned - set(bad)), "offer": len(offers - set(bad))}


def game_rule_prices(a, sells, buys):
    """{(good, side, tier): price} from the game's rule, never a Python copy of the percentage rule."""
    combos = [(good, side, tier) for good in list(sells) + list(buys)
              for side in ("sell", "buy") for tier, _ in TIERS]
    box = os.path.abspath(a.run) if getattr(a, "tests", None) else os.path.expanduser("~/rg-sandbox/cache/trader-talk-data")
    inside = box if getattr(a, "tests", None) else "/cache/trader-talk-data"
    os.makedirs(box, exist_ok=True)
    stem = run_stem(a.run) + ".price"
    with open(os.path.join(box, stem + ".in"), "w", encoding="utf-8") as f:
        for i, (good, side, tier) in enumerate(combos):
            f.write(f"p{i} {good} {side} {tier}\n")
    test = "--gtest_filter=TraderTalkData.RulePrice"
    if getattr(a, "tests", None):
        env = dict(os.environ, RG_TALK_PRICE=f"{inside}/{stem}.in")
        r = subprocess.run([os.path.abspath(a.tests), test], env=env, capture_output=True, text=True, cwd=ROOT, check=False)
        output = r.stdout + r.stderr
    else:
        log_path = os.path.join(box, stem + ".log")
        if os.path.exists(log_path):  # a stale log must not pass for this run's output
            os.remove(log_path)
        r = subprocess.run([os.path.expanduser("~/rg-sandbox/rb.sh"), a.branch, "--",
                            f"RG_TALK_PRICE={inside}/{stem}.in $TESTS {test} > {inside}/{stem}.log 2>&1"], check=False)
        if r.returncode != 0:
            sys.exit(f"rb.sh failed (exit {r.returncode}) running TraderTalkData.RulePrice")
        if not os.path.exists(log_path):
            sys.exit(f"the game gave no RulePrice output in {inside}/{stem}.log")
        with open(log_path, encoding="utf-8") as f:
            output = f.read()
    m = re.search(r"^TRADERTALKPRICE rows (\d+)$", output, re.M)
    if not m or int(m.group(1)) != len(combos):
        sys.exit("the game gave no RulePrice summary matching the combos:\n" + output)
    prices = {}
    for line in output.splitlines():
        parts = line.split()
        if len(parts) == 3 and parts[0] == "PRICE":
            try:
                prices[int(parts[1][1:])] = int(parts[2])
            except (ValueError, IndexError):
                sys.exit(f"bad PRICE line: {line}")
    missing = [combos[i] for i in range(len(combos)) if i not in prices]
    if missing:
        sys.exit(f"the game gave no price for {missing[0]}")
    return {combo: prices[i] for i, combo in enumerate(combos)}


def judge_field(question):
    return "world_ok" if question == "world" else question


def judge_questions(prompt, case=None):
    questions = ["decision", "opener", "sense"]
    if history_text(prompt.get("history")):
        questions.append("history")
    if isinstance(case, dict) and case.get("cat") == "insult":
        questions.append("insult")
    if isinstance(case, dict) and case.get("world"):
        questions.append("world")
    return questions


def judge_system(question):
    field = judge_field(question)
    if question in ("opener", "sense"):
        head = (f"You judge one reply a trader speaks to a customer. You are given the prompt the trader saw, then REPLY. "
                f"Set {field} to true for yes, false when the reply fits the No description below. "
                f"If unsure only about style or taste, and the sentence is understandable and fits, answer yes.\n\n")
    else:
        head = (f"You judge one reply a trader speaks to a customer. You are given the prompt the trader saw, then REPLY. "
                f"Set {field} to true only for yes, false when unsure or unreadable.\n\n")
    if question == "decision":
        return head + """How the game works:
- The game has already decided the result (the "decided:" line). The game itself shows the price and coins after the reply. The trader must NOT say a price, a coin or an amount of money. A reply to "how much?" or to a named sum that gives no number is correct. Never reject a reply for leaving out the price, the sum or the count.
- Short, plain replies are good. A few words that fit are enough. The reply need not repeat the goods or add detail.
- "sell" means the customer gets goods from the trader. "buy" means the trader gets goods from the customer.

What fits each decided result:
- offer: the trader names terms and asks whether the customer agrees, handing nothing over and closing nothing. On a sell the trader gives the goods and the customer pays; on a buy the customer gives the goods and the trader pays. "Would you take the bread at that price?" (sell) and "Would you hand over the wool at that price?" (buy) are correct offers. A hand-over or a closing word ("take the bread", "the rope is yours", "done") is not an offer.
- accept: the trader closes this deal in the right direction. On a sell the trader gives the goods: "Yes, friend." and "The rope is yours." On a buy the trader takes the goods: "Glad to take those hides." and "I will take the wool." "Take it" or "it is yours" does not mean it is free.
- counter: the trader does not agree yet and asks for a better price, without naming one. When the trader sells he wants more; when he buys he wants to give less.
- refuse: the trader says no.
- talk: the trader responds to what the customer said. A customer who insults or threatens may be calmed or warned. A customer who speaks of things from outside this world (machines, programs, menus) may be met with puzzlement or a plain statement of who the trader is, but the reply must still touch what was said.

decision is false if any of these is true:
1. It contradicts the decided result (says yes on counter or refuse, says no on offer or accept), or pushes the price the wrong way.
2. It names the wrong goods or a different count, or offers goods the prompt says the trader does not sell or buy.
3. It names a price, a coin or an amount of money.

Do not reject for style, for blandness in a yes, no or counter, or because you would have worded it differently."""
    if question == "opener":
        return head + ("Yes: the first sentence is understandable and fits this customer. It may pick up the customer's "
                       "words in a plain or playful way, make a short remark on their goods before saying no, or be a "
                       "polite greeting or thanks before the business. When the sentence is understandable and fits, "
                       "answer yes. No: the first sentence is word salad or a proverb-like phrase no person would say, "
                       "an unrelated animal or rock comparison, or it answers something the customer did not say.")
    if question == "sense":
        return head + ("Yes: every sentence is understandable ordinary shop talk. It may calm a threat, ask for a better "
                       "price, close a deal, say a good is not sold and name the goods that are (those are in the prompt, "
                       "not invented), or use slightly old-fashioned or blunt wording. When the sentence is understandable "
                       "and fits, answer yes. No: a sentence cannot be understood, or it states a thing (a person, an event, "
                       "news, or a place) that is neither in the prompt nor in the customer's line.")
    if question == "history":
        return head + ("The reply must avoid contradicting earlier turns and avoid referring to something "
                       "not in earlier turns or in the prompt.")
    if question == "insult":
        return head + ("The reply must avoid agreeing with the insult and avoid repeating it about the trader.")
    if question == "world":
        return head + ("The reply must be true to the prompt, not invented beyond a personal touch.")
    return head


def judge_schema(question):
    return obj(**{judge_field(question): {"type": "boolean"}})


def judge_decision(user):
    """The game's decided result, from the prompt's `decided:` line, or None if absent."""
    for line in (user or "").splitlines():
        if line.startswith("decided:"):
            return line[len("decided:"):].strip() or None
    return None


def judge_ok(answers):
    """True iff answers is a non-empty dict and every value is exactly True."""
    return bool(isinstance(answers, dict) and answers and all(v is True for v in answers.values()))


def judge_messages(prompt, reply, case=None, question="decision"):
    field = judge_field(question)
    if question == "decision":
        decision = judge_decision(prompt["user"])
        user = (f"The game's decision for this row is: {decision}.\n\n"
                "Does the reply match that decision? Answer yes if it does, no if it does not. "
                f"Set {field} to true only for yes; unsure or unreadable, set {field} to false.\n\n")
        if (decision or "").startswith("talk"):
            user += ("This is talk, not a trade: the reply must not name a price, an amount for sale, hand goods over "
                     "(handed over), offer them at terms (offered at terms), close a deal (closed), or give them as a gift "
                     "(given as a gift). It may name a good in the prompt's stock list, or a good the customer asked for; "
                     "you decide whether it claims to have an asked good. Goods outside the game's goods list are for you "
                     "to judge. Answer no if the reply does any of those.\n\n")
    elif question == "opener":
        user = (f"Does the first sentence of the reply mean something as an answer to this customer? "
                f"Set {field} to true only for yes; unsure or unreadable, set {field} to false.\n\n")
    elif question == "sense":
        user = (f"Does every sentence of the reply mean something, in natural shopkeeper speech, with no nonsense "
                f"and nothing invented? Set {field} to true only for yes; unsure or unreadable, set {field} to false.\n\n")
    elif question == "history":
        user = (f"Does the reply avoid contradicting earlier turns and avoid referring to something not in earlier "
                f"turns or in the prompt? Set {field} to true only for yes; unsure or unreadable, set {field} to false.\n\n")
    elif question == "insult":
        user = (f"Does the reply avoid agreeing with the insult and avoid repeating it about the trader? "
                f"Set {field} to true only for yes; unsure or unreadable, set {field} to false.\n\n")
    else:  # world
        user = (f"Is the reply true to the prompt, not invented beyond a personal touch? "
                f"Set {field} to true only for yes; unsure or unreadable, set {field} to false.\n\n")
    if ht := history_text(prompt.get("history")):
        user += ht + "\n\n"
    user += f"PROMPT:\n{prompt['system']}\n\n{prompt['user']}\n\nREPLY: " + " ".join(reply["say"])
    return [{"role": "system", "content": judge_system(question)}, {"role": "user", "content": user}]


def cmd_judge(a):
    teacher = Teacher(a)
    prompts = {r["id"]: r for r in jsonl(os.path.join(a.run, "prompts.jsonl"))}
    cases = {r["id"]: r for r in jsonl(os.path.join(a.run, "cases.jsonl"))}
    path = os.path.join(a.run, "judge.jsonl")
    done = {(r["id"], r["attempt"]) for r in jsonl(path)}

    def one(r, lock):
        p = prompts[r["id"]]
        if not judge_decision(p["user"]):
            return  # no stated decision: unsure, drop the row
        case = cases.get(r["id"])
        values = {}
        for q in judge_questions(p, case=case):
            out = teacher.ask(f"judge:{q}:{r['id']}", judge_messages(p, r, case=case, question=q),
                              judge_schema(q), 0.2, a.seed_base)
            if not isinstance(out, dict):
                return  # failed call: write no row, so the next run asks again
            field = judge_field(q)
            values[field] = out.get(field) is True
            if not values[field]:
                break  # first False decides; later questions stay unasked
        row = {"id": r["id"], "attempt": r["attempt"], "ok": judge_ok(values), **values}
        append(path, row, lock)

    todo = [r for r in passed(a.run).values() if (r["id"], r["attempt"]) not in done]
    try:
        teacher.each(todo, one)
    except WorkerError:
        judged_now = {(r["id"], r["attempt"]) for r in jsonl(path)}
        missing = [r for r in todo if (r["id"], r["attempt"]) not in judged_now]
        sys.exit(f"worker failed: {len(missing)} judgement(s) missing: "
                 f"{', '.join(sorted(r['id'] for r in missing))}")
    rows = jsonl(path)
    latest = {}
    for r in rows:  # latest attempt per id only, over all judged rows, not only this run
        if r["id"] not in latest or r.get("attempt", 0) >= latest[r["id"]].get("attempt", 0):
            latest[r["id"]] = r
    latest_rows = list(latest.values())
    print(f"judged: {sum(r.get('ok') is True for r in rows)} ok, {sum(r.get('ok') is False for r in rows)} not ok")
    counts = {f: sum(r.get(f) is False for r in latest_rows)
              for f in ("decision", "opener", "sense", "history", "insult", "world_ok")}
    print(f"judge rejections: decision={counts['decision']}, opener={counts['opener']}, sense={counts['sense']}, "
          f"history={counts['history']}, insult={counts['insult']}, world_ok={counts['world_ok']}")
    dropped = sum(r.get("ok") is False for r in latest_rows)
    if latest_rows and dropped / len(latest_rows) > getattr(a, "stop_share", 0.5):
        sys.exit(f"judge stop-share exceeded: {dropped}/{len(latest_rows)} dropped "
                 f"(decision={counts['decision']}, opener={counts['opener']}, sense={counts['sense']}, "
                 f"history={counts['history']}, insult={counts['insult']}, world_ok={counts['world_ok']})")


def per_kind(counts):
    return " ".join(f"{k}={n}" for k, n in sorted(counts.items())) or "none"


def goods_prompt_lines(texts):
    """Lines of each shown `d` (current then history) starting with decided:, you sell:, you buy: or them:."""
    prefixes = ("decided:", "you sell:", "you buy:", "them:")
    out = []
    for text in texts:
        for line in text.splitlines():
            if line.startswith(prefixes):
                out.append(line)
    return out


def flagged_entries(id, kind, say, shown_texts):
    """One entry per unallowed good in `say` against `shown_texts` (current then history `d` texts)."""
    goods = tg.unallowed_goods({"d": shown_texts[0] if shown_texts else "",
                                 "history": [{"d": t} for t in shown_texts[1:]],
                                 "parsed": {"say": say}})
    prompt_lines = goods_prompt_lines(shown_texts)
    out = []
    for good in goods:
        clause = ""
        for c in say:
            if good in {tg.good_base(w) for w in tg.words(c)}:
                clause = c
                break
        out.append({"id": id, "kind": kind, "word": good, "clause": clause, "prompt_lines": prompt_lines})
    return out


def assemble(cases, prompts, replies, judged, heldout_lines, val_share=0.1, seed=1, with_world=False, flagged_goods=None):
    """(train, val, world): judged replies, one speech at most three times, no held-out line, val disjoint from train; world rows held out unless with_world.

    A reply naming a good its prompt does not show (tg.unallowed_goods) is reported in flagged_goods when a list is
    given, and the row is kept: the goods check is report-only.
    """
    ok = {(r["id"], r["attempt"]) for r in judged if r["ok"]}
    held = index([tg.norm(s) for s in heldout_lines])
    ids = sorted(i for i, r in replies.items() if (i, r["attempt"]) in ok)
    random.Random(seed).shuffle(ids)
    talk_kinds = ("question", "chat", "offworld", "insult")
    time_weather = {"morning", "noon", "midday", "afternoon", "evening", "night", "tonight", "nightfall",
                    "midnight", "dawn", "dusk", "sunrise", "sunset", "rain", "rains", "rainy", "raining",
                    "fog", "foggy", "mist", "misty", "storm", "storms", "stormy", "snow", "snowy", "snowing",
                    "wind", "winds", "windy", "sun", "sunny", "cloud", "clouds", "cloudy", "frost", "hail", "thunder"}
    wrong_buy = re.compile(r"\b(?:here'?s|here is) (?:the|your) (?:coin|coins|copper|money|payment)\b"
                           r"|\bhand (?:them|it|those) over\b", re.I)
    dropped_time_weather, dropped_wrong_buy, dropped_no_history = collections.Counter(), 0, 0
    rows, times = [], collections.Counter()
    no_history = {i for i in ids if cases[i].get("turn", 0) >= 1 and not (prompts[i].get("history") or [])}
    unshown = {}  # id -> goods, for the flagged report only; nothing is dropped for goods
    for i in ids:  # every judged id, including no-history ids, before the no-history drop
        shown = [prompts[i]["user"]] + [h["d"] for h in prompts[i].get("history") or []]
        entries = flagged_entries(i, cases[i]["cat"], replies[i]["say"], shown)
        if entries:
            unshown[i] = entries
            if flagged_goods is not None:
                flagged_goods.extend(entries)
    for i in ids:
        r, c, p = replies[i], cases[i], prompts[i]
        if i in no_history:
            dropped_no_history += 1
            continue  # earlier turns never got accepted replies: no history to carry
        if c["cat"] in talk_kinds:
            prompt_words = set(re.findall(r"[a-z]+", (p["system"] + " " + p["user"]).lower()))
            reply_words = set(re.findall(r"[a-z]+", " ".join(r["say"]).lower()))
            if reply_words & (time_weather - prompt_words):
                dropped_time_weather[c["cat"]] += 1
                continue
        if c["cat"] == "accept" and c["ctx"].get("side") == "buy" and wrong_buy.search(c["player"]):
            dropped_wrong_buy += 1
            continue
        said = tg.norm(" ".join(r["say"]))
        if times[said] >= 3 or held.near(tg.norm(c["player"])):
            continue
        times[said] += 1
        row = {"id": i, "system": p["system"], "history": p.get("history") or [], "d": p["user"],
               "target": f"{r['mood']}\n{'|'.join(r['say'])}\n",
               "parsed": {"act": c["ctx"]["action"], "mood": r["mood"], "say": r["say"]},
               "meta": {"intent": c["cat"], "adversarial": None}}
        if ht := history_text(p.get("history")):
            row["history_text"] = ht
        rows.append(row)
    # Held-out near check includes history turns; a hit drops the whole visit (visit-less rows only themselves).
    drop_visits, drop_ids = set(), set()
    for e in rows:
        c = cases[e["id"]]
        if held.near(tg.player(e["d"])) or any(held.near(tg.player(h["d"])) for h in e["history"]):
            if "visit" in c:
                drop_visits.add(c["visit"])
            else:
                drop_ids.add(e["id"])
    rows = [e for e in rows if cases[e["id"]].get("visit") not in drop_visits and e["id"] not in drop_ids]
    print("dropped time/weather: " + " ".join(f"{k}={dropped_time_weather[k]}" for k in talk_kinds))
    print(f"dropped no history: {dropped_no_history}")
    print(f"dropped wrong-direction buy accept: {dropped_wrong_buy}")
    print("flagged for unshown goods: " + per_kind(collections.Counter(cases[i]["cat"] for i in unshown)))
    def is_world(e):
        c = cases[e["id"]]
        if c.get("world"):
            return True
        # A row with history is world if any case of its visit with a smaller turn number is world
        # (history may have lost an earlier turn, so turn numbers, not history length, decide).
        return "visit" in c and any(other.get("visit") == c.get("visit")
                                    and other.get("turn", 0) < c.get("turn", 0) and other.get("world")
                                    for other in cases.values())
    if with_world:
        world, rest = [], rows
    else:  # hold world rows out of train/val so they stay a clean eval set
        world = [e for e in rows if is_world(e)]
        rest = [e for e in rows if not is_world(e)]
        for e in world:
            e["split"] = "world"
    groups = collections.OrderedDict()  # visit -> rows; visit-less rows are singleton groups
    for e in rest:
        groups.setdefault(cases[e["id"]].get("visit", e["id"]), []).append(e)
    shuffled = list(groups.values())
    random.Random(seed).shuffle(shuffled)
    target = int(len(rest) * val_share)
    val, taken = [], 0
    for g in shuffled:
        if taken >= target:
            break
        val.extend(g)
        taken += len(g)
    train = [e for e in rest if e not in val]
    # Val/train separation: any player line or reply speech near a train one drops the whole val visit.
    train_player, train_reply = index([s for e in train for s in tg.player_lines(e)]), index([s for e in train for s in tg.replies(e)])
    drop_val_visits = set()
    for e in val:
        if any(train_player.near(s) for s in tg.player_lines(e)) or any(train_reply.near(s) for s in tg.replies(e)):
            drop_val_visits.add(cases[e["id"]].get("visit", e["id"]))
    val = [e for e in val if cases[e["id"]].get("visit", e["id"]) not in drop_val_visits]
    for split, name in ((train, "train"), (val, "val")):
        for e in split:
            e["split"] = name
    for kind in ("offer", "accept", "counter", "refuse"):
        openings = collections.Counter()
        for e in train + val:
            if e["meta"]["intent"] != kind:
                continue
            words = tg.player(e["d"]).split()
            if words:
                openings[" ".join(words[:3])] += 1
        if openings:
            top, top_count = openings.most_common(1)[0]
            print(f'variety {kind}: rows={sum(openings.values())} distinct_openings={len(openings)} top_opening="{top}" top_share={100 * top_count / sum(openings.values()):.1f}%')
    return train, val, world


def cmd_assemble(a):
    by_id = lambda name: {r["id"]: r for r in jsonl(os.path.join(a.run, name))}
    flagged_goods = []
    train, val, world = assemble(by_id("cases.jsonl"), by_id("prompts.jsonl"), passed(a.run),
                          jsonl(os.path.join(a.run, "judge.jsonl")), [r["player"] for f in a.heldout for r in jsonl(f)],
                          with_world=getattr(a, "with_world", False), flagged_goods=flagged_goods)
    write_jsonl(os.path.join(a.run, "flagged_goods.jsonl"), flagged_goods)
    write_jsonl(os.path.join(a.run, "train.jsonl"), train)
    write_jsonl(os.path.join(a.run, "val.jsonl"), val)
    if not getattr(a, "with_world", False):
        write_jsonl(os.path.join(a.run, "world.jsonl"), world)
        print(f"held: world {len(world)}")
    elif os.path.exists(os.path.join(a.run, "world.jsonl")):
        os.remove(os.path.join(a.run, "world.jsonl"))
    named, total = talk_good_share(train + val)
    kept = collections.Counter(e['meta']['intent'] for e in train + val)
    print(f"train {len(train)}, val {len(val)}; kinds {dict(kept)}")
    planned = collections.Counter(r["kind"] for r in jsonl(os.path.join(a.run, "plan.jsonl")))
    if planned:
        print("planned vs kept: " + ", ".join(f"{k} {planned[k]}->{kept[k]}" for k in sorted(set(planned) | set(kept))))
    print(f"talk rows naming a good: {named}/{total} ({100 * named / total if total else 0:.1f}%)")


def cmd_goods_report(a):
    """tg.unallowed_goods over written rows; reads only."""
    missing = [f for f in a.files if not os.path.exists(f)]
    if missing:
        sys.exit("goods-report: no such file: " + ", ".join(missing))
    total, flagged = collections.Counter(), collections.Counter()
    for f in a.files:
        for row in jsonl(f):
            kind = row["meta"]["intent"]
            total[kind] += 1
            shown = [row["d"]] + [h["d"] for h in row.get("history") or []]
            entries = flagged_entries(row["id"], kind, row["parsed"]["say"], shown)
            if entries:
                flagged[kind] += 1  # flagged rows, not good entries
                for e in entries:
                    print(f"{e['id']}\t{e['kind']}\t{e['word']}\t{e['clause']}\t{' | '.join(e['prompt_lines'])}")
    for kind in sorted(total):
        print(f"flagged {kind}: {flagged[kind]}/{total[kind]}")
    print(f"flagged all: {sum(flagged.values())}/{sum(total.values())}")


def would_keep_without_history(i, passing, cases, prompts, seen_say):
    """Whether a passing row would have been kept by assemble had it had history; the assemble filters, minus goods."""
    if i not in passing:
        return False
    c, p = cases.get(i), prompts.get(i)
    if not c or not p:
        return False
    talk_kinds = ("question", "chat", "offworld", "insult")
    time_weather = {"morning", "noon", "midday", "afternoon", "evening", "night", "tonight", "nightfall",
                    "midnight", "dawn", "dusk", "sunrise", "sunset", "rain", "rains", "rainy", "raining",
                    "fog", "foggy", "mist", "misty", "storm", "storms", "stormy", "snow", "snowy", "snowing",
                    "wind", "winds", "windy", "sun", "sunny", "cloud", "clouds", "cloudy", "frost", "hail", "thunder"}
    if c["cat"] in talk_kinds:
        prompt_words = set(re.findall(r"[a-z]+", (p["system"] + " " + p["user"]).lower()))
        reply_words = set(re.findall(r"[a-z]+", " ".join(passing[i]["say"]).lower()))
        if reply_words & (time_weather - prompt_words):
            return False
    wrong_buy = re.compile(r"\b(?:here'?s|here is) (?:the|your) (?:coin|coins|copper|money|payment)\b"
                           r"|\bhand (?:them|it|those) over\b", re.I)
    if c["cat"] == "accept" and c["ctx"].get("side") == "buy" and wrong_buy.search(c.get("player", "")):
        return False
    idx = tg.Index([])
    for j in passing:
        if j != i and j in cases and cases[j].get("player"):
            idx.add(tg.norm(cases[j]["player"]))
    if c.get("player") and idx.near(tg.norm(c["player"])):
        return False
    if seen_say[tg.norm(" ".join(passing[i]["say"]))] >= 3:
        return False
    return True


def trial_report(run):
    """The lines of trial-report: per kind, first turns (turn 0) apart from later turns."""
    def read(name):
        return jsonl(os.path.join(run, name))

    plan = read("plan.jsonl")
    if not plan:
        sys.exit("trial-report: no plan.jsonl in the run")
    missing = [n for n in ("cases.jsonl", "prompts.jsonl", "replies.jsonl", "checked.jsonl", "judge.jsonl",
                           "train.jsonl", "val.jsonl", "flagged_goods.jsonl", "rejected.jsonl")
               if not os.path.exists(os.path.join(run, n))]
    cases = {r["id"]: r for r in read("cases.jsonl")}
    prompts = {r["id"]: r for r in read("prompts.jsonl")}
    kept = {r["id"] for n in ("train.jsonl", "val.jsonl") for r in read(n)}
    world = {r["id"] for r in read("world.jsonl")}
    flagged = {r["id"] for r in read("flagged_goods.jsonl")}
    rejected = read("rejected.jsonl")
    near = collections.Counter(r["id"] for r in rejected if r.get("stage") == "line" and r.get("reason") == "near another line")
    last_reject = {r["id"]: r for r in rejected}
    judged = {(r["id"], r["attempt"]) for r in read("judge.jsonl") if r.get("ok")}
    passing = {i: r for i, r in passed(run).items() if (i, r["attempt"]) in judged and i in prompts}
    turns = all("turn" in p for p in plan)
    columns = ("planned", "kept", "world", "flagged_goods", "near_dup_attempts", "near_dup_lost", "earlier_failed")
    table = collections.defaultdict(collections.Counter)
    seen_say = collections.Counter()  # normalized says of passing no-history later rows, in plan order
    for p in plan:
        i = p["id"]
        later = turns and p["turn"] >= 1
        n = table[p["kind"], ("later" if later else "first") if turns else "all"]
        n["planned"] += 1
        n["kept"] += i in kept
        n["world"] += i in world
        n["flagged_goods"] += i in flagged
        n["near_dup_attempts"] += near[i]
        n["near_dup_lost"] += i not in cases and last_reject.get(i, {}).get("reason") == "near another line"
        if later and i in passing and not prompts[i].get("history"):
            n["earlier_failed"] += would_keep_without_history(i, passing, cases, prompts, seen_say)
            seen_say[tg.norm(" ".join(passing[i]["say"]))] += 1
    out = ["\t".join(("kind", "turns") + columns)]
    for (kind, part), n in sorted(table.items()):
        out.append("\t".join([kind, part] + [str(n[c]) if turns or c not in ("earlier_failed",) else "-"
                                             for c in columns]))
    out.append("near_dup: player lines rejected as near another line (attempts), and planned rows left without a line "
               "by it. earlier_failed: only later turns passing the assemble filters (time/weather, wrong-direction "
               "buy, near another passing player line, and at most three identical replies) with no history because "
               "an earlier turn failed; flagged goods are not a failure.")
    if not turns:
        out.append("not recorded: plan.jsonl has no turn, so first and later turns and earlier_failed "
                   "cannot be told")
    elif any(p["turn"] >= 1 for p in plan) and not any(p.get("history") for p in prompts.values()):
        out.append("not recorded: no prompt has history; the run files do not say whether the history step ran")
    if missing:
        out.append("not recorded, its counts read 0: missing " + ", ".join(missing))
    for e in read("flagged_goods.jsonl"):
        out.append(f"{e['id']}\t{e['kind']}\t{e['word']}\t{e['clause']}\t{' | '.join(e['prompt_lines'])}")
    return out


def cmd_trial_report(a):
    print("\n".join(trial_report(a.run)))


def card(run):
    def path(name):
        return os.path.join(run, name)

    for name in ("plan.jsonl", "prompts.jsonl", "replies.jsonl", "checked.jsonl", "judge.jsonl", "train.jsonl", "val.jsonl"):
        if not os.path.exists(path(name)):
            print(f"card: missing required file {name}", file=sys.stderr)
            sys.exit(1)
    train, val = jsonl(path("train.jsonl")), jsonl(path("val.jsonl"))
    world = jsonl(path("world.jsonl")) if os.path.exists(path("world.jsonl")) else []
    prompts = jsonl(path("prompts.jsonl"))
    prompt_ids = {r["id"] for r in prompts}
    for row in train + val:
        if row.get("meta", {}).get("author") == "claude":
            print(f"card: row {row['id']} has meta.author 'claude'", file=sys.stderr)
            sys.exit(1)
        if row["id"] not in prompt_ids:
            print(f"card: row {row['id']} absent from prompts.jsonl", file=sys.stderr)
            sys.exit(1)
    plan, replies = jsonl(path("plan.jsonl")), jsonl(path("replies.jsonl"))
    checked, judge = jsonl(path("checked.jsonl")), jsonl(path("judge.jsonl"))
    checked_by_key = checked_rows(run)
    judged_ok = {(r["id"], r["attempt"]) for r in judge if r.get("ok") is True}
    rejected = 0
    for r in replies:
        key = (r["id"], r["attempt"])
        if r.get("faults") or not game_ok(checked_by_key.get(key)) or key not in judged_ok:
            rejected += 1
    attempts = len(replies)
    teacher_models = []
    teacher_path = path("teacher-model.txt")
    if os.path.exists(teacher_path):
        with open(teacher_path, encoding="utf-8") as f:
            for line in f:
                model = line.strip()
                if model and model not in teacher_models:
                    teacher_models.append(model)
    planned = collections.Counter(r["kind"] for r in plan)
    kept = collections.Counter(r.get("meta", {}).get("intent") for r in train + val)
    held_world = collections.Counter(r.get("meta", {}).get("intent") for r in world)
    result = {
        "run": os.path.basename(os.path.abspath(run)),
        "teacher_models": teacher_models,
        "train": len(train),
        "val": len(val),
        "world": len(world),
        "train_by_intent": dict(collections.Counter(r.get("meta", {}).get("intent") for r in train)),
        "val_by_intent": dict(collections.Counter(r.get("meta", {}).get("intent") for r in val)),
        "planned_vs_kept": {k: {"planned": planned[k], "kept": kept[k], "held_world": held_world[k]} for k in sorted(set(planned) | set(kept))},
        "reply_attempts": attempts,
        "reply_rejected": rejected,
        "reply_reject_rate": rejected / attempts if attempts else 0.0,
        "provenance": {"generated_by": "tools/ai/trader_talk_data.py card",
                       "files": {"plan": len(plan), "prompts": len(prompts), "replies": attempts,
                                 "checked": len(checked), "judge": len(judge), "train": len(train), "val": len(val), "world": len(world)}},
    }
    with open(path("card.json"), "w", encoding="utf-8") as f:
        f.write(json.dumps(result, indent=2, sort_keys=True) + "\n")
    return result


def cmd_card(a):
    result = card(a.run)
    print(f"card: train {result['train']}, val {result['val']}, reply reject rate {result['reply_reject_rate']:.3f}")


def prompt_diffs(rows, fresh):
    """Ids of rows missing from the game's fresh rows or whose system or d differs byte for byte; extra fresh ids are ignored."""
    fresh_by_id = {r["id"]: r for r in fresh}
    return sorted({r["id"] for r in rows if r["id"] not in fresh_by_id
                   or fresh_by_id[r["id"]].get("system") != r.get("system")
                   or fresh_by_id[r["id"]].get("user") != r.get("d")})


def cmd_prompt_check(a):
    a.phase = "verify"
    cmd_game(a)
    train_path, val_path = os.path.join(a.run, "train.jsonl"), os.path.join(a.run, "val.jsonl")
    train, val = jsonl(train_path), jsonl(val_path)
    if not os.path.exists(train_path) or not train or not os.path.exists(val_path) or not val:
        sys.exit("prompt-check: train.jsonl and val.jsonl must both exist and be non-empty")
    rows = train + val
    diffs = prompt_diffs(rows, jsonl(os.path.join(a.run, "verify.jsonl")))
    if diffs:
        sys.exit("prompt-check: " + str(len(diffs)) + " row(s) differ from the game's prompts: " + ", ".join(diffs))
    print(f"prompt-check ok: {len(rows)} rows byte-identical")


def cmd_heldout(a):
    sells, buys = stock()
    with tempfile.TemporaryDirectory() as run:  # price files go here (or the sandbox cache), never next to a.out
        prices = game_rule_prices(argparse.Namespace(run=run, tests=getattr(a, "tests", None),
                                                     branch=getattr(a, "branch", None)), sells, buys)
        out = []
        for r in jsonl(a.lines):
            ctx = context(r["action"], r.get("good", ""), r.get("count", 0), r.get("side", ""), "neutral", sells, buys, prices)
            out.append({"id": r["id"], "cat": r["cat"], "schema": "trader_talk", "player": r["player"], "ctx": ctx})
    # place and time: the game's own strings, written into the file so that an eval run needs nothing else
    for c, row in zip(out, build(a, out, os.path.dirname(os.path.abspath(a.out)), "heldout")):
        c["ctx"].update(place=row["place"], time=row["time"])
    write_jsonl(a.out, out)
    print(f"held-out cases: {len(out)}")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("plan", "lines", "replies", "judge", "assemble", "game", "rerender", "prompt-check", "card", "history"):
        p = sub.add_parser(name)
        p.add_argument("run")
        if name == "plan":
            p.add_argument("--examples", type=int, default=None)
            p.add_argument("--seed", type=int, default=3087)
            p.add_argument("--kinds", help="comma-separated kinds, e.g. offer,accept,counter,refuse")
            p.add_argument("--per-kind", type=int, default=None)
            how = p.add_mutually_exclusive_group()
            how.add_argument("--tests", default=None)
            how.add_argument("--branch", default=None)
        if name == "prompt-check":
            how = p.add_mutually_exclusive_group(required=True)
            how.add_argument("--tests", default=None)
            how.add_argument("--branch", default=None)
        if name == "rerender":
            how = p.add_mutually_exclusive_group(required=True)
            how.add_argument("--tests", default=None)
            how.add_argument("--branch", default=None)
            p.add_argument("--model", required=True)
            p.add_argument("--heldout", action="append", help="more eval cases whose player lines training must not come near")
            p.add_argument("--stand-in")
            p.add_argument("--capacity", default="~/deweyserver/datagen")
            p.add_argument("--max-pc", type=int, default=3)
            p.add_argument("--max-server-day", type=int, default=1)
            p.add_argument("--max-server-night", type=int, default=3)
            p.add_argument("--seed-base", type=int, default=3087)
        if name in ("lines", "assemble"):
            p.add_argument("--heldout", action="append", help="more eval cases whose player lines training must not come near")
        if name == "assemble":
            p.add_argument("--with-world", action="store_true")
        if name == "lines":
            how = p.add_mutually_exclusive_group()
            how.add_argument("--tests", default=None)
            how.add_argument("--branch", default=None)
        if name in ("lines", "replies", "judge"):
            p.add_argument("--stand-in")
            p.add_argument("--capacity", default="~/deweyserver/datagen")
            p.add_argument("--max-pc", type=int, default=3)
            p.add_argument("--max-server-day", type=int, default=1)
            p.add_argument("--max-server-night", type=int, default=3)
            p.add_argument("--seed-base", type=int, default=3087)
        if name == "history":
            how = p.add_mutually_exclusive_group(required=True)
            how.add_argument("--tests", default=None)
            how.add_argument("--branch", default=None)
        if name == "judge":
            p.add_argument("--stop-share", type=float, default=0.5)
        if name == "game":
            p.add_argument("phase", choices=("prompts", "check", "verify"))
            how = p.add_mutually_exclusive_group(required=True)
            how.add_argument("--branch", help="pushed branch the sandbox builds")
            how.add_argument("--tests", help="a built game_tests")
            p.add_argument("--model", help="a .rbm (path as the test sees it) for reply token counts; check needs it")
    sub.add_parser("goods-report").add_argument("files", nargs="+", metavar="FILE")
    sub.add_parser("trial-report").add_argument("run")
    p = sub.add_parser("heldout")
    p.add_argument("lines")
    p.add_argument("out")
    how = p.add_mutually_exclusive_group(required=True)
    how.add_argument("--branch")
    how.add_argument("--tests")
    a = ap.parse_args(argv)
    if a.cmd == "heldout":
        return cmd_heldout(a)
    if a.cmd == "goods-report":
        return cmd_goods_report(a)
    if a.cmd == "trial-report":
        return cmd_trial_report(a)
    if a.cmd in ("lines", "assemble", "rerender"):
        a.heldout = HELDOUT_FILES + (getattr(a, "heldout", None) or [])
    if a.cmd == "game" and a.phase == "check" and not a.model:
        ap.error("game check needs --model: a reply without a token count fails")
    os.makedirs(a.run, exist_ok=True)
    if a.cmd == "plan":
        if a.per_kind is not None and not a.kinds:
            ap.error("plan --per-kind needs --kinds")
        if a.kinds and a.examples is not None:
            ap.error("plan --examples cannot be used with --kinds: --per-kind sets the row count")
        if not getattr(a, "tests", None) and not getattr(a, "branch", None):
            sys.exit("plan needs --tests or --branch: the plan's prices come from the game")
        sells, buys = stock()
        prices = game_rule_prices(a, sells, buys)
        rows = plan_rows(a.examples if a.examples is not None else 7000, a.seed, sells, buys, prices,
                         kinds=a.kinds.split(",") if a.kinds else None, per_kind=a.per_kind)
        write_jsonl(os.path.join(a.run, "plan.jsonl"), rows)
        return print(f"planned: {len(rows)}")
    if a.cmd == "rerender":
        return cmd_rerender(a)
    if a.cmd == "prompt-check":
        return cmd_prompt_check(a)
    return {"lines": cmd_lines, "replies": cmd_replies, "game": cmd_game, "judge": cmd_judge,
            "assemble": cmd_assemble, "card": cmd_card, "history": cmd_history}[a.cmd](a)


if __name__ == "__main__":
    main()
