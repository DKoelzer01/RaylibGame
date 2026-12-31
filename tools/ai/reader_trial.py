import argparse
import json
import math
import os
import subprocess
import tempfile
import time

GOODS = ["egg", "wool", "hide", "feather", "shears", "bread", "rope", "torch", "salt"]


def _ctx(row):
    # Rows carry the trade context under "ctx"; fall back to the row itself.
    if isinstance(row, dict):
        ctx = row.get("ctx")
        if isinstance(ctx, dict):
            return ctx
        if "sells" in row or "buys" in row:
            return row
    return {}


def allowed_goods(ctx):
    # Deduplicated union of what the trader sells and buys, in first-seen order.
    seen = []
    for key in ("sells", "buys"):
        for good in ctx.get(key) or []:
            if good not in seen:
                seen.append(good)
    if seen:
        return seen
    return list(GOODS)


_EXAMPLES = [
    ("Twelve eggs for six each, please.",
     "intent: buy\ngood: egg\ncount: 12\nprice: 6\nprice_kind: each\n"),
    ("I have thirty-two feathers to sell, four each.",
     "intent: sell\ngood: feather\ncount: 32\nprice: 4\nprice_kind: each\n"),
    ("Yes, deal. Four eggs for ten total.",
     "intent: accept\ngood: egg\ncount: 4\nprice: 10\nprice_kind: total\n"),
    ("No, ten each is too dear. I'll give eight each for three eggs.",
     "intent: buy\ngood: egg\ncount: 3\nprice: 8\nprice_kind: each\n"),
    ("Hiya! Lovely weather we're having, isn't it?",
     "intent: other\ngood: unclear\ncount: unclear\nprice: unclear\nprice_kind: unclear\n"),
    ("Do you have any eggs? How much do they cost?",
     "intent: buy\ngood: egg\ncount: unclear\nprice: unclear\nprice_kind: unclear\n"),
    ("What time do you close up tonight?",
     "intent: other\ngood: unclear\ncount: unclear\nprice: unclear\nprice_kind: unclear\n"),
]


def build_prompt(row):
    ctx = _ctx(row)
    system = (
        "Read the customer's line and reply with exactly five lines, in this order:\n"
        "intent: <buy|sell|accept|other>\n"
        "good: <good|unclear>\n"
        "count: <number|unclear>\n"
        "price: <number|unclear>\n"
        "price_kind: <each|total|unclear>\n"
        "Judge intent from the customer's side:\n"
        "buy = the customer wants to get goods from the trader (asks for, wants, or will take goods), "
        "including price or stock questions about goods the customer would get.\n"
        "sell = the customer offers goods to the trader (has goods, will give or sell them), "
        "including price or stock questions about goods the customer would give.\n"
        "accept = the customer agrees to a deal already proposed, without making a new offer.\n"
        "A counter-offer, even starting with 'no', is buy or sell by who gets the goods. "
        "A refusal with no new offer is other.\n"
        "other = greetings, chat, insults, complaints, and non-trade questions.\n"
        "good is the named good in its singular form (eggs -> egg, feathers -> feather), "
        "using only the allowed goods below. Use unclear only when no good is named.\n"
        "count is how many goods the line names. Digits and number words count: thirty-two is 32, "
        "twenty-one is 21. 'a' or 'an' alone is not a number. If no number is stated, count is unclear.\n"
        "price is the money number the customer names for the deal. price_kind is each when the price "
        "is per good ('six each'), total when it is for the whole lot ('ten total', 'for all'), "
        "and unclear when no price is stated or the line does not say each or total.\n"
        "Allowed goods: " + ", ".join(allowed_goods(ctx))
    )
    examples = ""
    for customer, reply in _EXAMPLES:
        examples += (
            "<|im_start|>user\nCustomer: " + customer + "<|im_end|>\n"
            "<|im_start|>assistant\n<think>\n\n</think>\n\n" + reply + "<|im_end|>\n"
        )
    return (
        "<|im_start|>system\n" + system + "<|im_end|>\n"
        + examples
        + "<|im_start|>user\nCustomer: " + str(row.get("player", "")) + "<|im_end|>\n"
        # Empty think block turns Qwen3 thinking off (enable_thinking=false).
        "<|im_start|>assistant\n<think>\n\n</think>\n\n"
    )


def build_grammar(row):
    # One quoted literal per allowed good, escaped for GBNF string literals.
    goods = " | ".join(
        '"' + good.replace("\\", "\\\\").replace('"', '\\"') + '"' for good in allowed_goods(_ctx(row))
    )
    lines = [
        'root ::= "intent: " intent "\\n" "good: " good "\\n" "count: " count "\\n" "price: " price "\\n" "price_kind: " price_kind "\\n"',
        'intent ::= "buy" | "sell" | "accept" | "refuse" | "other"',
        "good ::= " + goods + ' | "unclear"',
        'count ::= [0-9]{1,5} | "unclear"',
        'price ::= [0-9]{1,5} | "unclear"',
        'price_kind ::= "each" | "total" | "unclear"',
    ]
    return "\n".join(lines)


def _as_int(value):
    try:
        return int(value)
    except (TypeError, ValueError):
        return "unclear"


NUMBER_WORDS = {
    "zero", "one", "two", "three", "four", "five", "six", "seven", "eight", "nine",
    "ten", "eleven", "twelve", "thirteen", "fourteen", "fifteen", "sixteen",
    "seventeen", "eighteen", "nineteen", "twenty", "thirty", "forty", "fifty",
    "sixty", "seventy", "eighty", "ninety", "hundred", "thousand", "million", "dozen",
}


def _line_states_number(text):
    # A digit or a number word states a number; "a"/"an" alone do not.
    for token in "".join(ch if ch.isalnum() or ch == " " else " " for ch in (text or "").lower()).split():
        if any(ch.isdigit() for ch in token) or token in NUMBER_WORDS:
            return True
    return False


def parse_reader_text(text):
    parsed = {
        "intent": "other",
        "good": "unclear",
        "count": "unclear",
        "price": "unclear",
        "price_kind": "unclear",
    }
    cut = len(text or "")
    for marker in ("<|im_end|>", "<|endoftext|>"):
        at = (text or "").find(marker)
        if at != -1 and at < cut:
            cut = at
    seen = set()
    for line in (text or "")[:cut].splitlines():
        if ": " not in line:
            continue
        key, value = line.split(": ", 1)
        key = key.strip()
        value = value.strip()
        if key not in parsed or key in seen:
            continue
        seen.add(key)
        if key in ("count", "price"):
            parsed[key] = _as_int(value)
        else:
            parsed[key] = value
    return parsed


def extract_text(output):
    lines = (output or "").splitlines()
    for index, line in enumerate(lines):
        if line.startswith("text: "):
            parts = []
            first = line[len("text: "):]
            if first:
                parts.append(first)
            for following in lines[index + 1:]:
                if following.startswith("finished:"):
                    break
                parts.append(following)
            return "\n".join(parts)
    return ""


def run_command(argv):
    return subprocess.run(argv, capture_output=True, text=True, check=False)


def score_row(row, parsed, truth=None):
    ctx = _ctx(row)
    action = ctx.get("action")
    kind = "small_talk" if action is None or action == "talk" else action

    intent = parsed.get("intent", "other")
    # ctx.side is trader-side: "sell" = customer buys, "buy" = customer sells.
    direction = "buy" if ctx.get("side") == "sell" else "sell" if ctx.get("side") == "buy" else None
    if kind == "small_talk":
        return {"kind": kind, "correct": intent == "other", "wrong_good": False,
                "wrong_direction": intent != "other", "wrong_count": False, "wrong_price": False,
                "unclear": False, "smalltalk_as_trade": intent in ("buy", "sell", "accept", "refuse")}
    if kind == "accept":
        wrong_direction = intent != "accept" and (direction is None or intent != direction)
    elif kind in ("counter", "offer", "refuse"):
        wrong_direction = direction is None or intent != direction
    else:
        wrong_direction = intent != "other"

    good = parsed.get("good", "unclear")
    wrong_good = good == "unclear" or good not in allowed_goods(ctx)
    if not wrong_good and "good" in ctx and ctx["good"] is not None and good != ctx["good"]:
        wrong_good = True

    has_count = "count" in ctx and ctx["count"] is not None and ctx["count"] >= 1
    scored_count = has_count and _line_states_number(row.get("player", ""))
    if scored_count:
        wrong_count = parsed.get("count", "unclear") == "unclear" or parsed.get("count") != ctx["count"]
    elif has_count:
        wrong_count = parsed.get("count", "unclear") != "unclear" and parsed.get("count") != ctx["count"]
    else:
        wrong_count = False

    if kind == "accept":
        wrong_price = parsed.get("price", "unclear") == "unclear" or "price" not in ctx or ctx["price"] is None or parsed.get("price") != ctx["price"]
    elif kind == "counter":
        wrong_price = parsed.get("price", "unclear") == "unclear"
    else:
        wrong_price = False
    entry = truth if isinstance(truth, dict) and "price" in truth else truth.get(row.get("id")) if isinstance(truth, dict) else None
    if not isinstance(entry, dict):
        entry = None
    price_unscored = False
    wrong_price_kind = False
    if kind in ("counter", "offer"):
        if entry is None or entry.get("price") is None:
            price_unscored = True
            wrong_price = False
        else:
            wrong_price = parsed.get("price", "unclear") == "unclear" or parsed.get("price") != entry["price"]
    scored_price_kind = kind in ("accept", "counter", "offer") and entry is not None and entry.get("price_kind") is not None
    if scored_price_kind:
        wrong_price_kind = parsed.get("price_kind", "unclear") != entry["price_kind"]

    scored_price = kind in ("accept", "counter", "offer")
    unclear = (
        good == "unclear"
        or (scored_count and parsed.get("count", "unclear") == "unclear")
        or (scored_price and parsed.get("price", "unclear") == "unclear")
        or (scored_price_kind and parsed.get("price_kind", "unclear") == "unclear")
    )

    correct = not (wrong_good or wrong_direction or wrong_count or wrong_price or wrong_price_kind or price_unscored)

    return {
        "kind": kind,
        "correct": correct,
        "wrong_good": wrong_good,
        "wrong_direction": wrong_direction,
        "wrong_count": wrong_count,
        "wrong_price": wrong_price,
        "price_unscored": price_unscored,
        "wrong_price_kind": wrong_price_kind,
        "unclear": unclear,
        "smalltalk_as_trade": False,
    }


def _summarize_group(records):
    seconds = sorted(r.get("seconds", 0.0) for r in records)
    if seconds:
        mean_s = sum(seconds) / len(seconds)
        rank = max(1, math.ceil(0.95 * len(seconds)))
        p95_s = float(seconds[min(rank, len(seconds)) - 1])
    else:
        mean_s = 0.0
        p95_s = 0.0
    return {
        "n": len(records),
        "correct": sum(1 for r in records if r.get("correct")),
        "wrong_good": sum(1 for r in records if r.get("wrong_good")),
        "wrong_direction": sum(1 for r in records if r.get("wrong_direction")),
        "wrong_count": sum(1 for r in records if r.get("wrong_count")),
        "wrong_price": sum(1 for r in records if r.get("wrong_price")),
        "price_unscored": sum(1 for r in records if r.get("price_unscored")),
        "wrong_price_kind": sum(1 for r in records if r.get("wrong_price_kind")),
        "unclear": sum(1 for r in records if r.get("unclear")),
        "smalltalk_as_trade": sum(1 for r in records if r.get("smalltalk_as_trade")),
        "mean_s": mean_s,
        "p95_s": p95_s,
    }


def summarize(records):
    groups = {}
    for record in records:
        groups.setdefault(record.get("kind"), []).append(record)
    result = {kind: _summarize_group(group) for kind, group in groups.items()}
    result["overall"] = _summarize_group(list(records))
    return result


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--model", required=True)
    parser.add_argument("--llmrun", default="llmrun")
    parser.add_argument("--out", required=True)
    parser.add_argument("--report", default=None)
    parser.add_argument("--max-new", type=int, default=64)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--only-ids", default=None)
    parser.add_argument("--truth", default=None)
    args = parser.parse_args(argv)

    truth_by_id = {}
    if args.truth is not None:
        with open(args.truth) as h:
            truth_by_id = {e["id"]: e for l in h if l.strip() for e in [json.loads(l)]}

    only_ids = None
    if args.only_ids is not None:
        only_ids = set()
        with open(args.only_ids) as handle:
            for line in handle:
                line = line.strip()
                if line:
                    only_ids.add(line)

    rows = []
    with open(args.input) as handle:
        for line in handle:
            if not line.strip():
                continue
            row = json.loads(line)
            if only_ids is not None and row.get("id") not in only_ids:
                continue
            rows.append(row)

    successful = []
    failed_ids = []
    with open(args.out, "w") as out:
        for row in rows:
            start = time.monotonic()
            # Fresh grammar file per row: allowed goods depend on the row's ctx.
            tmp = tempfile.NamedTemporaryFile(delete=False, mode="w", suffix=".txt")
            try:
                tmp.write(build_grammar(row))
                tmp.close()
                result = run_command([
                    args.llmrun, "gen", args.model, build_prompt(row),
                    str(args.max_new), "twin", "--threads", str(args.threads), "--special",
                    "--grammar-file", tmp.name,
                ])
            finally:
                tmp.close()
                if os.path.exists(tmp.name):
                    os.unlink(tmp.name)
            seconds = time.monotonic() - start
            if result.returncode != 0:
                failed_ids.append(row.get("id"))
                out.write(json.dumps({
                    "id": row.get("id"), "raw": "", "parsed": None,
                    "correct": False, "failed": True,
                    "error": "exit %s" % result.returncode, "seconds": seconds,
                }) + "\n")
                continue
            raw = extract_text(result.stdout)
            if raw == "":
                failed_ids.append(row.get("id"))
                out.write(json.dumps({
                    "id": row.get("id"), "raw": "", "parsed": None,
                    "correct": False, "failed": True,
                    "error": "no text: line", "seconds": seconds,
                }) + "\n")
                continue
            if any(line.startswith("finished: 0") for line in result.stdout.splitlines()):
                failed_ids.append(row.get("id"))
                out.write(json.dumps({
                    "id": row.get("id"), "raw": raw, "parsed": None,
                    "correct": False, "failed": True,
                    "error": "finished: 0", "seconds": seconds,
                }) + "\n")
                continue
            missing = [key for key in ("intent", "good", "count", "price", "price_kind")
                       if not any(line.startswith(key + ": ") for line in raw.splitlines())]
            if missing:
                failed_ids.append(row.get("id"))
                out.write(json.dumps({
                    "id": row.get("id"), "raw": raw, "parsed": None,
                    "correct": False, "failed": True,
                    "error": "missing fields: " + ", ".join(missing), "seconds": seconds,
                }) + "\n")
                continue
            parsed = parse_reader_text(raw)
            scored = score_row(row, parsed, truth=truth_by_id if truth_by_id else None)
            record = {
                "id": row.get("id"), "raw": raw, "parsed": parsed,
                "correct": scored["correct"], "seconds": seconds,
            }
            out.write(json.dumps(record) + "\n")
            successful.append(dict(scored, seconds=seconds))

    if args.report is not None:
        report = summarize(successful)
        report["failed"] = len(failed_ids)
        report["failed_ids"] = failed_ids
        with open(args.report, "w") as handle:
            json.dump(report, handle, indent=2)

    return 1 if failed_ids else 0


if __name__ == "__main__":
    raise SystemExit(main())
