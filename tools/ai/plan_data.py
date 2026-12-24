#!/usr/bin/env python3
"""Plan cases for the building-plan adapter: code decides the plan, the teacher words the request."""
import argparse, json, os, random, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import trader_gates as tg  # noqa: E402
import trader_talk_data as td  # noqa: E402

PURPOSES = ["house", "storage", "workshop", "farm", "shrine", "watchpost", "hall"]
SIZES = ["small", "medium", "large"]
ROOFS = {"medieval": ["gable", "hip", "cone", "shed"],
         "colony": ["flat", "shed", "barrel"],
         "native": ["dome", "flat", "pyramid", "none"],
         "steampunk": ["sawtooth", "shed", "gable", "flat"]}
WINDOWS = {"medieval": ["low", "med", "high"],
           "colony": ["low", "med"],
           "native": ["low", "med"],
           "steampunk": ["low", "med"]}
DECOR = ["low", "med", "high"]
STYLES = ["plain", "chatty", "terse", "typos", "numbers-as-words", "self-correction", "indirect", "hostile"]
INSTRUCTION = "Turn the player's building request into plan lines. Write only what the request says. Use only the offered words."
FIELD_ORDER = ["size", "storeys", "wear", "budget", "roof", "windows", "decor"]


def make_cases(n, seed):
    rng = random.Random(seed)
    cases = []
    for i in range(n):
        case = {"id": "p%05d" % i,
                "purpose": rng.choice(PURPOSES),
                "culture": rng.choice(list(ROOFS)),
                "style": rng.choice(STYLES)}
        if rng.random() >= 0.05:  # first with p 0.05 all absent
            if rng.random() >= 0.5:
                case["size"] = rng.choice(SIZES)
            if rng.random() >= 0.5:
                case["storeys"] = rng.randint(1, 6)
            if rng.random() >= 0.5:
                case["wear"] = rng.choice([0, 6, 9])
            if rng.random() >= 0.5:
                case["budget"] = rng.randint(10, 5000)
            if rng.random() >= 0.5:
                case["roof"] = rng.choice(ROOFS[case["culture"]])
            if rng.random() >= 0.5:
                case["windows"] = rng.choice(WINDOWS[case["culture"]])
            if rng.random() >= 0.5:
                case["decor"] = rng.choice(DECOR)
        offered = {}
        k = rng.randint(3, 7)
        others = [p for p in PURPOSES if p != case["purpose"]]
        purposes = rng.sample(others, k - 1) + [case["purpose"]]
        rng.shuffle(purposes)
        offered["purposes"] = purposes
        for name, values in (("sizes", SIZES), ("roofs", ROOFS[case["culture"]]),
                             ("windows", WINDOWS[case["culture"]]), ("decor", DECOR)):
            offered[name] = list(values)
            rng.shuffle(offered[name])
        for field, key in (("size", "sizes"), ("roof", "roofs"), ("windows", "windows")):
            if field in case and rng.random() < 0.10:  # at most one removal
                word = case.pop(field)
                offered[key].remove(word)
                case["asked_unoffered"] = word
                break
        case["offered"] = offered
        cases.append(case)
    return cases


def prompt(offered, sentence):
    return (INSTRUCTION + "\npurpose: " + ", ".join(offered["purposes"]) +
            "\nsize: " + ", ".join(offered["sizes"]) +
            "\nroof: " + ", ".join(offered["roofs"]) +
            "\nwindows: " + ", ".join(offered["windows"]) +
            "\ndecor: " + ", ".join(offered["decor"]) +
            "\nrequest: " + sentence)


def render(case):
    out = "plan v1 building surface\nintent " + case["purpose"] + "\n"
    for name in FIELD_ORDER:
        if name in case:
            out += "%s %s\n" % (name, case[name])
    return out


def check(case, sentence, seen, excluded):
    if not sentence:
        return "empty"
    if len(sentence) > 300:
        return "too long"
    if "\n" in sentence:
        return "newline"
    low = sentence.lower()
    if "plan v1" in low:
        return "plan v1"
    if "intent" in low:
        return "intent"
    n = tg.norm(sentence)
    if seen.near(n) or excluded.near(n):
        return "near duplicate"
    if "storeys" not in case and "budget" not in case:
        if any(c.isdigit() for c in sentence) or set(tg.words(sentence)) & set(tg.NUMBERS):
            return "number"
    return ""


def _exclude_index(paths):
    lines = []
    for path in paths:
        with open(path, encoding="utf-8") as f:
            for line in f:
                line = line.rstrip("\n")
                if not line:
                    continue
                try:
                    row = json.loads(line)
                except ValueError:
                    lines.append(line)
                else:
                    if isinstance(row, dict) and "sentence" in row:
                        lines.append(row["sentence"])
                    else:
                        lines.append(line)
    idx = tg.Index([tg.norm(s) for s in lines])
    for s in lines:
        idx.add(tg.norm(s))
    return idx


def main(argv=None):
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("cases")
    c.add_argument("run")
    c.add_argument("--n", type=int, default=100)
    c.add_argument("--seed", type=int, default=1)
    c.add_argument("--exclude", action="append", default=[])
    args = p.parse_args(argv)
    if args.cmd == "cases":
        if args.exclude:
            _exclude_index(args.exclude)
        cases = make_cases(args.n, args.seed)
        os.makedirs(args.run, exist_ok=True)
        td.write_jsonl(os.path.join(args.run, "cases.jsonl"), cases)
        print(len(cases))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
