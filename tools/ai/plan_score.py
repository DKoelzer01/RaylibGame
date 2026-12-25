import json
import sys

FIELDS = ("purpose", "size", "storeys", "wear10", "budget", "roof", "windows", "decor")

INSTRUCTION = "Turn the player's building request into plan lines. Write only what the request says. Use only the offered words."


def build_case(row):
    offered = row["offered"]
    prompt = (
        INSTRUCTION
        + "\npurpose: " + ", ".join(offered["purposes"])
        + "\nsize: " + ", ".join(offered["sizes"])
        + "\nroof: " + ", ".join(offered["roofs"])
        + "\nwindows: " + ", ".join(offered["windows"])
        + "\ndecor: " + ", ".join(offered["decor"])
        + "\nrequest: " + row["sentence"]
    )
    return {
        "id": row["id"],
        "cat": "plan-v2",
        "player": prompt,
        "ctx": {
            "purposes": offered["purposes"],
            "sizes": offered["sizes"],
            "roofs": offered["roofs"],
            "windows": offered["windows"],
            "decor": offered["decor"],
            "eras": ["A", "B", "C"],
            "buildings": ["barn", "bench", "forge", "mill", "silo", "store", "vault"],
            "slots": ["pit", "store", "door"],
            "maxStoreys": 99,
            "sizeBudget": 99999,
        },
        "schema": "layout_hints_building",
    }


def parse_reply(reply):
    # Only newline-terminated lines count: the final segment is dropped.
    lines = reply.split("\n")[:-1]
    parsed = {name: None for name in FIELDS}
    if not lines or lines[0] != "plan v1 building surface":
        return parsed
    seen = set()
    for line in lines[1:]:
        parts = line.split(" ", 1)
        if len(parts) != 2 or parts[1] == "":
            continue
        key, token = parts
        mapping = {
            "intent": "purpose",
            "size": "size",
            "storeys": "storeys",
            "wear": "wear10",
            "budget": "budget",
            "roof": "roof",
            "windows": "windows",
            "decor": "decor",
        }
        if key not in mapping or mapping[key] in seen:
            continue
        seen.add(mapping[key])
        if mapping[key] in ("storeys", "wear10", "budget"):
            try:
                parsed[mapping[key]] = int(token)
            except ValueError:
                parsed[mapping[key]] = token
        else:
            parsed[mapping[key]] = token
    return parsed


def _is_set(name, expected):
    # Unset sentinels: "" for words, 0 for storeys/budget, -1 for wear10 (0 is set).
    if name == "purpose":
        if isinstance(expected, list):
            return bool(expected)
        return isinstance(expected, str) and expected != "" and not expected.startswith("NO_EQUIV")
    if name == "wear10":
        return expected != -1
    if name in ("storeys", "budget"):
        return expected != 0
    return expected != ""


def _is_correct(name, expected, given):
    if name == "purpose" and isinstance(expected, list):
        return given in expected
    if name == "wear10" and isinstance(expected, list):
        return isinstance(given, int) and not isinstance(given, bool) and expected[0] <= given <= expected[1]
    return given == expected


def merge_rule(rule, parsed):
    # A rule value always wins; the adapter never fills storeys, wear10 or budget.
    merged = {}
    for name in FIELDS:
        value = rule.get(name)
        if value is None and name not in ("storeys", "wear10", "budget"):
            value = parsed[name]
        merged[name] = value
    return merged


def score_rows(heldout, results, rules=None):
    first = {}
    for row in results:
        first.setdefault(row["id"], row.get("reply", ""))
    first_rule = {}
    for row in rules or []:
        first_rule.setdefault(row["id"], row.get("values", {}))
    field_stats = {name: [0, 0] for name in FIELDS}
    all_correct = 0
    invented = 0
    unset_total = 0
    omitted = 0
    wrong = 0
    set_total = 0
    missing = []
    for row in heldout:
        expected = row["expected"]
        row_id = row["id"]
        if row_id not in first:
            missing.append(row_id)
            given = {name: None for name in FIELDS}
        else:
            given = parse_reply(first[row_id])
        if rules is not None:
            given = merge_rule(first_rule.get(row_id, {}), given)
        case_ok = True
        for name in FIELDS:
            exp = expected.get(name)
            if name == "purpose":
                if not _is_set(name, exp):
                    # purpose is never scored and never counts towards invented
                    continue
            elif not _is_set(name, exp):
                unset_total += 1
                if given[name] is not None:
                    invented += 1
                    case_ok = False
                continue
            set_total += 1
            field_stats[name][1] += 1
            if given[name] is None:
                omitted += 1
                case_ok = False
            elif _is_correct(name, exp, given[name]):
                field_stats[name][0] += 1
            else:
                wrong += 1
                case_ok = False
        if case_ok:
            all_correct += 1
    report = {
        "fields": {name: tuple(field_stats[name]) for name in FIELDS},
        "all_fields": (all_correct, len(heldout)),
        "invented": (invented, unset_total),
        "omitted": (omitted, set_total),
        "wrong": (wrong, set_total),
        "missing": missing,
    }
    return report


def render_score(report):
    lines = []
    for name in FIELDS:
        correct, scored = report["fields"][name]
        lines.append(f"{name}: {correct}/{scored}")
    lines.append(f"all-fields: {report['all_fields'][0]}/{report['all_fields'][1]}")
    lines.append(f"invented: {report['invented'][0]}/{report['invented'][1]}")
    lines.append(f"omitted: {report['omitted'][0]}/{report['omitted'][1]}")
    lines.append(f"wrong: {report['wrong'][0]}/{report['wrong'][1]}")
    lines.append("missing: " + (", ".join(report["missing"]) if report["missing"] else "none"))
    return "\n".join(lines) + "\n"


def main(argv):
    if len(argv) >= 2 and argv[1] == "cases":
        with open(argv[2], "r", encoding="utf-8") as f:
            rows = [json.loads(line) for line in f if line.strip()]
        with open(argv[3], "w", encoding="utf-8") as out:
            for row in rows:
                out.write(json.dumps(build_case(row)) + "\n")
    elif len(argv) >= 2 and argv[1] == "score":
        with open(argv[2], "r", encoding="utf-8") as f:
            heldout = [json.loads(line) for line in f if line.strip()]
        with open(argv[3], "r", encoding="utf-8") as f:
            results = [json.loads(line) for line in f if line.strip()]
        rules = None
        if len(argv) > 4:
            with open(argv[4], "r", encoding="utf-8") as f:
                rules = [json.loads(line) for line in f if line.strip()]
        print(render_score(score_rows(heldout, results, rules)), end="")
    else:
        print(
            "usage: plan_score.py cases <heldout.jsonl> <out.jsonl>\n"
            "       plan_score.py score <heldout.jsonl> <results.jsonl> [<rule.jsonl>]",
            file=sys.stderr,
        )
        sys.exit(2)


if __name__ == "__main__":
    main(sys.argv)
