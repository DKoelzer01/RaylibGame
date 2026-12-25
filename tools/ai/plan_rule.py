import re
import sys

NUMBER_WORDS = {"one": 1, "two": 2, "three": 3, "four": 4, "five": 5, "six": 6}
FIELD_KEYS = {"purpose": "purposes", "size": "sizes", "roof": "roofs",
              "windows": "windows", "decor": "decor"}


def _number(token):
    if token.isdigit():
        value = int(token)
        return value if 1 <= value <= 6 else None
    return NUMBER_WORDS.get(token)


def predict(sentence, offered):
    tokens = re.findall(r"[a-z0-9]+", sentence.lower())
    result = {}
    for i, token in enumerate(tokens):
        matches = [field for field, key in FIELD_KEYS.items()
                   if token in offered.get(key, [])]
        if len(matches) > 1:
            # Shared values (low/med/high) belong to the field named
            # next to them, e.g. "low windows" vs "high decor".
            neighbours = [tokens[j] for j in (i - 1, i + 1) if 0 <= j < len(tokens)]
            named = [f for f in matches if f in neighbours]
            if named:
                matches = named
        for field in matches:
            result[field] = token
        number = _number(token)
        if number is not None:
            neighbours = [tokens[j] for j in (i - 1, i + 1) if 0 <= j < len(tokens)]
            if any(t in ("storey", "storeys") for t in neighbours):
                result["storeys"] = number
    return result


FIELDS = ("purpose", "size", "storeys", "roof", "windows", "decor")


def _tally(rows):
    fields = {name: [0, 0] for name in FIELDS}
    all_right = 0
    for row in rows:
        case = row["case"]
        predicted = predict(row["sentence"], case["offered"])
        stated = {name: case[name] for name in FIELDS if name in case}
        ok = (all(predicted.get(name) == value for name, value in stated.items())
              and all(name in stated for name in predicted))
        for name, value in stated.items():
            fields[name][1] += 1
            if predicted.get(name) == value:
                fields[name][0] += 1
        if ok:
            all_right += 1
    return {"fields": {name: tuple(v) for name, v in fields.items()},
            "all_fields": (all_right, len(rows))}


def score(rows):
    by_style = {}
    for row in rows:
        by_style.setdefault(row["case"].get("style", "unknown"), []).append(row)
    return {"fields": _tally(rows)["fields"], "all_fields": _tally(rows)["all_fields"],
            "by_style": {style: _tally(group) for style, group in by_style.items()}}


def render_score(report):
    lines = [f"{name}: {c}/{s}" for name, (c, s) in report["fields"].items()]
    lines.append(f"all-fields: {report['all_fields'][0]}/{report['all_fields'][1]}")
    lines.append("by style:")
    for style in sorted(report["by_style"]):
        sub = report["by_style"][style]
        detail = ", ".join(f"{name} {c}/{s}" for name, (c, s) in sub["fields"].items())
        lines.append(f"{style}: {detail}; all-fields {sub['all_fields'][0]}/{sub['all_fields'][1]}")
    return "\n".join(lines) + "\n"


def main(argv):
    if len(argv) != 2:
        print("usage: plan_rule.py <kept.jsonl>", file=sys.stderr)
        sys.exit(2)
    import json
    with open(argv[1], encoding="utf-8") as f:
        rows = [json.loads(line) for line in f if line.strip()]
    print(render_score(score(rows)), end="")


if __name__ == "__main__":
    main(sys.argv)
