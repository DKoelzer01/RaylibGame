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


def _one_edit(a, b):
    # True only when a is b with one letter dropped, or with two
    # adjacent letters swapped. A substitution or an added letter
    # is not a typo: it would turn a real word into a field word.
    if a == b:
        return False
    if len(a) == len(b):
        diffs = [k for k in range(len(a)) if a[k] != b[k]]
        return len(diffs) == 2 and diffs[1] == diffs[0] + 1 \
            and a[diffs[0]] == b[diffs[1]] and a[diffs[1]] == b[diffs[0]]
    if len(b) != len(a) + 1:
        return False
    k = 0
    while k < len(a) and a[k] == b[k]:
        k += 1
    return a[k:] == b[k + 1:]


def _canon(token, candidates):
    if token in candidates:
        return token
    if len(token) < 5:
        return None
    hits = [c for c in candidates if _one_edit(token, c)]
    return hits[0] if len(hits) == 1 else None


DECOR_WORDS = ("decor", "decoration", "adornment", "ornamentation", "decorated")
FIELD_WORDS = ("windows", "window", "openings", "opening") + DECOR_WORDS


def _field_word(token):
    if token == "decr":
        return "decor"
    hit = _canon(token, FIELD_WORDS)
    return "windows" if hit in ("windows", "window", "openings", "opening") \
        else "decor" if hit else None


def _is_roof_word(token):
    return _canon(token, ["roof"]) == "roof"


PHRASES = [
    ("size", ("moderate", "size"), "medium"),
    ("size", ("moderately", "sized"), "medium"),
    ("size", ("moderate", "sized"), "medium"),
    ("size", ("middling", "size"), "medium"),
    ("roof", ("one", "sloped"), "shed"),
    ("roof", ("single", "sloped"), "shed"),
    ("roof", ("single", "sloping"), "shed"),
    ("roof", ("slanted", "single", "slope"), "shed"),
    ("roof", ("single", "sided"), "shed"),
    ("roof", ("pointed", "top"), "cone"),
    ("roof", ("rounded", "top"), "dome"),
    ("roof", ("level", "top"), "flat"),
    ("roof", ("pitched", "peak"), "gable"),
    ("roof", ("open", "sky", "above"), "none"),
    ("roof", ("jagged", "zigzag"), "sawtooth"),
    ("windows", ("near", "the", "ground"), "low"),
    ("windows", ("near", "the", "bottom"), "low"),
    ("windows", ("mid", "height"), "med"),
    ("windows", ("medium", "height"), "med"),
    ("windows", ("average", "height"), "med"),
    ("windows", ("middling", "height"), "med"),
    ("windows", ("middle", "height"), "med"),
    ("decor", ("lots", "of"), "high"),
    ("decor", ("plenty", "of"), "high"),
    ("decor", ("moderate", "amount", "of"), "med"),
    ("decor", ("medium", "amount", "of"), "med"),
    ("purpose", ("place", "for", "keeping", "things"), "storage"),
]
PHRASES.sort(key=lambda item: -len(item[1]))

# key -> (field, value, required adjacent field or None)
SYNONYMS = {
    "spacious": ("size", "large", "no-field"),
    "tiny": ("size", "small", "no-field"),
    "compact": ("size", "small", "no-field"),
    "level": ("roof", "flat", "roof"),
    "curved": ("roof", "barrel", "roof"),
    "tall": ("windows", "high", "windows"),
    "short": ("windows", "low", "windows"),
    "moderate": ("windows", "med", "windows"),
    "middling": ("windows", "med", "windows"),
    "little": ("decor", "low", "decor"),
    "plain": ("decor", "low", "decor"),
    "sparse": ("decor", "low", "decor"),
    "minimal": ("decor", "low", "decor"),
    "undecorated": ("decor", "low", "decor"),
    "peaked": ("roof", "gable", "roof"),
    "moderately": ("decor", "med", "decor"),
}
# moderate/middling also mean med for decor when next to a decor word.
DECOR_MED_WORDS = ("moderate", "middling")


def predict(sentence, offered):
    raw = re.findall(r"[a-z0-9]+|[,;]", sentence.lower())
    segments, segment = [], []
    for token in raw:
        if token in (",", ";"):
            segments.append(segment)
            segment = []
        else:
            segment.append(token)
    segments.append(segment)
    other_roof = any(_canon(token, offered.get("roofs", [])) not in (None, "none")
                     for tokens in segments for token in tokens)
    result = {}
    for tokens in segments:
        i = 0
        negated = False
        while i < len(tokens):
            token = tokens[i]
            if _canon(token, ["not"]) == "not":
                negated = True
                i += 1
                continue
            if negated:
                is_value = any(_canon(token, offered.get(key, [])) is not None
                               for key in list(FIELD_KEYS.values()) + ["purposes"]) \
                    or _canon(token, ["medium"]) is not None \
                    or any(_canon(token, [key]) == key for key in SYNONYMS)
                if token in ("or", "and", "a", "an", "the") or is_value:
                    i += 1
                    continue
                negated = False
            # Phrase synonyms first: set once, then skip the phrase words.
            phrase = next((p for p in PHRASES
                           if i + len(p[1]) <= len(tokens)
                           and all(_canon(tokens[i + k], [word]) == word
                                   for k, word in enumerate(p[1]))), None)
            if phrase is not None and phrase[0] in ("windows", "decor", "roof") \
                    and phrase[1] not in (("pointed", "top"), ("level", "top"),
                                          ("pitched", "peak"), ("open", "sky", "above"),
                                          ("rounded", "top"), ("single", "sloped")):
                neighbours = []
                if i > 0:
                    neighbours.append(tokens[i - 1])
                if i + len(phrase[1]) < len(tokens):
                    neighbours.append(tokens[i + len(phrase[1])])
                if phrase[0] == "roof":
                    adjacent = any(_is_roof_word(t) for t in neighbours)
                else:
                    adjacent = any(_field_word(t) == phrase[0] for t in neighbours)
                if not adjacent:
                    phrase = None
            if phrase is not None and phrase[1] == ("rounded", "top") \
                    and any(0 <= j < len(tokens) and _field_word(tokens[j]) == "windows"
                            for j in (i - 1, i + len(phrase[1]))):
                # "rounded top windows" describes windows, not a roof.
                phrase = None
            if phrase is not None and phrase[0] == "size":
                nxt = tokens[i + len(phrase[1])] if i + len(phrase[1]) < len(tokens) else None
                if nxt is not None and (_field_word(nxt) is not None or _is_roof_word(nxt)):
                    phrase = None
            if phrase is not None and phrase[1] in (("level", "top"), ("pitched", "peak"),
                                                    ("open", "sky", "above")):
                end = i + len(phrase[1])
                nxt = tokens[end] if end < len(tokens) else None
                prev = tokens[i - 1] if i > 0 else None
                near_roof = (nxt is not None and _is_roof_word(nxt)) or \
                    (prev is not None and _is_roof_word(prev))
                ok_place = nxt is None or near_roof or \
                    _canon(nxt, ["please", "and"]) is not None
                negated = any(_canon(t, ["not", "no", "without", "don"]) is not None
                              for t in tokens[max(0, i - 4):i])
                if not ok_place or negated:
                    phrase = None
            if phrase is not None:
                field, _, value = phrase
                if phrase[1] == ("open", "sky", "above"):
                    if not other_roof and "none" in offered.get("roofs", []):
                        result["roof"] = "none"
                elif value in offered.get(FIELD_KEYS[field], []):
                    result[field] = value
                i += len(phrase[1])
                continue
            if _canon(token, ["no", "without"]) in ("no", "without") \
                    and "none" in offered.get("roofs", []) and not other_roof:
                # "no roof" or "without a roof": the roof word sits one
                # token (or one article) ahead; a following field word
                # ("no roof decorations") is not a roof.
                if _canon(token, ["no"]) == "no":
                    roof_at = i + 1 if i + 1 < len(tokens) \
                        and _canon(tokens[i + 1], ["roof"]) == "roof" else None
                else:
                    roof_at = i + 1 if i + 1 < len(tokens) \
                        and _canon(tokens[i + 1], ["roof"]) == "roof" else \
                        i + 2 if i + 2 < len(tokens) \
                        and _canon(tokens[i + 1], ["a"]) == "a" \
                        and _canon(tokens[i + 2], ["roof"]) == "roof" else None
                if roof_at is not None:
                    nxt = tokens[roof_at + 1] if roof_at + 1 < len(tokens) else None
                    if _canon(token, ["without"]) == "without":
                        # "without a roof X" is "none" only at segment
                        # end (punctuation splits segments) or before
                        # "please"/"and"; "terrace", "hatch", "beams"
                        # make "roof" a modifier, not a missing roof.
                        gives_none = nxt is None or _canon(
                            nxt, ["please", "and"]) in ("please", "and")
                    else:
                        # "no roof": a following field word,
                        # "decorations" or "garden" makes "roof" a
                        # modifier; other words ("and", "on", "for")
                        # still give none.
                        gives_none = not (nxt is not None and (
                            _field_word(nxt) is not None
                            or _canon(nxt, ["decorations", "garden"])
                            is not None))
                    if gives_none:
                        result["roof"] = "none"
                        i += roof_at - i
                        continue
            if _canon(token, ["medium"]) == "medium" and i + 1 < len(tokens) \
                    and _canon(tokens[i + 1], ["amount", "number", "count"]) is not None:
                # "a medium amount/number/count of ..." counts things,
                # it sets no size/windows/decor value.
                i += 1
                continue
            if _canon(token, ["medium"]) == "medium":
                # "medium windows" / "decor medium" -> med for that
                # field when med is offered; not also a size. A field
                # word on either side binds medium to that field only:
                # if it does not offer med, medium sets nothing.
                adjacent = next((_field_word(tokens[j])
                                 for j in (i + 1, i - 1)
                                 if 0 <= j < len(tokens)
                                 and _field_word(tokens[j])), None)
                if adjacent is not None:
                    if "med" in offered.get(adjacent, []):
                        result[adjacent] = "med"
                elif "medium" in offered.get("sizes", []):
                    result["size"] = "medium"
                i += 1
                continue
            if _canon(token, ["rounded"]) == "rounded":
                # "rounded" fits barrel or dome; pick only when exactly
                # one is offered, and only beside a roof word.
                if any(_is_roof_word(tokens[j]) for j in (i - 1, i + 1)
                       if 0 <= j < len(tokens)):
                    barrel = "barrel" in offered.get("roofs", [])
                    dome = "dome" in offered.get("roofs", [])
                    if barrel and not dome:
                        result["roof"] = "barrel"
                    elif dome and not barrel:
                        result["roof"] = "dome"
                i += 1
                continue
            synonym = next(((key, SYNONYMS[key]) for key in SYNONYMS
                            if _canon(token, [key]) == key), None)
            if synonym is not None:
                _, (field, value, required) = synonym
                neighbours = [tokens[j] for j in (i - 1, i + 1) if 0 <= j < len(tokens)]
                if required == "no-field":
                    if not any(_field_word(t) or _is_roof_word(t) for t in neighbours) \
                            and value in offered.get(FIELD_KEYS[field], []):
                        result[field] = value
                elif required == "roof":
                    if any(_is_roof_word(t) for t in neighbours) \
                            and value in offered.get(FIELD_KEYS[field], []):
                        result[field] = value
                elif required is not None and any(
                        0 <= j < len(tokens) and _field_word(tokens[j]) == required
                        for j in (i + 1, i - 1)) \
                        and value in offered.get(FIELD_KEYS[field], []):
                    result[field] = value
                elif required == "windows" and token in DECOR_MED_WORDS and any(
                        0 <= j < len(tokens) and _field_word(tokens[j]) == "decor"
                        for j in (i + 1, i - 1)) \
                        and "med" in offered.get("decor", []):
                    result["decor"] = "med"
                i += 1
                continue
            matches = []
            for field, key in FIELD_KEYS.items():
                canon = _canon(token, offered.get(key, []))
                if canon is not None:
                    matches.append((field, canon))
            if len(matches) > 1:
                # A shared value (low/med/high) goes to ONE field:
                # the field word right after it, else the one right
                # before it, else the only field word in this segment.
                # With no such field word it sets nothing: guessing
                # would give a wrong value.
                if i + 1 < len(tokens) and _field_word(tokens[i + 1]) in [f for f, _ in matches]:
                    matches = [(f, v) for f, v in matches if f == _field_word(tokens[i + 1])]
                elif i > 0 and _field_word(tokens[i - 1]) in [f for f, _ in matches]:
                    matches = [(f, v) for f, v in matches if f == _field_word(tokens[i - 1])]
                else:
                    present = [f for f, _ in matches
                               if any(_field_word(t) == f for t in tokens)]
                    matches = [(f, v) for f, v in matches if f == present[0]] \
                        if len(present) == 1 else []
            if len(matches) == 1 and matches[0][0] in ("windows", "decor"):
                # A level word binds only to the field word right
                # next to it (next wins over previous). If that field
                # is not the matched one, the word sets nothing, even
                # when the other field offers the level: "med windows"
                # must not become decor=med when windows lacks med.
                adjacent = next((_field_word(tokens[j])
                                 for j in (i + 1, i - 1)
                                 if 0 <= j < len(tokens)
                                 and _field_word(tokens[j])), None)
                if adjacent is not None and adjacent != matches[0][0] \
                        and not any(_field_word(tokens[j]) == matches[0][0]
                                    for j in range(i + 1, len(tokens))):
                    # The matched field word appearing only later in
                    # the segment ("low windows and decor") still
                    # takes the value; one appearing only earlier
                    # ("high decor and med windows") does not.
                    matches = []
            if len(matches) == 1 and matches[0][0] == "size" \
                    and i + 1 < len(tokens) \
                    and _field_word(tokens[i + 1]) == "windows":
                # Only a size word directly before "windows" describes
                # the windows, not the building; decide from the
                # sentence, not from whether a windows value was stored.
                matches = []
            for field, canon in matches:
                if field == "roof" and canon == "shed" and i > 0 \
                        and _canon(tokens[i - 1], offered.get("purposes", [])) is not None:
                    # "storage shed" names the building, not a roof.
                    continue
                result[field] = canon
            number = _number(token)
            if _canon(token, ["single"]) == "single":
                number = 1
            if number is not None and i + 1 < len(tokens) \
                    and _canon(tokens[i + 1], ("storey", "storeys", "story")) \
                    and not (_canon(token, ["single"]) == "single" and "storeys" in result):
                # Only the number before the keyword counts; "single"
                # never overrides a storeys value already set.
                result["storeys"] = number
            i += 1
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
