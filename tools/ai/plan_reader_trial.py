"""Helpers for the plan-reader trial: grammar, prompt, and answer parsing."""

FIELDS = ["purpose", "size", "storeys", "roof", "windows", "decor"]
FIELD_KEYS = {"purpose": "purposes", "size": "sizes", "roof": "roofs", "windows": "windows", "decor": "decor"}
STOREYS_VALUES = ["1", "2", "3", "4", "5", "6"]
NOT_SAID = "not said"
EOS_TOKENS = ("<|im_end|>", "<|endoftext|>")


def allowed_values(field, offered):
    if field == "storeys":
        return list(STOREYS_VALUES)
    return list(offered.get(FIELD_KEYS[field], []))


def missing_fields(rule_filled, offered):
    return [f for f in FIELDS if f not in rule_filled and allowed_values(f, offered)]


def _lit(w):
    return '"' + w.replace('\\', '\\\\').replace('"', '\\"').replace('\n', '\\n') + '"'


def cut_at_eos(text):
    cut = None
    for token in EOS_TOKENS:
        index = text.find(token)
        if index != -1 and (cut is None or index < cut):
            cut = index
    return text[:cut] if cut is not None else text


def _ordered(asked):
    return [f for f in FIELDS if f in asked]


def build_grammar(asked, offered):
    ordered = _ordered(asked)
    if not ordered:
        return 'root ::= ""\n'
    lines = []
    first = ordered[0]
    lines.append(f'root ::= {_lit(first + " ")} {first} {_lit(chr(10))} tail1')
    for field in ordered:
        values = allowed_values(field, offered) + [NOT_SAID]
        lines.append(f'{field} ::= ' + ' | '.join(_lit(v) for v in values))
    for index, field in enumerate(ordered[:-1]):
        nxt = ordered[index + 1]
        lines.append(f'tail{index + 1} ::= {_lit("")} | {_lit(nxt + " ")} {nxt} {_lit(chr(10))} tail{index + 2}')
    lines.append(f'tail{len(ordered)} ::= {_lit("")}')
    return '\n'.join(lines) + '\n'


def build_prompt(sentence, asked, offered, rule_filled):
    lines = ["request: " + sentence]
    for field in FIELDS:
        if field in rule_filled:
            lines.append(f"already: {field} {rule_filled[field]}")
    for field in _ordered(asked):
        values = allowed_values(field, offered) + [NOT_SAID]
        lines.append(f"{field}: {', '.join(values)}")
    return '\n'.join(lines) + '\n'


def _first_values(text, asked):
    seen = {}
    for line in cut_at_eos(text).splitlines():
        parts = line.strip().split(None, 1)
        if len(parts) != 2:
            continue
        field, value = parts[0], parts[1].strip()
        if field in asked and field not in seen:
            seen[field] = value
    return seen


def parse_answer(text, asked, offered):
    result = {}
    for field, value in _first_values(text, asked).items():
        if value == NOT_SAID:
            result[field] = value
        elif value in allowed_values(field, offered):
            result[field] = int(value) if field == "storeys" else value
    return result


def invalid_fields(text, asked, offered):
    first = _first_values(text, asked)
    return [f for f in FIELDS
            if f in first and first[f] != NOT_SAID and first[f] not in allowed_values(f, offered)]
