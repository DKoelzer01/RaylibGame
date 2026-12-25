import re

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
