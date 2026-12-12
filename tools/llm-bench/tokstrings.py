#!/usr/bin/env python3
"""The tokenizer-diff string set (#3721): ~1,000 game strings as JSON Lines.

Built only from files in the tree plus a few pinned edge strings, so two runs on the same tree give the same set
byte for byte: no randomness, no clock.
"""
import argparse
import json
import os

# The three added special tokens, copied from the vocabulary build in src/engine/llm/llm_tokenizer.cpp (lines 200-210).
TOK_END_OF_TEXT = "<|endoftext|>"
TOK_START_MESSAGE = "<|im_start|>"
TOK_END_MESSAGE = "<|im_end|>"

# The data files hold the game text the tokenizer has to cope with, in reading order: (path under root, kept lines).
# SOURCES_ITEMS is the first entry: it is the one file with a field rule (see build_strings).
SOURCES_ITEMS = os.path.join("resources", "data", "items.txt")
SOURCES = (
    (SOURCES_ITEMS, 300),
    (os.path.join("resources", "data", "recipes.txt"), 300),
    (os.path.join("resources", "data", "machine_recipes.txt"), 250),
    (os.path.join("resources", "data", "quests.txt"), 100),
    (os.path.join("resources", "data", "help.txt"), 50),
)


def _read_lines(path, n):
    """The first n kept lines of a file: empty lines and "# " comment lines carry no game text, a missing file none."""
    try:
        with open(path, "r", encoding="utf-8") as fh:
            text = fh.read()
    except OSError:
        return []

    kept = []
    for raw in text.splitlines():
        line = raw[:-1] if raw.endswith("\r") else raw  # a trailing "\r\n" is a line ending, not text
        if not line or line.startswith("#"):
            continue
        kept.append(line)
        if len(kept) == n:
            break
    return kept


def build_strings(root):
    """The string set: the game text first, then the pinned edge cases."""
    strings = []

    for path, n in SOURCES:
        for line in _read_lines(os.path.join(root, path), n):
            # items.txt is "id | display name | kind | colour | description": with 3 or more "|" fields the display
            # name (field 1) is the text a player reads; every other file keeps the whole line.
            if path == SOURCES[0][0]:
                fields = line.split("|")
                line = fields[1] if len(fields) >= 3 else line
            strings.append(line)

    strings.append("")  # an empty string: the encoder must return nothing without failing
    strings.append("The quick brown fox jumps over the lazy dog.")
    strings.append("Zurich Straße naïve café 日本語")  # letters outside ASCII, and the ß
    strings.append("1234567890123456789012345678901234567890")  # 40 digits: longer than any single merge
    strings.append("1,234,567")  # digits split by punctuation
    strings.append("stone   bricks")  # three spaces between two words
    strings.append("line one\nline two\nline three")  # embedded newlines
    strings.append("a\tb\tc")  # embedded tabs
    strings.append(TOK_END_OF_TEXT)  # a special token on its own
    # One whole chat message in the ChatML form the tokenizer expects (src/engine/llm/llm_tokenizer.h).
    strings.append(TOK_START_MESSAGE + "user\nhello" + TOK_END_MESSAGE)
    strings.append(TOK_END_MESSAGE)  # the closing special token on its own
    return strings


def main():
    default_root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    parser = argparse.ArgumentParser(description="Build the tokenizer-diff string set (#3721) as JSON Lines.")
    parser.add_argument("--root", default=default_root, help="the tree the game text is read from (default: the repo)")
    parser.add_argument("--out", default=None, help="where the JSON Lines go (default: stdout)")
    args = parser.parse_args()

    lines = "".join(json.dumps(s, ensure_ascii=False) + "\n" for s in build_strings(args.root))
    if args.out:
        with open(args.out, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(lines)
    else:
        print(lines, end="")


if __name__ == "__main__":
    main()
