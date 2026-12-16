# Tokenizer golden corpus: a deterministic, deduplicated set of strings for the golden tokenizer tests.
# Built from fixed literals plus the game's own data files; no randomness, no embedded fallback data.
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "resources/data"


def _read_lines(path):
    # A missing data file is a test failure, not something to paper over with defaults.
    if not path.exists():
        raise FileNotFoundError(f"missing corpus data file: {path}")
    with open(path, "r", encoding="utf-8") as f:
        return f.read().split("\n")


def _data_words(out):
    # Game vocabulary straight from the data files: identifiers and names the tokenizer will really see.
    for line in _read_lines(DATA / "items.txt"):
        if line.strip() == "" or line.startswith("#"):
            continue  # blank lines and comments carry no items
        parts = line.split("|")
        out.append(parts[0].strip())
        out.append(parts[1].strip())
    for line in _read_lines(DATA / "biomes.txt"):
        if line.startswith("variant "):
            out.append(line[len("variant "):].strip())
    for line in _read_lines(DATA / "trader_stock.txt"):
        if line.startswith("item "):
            t = line.split()
            out.append(f"{t[1]} {t[2]} {t[3]}")
        elif line.startswith("trader "):
            out.append(line[len("trader "):].strip())


def build_corpus() -> list:
    out = []

    # 1. the empty string.
    out.append("")

    # 2. every printable ASCII character.
    out.extend([chr(c) for c in range(0x20, 0x7F)])

    # 3. whitespace runs.
    out.extend([" ", "  ", "\t", "\t\t", "\n", "\n\n", "\r\n", " \t\n", " \t\r\n ", "\r\n\r\n"])

    # 4. numbers: plain, decimal, quarter steps, and thousands-separated.
    out.extend(str(n) for n in range(0, 200))
    out.extend(["0.5", "3.14", "-2.75", "100.001"])
    out.extend(f"{n/4:.2f}" for n in range(0, 50))
    out.extend(["1,000", "12,345", "1,234,567", "99,999", "10,000", "1,000,000"])
    out.extend(f"{n*1000:,}" for n in range(1, 31))

    # 5. punctuation runs.
    out.extend(["!", "!!", "?!", "...", ",,", ";", ":", "::", "--", "==", "-=", "/*", "//",
                "@", "#", "$", "%", "^", "&", "*", "{}", "<>", "|", "~"])

    # 6. game vocabulary from the data files.
    _data_words(out)

    # 7. trader replies, the real 3-line format "act mood\nspeech\ndeal" (deal = sell|buy item count price or -).
    out.extend(["offer flat\nI can do that.\nsell egg 2 15\n",
                "offer warm\nTwo eggs, one silver twenty.\nsell egg 2 120\n",
                "accept glad\nDone.|Fine.|Good.\nbuy shears 4 148\n",
                "refuse stern\nNo.|Not today.\n-",
                "greet warm\nWelcome to my stall, friend.\n-"])

    # 8. case, identifiers and paths.
    out.extend(["Hello", "camelCaseWord", "snake_case_word", "PascalCase", "UPPER_CASE", "mixEdCase",
                "abc123", "getIronIngot", "max_stack_size", "src/space/trader.cpp",
                "tests/golden/tokenizer_qwen3.json", "a.b.c.d.e"])

    # 9. UTF-8: accented, non-latin, emoji, combining marks, zero-width space, replacement char, scripts.
    out.extend(["café", "naïve", "Zürich", "Ångström", "中文测试", "日本語テキスト", "한국어", "Привет мир",
                "🎉🌍✨", "e\u0301", "a\u200bb", "\ufffd", "𝕏𝕪𝕫", "العربية"])

    # 10. long repeats.
    out.extend(["a"*300, " "*256, "ab"*150, "0"*200, "🎉"*100])

    # Deduplicate keeping first occurrence: order is part of the golden expectations.
    out = list(dict.fromkeys(out))

    assert len(out) >= 900, "corpus too small"
    assert len(set(out)) == len(out), "duplicates"
    return out
