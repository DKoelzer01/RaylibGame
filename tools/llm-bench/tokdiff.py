import argparse
import json
import os
import sys


def load_strings(path):
    with open(path, encoding="utf-8") as f:
        return [json.loads(line) for line in f if line.strip()]


def compare(strings, encode_a, encode_b):
    matched = 0
    first_diff = None
    for i, s in enumerate(strings):
        ids_a = list(encode_a(s))
        ids_b = list(encode_b(s))
        if ids_a == ids_b:
            matched += 1
            continue
        if first_diff is None:
            first_diff_pos = next((j for j in range(min(len(ids_a), len(ids_b))) if ids_a[j] != ids_b[j]), min(len(ids_a), len(ids_b)))
            first_diff = {
                "index": i,
                "string": s,
                "ids_a": ids_a,
                "ids_b": ids_b,
                "first_diff_pos": first_diff_pos,
            }
    total = len(strings)
    return {
        "total": total,
        "matched": matched,
        "match_fraction": matched / total if total else 1.0,
        "first_diff": first_diff,
    }


def load_tokenizer(path):
    if path.endswith(".gguf"):
        raise SystemExit("GGUF tokenizer extraction is not implemented (#3721): pass the model's tokenizer.json (HuggingFace format) instead.")
    if os.path.isdir(path):
        json_path = os.path.join(path, "tokenizer.json")
        if not os.path.exists(json_path):
            raise SystemExit("no tokenizer.json in " + path)
    elif not os.path.exists(path):
        raise SystemExit("tokenizer file not found: " + path + ". Model files live on deweyserver (Qwen3.5-9B: /models/Qwen3.5-9B-Q8_0.gguf, see tools/llm-bench/server/router-presets.ini) and on the user's PC (Qwen4-35B-A3B), not reachable from this machine: copy the tokenizer.json files locally or run on deweyserver.")
    else:
        json_path = path
    try:
        from tokenizers import Tokenizer
    except ImportError:
        raise SystemExit("the Python 'tokenizers' package is not installed here: install it on deweyserver (pip install tokenizers), or run where the model files are.")
    tok = Tokenizer.from_file(json_path)
    encode = lambda s: tok.encode(s).ids
    label = path
    return (label, encode)


def main():
    parser = argparse.ArgumentParser(description="Compare two tokenizers on a set of strings (#3721)")
    parser.add_argument("strings", help="JSON Lines file from tokstrings.py")
    parser.add_argument("--tok-a", required=True, help="path to first tokenizer")
    parser.add_argument("--tok-b", required=True, help="path to second tokenizer")
    parser.add_argument("--out", help="output file (default: stdout)")
    args = parser.parse_args()

    _, encode_a = load_tokenizer(args.tok_a)
    _, encode_b = load_tokenizer(args.tok_b)
    strings = load_strings(args.strings)
    report = compare(strings, encode_a, encode_b)

    out = json.dumps(report, indent=2, ensure_ascii=False)
    if args.out:
        with open(args.out, "w", encoding="utf-8") as f:
            f.write(out + "\n")
    else:
        print(out)

    print(f"compared {report['total']} strings, {report['matched']} match ({report['match_fraction']})", file=sys.stderr)
    if report["first_diff"] is not None:
        fd = report["first_diff"]
        print(f"first difference at index {fd['index']}: {fd['string']}", file=sys.stderr)

    sys.exit(0 if report["first_diff"] is None else 1)


if __name__ == "__main__":
    main()
