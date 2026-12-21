import argparse
import json
import os
import subprocess
import sys
import tempfile


def load_strings(path):
    with open(path, encoding="utf-8") as f:
        return [json.loads(line) for line in f if line.strip()]


def compare(strings, encode_a, encode_b):
    return compare_ids(strings, [list(encode_a(s)) for s in strings], [list(encode_b(s)) for s in strings])

def compare_ids(strings, ids_a, ids_b):
    """The compare() body over pre-encoded id lists: the matched count, match_fraction and first_diff report."""
    matched = 0
    first_diff = None
    for i, s in enumerate(strings):
        a = ids_a[i]
        b = ids_b[i]
        if a == b:
            matched += 1
            continue
        if first_diff is None:
            first_diff_pos = next((j for j in range(min(len(a), len(b))) if a[j] != b[j]), min(len(a), len(b)))
            first_diff = {
                "index": i,
                "string": s,
                "ids_a": a,
                "ids_b": b,
                "first_diff_pos": first_diff_pos,
            }
    total = len(strings)
    return {
        "total": total,
        "matched": matched,
        "match_fraction": matched / total if total else 1.0,
        "first_diff": first_diff,
    }


def escape_llmrun_line(s):
    """One string as a line for llmrun tokenize (tools/llm/llmrun.cpp Tokenize); a backslash or CR has no line form (tokcompare.sh skips such cases)."""
    if "\\" in s or "\r" in s:
        raise SystemExit("string has no llmrun lines form (backslash or CR): " + repr(s) + "; pass tokenizer.json files instead")
    return s.replace("\n", "\\n").replace("\t", "\\t")


def llmrun_skippable(s):
    """True when s has no llmrun lines form: escape_llmrun_line raises SystemExit on a backslash or CR (#3721)."""
    return "\\" in s or "\r" in s


def split_llmrun_skipped(strings):
    """(kept, skipped), input order inside each: skipped = strings escape_llmrun_line cannot pass (#3721)."""
    kept = [s for s in strings if not llmrun_skippable(s)]
    skipped = [s for s in strings if llmrun_skippable(s)]
    return kept, skipped

def llmrun_tokenizer(model_path, llmrun_bin):
    """A .gguf tokenizer backend: encode one string per process call to the built llmrun."""
    def encode(s):
        line = escape_llmrun_line(s)
        with tempfile.NamedTemporaryFile("w", suffix=".txt", encoding="utf-8", newline="\n", delete=False) as f:
            f.write(line + "\n")
            tmp = f.name
        try:
            proc = subprocess.run([llmrun_bin, "tokenize", model_path, tmp, "special"], capture_output=True, text=True)
        except FileNotFoundError:
            raise SystemExit("llmrun binary not found: " + llmrun_bin + " (pass --llmrun or set LLMRUN)")
        finally:
            os.unlink(tmp)
        if proc.returncode != 0:
            raise SystemExit("llmrun tokenize failed on " + model_path + ": " + proc.stderr.strip())
        out = proc.stdout.strip("\n")
        return [int(x) for x in out.split()] if out else []
    return (model_path, encode)

def encode_batch_llmrun(model_path, strings, llmrun_bin, batch=1000):
    """Encode many strings with the built llmrun: one process per batch of `batch` strings, each batch written to a temp lines file. Returns one list of ids per string, in order."""
    result = []
    for start in range(0, len(strings), batch):
        chunk = strings[start:start + batch]
        lines = [escape_llmrun_line(s) for s in chunk]
        with tempfile.NamedTemporaryFile("w", suffix=".txt", encoding="utf-8", newline="\n", delete=False) as f:
            f.write("\n".join(lines) + "\n")
            tmp = f.name
        try:
            proc = subprocess.run([llmrun_bin, "tokenize", model_path, tmp, "special"], capture_output=True, text=True)
        except FileNotFoundError:
            raise SystemExit("llmrun binary not found: " + llmrun_bin + " (pass --llmrun or set LLMRUN)")
        finally:
            os.unlink(tmp)
        if proc.returncode != 0:
            raise SystemExit("llmrun tokenize failed on " + model_path + ": " + proc.stderr.strip())
        out = proc.stdout.split("\n")
        if out and out[-1] == "":
            out.pop()
        if len(out) != len(chunk):
            raise SystemExit("llmrun returned " + str(len(out)) + " id lines for " + str(len(chunk)) + " strings")
        for line in out:
            result.append([int(x) for x in line.split()])
    return result

def load_tokenizer(path, llmrun_bin="llmrun"):
    if path.endswith(".gguf"):
        return llmrun_tokenizer(path, llmrun_bin)
    if os.path.isdir(path):
        json_path = os.path.join(path, "tokenizer.json")
        if not os.path.exists(json_path):
            raise SystemExit("no tokenizer.json in " + path)
    elif not os.path.exists(path):
        raise SystemExit("tokenizer file not found: " + path + ". Model files live on deweyserver (Qwen3.5-9B: /models/Qwen3.5-9B-Q8_0.gguf, see tools/llm-bench/server/router-presets.ini) and on the user's PC (Qwen4-35B-A3B), not reachable from this machine: copy the tokenizer.json files locally or run on deweyserver.")
    else:
        json_path = path
    try:
        import tokenizers
        from tokenizers import Tokenizer
    except ImportError:
        raise SystemExit("the Python 'tokenizers' package is not installed here: install it on deweyserver (pip install tokenizers), or run where the model files are.")
    tok = Tokenizer.from_file(json_path)
    # #4680: tokenizers 1.0 removed Tokenizer.encode; tokdiff needs the <0.23 API (pinned in requirements.txt).
    if not hasattr(tok, "encode"):
        raise SystemExit("the installed python 'tokenizers' " + str(getattr(tokenizers, "__version__", "?")) + " is too new for tokdiff.py: Tokenizer.encode was removed in tokenizers 1.0. Install a supported version: pip install 'tokenizers<0.23' (pinned in tools/llm-bench/requirements.txt).")
    encode = lambda s: tok.encode(s).ids
    label = path
    return (label, encode)


def main():
    parser = argparse.ArgumentParser(description="Compare two tokenizers on a set of strings (#3721)",
        epilog="Two GGUF models, e.g. Qwen3.5 on deweyserver and Qwen4 on the PC: "
               "python3 tools/llm-bench/tokdiff.py strings.jsonl --tok-a /models/Qwen3.5-9B-Q8_0.gguf "
               "--tok-b /models/Qwen4.gguf --llmrun /path/to/llmrun  (llmrun is built with the game; "
               "--llmrun defaults to $LLMRUN, else llmrun on PATH). A .gguf side is encoded by one "
               "llmrun tokenize call per 1,000 strings.")
    parser.add_argument("strings", help="JSON Lines file from tokstrings.py")
    parser.add_argument("--tok-a", required=True, help="path to first tokenizer")
    parser.add_argument("--tok-b", required=True, help="path to second tokenizer")
    parser.add_argument("--out", help="output file (default: stdout)")
    parser.add_argument("--llmrun", default=os.environ.get("LLMRUN", "llmrun"), help="llmrun binary used for .gguf tokenizers")
    args = parser.parse_args()

    strings = load_strings(args.strings)
    skipped = []
    if args.tok_a.endswith(".gguf") or args.tok_b.endswith(".gguf"):
        # #3721: llmrun reads one string per line; backslash or CR has no line form, so skip
        # and count them, like tools/llm/tokcompare.sh does.
        strings, skipped = split_llmrun_skipped(strings)
    if args.tok_a.endswith(".gguf"):
        ids_a = encode_batch_llmrun(args.tok_a, strings, args.llmrun)
    else:
        _, encode_a = load_tokenizer(args.tok_a)
        ids_a = [list(encode_a(s)) for s in strings]
    if args.tok_b.endswith(".gguf"):
        ids_b = encode_batch_llmrun(args.tok_b, strings, args.llmrun)
    else:
        _, encode_b = load_tokenizer(args.tok_b)
        ids_b = [list(encode_b(s)) for s in strings]
    report = compare_ids(strings, ids_a, ids_b)
    report["skipped"] = len(skipped)
    report["skipped_examples"] = skipped[:5]

    out = json.dumps(report, indent=2, ensure_ascii=False)
    if args.out:
        with open(args.out, "w", encoding="utf-8") as f:
            f.write(out + "\n")
    else:
        print(out)

    print(f"compared {report['total']} strings, {report['matched']} match ({report['match_fraction']})", file=sys.stderr)
    if skipped:
        print("skipped " + str(len(skipped)) + " strings the llmrun backend cannot pass (backslash or CR), first: " + ", ".join(repr(s) for s in skipped[:5]), file=sys.stderr)
    if report["first_diff"] is not None:
        fd = report["first_diff"]
        print(f"first difference at index {fd['index']}: {fd['string']}", file=sys.stderr)

    sys.exit(0 if report["first_diff"] is None else 1)


if __name__ == "__main__":
    main()
