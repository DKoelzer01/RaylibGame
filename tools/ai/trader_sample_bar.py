"""Blind sample draw + two-reader merge for trader QA (#3087)."""
import argparse
import json
import random
import re
import sys
from pathlib import Path

TRADE_KINDS = ("offer", "accept", "counter", "refuse")
PER_KIND = 15
TALK_N = 20
SEED = 3087

_THEM_RE = re.compile(r"them: «(.*?)»")


def extract_fields(row):
    rid = row.get("id")
    try:
        lines = row["d"].splitlines()
        last = lines[-1] if lines else ""
        m = _THEM_RE.search(last)
        if not m or not m.group(1).strip():
            raise ValueError
        player = m.group(1)
        decided = None
        for line in lines:
            if line.startswith("decided: "):
                decided = line.split("decided: ", 1)[1].strip().split()[0] if line.split("decided: ", 1)[1].strip() else ""
        if not decided:
            raise ValueError
        say = row["parsed"]["say"]
        if not say:
            raise ValueError
        reply = " ".join(say)
        if not reply.strip():
            raise ValueError
    except (KeyError, IndexError, TypeError, ValueError, AttributeError):
        raise ValueError(f"missing/empty field in row {rid!r}") from None
    return {"id": rid, "player": player, "decided": decided, "reply": reply}


def draw_sample(rows, seed=SEED):
    rng = random.Random(seed)
    sample = []
    for kind in TRADE_KINDS:
        pool = [r for r in rows if r.get("meta", {}).get("intent") == kind]
        if len(pool) < PER_KIND:
            raise ValueError(f"kind {kind} has only {len(pool)} rows, need {PER_KIND}")
        shuffled = list(pool)
        rng.shuffle(shuffled)
        sample.extend(shuffled[:PER_KIND])
    pool = [r for r in rows if r.get("parsed", {}).get("act") == "talk"]
    if len(pool) < TALK_N:
        raise ValueError(f"kind talk has only {len(pool)} rows, need {TALK_N}")
    shuffled = list(pool)
    rng.shuffle(shuffled)
    sample.extend(shuffled[:TALK_N])
    return sample


def sheet_text(sample, seed):
    shuffled = list(sample)
    random.Random(seed).shuffle(shuffled)
    blocks = []
    for i, row in enumerate(shuffled, 1):
        f = extract_fields(row)
        blocks.append(
            f"Row {i}\n"
            f"id: {f['id']}\n"
            f"player: {f['player']}\n"
            f"decided: {f['decided']}\n"
            f"reply: {f['reply']}\n"
            "---"
        )
    return "\n".join(blocks) + "\n" if blocks else ""


def _read_jsonl(path):
    return [json.loads(line) for line in Path(path).read_text().splitlines() if line.strip()]


def _write_jsonl(path, rows):
    Path(path).write_text("".join(json.dumps(r) + "\n" for r in rows))


def cmd_draw(run, outdir, seed=SEED):
    rows = _read_jsonl(Path(run) / "train.jsonl")
    sample = draw_sample(rows, seed=seed)
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    (out / "reader-a.txt").write_text(sheet_text(sample, seed + 1))
    (out / "reader-b.txt").write_text(sheet_text(sample, seed + 2))
    meta = []
    for r in sample:
        kind = r.get("meta", {}).get("intent") if r.get("parsed", {}).get("act") != "talk" else "talk"
        # Talk rows: kind is "talk" regardless of intent; trade rows use intent.
        if r.get("parsed", {}).get("act") == "talk":
            kind = "talk"
        meta.append({"id": r.get("id"), "kind": kind})
    _write_jsonl(out / "sample.jsonl", meta)
    print("drawn 80 rows (60 trade, 20 talk)")


def _load_marks(path, sample_ids):
    marks = {}
    for entry in _read_jsonl(path):
        rid = entry.get("id")
        mark = entry.get("mark")
        if rid in marks:
            raise ValueError(f"duplicate id {rid!r} in {path}")
        if mark not in ("ok", "borderline", "clear"):
            raise ValueError(f"bad mark {mark!r} for id {rid!r}")
        marks[rid] = mark
    for rid in sample_ids:
        if rid not in marks:
            raise ValueError(f"missing mark for id {rid!r} in {path}")
    return marks


def merge_marks(sample, marks_a, marks_b):
    # sample: list of {"id":..., "kind":...} (from sample.jsonl)
    ids = [r["id"] for r in sample]
    # marks_a/b may be paths or already-loaded lists; accept both for flexibility.
    def load(m):
        if isinstance(m, (str, Path)):
            return _load_marks(m, ids)
        d = {}
        for entry in m:
            rid = entry.get("id")
            mark = entry.get("mark")
            if rid in d:
                raise ValueError(f"duplicate id {rid!r}")
            if mark not in ("ok", "borderline", "clear"):
                raise ValueError(f"bad mark {mark!r} for id {rid!r}")
            d[rid] = mark
        for rid in ids:
            if rid not in d:
                raise ValueError(f"missing mark for id {rid!r}")
        return d
    a = load(marks_a)
    b = load(marks_b)
    contradictions = 0
    clear = 0
    borderline_both = 0
    trade = 0
    talk = 0
    for r in sample:
        if r.get("kind") == "talk":
            talk += 1
            continue
        trade += 1
        ma, mb = a[r["id"]], b[r["id"]]
        has_clear = ma == "clear" or mb == "clear"
        both_borderline = ma == "borderline" and mb == "borderline"
        if has_clear:
            clear += 1
            contradictions += 1
        elif both_borderline:
            borderline_both += 1
            contradictions += 1
    return {"contradictions": contradictions, "clear": clear, "borderline_both": borderline_both, "trade": trade, "talk": talk}


def cmd_merge(sample_path, a_path, b_path):
    sample = _read_jsonl(sample_path)
    counts = {}
    for r in sample:
        counts[r.get("kind")] = counts.get(r.get("kind"), 0) + 1
    for kind in TRADE_KINDS:
        if counts.get(kind, 0) != PER_KIND:
            raise ValueError(f"kind {kind} has {counts.get(kind, 0)} rows in sample, need {PER_KIND}")
    if counts.get("talk", 0) != TALK_N:
        raise ValueError(f"kind talk has {counts.get('talk', 0)} rows in sample, need {TALK_N}")
    if set(counts) - set(TRADE_KINDS) - {"talk"}:
        raise ValueError(f"unexpected kind in sample: {sorted(set(counts) - set(TRADE_KINDS) - {'talk'})}")
    result = merge_marks(sample, a_path, b_path)
    print(f"contradictions: {result['contradictions']} of 60 trade rows (clear {result['clear']}, borderline both {result['borderline_both']})")
    if result["contradictions"] == 0:
        print("PASS")
        return 0
    print("FAIL")
    return 1


def main(argv=None):
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("draw")
    d.add_argument("run")
    d.add_argument("outdir")
    d.add_argument("--seed", type=int, default=SEED)
    m = sub.add_parser("merge")
    m.add_argument("sample")
    m.add_argument("a")
    m.add_argument("b")
    args = p.parse_args(argv)
    try:
        if args.cmd == "draw":
            cmd_draw(args.run, args.outdir, seed=args.seed)
            return 0
        return cmd_merge(args.sample, args.a, args.b)
    except (ValueError, OSError, KeyError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
