#!/usr/bin/env python3
"""Blind readers' sample from a finished rows run: sheet hides intent/judge, key beside it maps n back."""
import argparse, json, os, random, sys


def read_jsonl(path):
    rows = []
    with open(path, encoding="utf-8") as f:
        for line in f:
            if line.strip():
                rows.append(json.loads(line))
    return rows


def dedup(rows, seen):
    out = []
    for r in rows:
        if r["id"] not in seen:
            seen.add(r["id"])
            out.append(r)
    return out


def decided_of(d, fallback):
    for line in d.splitlines():
        if line.startswith("decided: "):
            value = line[len("decided: "):].strip()
            if value:
                return value
    return fallback


def customer_of(d):
    last = d.splitlines()[-1] if d.splitlines() else ""
    prefix, suffix = 'them: «', '»'
    if last.startswith(prefix) and last.endswith(suffix) and len(last) >= len(prefix) + len(suffix):
        return last[len(prefix):-len(suffix)]
    return last


def main():
    p = argparse.ArgumentParser()
    p.add_argument("run")
    p.add_argument("out")
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--world", type=int, default=30)
    p.add_argument("--offworld", type=int, default=20)
    p.add_argument("--insult", type=int, default=20)
    p.add_argument("--other", type=int, default=60)
    a = p.parse_args()

    if os.path.exists(os.path.join(a.out, "sheet.jsonl")):
        print(f"refusing: {a.out} already exists", file=sys.stderr)
        return 1

    for name in ("train.jsonl", "val.jsonl"):
        if not os.path.exists(os.path.join(a.run, name)):
            print(f"missing {name} in {a.run}", file=sys.stderr)
            return 1

    rng = random.Random(a.seed)
    world_path = os.path.join(a.run, "world.jsonl")
    if os.path.exists(world_path):
        world_pool = dedup(read_jsonl(world_path), set())
        world_ids = {r["id"] for r in world_pool}
        rest = dedup(read_jsonl(os.path.join(a.run, "train.jsonl")) + read_jsonl(os.path.join(a.run, "val.jsonl")), set(world_ids))
    else:
        cases_path = os.path.join(a.run, "cases.jsonl")
        if not os.path.exists(cases_path):
            print(f"missing cases.jsonl in {a.run}", file=sys.stderr)
            return 1
        world_ids = {r["id"] for r in read_jsonl(cases_path) if r.get("world") is True}
        all_rows = dedup(read_jsonl(os.path.join(a.run, "train.jsonl")) + read_jsonl(os.path.join(a.run, "val.jsonl")), set())
        world_pool = [r for r in all_rows if r["id"] in world_ids]
        rest = [r for r in all_rows if r["id"] not in world_ids]

    drawn = []  # (row, is_world)

    def draw(pool, want, is_world):
        pool = list(pool)
        rng.shuffle(pool)
        take = pool[:want]
        for r in take:
            drawn.append((r, is_world))
        return {r["id"] for r in take}

    taken = draw(world_pool, a.world, True)
    print(f"world: got {len(taken)} of {a.world} asked")
    for intent, want, label in (("offworld", a.offworld, "offworld"), ("insult", a.insult, "insult")):
        pool = [r for r in rest if r["id"] not in taken and r.get("meta", {}).get("intent") == intent]
        got = draw(pool, want, False)
        print(f"{label}: got {len(got)} of {want} asked")
        taken |= got
    pool = [r for r in rest if r["id"] not in taken]
    got = draw(pool, a.other, False)
    print(f"other: got {len(got)} of {a.other} asked")

    rng.shuffle(drawn)

    os.makedirs(a.out, exist_ok=True)
    sheet_path = os.path.join(a.out, "sheet.jsonl")
    key_path = a.out.rstrip("/") + ".key.jsonl"
    with open(sheet_path, "w", encoding="utf-8") as f, open(key_path, "w", encoding="utf-8") as k:
        for i, (r, is_world) in enumerate(drawn, 1):
            sheet = {"n": i, "set": "world" if is_world else "rows",
                     "system_prompt": r["system"], "customer": customer_of(r["d"]),
                     "decided": decided_of(r["d"], r["parsed"]["act"]), "reply": " ".join(r["parsed"]["say"])}
            f.write(json.dumps(sheet, ensure_ascii=False) + "\n")
            k.write(json.dumps({"n": i, "id": r["id"], "intent": r.get("meta", {}).get("intent"), "world": is_world}, ensure_ascii=False) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
