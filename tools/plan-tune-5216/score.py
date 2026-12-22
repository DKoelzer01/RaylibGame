#!/usr/bin/env python3
"""score.py <results dir>: per-variant field counts from rows-<set>-<variant>.jsonl (set = tune | scored)."""
import glob, json, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
CASES = {"tune": os.path.join(HERE, "cases.jsonl"),
         "scored": os.path.join(HERE, "../../resources/ai/evals/plan-building-v1.jsonl")}


def score(which, path):
    cases = {c["id"]: c for c in map(json.loads, open(CASES[which]))}
    rows = {d["id"]: d for d in map(json.loads, open(path))}
    n = dict(n=0, intent=0, size=0, storeys=0, budget=0, all4=0)
    for i, r in rows.items():
        m = re.match(r"Plan a (\S+) (\S+) building, at most (\d+) storeys, budget (\d+)\.", cases[i]["player"])
        h = {}
        for line in r["reply"].split("\n"):
            k, _, v = line.partition(" ")
            h.setdefault(k, v)
        st = h.get("storeys", "")
        ok = dict(intent=h.get("intent") == m.group(2), size=h.get("size") == m.group(1),
                  storeys=st.isdigit() and 1 <= int(st) <= int(m.group(3)), budget=h.get("budget") == m.group(4))
        # storeys_exact: "at most N" answered with N; the main score keeps the baseline's 1..N rule
        n["storeys_exact"] = n.get("storeys_exact", 0) + (st == m.group(3))
        for k, v in ok.items():
            n[k] += v
        n["n"] += 1
        n["all4"] += all(ok.values())
    return n


if __name__ == "__main__":
    for p in sorted(glob.glob(os.path.join(sys.argv[1], "rows-*.jsonl"))):
        _, which, variant = os.path.basename(p)[:-6].split("-")
        print(which, variant, score(which, p))
