#!/usr/bin/env python3
"""Rates from the rows of TEST(TraderDialog, Baseline) (resources/ai/evals/README.md)."""
import json
import sys


def speech(text):
    parts = text.split("\n")
    return parts[1] if len(parts) > 1 else text


def main(path):
    rows = [json.loads(line) for line in open(path, encoding="utf-8") if line.strip()]
    shown = [r for r in rows if not r["fallback"]]
    hit = [r for r in shown if r["replaced"]]
    clauses = sum(r["clauses"] for r in shown)
    replaced = sum(r["replaced"] for r in shown)

    def pct(a, b):
        return f"{a} of {b} ({100 * a / b:.1f}%)" if b else f"{a} of 0"

    print("replies:", len(rows))
    print("fallbacks:", pct(len(rows) - len(shown), len(rows)))
    print("accepted replies with a clause replaced:", pct(len(hit), len(shown)))
    print("clauses replaced:", pct(replaced, clauses))
    reasons = {}
    for r in rows:
        if r["fallback"]:
            reasons[r["reason"]] = reasons.get(r["reason"], 0) + 1
    print("fallback reasons:", reasons)
    print("distinct model speech lines:", len({speech(r["raw"]) for r in shown}))
    for r in hit:
        print(f'{r["id"]}/{r["turn"]} player: {r["player"]!r}\n    model: {speech(r["raw"])!r}\n    shown: {speech(r["shown"])!r}')


if __name__ == "__main__":
    main(sys.argv[1])
