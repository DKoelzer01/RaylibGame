#!/usr/bin/env python3
"""(#5854) Compare determinism/state-hash-s0-t1, -t4 and -t16 on a seed that has no stored goldens (any but 42).

Run from the repo root:  tools/state_hash_s0_compare.py --game <binary> [--seed 7]
Exit 0 only if every run passes and all print the same HASHLINEs. A missing line, a failed or missing verdict, a nonzero
exit or a mismatch exits 1. One case is let through: a run that printed PASS and then does not exit is stopped after a
grace time and reported.
--break N sets RAYLIBGAME_STATE_HASH_BREAK=1 for the tN run alone, to show that the comparison fails.
"""
import argparse
import os
import re
import signal
import subprocess
import sys
import tempfile
import time

LABELS = ("running", "later")
HASHLINE = re.compile(r"HASHLINE seed (\d+) (\w+) (s0water [0-9a-f]{16} edits [0-9a-f]{16})")


def run(game, seed, threads, broken, limit, grace):
    """Returns ({label: hashes}, [errors])."""
    name = f"determinism/state-hash-s0-t{threads}"
    verdict_re = re.compile(rf"scenario: {re.escape(name)} -> (\w+)")
    env = dict(os.environ)
    env.pop("RAYLIBGAME_STATE_HASH_BREAK", None)
    if broken:
        env["RAYLIBGAME_STATE_HASH_BREAK"] = "1"
    stopped = None
    with tempfile.TemporaryFile("w+", errors="replace") as out:
        # A session of its own, so that stopping it takes its children too.
        proc = subprocess.Popen([game, "--seed", str(seed), "--scenario", name, "--scenario-no-record"],
                                stdout=out, stderr=subprocess.STDOUT, env=env, start_new_session=True)
        start = time.monotonic()
        seen = None
        while proc.poll() is None:
            time.sleep(2)
            now = time.monotonic()
            if seen is None:
                out.seek(0)
                if verdict_re.search(out.read()):
                    seen = now
            if (seen is not None and now - seen > grace) or now - start > limit:
                stopped = f"still running {grace} s after its verdict" if seen is not None else f"no verdict in {limit} s"
                os.killpg(proc.pid, signal.SIGKILL)
                proc.wait()
        out.seek(0)
        text = out.read()

    hashes, errors = {}, []
    for line_seed, label, value in HASHLINE.findall(text):
        if int(line_seed) != seed or hashes.setdefault(label, value) != value:
            errors.append(f"t{threads}: unexpected HASHLINE (seed {line_seed} {label} {value})")
    errors += [f"t{threads}: no HASHLINE for '{label}'" for label in LABELS if label not in hashes]
    found = verdict_re.search(text)
    verdict = found.group(1) if found else None
    if verdict != "PASS":
        errors.append(f"t{threads}: verdict {verdict or 'missing'}")
    if stopped:
        print(f"t{threads}: {stopped}; stopped")
    if proc.returncode != 0 and not (stopped and verdict == "PASS"):
        errors.append(f"t{threads}: exit {proc.returncode}")
    for label, value in hashes.items():
        print(f"t{threads}: {label} {value}")
    print(f"t{threads}: verdict {verdict or 'missing'}, exit {proc.returncode}, {time.monotonic() - start:.0f} s", flush=True)
    if errors:
        print("\n".join(l for l in text.splitlines() if "FAIL" in l or "-> " in l)[-3000:])
    return hashes, errors


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--game", required=True)
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--break", dest="broken", type=int, choices=(1, 4, 16))
    ap.add_argument("--timeout", type=int, default=840, help="seconds per run")
    ap.add_argument("--grace", type=int, default=60, help="seconds a run may take to exit after its verdict")
    args = ap.parse_args()
    if args.seed == 42:
        ap.error("seed 42 has stored goldens and prints no HASHLINE: run the three scenarios themselves")

    results, errors = {}, []
    for threads in (1, 4, 16):
        results[threads], failed = run(args.game, args.seed, threads, args.broken == threads, args.timeout, args.grace)
        errors += failed
    for label in LABELS:
        values = {t: h[label] for t, h in results.items() if label in h}
        if len(set(values.values())) > 1:
            errors.append(f"MISMATCH '{label}': " + ", ".join(f"t{t} {v}" for t, v in values.items()))
    for e in errors:
        print(f"FAIL {e}")
    print(f"state-hash-s0 compare, seed {args.seed} -> {'FAIL' if errors else 'PASS'}")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
