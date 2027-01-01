#!/usr/bin/env python3
"""(#2516) Per-test time tables from downloaded game_tests.xml artifacts (read-only).

Layout expected under the data root:
    <root>/<run-id>/game-tests-xml-<linux|windows>-<1..4>/game_tests.xml
Parts 1-3 name their suites in tools/ci/windows_unit_tests.sh; part 4 is the
rest. Stack tests are gtest suite "Stack" (classname="Stack" in the XML),
full name Stack.<test name>; they all land in part 4.

Usage: python3 -I tools/ci/unit_times.py <data-root> [--log job-*.log ...]

Prints:
  1. run | os | part | tests | total s | Stack tests | Stack s
  2. Every Stack.* test with any measured time over 5 s, sorted by the
     Windows mean of the two runs.
  3. For each --log file: the step start (windows_unit_tests.sh 4) to the
     last timestamp in the log, and every [  FAILED  ] line.
  4. A proposed split of the Stack tests over parts 1-4, greedy by Windows
     mean time onto the least-loaded part (part 4 = stay), with before/after
     part totals on both OSes. Proposal only: nothing here edits
     windows_unit_tests.sh or any workflow.
"""
import re
import sys
import xml.etree.ElementTree as ET
from datetime import datetime
from pathlib import Path

RUNS = ["52247099160", "52225993247"]  # run A, run B
OSS = ["linux", "windows"]
STACK_SUITE = "Stack"
THRESHOLD_S = 5.0


def fmt(x):
    return f"{x:.1f}"


def load(root):
    """Return {(run, os, part): (tests, total_s, {full_name: seconds})}."""
    data = {}
    for run in RUNS:
        for os_ in OSS:
            for part in (1, 2, 3, 4):
                path = Path(root) / run / f"game-tests-xml-{os_}-{part}" / "game_tests.xml"
                if not path.is_file():
                    print(f"missing: {path}", file=sys.stderr)
                    continue
                tree = ET.parse(path)
                cases = tree.getroot().findall(".//testcase")
                times = {}
                for case in cases:
                    times[f"{case.get('classname')}.{case.get('name')}"] = float(case.get("time") or 0)
                data[(run, os_, part)] = (len(cases), sum(times.values()), times)
    return data


def stack_times(data, full):
    """Seconds per (run, os) for one full test name, None when absent."""
    out = {}
    for run in RUNS:
        for os_ in OSS:
            for part in (1, 2, 3, 4):
                entry = data.get((run, os_, part))
                if entry and full in entry[2]:
                    out[(run, os_)] = entry[2][full]
    return out


def mean(values):
    values = [v for v in values if v is not None]
    return sum(values) / len(values) if values else None


def part_totals(data):
    """Mean part totals per (os, part) over the runs, and Stack mean per part."""
    totals, stack = {}, {}
    for os_ in OSS:
        for part in (1, 2, 3, 4):
            vals, svals = [], []
            for run in RUNS:
                entry = data.get((run, os_, part))
                if entry:
                    vals.append(entry[1])
                    svals.append(sum(t for name, t in entry[2].items() if name.startswith("Stack.")))
            totals[(os_, part)] = mean(vals)
            stack[(os_, part)] = mean(svals)
    return totals, stack


def table1(data):
    print("run | os | part | tests | total s | Stack tests | Stack s")
    for run in RUNS:
        for os_ in OSS:
            for part in (1, 2, 3, 4):
                entry = data.get((run, os_, part))
                if not entry:
                    continue
                n, total, times = entry
                st = {k: v for k, v in times.items() if k.startswith("Stack.")}
                print(f"{run} | {os_} | {part} | {n} | {fmt(total)} | {len(st)} | {fmt(sum(st.values()))}")


def table2(data):
    names = sorted({k for entry in data.values() for k in entry[2] if k.startswith("Stack.")})
    rows = []
    for name in names:
        vals = stack_times(data, name)
        win = [vals.get((r, "windows")) for r in RUNS]
        lin = [vals.get((r, "linux")) for r in RUNS]
        if any(v is not None and v > THRESHOLD_S for v in win + lin):
            rows.append((name, win, lin))
    rows.sort(key=lambda r: -(mean(r[1]) or 0))
    print(f"\nStack.* over {THRESHOLD_S} s (any run) | sorted by Windows mean")
    print("test | windows s (run A, run B) | linux s (run A, run B) | windows mean")
    for name, win, lin in rows:
        show = lambda v: "-" if v is None else fmt(v)
        print(f"{name} | {show(win[0])}, {show(win[1])} | {show(lin[0])}, {show(lin[1])} | {fmt(mean(win) or 0)}")
    return rows


def log_report(path):
    text = Path(path).read_text(errors="replace").splitlines()
    start = None
    for line in text:
        if "##[group]Run bash tools/ci/windows_unit_tests.sh 4" in line:
            m = re.search(r"(\d{4}-\d{2}-\d{2}T[\d:.]+Z)", line)
            if m:
                start = m.group(1)
    # Step end: last timestamped line before the runner's post-job cleanup.
    end = None
    for line in text:
        if "Post job cleanup." in line:
            break
        m = re.search(r"(\d{4}-\d{2}-\d{2}T[\d:.]+Z)", line)
        if m:
            end = m.group(1)
    print(f"\n{path}: step start {start}, step end {end}")
    if start and end:
        elapsed = (datetime.fromisoformat(end.replace("Z", "")) - datetime.fromisoformat(start.replace("Z", ""))).total_seconds()
        print(f"  step start to step end: {fmt(elapsed)} s")
    failed = [line.split("Z ", 1)[-1] for line in text if re.search(r"\[  FAILED  \]", line)]
    print(f"  [  FAILED  ] lines: {len(failed)}")
    for line in failed:
        print(f"    {line}")


def green_landmarks(data):
    """Cumulated Windows part 4 XML time through landmark tests, mean of runs."""
    out = {}
    for label, pred, which in (
        ("Stack start (first Stack.*)", lambda cn: cn == "Stack", "first"),
        ("Stack end (last Stack.*)", lambda cn: cn == "Stack", "last"),
        ("Ipbf start (first Ipbf*)", lambda cn: cn.startswith("Ipbf"), "first"),
    ):
        vals = []
        for run in RUNS:
            entry = data.get((run, "windows", 4))
            if not entry:
                continue
            cum = 0.0
            hit = None
            for name, t in entry[2].items():
                cum += t
                if pred(name.split(".", 1)[0]) and (which == "last" or hit is None):
                    hit = cum
            if hit is not None:
                vals.append(hit)
        out[label] = mean(vals)
    return out


def log_landmarks(path):
    """Seconds after step start for print landmarks in a killed job log."""
    text = Path(path).read_text(errors="replace").splitlines()

    def stamp(line):
        m = re.search(r"(\d{4}-\d{2}-\d{2}T[\d:.]+Z)", line)
        return datetime.fromisoformat(m.group(1).replace("Z", "")) if m else None

    start = next((stamp(l) for l in text if "##[group]Run bash tools/ci/windows_unit_tests.sh 4" in l), None)
    if not start:
        return {}

    def first(pat):
        for line in text:
            if re.search(pat, line):
                return (stamp(line) - start).total_seconds()
        return None

    def last(pat):
        hit = None
        for line in text:
            if re.search(pat, line):
                hit = (stamp(line) - start).total_seconds()
        return hit

    return {
        "Stack start (first Stack.*)": first(r"engine[\\/]stack"),
        "Stack end (last Stack.*)": last(r"engine[\\/]stack"),
        "Ipbf start (first Ipbf*)": first(r"\[ ipbf"),
        "Last [ ipbf print before kill": last(r"\[ ipbf"),
    }


def landmark_table(data, logs):
    if not logs:
        return
    green = green_landmarks(data)
    killed = [log_landmarks(p) for p in logs]
    print("\nLandmarks (s after step start; green = cumulated XML time through the landmark test, mean of the two runs)")
    print("landmark | green mean | killed runs | factor vs green mean")
    for label in list(green) + ["Last [ ipbf print before kill"]:
        g = green.get(label)
        row = [k.get(label) for k in killed]
        if g is None and all(v is None for v in row):
            continue
        show = lambda v: "-" if v is None else fmt(v)
        factors = ", ".join("-" if (v is None or not g) else f"{v / g:.2f}" for v in row)
        print(f"{label} | {show(g)} | {', '.join(show(v) for v in row)} | {factors}")
    print("Note: a log line's timestamp is when it was printed, so each landmark is accurate to one test.")


def suite_means(data):
    """Mean seconds per gtest suite per OS (summed per run, then averaged), and the suite's current part."""
    per_run = {}
    for (run, os_, part), entry in data.items():
        for name, t in entry[2].items():
            key = (name.split(".", 1)[0], os_, run)
            per_run[key] = per_run.get(key, 0.0) + t
            per_run.setdefault((name.split(".", 1)[0], "_part"), part)
    suites = {}
    for key, total in per_run.items():
        if len(key) == 2:
            suites.setdefault(key[0], {"windows": [], "linux": [], "part": 0})["part"] = total
        else:
            suites.setdefault(key[0], {"windows": [], "linux": [], "part": 0})[key[1]].append(total)
    return {
        suite: {"windows": mean(v["windows"]), "linux": mean(v["linux"]), "part": v["part"]}
        for suite, v in suites.items()
    }


def suite_proposal(data, nparts):
    suites = suite_means(data)
    load = {p: 0.0 for p in range(1, nparts + 1)}
    assign = {}
    for suite in sorted(suites, key=lambda s: -(suites[s]["windows"] or 0)):
        target = min(load, key=lambda p: load[p])
        assign[suite] = target
        load[target] += suites[suite]["windows"] or 0
    after = {os_: {p: 0.0 for p in range(1, nparts + 1)} for os_ in OSS}
    for suite, target in assign.items():
        for os_ in OSS:
            after[os_][target] += suites[suite][os_] or 0
    print(f"\nVariant: {nparts} parts, whole suites only, greedy by Windows mean (largest suite first, least-loaded part):")
    moves = [(s, suites[s]["part"], t) for s, t in assign.items() if suites[s]["part"] != t]
    for suite, old, new in sorted(moves, key=lambda m: -(suites[m[0]]["windows"] or 0)):
        print(f"  part {old} -> part {new}: {suite}.* (windows mean {fmt(suites[suite]['windows'] or 0)} s)")
    for os_ in OSS:
        print(f"  {os_} after: " + ", ".join(f"part {p} {fmt(after[os_][p])} s" for p in range(1, nparts + 1)))
    worst = max(after["windows"].values())
    print(f"  largest Windows part: {fmt(worst)} s; at the measured slow factor 1.6: {fmt(worst * 1.6)} s vs the 1500 s limit")


def propose(data):
    totals, _ = part_totals(data)
    names = sorted({k for entry in data.values() for k in entry[2] if k.startswith("Stack.")})
    info = {}
    for name in names:
        vals = stack_times(data, name)
        info[name] = {
            "windows": mean([vals.get((r, "windows")) for r in RUNS]),
            "linux": mean([vals.get((r, "linux")) for r in RUNS]),
        }
    # Greedy: heaviest Stack test first onto the least-loaded part (Windows
    # mean loads). Part 4 load excludes Stack tests already moved away.
    load = {p: totals[("windows", p)] for p in (1, 2, 3, 4)}
    stack_in_4 = sum(v["windows"] or 0 for v in info.values())
    load[4] -= stack_in_4
    moved = {}
    for name in sorted(info, key=lambda n: -(info[n]["windows"] or 0)):
        target = min((1, 2, 3, 4), key=lambda p: load[p])
        moved[name] = target
        load[target] += info[name]["windows"] or 0
    print("\nProposed split (greedy, Windows mean): move these Stack tests:")
    for name in sorted(moved, key=lambda n: -(info[n]["windows"] or 0)):
        if moved[name] != 4:
            print(f"  part {moved[name]}: {name} (windows mean {fmt(info[name]['windows'] or 0)} s)")
    print("part totals before -> after (mean of the two runs, s):")
    after_totals = {}
    for os_ in OSS:
        for part in (1, 2, 3, 4):
            before = totals[(os_, part)]
            # "before" already includes every Stack test in part 4, so only
            # subtract the ones moved out of 4 and add the ones moved in.
            after = before - sum(info[n][os_] or 0 for n, t in moved.items() if part == 4 and t != 4)
            after += sum(info[n][os_] or 0 for n, t in moved.items() if part != 4 and t == part)
            after_totals[(os_, part)] = after
            print(f"  {os_} part {part}: {fmt(before)} -> {fmt(after)}")
    print(f"  largest Windows part before: {fmt(max(totals[('windows', p)] for p in (1, 2, 3, 4)))}"
          f" -> after: {fmt(max(after_totals[('windows', p)] for p in (1, 2, 3, 4)))}")


def main(argv):
    if not argv:
        print(__doc__, file=sys.stderr)
        return 2
    root = argv[0]
    logs = []
    if "--log" in argv:
        logs = argv[argv.index("--log") + 1:]
    data = load(root)
    if not data:
        print(f"no game_tests.xml found under {root}", file=sys.stderr)
        return 1
    table1(data)
    table2(data)
    for path in logs:
        log_report(path)
    landmark_table(data, logs)
    propose(data)
    suite_proposal(data, 4)
    suite_proposal(data, 5)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
