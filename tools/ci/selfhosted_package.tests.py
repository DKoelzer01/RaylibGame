#!/usr/bin/env python3
"""Slice-only checks for the `package` job in .github/workflows/selfhosted.yml."""
import pathlib
import re
import sys

EXPECTED = ["rest1", "rest2", "rest3-0", "rest3-1", "s0a-0", "s0a-1", "s0a-2",
            "s0b", "s0b-roof", "s0b-world", "s0b-cases", "swe1-hot", "swe1",
            "swe2", "swe3", "swe4", "swe4-cap", "swe4-share"]
SHARDS = {"rest3-0": ("2", "0"), "rest3-1": ("2", "1"),
          "s0a-0": ("3", "0"), "s0a-1": ("3", "1"), "s0a-2": ("3", "2")}


def fail(what, expected, found):
    print(f"FAIL: {what}: expected {expected}, found {found}")
    sys.exit(1)


def check(cond, what, expected, found):
    if not cond:
        fail(what, expected, found)


def main():
    text = pathlib.Path(".github/workflows/selfhosted.yml").read_text()
    lines = text.splitlines()
    try:
        start = next(i for i, l in enumerate(lines) if l == "  package:")
    except StopIteration:
        fail("package job start", "  package:", "absent")
    try:
        end = next(i for i in range(start + 1, len(lines)) if lines[i] == "  linux-gpu:")
    except StopIteration:
        fail("linux-gpu job start", "  linux-gpu:", "absent")
    slice_lines = lines[start:end]
    sl = "\n".join(slice_lines)

    found_parts = re.findall(r"bash tools/ci/unit_tests\.sh (\S+)", sl)
    check(found_parts == EXPECTED, "unit-test invocation order", EXPECTED, found_parts)

    check(sl.count("timeout-minutes: 340") == 1, "timeout-minutes: 340 count", 1,
          sl.count("timeout-minutes: 340"))
    check(sl.count("timeout-minutes: 15") == 18, "timeout-minutes: 15 count", 18,
          sl.count("timeout-minutes: 15"))
    check("timeout-minutes: 205" not in sl, "timeout-minutes: 205 absent",
          "absent", "present")

    # (c) parse each unit-test step block (from its `run:` line back to the step start).
    blocks = {}
    for i, line in enumerate(slice_lines):
        m = re.search(r"bash tools/ci/unit_tests\.sh (\S+)", line)
        if not m:
            continue
        j = i
        while j >= 0 and not slice_lines[j].startswith("      - "):
            j -= 1
        k = i
        while k + 1 < len(slice_lines) and not slice_lines[k + 1].startswith("      - "):
            k += 1
        blocks[m.group(1)] = "\n".join(slice_lines[j:k + 1])
    check(sorted(blocks) == sorted(EXPECTED), "parsed unit step blocks", sorted(EXPECTED), sorted(blocks))
    for part in EXPECTED:
        block = blocks[part]
        if part in SHARDS:
            total, index = SHARDS[part]
            check(f"GTEST_TOTAL_SHARDS: '{total}'" in block, f"{part} GTEST_TOTAL_SHARDS",
                  f"'{total}'", block)
            check(f"GTEST_SHARD_INDEX: '{index}'" in block, f"{part} GTEST_SHARD_INDEX",
                  f"'{index}'", block)
        else:
            check("GTEST_" not in block, f"{part} GTEST_ env", "no GTEST_ env", block)

    for banned in ("nine parts", "9 x 15", "timeout-minutes: 205"):
        check(banned not in sl, f"banned string {banned!r}", "absent", "present")

    for line in slice_lines:
        if line.strip().startswith("if: ${{"):
            check(line.count("(") == line.count(")"), "balanced parentheses in if: line",
                  "equal ( and ) counts", line)

    check("build: ${{ steps.build.outcome }}" in sl, "#6828 outputs build",
          "build: ${{ steps.build.outcome }}", "absent")
    check("id: build" in sl, "#6828 build step id", "id: build", "absent")

    print("PASS")


if __name__ == "__main__":
    main()
