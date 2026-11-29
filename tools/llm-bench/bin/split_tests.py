"""The test part of a unified diff (#2214, must_fail_on_base): prints only the hunks that add tests, so they can be
applied to the base without the fix. A test hunk is any hunk in a file under tests/, or a hunk in a source file whose
first added line falls inside the file's `#ifdef RAYLIBGAME_UNIT_TESTS` block (tests live at the end of the .cpp they
test). Usage: split_tests.py <full.diff>   (run from the work tree, which holds the changed files)."""
import os
import re
import sys

HUNK = re.compile(r"^@@ -\d+(?:,\d+)? \+(\d+)(?:,\d+)? @@")


def test_block_start(path):
    """1-based line of the first `#ifdef RAYLIBGAME_UNIT_TESTS` in the changed file, or None."""
    try:
        with open(path, errors="replace", newline="") as f:
            for n, line in enumerate(f, 1):
                if line.startswith("#ifdef RAYLIBGAME_UNIT_TESTS"):
                    return n
    except OSError:
        pass
    return None


def main():
    with open(sys.argv[1], errors="replace", newline="") as f:
        lines = f.read().split("\n")
    out, i = [], 0
    while i < len(lines):
        if not lines[i].startswith("diff --git "):
            i += 1
            continue
        header = [lines[i]]
        i += 1
        while i < len(lines) and not lines[i].startswith(("@@", "diff --git ")):
            header.append(lines[i])
            i += 1
        path = next((h[6:].rstrip("\r") for h in header if h.startswith("+++ b/")), None)
        hunks = []
        while i < len(lines) and lines[i].startswith("@@"):
            h = [lines[i]]
            i += 1
            while i < len(lines) and not lines[i].startswith(("@@", "diff --git ")):
                h.append(lines[i])
                i += 1
            hunks.append(h)
        if path is None:
            continue
        if path.startswith("tests/"):
            keep = hunks
        else:
            start = test_block_start(path)
            keep = []
            for h in hunks:
                m = HUNK.match(h[0])
                n, first_add = int(m.group(1)), None
                for l in h[1:]:
                    if l.startswith("+"):
                        first_add = n
                        break
                    if not l.startswith("-"):
                        n += 1
                # >=: a chunk that adds a file's first test block adds the #ifdef line itself
                if start is not None and first_add is not None and first_add >= start:
                    keep.append(h)
        if keep:
            out += header
            for h in keep:
                out += h
    if out:
        sys.stdout.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
