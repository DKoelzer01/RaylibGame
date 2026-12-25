"""Rank headers by commit churn x includer count (cheap refactor signal)."""
import argparse
import posixpath
import re
import subprocess
from pathlib import Path

_INCLUDE_RE = re.compile(r'^\s*#\s*include\s*"([^"]+)"', re.MULTILINE)


def parse_includes(text):
    return _INCLUDE_RE.findall(text)


def discover_files(root):
    root = Path(root)
    headers = []
    cpps = []
    for p in sorted(root.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(root).as_posix()
        parts = rel.split("/")
        if len(parts) >= 2 and parts[0] == "src" and p.suffix in (".h", ".hpp"):
            headers.append(rel)
        elif len(parts) >= 2 and parts[0] in ("src", "tests") and p.suffix == ".cpp":
            cpps.append(rel)
    return sorted(headers), sorted(cpps)


def resolve_include(includer, inc, headers, src_root):
    # (1) relative to includer's directory
    candidate = posixpath.normpath(posixpath.join(posixpath.dirname(includer), inc))
    if candidate in headers:
        return candidate
    # (2) relative to src_root
    candidate = posixpath.normpath(posixpath.join(src_root, inc))
    if candidate in headers:
        return candidate
    # (3) unique basename match
    matches = [h for h in headers if posixpath.basename(h) == posixpath.basename(inc)]
    if len(matches) == 1:
        return matches[0]
    return None


def transitive_headers(start_headers, header_includes):
    visited = set()
    stack = list(start_headers)
    while stack:
        h = stack.pop()
        if h in visited:
            continue
        visited.add(h)
        stack.extend(header_includes.get(h, []))
    return visited


def count_includers(root, headers, cpps):
    root = Path(root)
    src_root = "src"
    header_set = set(headers)
    header_includes = {}
    for h in headers:
        text = (root / h).read_text()
        resolved = []
        for inc in parse_includes(text):
            r = resolve_include(h, inc, headers, src_root)
            if r is not None:
                resolved.append(r)
        header_includes[h] = resolved
    counts = {h: 0 for h in headers}
    for cpp in cpps:
        text = (root / cpp).read_text()
        starts = []
        for inc in parse_includes(text):
            r = resolve_include(cpp, inc, headers, src_root)
            if r is not None:
                starts.append(r)
        for h in transitive_headers(starts, header_includes):
            if h in header_set:
                counts[h] += 1
    return counts


def commit_counts(root, ref, days):
    out = subprocess.run(
        ["git", "-C", str(root), "log", "--since", f"{days}.days.ago", "--name-only", "--pretty=format:COMMIT", ref],
        check=True, text=True, capture_output=True,
    ).stdout
    counts = {}
    current = set()
    def flush():
        for p in current:
            counts[p] = counts.get(p, 0) + 1
    for line in out.splitlines():
        if line == "COMMIT":
            flush()
            current = set()
        elif line.strip():
            current.add(line.strip())
    flush()
    return counts


def rank(headers, includers, commits):
    rows = []
    for h in headers:
        c = commits.get(h, 0)
        i = includers.get(h, 0)
        rows.append((h, c, i, c * i))
    rows.sort(key=lambda r: (-r[3], -r[1], -r[2], r[0]))
    return rows


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", default=".")
    parser.add_argument("--ref", default="HEAD")
    parser.add_argument("--days", type=int, default=14)
    args = parser.parse_args(argv)
    headers, cpps = discover_files(args.root)
    includers = count_includers(args.root, headers, cpps)
    commits = commit_counts(args.root, args.ref, args.days)
    print("header commits includers score")
    for header, c, i, score in rank(headers, includers, commits):
        print(f"{header} {c} {i} {score}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
