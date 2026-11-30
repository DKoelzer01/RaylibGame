#!/bin/bash
# (#2457) The engine/game boundary: nothing in src/engine includes the game (src/space) or a tool (src/editor, src/fantasy).
# The engine library is built first and the game and editor link it; an include the other way is a dependency cycle that the
# build only hides while both directories are on the include path.
#   tools/ci/engine_boundary.sh [ROOT]      (ROOT = the repo root, default: this checkout)  exit 1 = a violation
# A violation is, in a .h/.hpp/.cpp/.c/.inl/.inc file under src/engine:
#   - an #include whose path has a space/, editor/ or fantasy/ folder (src/space/x.h, ../space/x.h, ...), or
#   - an #include of a bare header name that exists under src/space, src/editor or src/fantasy and not under src/engine.
# Prints "::error file=...,line=...::" annotations (GitHub) and a summary line "boundary: N violations in M files".
root="${1:-$(cd "$(dirname "$0")/../.." && pwd)}"
eng="$root/src/engine"
[ -d "$eng" ] || { echo "boundary: no src/engine under $root" >&2; exit 2; }
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT

# header basenames that exist in the game or editor tree but not in the engine
names() { [ -d "$1" ] && find "$1" -type f \( -name '*.h' -o -name '*.hpp' -o -name '*.inl' \) -printf '%f\n' 2> /dev/null | sort -u; }
names "$eng" > "$tmp/engine"
{ names "$root/src/space"; names "$root/src/editor"; names "$root/src/fantasy"; } | sort -u | comm -23 - "$tmp/engine" > "$tmp/gameonly"

# One pass over all engine files: awk reads the game-only names first, then every include line.
out=$(find "$eng" -type f \( -name '*.h' -o -name '*.hpp' -o -name '*.cpp' -o -name '*.c' -o -name '*.inl' -o -name '*.inc' \) -print0 \
    | xargs -0 awk -v root="$root/" -v names="$tmp/gameonly" '
        BEGIN { while ((getline l < names) > 0) { sub(/\r$/, "", l); gameonly[l] = 1 } }
        { line = $0; sub(/\r$/, "", line) }
        line ~ /^[ \t]*#[ \t]*include[ \t]*[<"]/ {
            p = line; sub(/^[ \t]*#[ \t]*include[ \t]*[<"]/, "", p); sub(/[>"].*$/, "", p)
            bad = ""
            if (p ~ /(^|\/)(space|editor|fantasy)\//) bad = "names the game or a tool (src/space, src/editor, src/fantasy)"
            else if (index(p, "/") == 0 && (p in gameonly)) bad = "is a game or tool header (" p " exists only outside src/engine)"
            if (bad != "") {
                f = FILENAME; sub(root, "", f)
                printf "::error file=%s,line=%d::engine boundary: #include \"%s\" %s (#2457)\n", f, FNR, p, bad
                n++; if (!(FILENAME in seen)) { seen[FILENAME] = 1; nf++ }
            }
        }
    ')
# (xargs may batch the files: one awk each, so count the annotations instead of reading a per-batch summary)
printf '%s\n' "$out" | grep '^::error'
n=$(printf '%s\n' "$out" | grep -c '^::error')
echo "boundary: $n violations in $(printf '%s\n' "$out" | grep '^::error' | sed 's/,line=.*//' | sort -u | wc -l) files"
[ "$n" -eq 0 ]
