#!/bin/bash
# (#3335) Static check 15: text rules over GLSL (hosted CI has no GL, so no compiler)
#
#   tools/ci/shader_lint.sh [BASE]   BASE = the commit to compare against; env SHADER_LINT_ROOT = the tree to scan (default: this checkout)
#
# A hit on a line whose text is not in BASE's copy of the file is an ::error, else a ::warning (so an older branch,
# e.g. ladder, isn't broken by its existing shaders). Without BASE or for a bad BASE every hit is a warning.
# A line containing "shader-lint-ok:" is never flagged (the escape, needs a reason after it).
# Prints "shader_lint: H hits (E errors) in N files" last. Exit 1 on any error.
set -uo pipefail
export LC_ALL=C
BASE="${1:-}"
# Scan from the checkout root (two levels above this script) so the file list is stable.
root="${SHADER_LINT_ROOT:-$(cd "$(dirname "$0")/../.." && pwd)}" # SHADER_LINT_ROOT: the tests scan a planted tree
cd "$root" || exit 1
if [ -n "$BASE" ] && ! git cat-file -e "$BASE^{commit}" 2>/dev/null; then
    echo "shader_lint: base $BASE is not a commit here: hits are warnings"; BASE=""
fi

errors=0; hits=0; files=0
tmp="$(mktemp)"; trap 'rm -f "$tmp"' EXIT

mapfile -t shaders < <(find resources/ -type f \( -name '*.glsl' -o -name '*.fs' -o -name '*.vs' -o -name '*.comp' \) | sort)

for f in "${shaders[@]:-}"; do
    [ -f "$f" ] || continue
    files=$((files + 1))
    : > "$tmp"
    [ -n "$BASE" ] && git show "$BASE:$f" 2> /dev/null | tr -d '\r' > "$tmp"
    out="$(tr -d '\r' < "$f" | awk -v f="$f" -v basef="$tmp" -v hasbase="$([ -n "$BASE" ] && echo 1 || echo 0)" '
        BEGIN {
            while ((getline l < basef) > 0) inbase[l] = 1
            close(basef)
            incomment = 0
            legacy[1] = "texture2D"; legacy[2] = "texture3D"; legacy[3] = "textureCube"
            legacy[4] = "shadow2D"; legacy[5] = "gl_FragColor"; legacy[6] = "gl_FragData"
            legacy[7] = "varying"; legacy[8] = "attribute"
        }
        {
            raw = $0
            # Strip block comments (can span lines) and line comments.
            code = raw
            out = ""
            for (i = 1; i <= length(code); i++) {
                c = substr(code, i, 1)
                if (incomment) {
                    if (c == "*" && substr(code, i+1, 1) == "/") { incomment = 0; i++ }
                    continue
                }
                if (c == "/" && substr(code, i+1, 1) == "*") { incomment = 1; i++; continue }
                if (c == "/" && substr(code, i+1, 1) == "/") { break }
                out = out c
            }
            code = out

            if (raw ~ /shader-lint-ok:/) next

            lvl = (hasbase && !(raw in inbase)) ? "error" : "warning"

            # R1: plain shadow sampler
            if (tolower(code) ~ /sampler2d[ \t]+[a-z0-9_]*shadow/) {
                printf "::%s file=%s,line=%d::R1: a shadow map declared as plain sampler2D: read depth-compare maps as sampler2DShadow through shadow.glsl (KB lighting.sun-shadows)\n", lvl, f, NR
            }

            # R2: #include
            if (raw ~ /^[ \t]*#[ \t]*include/) {
                if (raw !~ /"[^"]*"/) {
                    printf "::%s file=%s,line=%d::R2: #include without a quoted file is not expanded by HotShader (scene.cpp ExpandShaderIncludes)\n", lvl, f, NR
                } else {
                    # target = text between first and last quote
                    start = index(raw, "\"")
                    # find last quote by scanning backwards
                    lastq = 0
                    for (k = length(raw); k > start; k--) {
                        if (substr(raw, k, 1) == "\"") { lastq = k; break }
                    }
                    if (lastq > start) {
                        target = substr(raw, start+1, lastq-start-1)
                        dir = f
                        sub(/\/[^\/]*$/, "", dir)
                        path = dir "/" target
                        if ((getline _x < path) < 0) {
                            printf "::%s file=%s,line=%d::R2: #include target does not exist (resolved relative to the including file'"'"'s folder)\n", lvl, f, NR
                        } else {
                            close(path)
                        }
                    }
                }
            }

            # R3: version above 430
            if (code ~ /^[ \t]*#[ \t]*version[ \t]+[0-9]+/) {
                n = code
                sub(/^[ \t]*#[ \t]*version[ \t]+/, "", n)
                sub(/[^0-9].*$/, "", n)
                if (n+0 > 430) {
                    printf "::%s file=%s,line=%d::R3: #version %s is above 430: GL 4.3 is the floor (#185); gate newer features with GL_Caps\n", lvl, f, NR, n
                }
            }

            # R4: extension
            if (code ~ /^[ \t]*#[ \t]*extension/) {
                printf "::%s file=%s,line=%d::R4: #extension needs a GL_Caps gate on the 4.3 floor (#185): add shader-lint-ok: <the gate>\n", lvl, f, NR
            }

            # R5: fast math
            if (code ~ /#[ \t]*pragma[ \t]+optionNV[ \t]*\([ \t]*fastmath[ \t]+on/) {
                printf "::%s file=%s,line=%d::R5: fastmath breaks CPU/GPU bit-exactness (KB core.fp-determinism, #1905)\n", lvl, f, NR
            }

            # R6: legacy names, whole-word match
            for (j = 1; j <= 8; j++) {
                name = legacy[j]
                if (code ~ "(^|[^A-Za-z0-9_])" name "([^A-Za-z0-9_]|$)") {
                    printf "::%s file=%s,line=%d::R6: legacy GLSL name %s: removed in core profile, NVIDIA accepts it but AMD/Intel reject it (#185: core context)\n", lvl, f, NR, name
                    break
                }
            }
        }')"
    [ -n "$out" ] || continue
    printf '%s\n' "$out"
    hits=$((hits + $(printf '%s\n' "$out" | wc -l)))
    errors=$((errors + $(printf '%s\n' "$out" | grep -c '^::error' || true)))
done

echo "shader_lint: $hits hits ($errors errors) in $files files"
[ "$errors" -eq 0 ]
