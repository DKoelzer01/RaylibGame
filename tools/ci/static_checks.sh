#!/bin/bash
# Cheap static checks for CI (#1016), seconds on any Linux runner (bash, awk, git; no build):
#
#   tools/ci/static_checks.sh [BASE]      BASE = the commit to compare against (the PR's base tip, a push's previous tip);
#                                         without it only the checks that need no history run
#
#   1. NetMsg ids (src/engine/netproto.h, enum class NetMsg) are unique, fit the uint8 wire id, and parse. Against BASE: a
#      message added, removed or renumbered and network protocol changes are listed in the job summary; a NetMsg change
#      without an added src/engine/protocol/<issue>-<slug>.txt is an error (#5619; a revert that only removes messages
#      removes its file instead), and a protocol file removed or renamed is a warning.
#   2. The erosion bake (src/engine/erosion*.cpp/h) changed in code (not only comments) while kErosionBakeVersion did not:
#      a warning annotation (stale <save>.erosion caches would load; CLAUDE.md "bump the version on ANY bake code change").
#   3. A new `gh project` command in tools/ (forbidden by CLAUDE.md: it burns the shared GraphQL budget): an error.
#   4. renderOrigin (the drawing-only floating origin, Plan 11 #1412) used more in a file than tools/ci/render_origin_baseline.txt
#      records, or in a new file: a warning (simulation reads body-local doubles). --render-origin-baseline rewrites it.
#   5. Every scenario lands in exactly one of the workflow's four `--scenario tag:...` lists (or carries a local-only tag): else an error.
#   6. The network protocol comes only from src/engine/protocol/ (#5619): a badly named file there, a kNetProtocol literal
#      in netproto.h or a protocol number line in tools/ci/protocol_reservations.txt is an error; kSaveVersion and a changed
#      kErosionBakeVersion are reserved in that file (#1881, #2009): else an error.
#   7. The integer simulation files (tools/ci/sim_integer_files.txt) use no float, double or libm (#1015): else an error.
#   8. A kSaveVersion / kErosionBakeVersion number this branch reserves is not reserved for another issue on origin/staging,
#      origin/ladder or in an open PR into them (tools/ci/reservation_clash.sh, #2009): an error against BASE.
#   8. Every tools/ci/known_failures.txt line's note starts "[<owner>, until <date>]", at most 7 days ahead (#2122): else an
#      error; a line past its date is a warning.
#   9. Every scenario (SCENARIO("...") in tests/scenarios) has an owner in tools/ci/scenario_owners.txt (#2127):
#      tools/ci/scenario_owners.sh, an error for a scenario added or renamed against BASE, else a warning (#2223).
#  10. Every quarantine line of tools/ci/nightly_scenarios.txt has "[<owner>, until <date>] #<issue>", at most 14 days ahead
#      (#2328): else an error; a line past its date is a warning.
#  11. No unexplained wall-clock read in tests/scenarios (tools/ci/wall_clock_check.sh, #2335): a read needs a
#      "wall-clock: <why>" comment; waits use c.waitingForWall. An error on a line added against BASE, else a warning.
#  12. Art assets (tools/ci/asset_budgets.sh, #2453): every .glb is an LFS pointer within its size budget
#      (tools/ci/asset_budgets.txt), each model pack has a LICENSE.txt, no .blend in the repo; reports the assets/ size
#      and its change against BASE. Reads git objects only: no LFS download. Errors fail the job.
#  14. The engine/game boundary (tools/ci/engine_boundary.sh, #2457): no file under src/engine includes src/space, src/editor
#      or src/fantasy (by path, or a bare name that exists only there); its planted-include tests run too. An error.
#  15. Shader text rules (tools/ci/shader_lint.sh, #3335): no plain sampler2D shadow map, no #include of a missing file, no #version above 430, no
#      ungated #extension, no fastmath pragma, no legacy GLSL names. An error on a line added against BASE, else a warning; its own tests run too.
#  17. The slot.sh queue heartbeat's own tests (tools/slot.tests.sh, #4012): a throwaway repo (mktemp + git init)
#      exercises the 60+ s stale-head drop and the 5-field compatibility; every FAIL is an error. Always runs (~15 s):
#      tools/slot.sh lives outside tools/ci, so prereview's STATIC_SKIP_SELFTESTS gate would skip it when slot.sh changes.
#  18. docs/kb card front matter of cards added or changed against BASE (#3893, #4729): closing `---`, required fields,
#      the whole front matter parses as YAML (python3 -I + PyYAML; skipped with one ::warning when python3 or
#      PyYAML is missing): an error; existing cards are not scanned. Its own tests (tools/ci/test_kb_frontmatter.sh, #4729) run too; STATIC_SKIP_SELFTESTS gates them like checks 13-16 (the test runs this script itself).
#  19. The workflow's numbers (tools/ci/check_rule_numbers.sh, #4510): protocol.md, sessions.md, the requester checklist,
#      the allowlist and CLAUDE.md must state the numbers in docs/rules/limits.json; a mismatch is an error, a reworded
#      sentence the check no longer finds is a warning. Always runs (well under a second).
#  20. Weights-pack shell self-tests (tools/ci/test_bundle_llm_pack.sh, tools/ci/test_fetch_weights.sh, tools/ci/test_build_pack.sh, #3213): the pack-bundling cmake validation and the weights fetch script's tests; STATIC_SKIP_SELFTESTS gates them like checks 13-16. An error.
#  21. Every line of tools/ci/known_gtest_failures.txt is "Suite.Test | #<issue> | [<owner>, until <YYYY-MM-DD>] <why>" with a
#      parseable date (#5092): else an error; a date in the past is a warning. The filter script's own tests
#      (tools/ci/gtest_filter.tests.sh) run too; STATIC_SKIP_SELFTESTS gates them like checks 13-16.
#  22. The generated network protocol's own tests (tools/ci/net_protocol.tests.sh, #5619); STATIC_SKIP_SELFTESTS gates
#      them like checks 13-16. An error.
#  23. The Linux Configure and Build commands of pr-checks.yml match ccache-warm.yml's (tools/ci/ccache_drift_check.sh,
#      #5649): else an error (PR builds would miss the warmed ccache).
#  24. The sanitizer split's own tests (tools/ci/sanitizer_run.tests.sh, tools/ci/sanitizer_workflow.tests.sh, tools/ci/sanitizer_split.tests.sh, #3589)
#      and the package build-output gate test (tools/ci/package_gate.tests.sh);
#      STATIC_SKIP_SELFTESTS gates them like checks 13-16. An error.
#  25. Every non-comment line of tools/ci/known_failures.txt points at an OPEN issue (tools/ci/known_open_issues.sh,
#      #4793), except lines with a `baseline` bracket tag; a closed issue is an error only when the diff touches
#      the file, else a warning. gh missing/
#      unauthenticated or KNOWN_OPEN_ISSUES=0 skips with a note; its own tests run too, STATIC_SKIP_SELFTESTS-gated
#      like checks 13-16.
#  26. The selfhosted package slice's own tests (tools/ci/selfhosted_package.tests.py, #5377): the unit-test
#      invocation order, shard env and timeouts in the package job; STATIC_SKIP_SELFTESTS-gated like checks 13-16. An error.
#
# Exit code 1 only for errors (duplicate / unparsable ids, checks 3, 5, 6, 7, 8, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25 and 26). Warnings never fail the job.
# Writes a Markdown summary to $GITHUB_STEP_SUMMARY when set (else to stdout) and ::warning/::error lines for annotations.
set -uo pipefail
export LC_ALL=C # sort and join must agree on the order

REPO="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$REPO"
BASE="${1:-}"
if [ -n "$BASE" ] && ! git cat-file -e "$BASE^{commit}" 2>/dev/null; then
    echo "static_checks: base $BASE is not in this clone: history checks skipped"
    BASE=""
fi
SUMMARY="${GITHUB_STEP_SUMMARY:-/dev/stdout}"
errors=0
NETPROTO=src/engine/netproto.h
EROSION_H=src/engine/erosion.h

sum() { printf '%s\n' "$*" >> "$SUMMARY"; }
annot() { # level file line message
    printf '::%s file=%s,line=%s::%s\n' "$1" "$2" "$3" "$4"
}

# ---- 1. NetMsg ids ----
# Prints "name value" per enumerator of enum class NetMsg (Count left out), or "!unparsed <entry>" for a value it can't read.
netmsg_ids() { # reads the header on stdin
    tr -d '\r' | awk '
        /enum class NetMsg/ { inside = 1; next }
        inside && /^[ \t]*\};/ { inside = 0 }
        inside { line = $0; sub(/\/\/.*/, "", line); buf = buf " " line }
        END {
            n = split(buf, parts, ","); v = -1
            for (i = 1; i <= n; i++) {
                p = parts[i]; gsub(/[ \t]/, "", p)
                if (p == "") continue
                eq = index(p, "=")
                if (eq) {
                    name = substr(p, 1, eq - 1); val = substr(p, eq + 1)
                    if (val !~ /^[0-9]+$/) { print "!unparsed " p; v = -1000000; continue }
                    v = val + 0
                } else { name = p; v = v + 1 }
                if (name == "Count") continue
                print name, v
            }
        }'
}
PROTODIR=src/engine/protocol
line_of() { grep -n "$2" "$1" | head -1 | cut -d: -f1; }

sum "## Static checks"
sum ""
if [ ! -f "$NETPROTO" ]; then
    annot error "$NETPROTO" 1 "static_checks: $NETPROTO not found (moved? update tools/ci/static_checks.sh)"
    errors=$((errors + 1))
else
    ids="$(netmsg_ids < "$NETPROTO")"
    enum_line="$(line_of "$NETPROTO" 'enum class NetMsg')"
    count="$(printf '%s\n' "$ids" | grep -vc '^!' || true)"
    if [ "$count" -lt 2 ]; then
        annot error "$NETPROTO" "${enum_line:-1}" "static_checks: could not read enum class NetMsg (format changed? update tools/ci/static_checks.sh)"
        errors=$((errors + 1))
    fi
    while read -r _ entry; do
        [ -n "$entry" ] || continue
        annot error "$NETPROTO" "${enum_line:-1}" "NetMsg entry '$entry': the checker reads only plain decimal ids"
        errors=$((errors + 1))
    done < <(printf '%s\n' "$ids" | grep '^!unparsed' || true)
    dups="$(printf '%s\n' "$ids" | grep -v '^!' | awk '{ seen[$2] = seen[$2] (seen[$2] ? ", " : "") $1; n[$2]++ } END { for (v in n) if (n[v] > 1) print v ": " seen[v] }')"
    if [ -n "$dups" ]; then
        while read -r d; do
            annot error "$NETPROTO" "${enum_line:-1}" "Duplicate NetMsg id $d (two messages share a wire id)"
        done <<< "$dups"
        errors=$((errors + 1))
    fi
    big="$(printf '%s\n' "$ids" | grep -v '^!' | awk '$2 > 255 || $2 < 1 { print $1 " = " $2 }')"
    if [ -n "$big" ]; then
        annot error "$NETPROTO" "${enum_line:-1}" "NetMsg ids must be 1..255 (uint8 on the wire): $(echo $big)"
        errors=$((errors + 1))
    fi
    if ! proto="$("$BASH" tools/ci/net_protocol.sh 2>&1)"; then
        annot error "$PROTODIR" 1 "static_checks: $proto"
        errors=$((errors + 1))
        proto=""
    fi
    sum "**Network protocol:** ${proto:-?}, $count NetMsg ids, $( [ -z "$dups" ] && echo "no duplicates" || echo "**duplicates**")."

    if [ -n "$BASE" ] && git cat-file -e "$BASE:$NETPROTO" 2>/dev/null; then
        base_ids="$(git show "$BASE:$NETPROTO" | netmsg_ids | grep -v '^!' || true)"
        base_proto="$("$BASH" tools/ci/net_protocol.sh "$BASE" 2>/dev/null)"
        new_files="$(git diff --no-renames --diff-filter=A --name-only "$BASE" HEAD -- "$PROTODIR/*.txt")"
        gone_files="$(git diff --no-renames --diff-filter=D --name-only "$BASE" HEAD -- "$PROTODIR/*.txt")"
        added="$(join -v2 <(printf '%s\n' "$base_ids" | sort) <(printf '%s\n' "$ids" | grep -v '^!' | sort) || true)"
        removed="$(join -v1 <(printf '%s\n' "$base_ids" | sort) <(printf '%s\n' "$ids" | grep -v '^!' | sort) || true)"
        renumbered="$(join <(printf '%s\n' "$base_ids" | sort) <(printf '%s\n' "$ids" | grep -v '^!' | sort) | awk '$2 != $3 { print $1 " " $2 " -> " $3 }' || true)"
        changed=0
        if [ -n "$added" ]; then sum ""; sum "New NetMsg ids:"; while read -r n v; do sum "- \`$n = $v\`"; done <<< "$added"; changed=1; fi
        if [ -n "$removed" ]; then sum ""; sum "Removed NetMsg ids:"; while read -r n v; do sum "- \`$n = $v\`"; done <<< "$removed"; changed=1; fi
        if [ -n "$renumbered" ]; then sum ""; sum "Renumbered NetMsg ids:"; while read -r l; do sum "- \`$l\`"; done <<< "$renumbered"; changed=1; fi
        if [ -n "$proto" ] && [ -n "$base_proto" ] && [ "$proto" != "$base_proto" ]; then
            sum ""; sum "**Network protocol changed: $base_proto -> $proto**"
        fi
        for f in $gone_files; do
            annot warning "$PROTODIR" 1 "$f was removed or renamed: the protocol returns towards an older value, right only for a revert of that wire change"
        done
        # a revert: a file goes, and messages only go
        if [ "$changed" = 1 ] && [ -z "$new_files" ] && ! { [ -n "$gone_files" ] && [ -z "$added$renumbered" ]; }; then
            annot error "$NETPROTO" "${enum_line:-1}" "NetMsg ids changed but no file was added under $PROTODIR/: add <issue>-<slug>.txt (what changed), so mismatched builds refuse each other at the handshake (#5619)"
            errors=$((errors + 1))
        fi
    fi
fi

# ---- 2. Erosion bake version ----
if [ -n "$BASE" ]; then
    # Code lines changed in the bake's files: added or removed lines that are not blank or // comments.
    code_changes="$(git diff -U0 "$BASE" HEAD -- 'src/engine/erosion*.cpp' 'src/engine/erosion*.h' \
        | tr -d '\r' | grep -E '^[+-]' | grep -vE '^(\+\+\+|---) ' \
        | grep -vE '^[+-][[:space:]]*(//.*)?$' | grep -v 'kErosionBakeVersion' | wc -l)"
    if [ "$code_changes" -gt 0 ] && [ -f "$EROSION_H" ]; then
        ver_of() { tr -d '\r' | sed -n 's/^[[:space:]]*constexpr[[:space:]]\{1,\}uint32_t[[:space:]]\{1,\}kErosionBakeVersion[[:space:]]*=[[:space:]]*\([0-9]\{1,\}\).*/\1/p' | head -1; }
        ver="$(ver_of < "$EROSION_H")"
        base_ver="$(git show "$BASE:$EROSION_H" 2>/dev/null | ver_of)"
        files="$(git diff --name-only "$BASE" HEAD -- 'src/engine/erosion*.cpp' 'src/engine/erosion*.h' | tr '\n' ' ')"
        if [ -n "$ver" ] && [ "$ver" = "$base_ver" ]; then
            annot warning "$EROSION_H" "$(line_of "$EROSION_H" 'constexpr uint32_t kErosionBakeVersion')" \
                "The erosion bake's code changed ($files) but kErosionBakeVersion is still $ver: if the bake's output changes, bump it or stale .erosion caches load (ignore for changes outside the bake, e.g. ErosionGullies)"
            sum ""; sum "Erosion code changed ($files) with kErosionBakeVersion unchanged ($ver): see the warning."
        elif [ -n "$ver" ]; then
            sum ""; sum "kErosionBakeVersion: ${base_ver:-?} -> $ver."
        fi
    fi
fi

# ---- 3. No new `gh project` in tools/ ----
if [ -n "$BASE" ]; then
    pat='gh[[:space:]]+'"project"'([[:space:]]|$)'
    hits="$(git diff -U0 "$BASE" HEAD -- tools/ ':(exclude)tools/ci/static_checks.sh' | tr -d '\r' | awk -v pat="$pat" '
        /^\+\+\+ / { f = substr($0, 7); next }
        /^@@/ { split($3, a, ","); ln = substr(a[1], 2) + 0; next }
        /^\+/ { t = substr($0, 2); if (t ~ pat && t !~ /^[ \t]*#/) print f ":" ln; ln++ }')"
    if [ -n "$hits" ]; then
        while IFS=: read -r f l; do
            annot error "$f" "$l" "New 'gh project' command: forbidden in tools/ (CLAUDE.md, #582: it reads the whole board over GraphQL). Use tools/board.sh or REST."
        done <<< "$hits"
        sum ""; sum "**New \`gh project\` usage in tools/** (error): $(echo $hits)"
        errors=$((errors + 1))
    fi
fi

# ---- 4. renderOrigin doesn't creep into more code (Plan 11 F4, #1412) ----
# The render origin is for drawing; simulation reads body-local doubles. tools/ci/render_origin_baseline.txt holds each
# file's count of `renderOrigin` (word); a file whose count rises, or a new file using it, is a warning (an error once F8
# has moved simulation code off it). Counts may only fall: after removing uses, refresh the baseline with
#   bash tools/ci/static_checks.sh --render-origin-baseline
RO_BASE=tools/ci/render_origin_baseline.txt
ro_counts() { grep -rcw renderOrigin src --include=*.cpp --include=*.h | awk -F: '$2 > 0 { print $2 " " $1 }' | sort -k2; }
if [ "${1:-}" = "--render-origin-baseline" ]; then ro_counts > "$RO_BASE"; echo "static_checks: wrote $RO_BASE"; exit 0; fi
if [ -f "$RO_BASE" ]; then
    rose="$(ro_counts | tr -d '\r' | awk 'NR == FNR { base[$2] = $1; next } ($2 in base) ? $1 > base[$2] : 1 { print $2 " " (($2 in base) ? base[$2] : 0) " " $1 }' <(tr -d '\r' < "$RO_BASE") -)"
    if [ -n "$rose" ]; then
        while read -r f was now; do
            annot warning "$f" 1 "renderOrigin uses rose $was -> $now (Plan 11 #1412): simulation code reads body-local doubles; drawing may, then refresh $RO_BASE"
        done <<< "$rose"
        sum ""; sum "**renderOrigin uses rose** (warning; Plan 11 #1412): $(echo "$rose" | awk '{ printf "%s %s->%s; ", $1, $2, $3 }')"
    fi
fi

# 5. (#1367) Every scenario runs on the self-hosted runner exactly once: its tags match one of the workflow's four
#    `--scenario tag:...` lists (parts 1 and 2 of the headless scenarios, the pose twins, worldgen), not more than one -
#    unless it carries a local-only tag (rendering, timing and looks belong on the PC). A new tag in no list would
#    silently never run there: an error.
LOCAL_ONLY_TAGS="perf visual fx light local" # local: needs the PC's real-time rates (fluid tests the runner can't keep up with, #1447)
WF=.github/workflows/selfhosted.yml
part1=$(grep -o -- '--scenario tag:[a-z0-9_,:-]*' "$WF" | sed -n 1p | sed 's/--scenario //; s/tag://g; s/,/ /g')
part2=$(grep -o -- '--scenario tag:[a-z0-9_,:-]*' "$WF" | sed -n 2p | sed 's/--scenario //; s/tag://g; s/,/ /g')
part3=$(grep -o -- '--scenario tag:[a-z0-9_,:-]*' "$WF" | sed -n 3p | sed 's/--scenario //; s/tag://g; s/,/ /g')
part4=$(grep -o -- '--scenario tag:[a-z0-9_,:-]*' "$WF" | sed -n 4p | sed 's/--scenario //; s/tag://g; s/,/ /g') # (#1882) world generation metrics: the full tier and manual runs
if [ -z "$part1" ] || [ -z "$part2" ] || [ -z "$part3" ] || [ "$part4" != worldgen ]; then
    echo "::error file=$WF::static check 5: the four headless scenario tag lists (part 1, part 2, pose twins, worldgen) were not found in the workflow, in that order"
    errors=$((errors + 1))
else
    unplaced=""
    # One awk pass over all files (#2669: five processes a file took 6 minutes on Windows): "file|name|tags " per scenario file,
    # the first SCENARIO("...") and the first `s.tags = {...}` of each.
    while IFS='|' read -r f name tags; do
        in1=0; in2=0; in3=0; in4=0; local=0
        for t in $tags; do
            for x in $part1; do [ "$t" = "$x" ] && in1=1; done
            for x in $part2; do [ "$t" = "$x" ] && in2=1; done
            for x in $part3; do [ "$t" = "$x" ] && in3=1; done
            for x in $part4; do [ "$t" = "$x" ] && in4=1; done
            for x in $LOCAL_ONLY_TAGS; do [ "$t" = "$x" ] && local=1; done
        done
        if [ $((in1 + in2 + in3 + in4)) -gt 1 ]; then
            echo "::error file=$f::scenario $name matches more than one runner scenario step (tags: $tags): it would run twice"
            errors=$((errors + 1))
        elif [ $in1 = 0 ] && [ $in2 = 0 ] && [ $in3 = 0 ] && [ $in4 = 0 ] && [ $local = 0 ]; then
            echo "::error file=$f::scenario $name matches neither runner scenario step (tags: $tags): add a tag to a list in $WF or a local-only tag ($LOCAL_ONLY_TAGS)"
            errors=$((errors + 1)); unplaced="$unplaced $name"
        fi
    done < <(awk '
        function flush() { if (name != "") print file "|" name "|" tags }
        FNR == 1 { flush(); file = FILENAME; name = ""; tags = ""; gotn = 0; gott = 0 }
        !gotn && match($0, /SCENARIO\("[^"]*"\)/) { name = substr($0, RSTART + 10, RLENGTH - 12); gotn = 1 }
        !gott && match($0, /s.tags = \{[^}]*\}/) {
            s = substr($0, RSTART, RLENGTH); t = ""
            while (match(s, /"[a-z0-9_-]*"/)) { t = t substr(s, RSTART + 1, RLENGTH - 2) " "; s = substr(s, RSTART + RLENGTH) }
            tags = t; gott = 1
        }
        END { flush() }' tests/scenarios/*.cpp)
    sum ""; sum "**Scenario steps (#1367):** part 1 \`$part1\`, part 2 \`$part2\`, pose twins (nightly) \`$part3\`, world generation (full tier, manual runs) \`$part4\`; local-only tags \`$LOCAL_ONLY_TAGS\`${unplaced:+; not placed:$unplaced}"
fi

# ---- 6. the network protocol has one source (#5619); kSaveVersion and kErosionBakeVersion are reserved ----
# The protocol is generated from src/engine/protocol/ (check 1 refuses a bad name there). A branch from before #5619 that
# merges in with a hand-written number, or a number line in the reservation list, would be silently ignored: an error.
RES=tools/ci/protocol_reservations.txt
if grep -qE 'constexpr[[:space:]].*kNetProtocol[[:space:]]*=' "$NETPROTO" 2>/dev/null; then
    echo "::error file=$NETPROTO::static check 6: kNetProtocol is generated: remove the literal and add $PROTODIR/<issue>-<slug>.txt (#5619)"
    errors=$((errors + 1))
fi
if [ ! -f "$RES" ]; then
    echo "::error file=$RES::static check 6: the version reservation list is missing"; errors=$((errors + 1))
elif tr -d '\r' < "$RES" | grep -qE '^[0-9]+[[:space:]]*\|'; then
    echo "::error file=$RES::static check 6: protocol numbers are no longer reserved here: delete the line and add $PROTODIR/<issue>-<slug>.txt (#5619)"
    errors=$((errors + 1))
fi
# (#1881) kSaveVersion: a "save <n> | ..." line in the reservation list, not "(unused)". Two branches that bumped the
# save version independently would each write a different format under one number, and the migration chain would read
# one of them wrongly.
SAVEVER=src/engine/saveversion.h
savever=$(grep -oE 'kSaveVersion = [0-9]+' "$SAVEVER" 2>/dev/null | head -1 | grep -oE '[0-9]+$')
if [ -z "$savever" ]; then
    echo "::error file=$SAVEVER::static check 6: kSaveVersion not found"; errors=$((errors + 1))
elif [ -f "$RES" ]; then
    line=$(tr -d '\r' < "$RES" | grep -E "^save[[:space:]]+${savever}[[:space:]]*\|" | head -1)
    if [ -z "$line" ]; then
        echo "::error file=$SAVEVER::kSaveVersion $savever is not reserved in $RES: add a line \"save $savever | <branch> | #<issue> | <what>\" (#1881)"
        errors=$((errors + 1))
    elif echo "$line" | grep -q "(unused)"; then
        echo "::error file=$SAVEVER::kSaveVersion $savever is marked (unused) in $RES: reserve the next free number instead (#1881)"
        errors=$((errors + 1))
    else
        sum ""; sum "**kSaveVersion $savever** reserved: \`$(echo "$line" | sed 's/  */ /g')\`"
    fi
fi
# (#2009) kErosionBakeVersion: an "erosion <n> | ..." line when the branch CHANGES the version against BASE (a branch
# that keeps its base's version needs none, so ladder's older bake still passes). Two branches that bumped to one number
# would each bake different terrain under it, and a cache baked by one loads in the other.
if [ -n "$BASE" ] && [ -f "$RES" ]; then
    ero_ver() { tr -d '\r' | grep -oE 'kErosionBakeVersion = [0-9]+' | head -1 | grep -oE '[0-9]+$'; }
    ero_new=$(ero_ver < "$EROSION_H" 2>/dev/null)
    ero_old=$(git show "$BASE:$EROSION_H" 2>/dev/null | ero_ver)
    if [ -n "$ero_new" ] && [ "$ero_new" != "$ero_old" ]; then
        line=$(tr -d '\r' < "$RES" | grep -E "^erosion[[:space:]]+${ero_new}[[:space:]]*\|" | head -1)
        if [ -z "$line" ]; then
            echo "::error file=$EROSION_H::kErosionBakeVersion ${ero_old:-?} -> $ero_new is not reserved in $RES: add a line \"erosion $ero_new | <branch> | #<issue> | <what>\" (#2009)"
            errors=$((errors + 1))
        elif echo "$line" | grep -q "(unused)"; then
            echo "::error file=$EROSION_H::kErosionBakeVersion $ero_new is marked (unused) in $RES: reserve the next free number instead (#2009)"
            errors=$((errors + 1))
        else
            sum ""; sum "**kErosionBakeVersion $ero_new** reserved: \`$(echo "$line" | sed 's/  */ /g')\`"
        fi
    fi
fi

# ---- 7. (#2009) a number this branch reserves is not reserved for another issue on the other base or in an open PR ----
# (check 6 reads only this branch's copy). RESERVATION_CLASH=0 skips it (offline).
if [ "${RESERVATION_CLASH:-1}" != 0 ]; then
    rc_out=$("$BASH" tools/ci/reservation_clash.sh "$BASE" 2>&1)
    rc_rc=$?
    printf '%s\n' "$rc_out" | grep -E '^(::|reservation_clash:)'
    sum ""; sum "**Reservation clashes (check 8):** $(printf '%s\n' "$rc_out" | grep '^reservation_clash:' | sed 's/^reservation_clash: //')"
    [ "$rc_rc" -ne 0 ] && errors=$((errors + 1))
fi

# ---- 7. The integer simulation stays integer (#1015) ----
# The files in tools/ci/sim_integer_files.txt use no float, double or libm before their unit-test block (comments ignored):
# else an error, since their state must hash the same on every machine and compiler.
SIMLIST=tools/ci/sim_integer_files.txt
sim_hits=0
while read -r f; do
    [ -f "$f" ] || { echo "::error file=$SIMLIST::static check 7: $f is listed but missing"; errors=$((errors + 1)); continue; }
    hits=$(tr -d '\r' < "$f" | awk '/^#ifdef RAYLIBGAME_UNIT_TESTS/ { exit } { sub(/\/\/.*/, "") }
        /(^|[^A-Za-z_])(float|double)([^A-Za-z_]|$)|<cmath>|<math\.h>/ { print NR }')
    for n in $hits; do
        annot error "$f" "$n" "float, double or libm in an integer-only simulation file ($SIMLIST, #1015): its state must hash the same on every machine"
        sim_hits=$((sim_hits + 1))
    done
done < <(tr -d '\r' < "$SIMLIST" | grep -v '^#' | grep -v '^[[:space:]]*$')
errors=$((errors + sim_hits))
sum ""; sum "**Integer simulation files** ($(tr -d '\r' < "$SIMLIST" | grep -vc '^#\|^[[:space:]]*$') listed): $sim_hits float/libm use(s)"

# ---- 8. (#2122) every known-failure line names its owner and an expiry, at most 7 days ahead ----
# The note starts "[<owner>, until <YYYY-MM-DD>]" (or "until never": a baseline by design); extra bracket
# tags after the date (e.g. ", baseline", #4793) are allowed. A line past its date is a
# warning (its owner fixes it or renews it, at most 7 days ahead); a missing or malformed tag, or a date further out, is an
# error. KNOWN_TODAY=<YYYY-MM-DD> overrides today (tests).
# (#2469) The null-GL shards' lines (#2123) are in the same file, tagged "(nogl only)".
for KF in tools/ci/known_failures.txt; do
if [ -f "$KF" ]; then
    today="${KNOWN_TODAY:-$(date -u +%F)}"
    latest=$(date -u -d "$today +7 days" +%F 2>/dev/null || echo 9999-12-31)
    kf_out=$(tr -d '\r' < "$KF" | awk -F'|' -v today="$today" -v latest="$latest" -v kf="$KF" '
        /^[[:space:]]*(#|$)/ { next }
        {
            note = $3; sub(/^[[:space:]]+/, "", note)
            if (NF < 3 || note !~ /^\[(L&G|Water|UI\/UX|Progression|Space|Art|Tools|Coordinator), until ([0-9][0-9][0-9][0-9]-[0-9][0-9]-[0-9][0-9]|never)(,[^]]*)?\]/) {
                printf "::error file=%s,line=%d::known failure line without \"[<owner>, until <YYYY-MM-DD>]\" at the start of its note (owners: L&G, Water, UI/UX, Progression, Space, Art, Tools, Coordinator; #2122)\n", kf, NR; bad++; next
            }
            d = note; sub(/^\[[^,]*, until /, "", d); sub(/,.*/, "", d); sub(/\].*/, "", d)
            o = note; sub(/^\[/, "", o); sub(/,.*/, "", o)
            if (d == "never") { never++; next }
            if (d > latest) { printf "::error file=%s,line=%d::known failure expiry %s is more than 7 days ahead (latest %s, #2122)\n", kf, NR, d, latest; bad++; next }
            if (d < today) { printf "::warning file=%s,line=%d::known failure expired %s (%s): fix it, drop it, or renew it (#2122)\n", kf, NR, d, o; expired++ }
            lines++
        }
        END { printf "known_lines: %d dated, %d never, %d expired, %d bad\n", lines, never, expired, bad; exit bad > 0 }')
    kf_rc=$?
    printf '%s\n' "$kf_out" | grep -E '^::'
    sum ""; sum "**Known failures (check 8, $(basename "$KF")):** $(printf '%s\n' "$kf_out" | grep '^known_lines:' | sed 's/^known_lines: //')"
    [ "$kf_rc" -ne 0 ] && errors=$((errors + 1))
fi
done

# ---- 9. (#2127) every scenario has an owner (tools/ci/scenario_owners.txt), so a flake is routed to a session ----
SO=tools/ci/scenario_owners.txt
if [ -f "$SO" ]; then
    so_out=$("$BASH" tools/ci/scenario_owners.sh "$BASE")
    so_rc=$?
    printf '%s\n' "$so_out" | grep -E '^::'
    sum ""; sum "**Scenario owners (check 9):** $(printf '%s\n' "$so_out" | grep '^owners:' | sed 's/^owners: //')"
    [ "$so_rc" -ne 0 ] && errors=$((errors + 1))
fi

# ---- 10. (#2328) every quarantined scenario names its owner and an expiry, at most 14 days ahead ----
# A quarantine line of tools/ci/nightly_scenarios.txt ("name  # [<owner>, until <date>] #N why") is malformed without a known
# owner, a date and an issue (an error); a date further than 14 days out is an error; past its date a warning. A note that
# starts "[" is taken as a quarantine, so a typo in the owner is caught here and not silently read as a timing comment.
# KNOWN_TODAY=<YYYY-MM-DD> overrides today (tests).
NS=tools/ci/nightly_scenarios.txt
if [ -f "$NS" ]; then
    today="${KNOWN_TODAY:-$(date -u +%F)}"
    latest=$(date -u -d "$today +14 days" +%F 2>/dev/null || echo 9999-12-31)
    q_out=$(tr -d '\r' < "$NS" | awk -v today="$today" -v latest="$latest" -v f="$NS" '
        /^[[:space:]]*(#|$)/ { next }
        {
            i = index($0, "#"); if (i == 0) next
            note = substr($0, i + 1); sub(/^[[:space:]]+/, "", note)
            if (note !~ /^\[/) next   # a timing comment
            if (note !~ /^\[(L&G|Water|UI\/UX|Progression|Space|Art|Tools|Coordinator), until [0-9][0-9][0-9][0-9]-[0-9][0-9]-[0-9][0-9]\] #[0-9]+ /) {
                printf "::error file=%s,line=%d::quarantine line without \"[<owner>, until <YYYY-MM-DD>] #<issue> <why>\" (owners: L&G, Water, UI/UX, Progression, Space, Art, Tools, Coordinator; #2328)\n", f, NR; bad++; next
            }
            d = note; sub(/^\[[^,]*, until /, "", d); sub(/\].*/, "", d)
            if (d > latest) { printf "::error file=%s,line=%d::quarantine expiry %s is more than 14 days ahead (latest %s, #2328)\n", f, NR, d, latest; bad++; next }
            if (d < today) { printf "::warning file=%s,line=%d::quarantine expired %s: fix the scenario, drop the line, or renew it (#2328)\n", f, NR, d; expired++ }
            n++
        }
        END { printf "quarantined: %d, %d expired, %d bad\n", n, expired, bad; exit bad > 0 }')
    q_rc=$?
    printf '%s\n' "$q_out" | grep -E '^::'
    sum ""; sum "**Quarantine (check 10):** $(printf '%s\n' "$q_out" | grep '^quarantined:' | sed 's/^quarantined: //')"
    [ "$q_rc" -ne 0 ] && errors=$((errors + 1))
fi

# ---- 11. (#2335) no unexplained wall-clock read in a scenario: deadlines and waits are sim time ----
wc_out=$("$BASH" tools/ci/wall_clock_check.sh "$BASE")
wc_rc=$?
printf '%s\n' "$wc_out" | grep -E '^::'
sum ""; sum "**Wall-clock reads in scenarios (check 11):** $(printf '%s\n' "$wc_out" | grep '^wall_clock:' | sed 's/^wall_clock: //')"
[ "$wc_rc" -ne 0 ] && errors=$((errors + 1))

# ---- 12. (#2453) art assets: LFS pointers within budget, a licence per model pack, no .blend sources ----
as_out=$("$BASH" tools/ci/asset_budgets.sh "$BASE")
as_rc=$?
printf '%s\n' "$as_out" | grep -E '^::'
sum ""; sum "**Art assets (check 12):** $(printf '%s\n' "$as_out" | grep '^assets:' | sed 's/^assets: //')"
[ "$as_rc" -ne 0 ] && errors=$((errors + 1))

# ---- 13. (#2468) the verdict script's own tests: a missing scenario log is judged by its part's results, never by the exit code alone ----
# STATIC_SKIP_SELFTESTS=1 (prereview.sh, when the diff leaves tools/ci alone, #2669): these two self-tests take ~4 minutes on a
# Windows PC (hundreds of process starts) and only change with the scripts they test; hosted CI always runs them.
if [ "${STATIC_SKIP_SELFTESTS:-0}" = 1 ]; then mf_out="ok (skipped)"; mf_rc=0; else
mf_out=$("$BASH" tools/ci/mark_failures.tests.sh 2>&1)
mf_rc=$?
fi
if [ "$mf_rc" -ne 0 ]; then
    printf '%s\n' "$mf_out" | grep '^FAIL' | sed 's/^/::error file=tools\/ci\/mark_failures.sh::mark_failures test /'
    errors=$((errors + 1))
fi
sum ""; sum "**mark_failures tests (check 13):** $(printf '%s\n' "$mf_out" | grep -c '^ok') ok, $(printf '%s\n' "$mf_out" | grep -c '^FAIL') failed"

# ---- 14. (#2457) the engine/game boundary: nothing in src/engine includes src/space, src/editor or src/fantasy; its own tests ----
eb_out=$("$BASH" tools/ci/engine_boundary.sh)
eb_rc=$?
printf '%s\n' "$eb_out" | grep '^::error'
if [ "${STATIC_SKIP_SELFTESTS:-0}" = 1 ]; then eb_t=""; eb_trc=0; else
eb_t=$("$BASH" tools/ci/test_engine_boundary.sh 2>&1); eb_trc=$?
fi
if [ "$eb_trc" -ne 0 ]; then
    printf '%s\n' "$eb_t" | grep '^FAIL' | sed 's/^/::error file=tools\/ci\/engine_boundary.sh::boundary test /'
    errors=$((errors + 1))
fi
sum ""; sum "**Engine/game boundary (check 14):** $(printf '%s\n' "$eb_out" | grep '^boundary:' | sed 's/^boundary: //')"
[ "$eb_rc" -ne 0 ] && errors=$((errors + 1))

# ---- 15. (#3335) shader text rules: hosted CI has no GL, so GLSL mistakes are found by text; its own tests ----
sl_out=$("$BASH" tools/ci/shader_lint.sh "$BASE")
sl_rc=$?
printf '%s\n' "$sl_out" | grep -E '^::'
if [ "${STATIC_SKIP_SELFTESTS:-0}" = 1 ]; then sl_t=""; sl_trc=0; else
sl_t=$("$BASH" tools/ci/shader_lint.tests.sh 2>&1); sl_trc=$?
fi
if [ "$sl_trc" -ne 0 ]; then
    printf '%s\n' "$sl_t" | grep '^FAIL' | sed 's/^/::error file=tools\/ci\/shader_lint.sh::shader lint test /'
    errors=$((errors + 1))
fi
sum ""; sum "**Shader text rules (check 15):** $(printf '%s\n' "$sl_out" | grep '^shader_lint:' | sed 's/^shader_lint: //')"
[ "$sl_rc" -ne 0 ] && errors=$((errors + 1))

# ---- 16. (#4058) the run-summary script's own tests (tools/ci/save_summary.tests.sh): errors fail the job ----
if [ "${STATIC_SKIP_SELFTESTS:-0}" = 1 ]; then ss_out="ok (skipped)"; ss_rc=0; else
ss_out=$("$BASH" tools/ci/save_summary.tests.sh 2>&1)
ss_rc=$?
fi
if [ "$ss_rc" -ne 0 ]; then
    printf '%s\n' "$ss_out" | grep '^FAIL' | sed 's/^/::error file=tools\/ci\/save_summary.sh::save_summary test /'
    errors=$((errors + 1))
fi
sum ""; sum "**save_summary tests (check 16):** $(printf '%s\n' "$ss_out" | grep -c '^ok') ok, $(printf '%s\n' "$ss_out" | grep -c '^FAIL') failed"

# ---- 17. (#4012) the slot.sh queue heartbeat's own tests (tools/slot.tests.sh): errors fail the job ----
# Not behind STATIC_SKIP_SELFTESTS: ~15 s, and tools/slot.sh lives outside tools/ci, where prereview's skip gate
# looks, so gating it would skip it exactly when slot.sh changes. Throwaway repo: no machine slot, no network.
st_out=$("$BASH" tools/slot.tests.sh 2>&1)
st_rc=$?
if [ "$st_rc" -ne 0 ]; then
    printf '%s\n' "$st_out" | grep '^FAIL' | sed 's/^/::error file=tools\/slot.sh::slot test /'
    errors=$((errors + 1))
fi
sum ""; sum "**slot tests (check 17):** $(printf '%s\n' "$st_out" | grep -c '^ok') ok, $(printf '%s\n' "$st_out" | grep -c '^FAIL') failed"

# ---- 18. (#3893, #4729) docs/kb card front matter of cards changed against BASE (diff-scoped: existing cards predate the rules) ----
if [ -n "$BASE" ]; then
    kb_fields="id title kind area topics sources paths confidence supersedes verified status"
    kb_scanned=0
    kb_yaml=0
    if command -v python3 >/dev/null 2>&1 && python3 -I -c 'import yaml' >/dev/null 2>&1; then
        kb_yaml=1
    else
        echo "::warning file=docs/kb::static check 18: YAML validation skipped: python3 or PyYAML is missing"
    fi
    while IFS= read -r kb_f; do
        case "$kb_f" in */README.md|*/INDEX.md) continue ;; esac
        [ -f "$kb_f" ] || continue # deleted against BASE
        [ "$(head -n1 "$kb_f")" = "---" ] || continue
        kb_scanned=$((kb_scanned + 1))
        kb_end=$(awk 'NR > 1 && $0 == "---" { print NR; exit }' "$kb_f")
        if [ -z "$kb_end" ]; then
            echo "::error file=$kb_f::static check 18: $kb_f: front matter has no closing ---"
            errors=$((errors + 1)); continue
        fi
        kb_fm=$(sed -n "2,$((kb_end - 1))p" "$kb_f")
        for kb_field in $kb_fields; do
            if ! printf '%s\n' "$kb_fm" | grep -q "^$kb_field:"; then
                echo "::error file=$kb_f::static check 18: $kb_f: front matter is missing '$kb_field:'"
                errors=$((errors + 1))
            fi
        done
        if [ "$kb_yaml" = 1 ]; then
            if ! printf '%s\n' "$kb_fm" | python3 -I -c 'import sys, yaml; yaml.safe_load(sys.stdin.read())' >/dev/null 2>&1; then
                echo "::error file=$kb_f::static check 18: $kb_f: front matter is not valid YAML"
                errors=$((errors + 1))
            fi
        fi
    done < <(git diff --name-only "$BASE" -- docs/kb | grep '\.md$')
    sum ""; sum "**kb card front matter (check 18):** $kb_scanned card(s)"
fi

# ---- 18's own tests (#4729) tools/ci/test_kb_frontmatter.sh: every FAIL is an error. ----
# STATIC_SKIP_SELFTESTS gates it like checks 13-16: the test runs this script itself (its inner runs set
# STATIC_SKIP_SELFTESTS=1), so with the gate on this step must be skipped or the run recurses.
if [ "${STATIC_SKIP_SELFTESTS:-0}" = 1 ]; then kbt_out="ok (skipped)"; kbt_rc=0; else
kbt_out=$("$BASH" tools/ci/test_kb_frontmatter.sh 2>&1); kbt_rc=$?
fi
if [ "$kbt_rc" -ne 0 ]; then
    printf '%s\n' "$kbt_out" | grep '^FAIL' | sed 's/^/::error file=tools\/ci\/test_kb_frontmatter.sh::kb front matter test /'
    errors=$((errors + 1))
fi
sum ""; sum "**kb front matter tests (check 18):** $(printf '%s\n' "$kbt_out" | grep -c '^ok') ok, $(printf '%s\n' "$kbt_out" | grep -c '^FAIL') failed"

# 19. the workflow's numbers agree with docs/rules/limits.json (#4510)
if [ -f docs/rules/limits.json ]; then
    rn_out=$("$BASH" tools/ci/check_rule_numbers.sh . 2>&1); rn_rc=$?
    printf '%s\n' "$rn_out" | grep -E '^::(error|warning)' || true
    [ "$rn_rc" -ne 0 ] && errors=$((errors + 1))
    sum ""; sum "**Rule numbers (check 19):** $(printf '%s\n' "$rn_out" | tail -1)"
fi

# ---- 20. (#3213) weights-pack self-tests (bundle, fetch): errors fail the job ----
if [ "${STATIC_SKIP_SELFTESTS:-0}" = 1 ]; then wp_out="ok (skipped)"; wp_rc=0; else
wp_out=$("$BASH" tools/ci/test_bundle_llm_pack.sh 2>&1); wp_rc=$?
fi
if [ "$wp_rc" -ne 0 ]; then
    printf '%s\n' "$wp_out" | grep '^FAIL' | sed 's/^/::error file=tools\/ci\/test_bundle_llm_pack.sh::bundle test /'
    errors=$((errors + 1))
fi
if [ "${STATIC_SKIP_SELFTESTS:-0}" = 1 ]; then fw_out="ok (skipped)"; fw_rc=0; else
fw_out=$("$BASH" tools/ci/test_fetch_weights.sh 2>&1); fw_rc=$?
fi
if [ "$fw_rc" -ne 0 ]; then
    printf '%s\n' "$fw_out" | grep '^FAIL' | sed 's/^/::error file=tools\/ci\/test_fetch_weights.sh::fetch test /'
    errors=$((errors + 1))
fi
if [ "${STATIC_SKIP_SELFTESTS:-0}" = 1 ]; then fo_out="ok (skipped)"; fo_rc=0; else
fo_out=$("$BASH" tools/ci/test_fetch_opus.sh 2>&1); fo_rc=$?
fi
if [ "$fo_rc" -ne 0 ]; then
    printf '%s\n' "$fo_out" | grep '^FAIL' | sed 's/^/::error file=tools\/ci\/test_fetch_opus.sh::opus fetch test /'
    errors=$((errors + 1))
fi
if [ "${STATIC_SKIP_SELFTESTS:-0}" = 1 ]; then bp_out="ok (skipped)"; bp_rc=0; else bp_out=$("$BASH" tools/ci/test_build_pack.sh 2>&1); bp_rc=$?; fi
if [ "$bp_rc" -ne 0 ]; then
    printf '%s\n' "$bp_out" | grep '^FAIL' | sed 's/^/::error file=tools\/ci\/test_build_pack.sh::build-pack test /'
    errors=$((errors + 1))
fi
sum ""; sum "**weights-pack self-tests (check 20):** bundle $(printf '%s\n' "$wp_out" | grep -c '^ok') ok, fetch $(printf '%s\n' "$fw_out" | grep -c '^ok') ok, opus $(printf '%s\n' "$fo_out" | grep -c '^ok') ok, build-pack $(printf '%s\n' "$bp_out" | grep -c '^ok') ok, $(printf '%s\n' "$wp_out" "$fw_out" "$fo_out" "$bp_out" | grep -c '^FAIL') failed"

# ---- 21. (#5092) known gtest failures: "Suite.Test | #<issue> | [<owner>, until <date>] <why>", a parseable date ----
# A past date is a warning (fix the test, drop the line or renew it), a malformed line an error. KNOWN_TODAY=<YYYY-MM-DD> overrides today.
KG=tools/ci/known_gtest_failures.txt
if [ -f "$KG" ]; then
    today="${KNOWN_TODAY:-$(date -u +%F)}"
    kg_out=$(tr -d '\r' < "$KG" | awk -F'|' -v today="$today" -v f="$KG" '
        /^[[:space:]]*(#|$)/ { next }
        {
            t = $1; gsub(/^[[:space:]]+|[[:space:]]+$/, "", t)
            if (NF < 3 || t !~ /^[A-Za-z0-9_\/]+\.[A-Za-z0-9_\/]+$/ || $2 !~ /^[[:space:]]*#[0-9]+[[:space:]]*$/ || $3 !~ /^[[:space:]]*\[[^],]*, until [0-9][0-9][0-9][0-9]-[0-9][0-9]-[0-9][0-9]\]/) {
                printf "::error file=%s,line=%d::known gtest failure line without \"Suite.Test | #<issue> | [<owner>, until <YYYY-MM-DD>] <why>\" (#5092)\n", f, NR; bad++; next
            }
            d = $3; sub(/^.*until /, "", d); sub(/\].*/, "", d)
            if (d < today) { printf "::warning file=%s,line=%d::known gtest failure expired %s: fix the test, drop the line, or renew it (#5092)\n", f, NR, d; expired++ }
            n++
        }
        END { printf "known gtest failures: %d, %d expired, %d bad\n", n, expired, bad; exit bad > 0 }')
    kg_rc=$?
    printf '%s\n' "$kg_out" | grep -E '^::'
    sum ""; sum "**Known gtest failures (check 21):** $(printf '%s\n' "$kg_out" | grep '^known gtest failures:' | sed 's/^known gtest failures: //')"
    [ "$kg_rc" -ne 0 ] && errors=$((errors + 1))
fi
if [ "${STATIC_SKIP_SELFTESTS:-0}" = 1 ]; then gf_out="ok (skipped)"; gf_rc=0; else
gf_out=$("$BASH" tools/ci/gtest_filter.tests.sh 2>&1); gf_rc=$?
fi
if [ "$gf_rc" -ne 0 ]; then
    printf '%s\n' "$gf_out" | grep '^FAIL' | sed 's/^/::error file=tools\/ci\/gtest_filter.sh::gtest filter test /'
    errors=$((errors + 1))
fi

# ---- 22. (#5619) the generated network protocol's own tests ----
if [ "${STATIC_SKIP_SELFTESTS:-0}" = 1 ]; then np_out="ok (skipped)"; np_rc=0; else
np_out=$("$BASH" tools/ci/net_protocol.tests.sh 2>&1); np_rc=$?
fi
if [ "$np_rc" -ne 0 ]; then
    printf '%s\n' "$np_out" | grep '^FAIL' | sed 's/^/::error file=tools\/ci\/net_protocol.sh::net protocol test /'
    errors=$((errors + 1))
fi
sum ""; sum "**net protocol tests (check 22):** $(printf '%s\n' "$np_out" | grep -c '^ok') ok, $(printf '%s\n' "$np_out" | grep -c '^FAIL') failed"

# ---- 23. (#5649) the PR Linux job builds as ccache-warm.yml does, or the warmed ccache stops matching ----
if [ -f tools/ci/ccache_drift_check.sh ]; then # absent in the throwaway repos of other checks' tests
    cd_out=$("$BASH" tools/ci/ccache_drift_check.sh 2>&1); cd_rc=$?
    printf '%s\n' "$cd_out" | grep -E '^(::|    )'
    [ "$cd_rc" -ne 0 ] && errors=$((errors + 1))
    sum ""; sum "**ccache build commands (check 23):** $(printf '%s\n' "$cd_out" | grep '^ccache_drift:' | sed 's/^ccache_drift: //')"
fi

# ---- 24. (#3589) the sanitizer split's own tests ----
if [ "${STATIC_SKIP_SELFTESTS:-0}" = 1 ]; then sr_out="ok (skipped)"; sr_rc=0; sw_out="ok (skipped)"; sw_rc=0; pg_out="ok (skipped)"; pg_rc=0; ss_out="ok (skipped)"; ss_rc=0; else
sr_out=$("$BASH" tools/ci/sanitizer_run.tests.sh 2>&1); sr_rc=$?
sw_out=$("$BASH" tools/ci/sanitizer_workflow.tests.sh 2>&1); sw_rc=$?
pg_out=$("$BASH" tools/ci/package_gate.tests.sh 2>&1); pg_rc=$?
ss_out=$("$BASH" tools/ci/sanitizer_split.tests.sh 2>&1); ss_rc=$?
fi
if [ "$sr_rc" -ne 0 ]; then
    printf '%s\n' "$sr_out" | grep '^FAIL' | sed 's/^/::error file=tools\/ci\/sanitizer_run.sh::sanitizer run test /'
    errors=$((errors + 1))
fi
if [ "$sw_rc" -ne 0 ]; then
    printf '%s\n' "$sw_out" | grep '^FAIL' | sed 's/^/::error file=.github\/workflows\/selfhosted.yml::sanitizer workflow test /'
    errors=$((errors + 1))
fi
if [ "$pg_rc" -ne 0 ]; then
    printf '%s\n' "$pg_out" | grep '^FAIL' | sed 's/^/::error file=.github\/workflows\/selfhosted.yml::package gate test /'
    errors=$((errors + 1))
fi
if [ "$ss_rc" -ne 0 ]; then
    printf '%s\n' "$ss_out" | grep '^FAIL' | sed 's/^/::error file=tools\/ci\/sanitizer_split.sh::sanitizer split test /'
    errors=$((errors + 1))
fi
sum ""; sum "**sanitizer tests (check 24):** run: $(printf '%s\n' "$sr_out" | grep -c '^ok') ok, $(printf '%s\n' "$sr_out" | grep -c '^FAIL') failed; workflow: $(printf '%s\n' "$sw_out" | grep -c '^FAIL') failed; split: $(printf '%s\n' "$ss_out" | grep -c '^ok') ok, $(printf '%s\n' "$ss_out" | grep -c '^FAIL') failed"

# ---- 25. (#4793) known failures point at open issues ----
# A closed issue is an error only when this diff touches known_failures.txt; without a base it is a warning.
ko_touched=0
if [ -n "$BASE" ] && git diff --name-only "$BASE" -- tools/ci/known_failures.txt 2>/dev/null | grep -q .; then ko_touched=1; fi
ko_out=$("$BASH" tools/ci/known_open_issues.sh tools/ci/known_failures.txt "$ko_touched" 2>&1); ko_rc=$?
printf '%s\n' "$ko_out" | grep -E '^::' || true
sum ""; sum "**Known failure issues (check 25):** $(printf '%s\n' "$ko_out" | grep '^known_open_issues:' | sed 's/^known_open_issues: //')"
[ "$ko_rc" -ne 0 ] && errors=$((errors + 1))
if [ "${STATIC_SKIP_SELFTESTS:-0}" = 1 ]; then ko_t_out="ok (skipped)"; ko_t_rc=0; else
ko_t_out=$("$BASH" tools/ci/known_open_issues.tests.sh 2>&1); ko_t_rc=$?
fi
if [ "$ko_t_rc" -ne 0 ]; then
    printf '%s\n' "$ko_t_out" | grep '^FAIL' | sed 's/^/::error file=tools\/ci\/known_open_issues.sh::known open issues test /'
    errors=$((errors + 1))
fi

# ---- 26. (#5377) the selfhosted package slice's own tests ----
if [ "${STATIC_SKIP_SELFTESTS:-0}" = 1 ]; then sh_out="ok (skipped)"; sh_rc=0; else
sh_out=$(python3 tools/ci/selfhosted_package.tests.py 2>&1); sh_rc=$?
fi
if [ "$sh_rc" -ne 0 ]; then
    printf '%s\n' "$sh_out" | grep '^FAIL' | sed 's/^/::error file=.github\/workflows\/selfhosted.yml::selfhosted package test /'
    printf '%s\n' "$sh_out" | grep -q '^FAIL' || printf '%s\n' "$sh_out" | tail -n 5
    errors=$((errors + 1))
fi
sum ""; sum "**selfhosted package tests (check 26):** $(printf '%s\n' "$sh_out" | grep -c '^FAIL') failed"

if [ -z "$BASE" ]; then sum ""; sum "_No base commit: only the NetMsg id check ran._"; fi
if [ "$errors" -gt 0 ]; then
    echo "static_checks: $errors error(s)"
    exit 1
fi
echo "static_checks: ok"
