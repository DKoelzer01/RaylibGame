#!/usr/bin/env bash
# (#4729) check 18: docs/kb front matter must parse as YAML. The block is neither awk-extracted nor sourced
# (that gave a stray errors=1): each case copies the real static_checks.sh into a throwaway repo and runs it.
set -u
root=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd) # repo root: this test runs as tools/ci/test_kb_frontmatter.sh
fails=0
ok()   { echo "ok   $1"; }
bad()  { echo "FAIL $1: $2"; fails=$((fails + 1)); }

# case_repo NAME: a fresh throwaway repo dir for one case ($repo, $tmp); removed when this script exits.
case_repo() {
    tmp=$(mktemp -d)
    trap 'rm -rf "$tmp"' EXIT
    repo=$tmp/repo
    mkdir -p "$repo/tools/ci" "$repo/docs/kb"
    cp "$root/tools/ci/static_checks.sh" "$repo/tools/ci/"
}

card=$(cat <<'EOF'
---
id: test.card
title: "Valid: Quoted Title"
kind: recipe
area: tools-and-ci
topics: [test]
sources: [repo]
paths: [docs/kb/test/card.md]
confidence: code-verified
supersedes: []
verified: 0000000 test
status: active
---
Body.
EOF
)
card_unquoted=${card/'title: "Valid: Quoted Title"'/title: X: Y}

# 1. valid card: check 18 must not error
case_repo valid
printf '%s\n' "$card" > "$repo/docs/kb/card.md"
git -C "$repo" init -q
git -C "$repo" config user.email ci@example.invalid
git -C "$repo" config user.name "check 18 test"
git -C "$repo" commit -qm base --allow-empty
git -C "$repo" add -A
git -C "$repo" commit -qm card
# BASH is set: static_checks.sh reads "$BASH" under set -u. Only "static check 18" lines are judged.
out=$(cd "$repo" && env BASH=bash STATIC_SKIP_SELFTESTS=1 GITHUB_STEP_SUMMARY=/dev/null \
    bash tools/ci/static_checks.sh HEAD~1 2>&1 | grep 'static check 18' || true)
if grep -qE '^::error .*static check 18' <<<"$out"; then
    bad "valid card is not an error" "$(grep -E '^::error .*static check 18' <<<"$out" | head -1)"
else
    ok "valid card is not an error"
fi

# 2. title: X: Y unquoted: not valid YAML, so check 18 must error
case_repo unquoted
printf '%s\n' "$card_unquoted" > "$repo/docs/kb/card.md"
git -C "$repo" init -q
git -C "$repo" config user.email ci@example.invalid
git -C "$repo" config user.name "check 18 test"
git -C "$repo" commit -qm base --allow-empty
git -C "$repo" add -A
git -C "$repo" commit -qm card
out=$(cd "$repo" && env BASH=bash STATIC_SKIP_SELFTESTS=1 GITHUB_STEP_SUMMARY=/dev/null \
    bash tools/ci/static_checks.sh HEAD~1 2>&1 | grep 'static check 18' || true)
if grep -qE '^::error .*static check 18.*not valid YAML' <<<"$out"; then
    ok "unquoted title is not valid YAML"
else
    bad "unquoted title is not valid YAML" "no 'not valid YAML' ::error; check-18 lines: ${out:-<none>}"
fi

# 3. python3 present but PyYAML missing ($noyaml/python3 fails): one ::warning, no ::error
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
noyaml=$tmp/noyaml
mkdir -p "$noyaml"
printf '#!/bin/sh\nexit 1\n' > "$noyaml/python3"
chmod +x "$noyaml/python3"
case_repo noyaml
printf '%s\n' "$card" > "$repo/docs/kb/card.md"
git -C "$repo" init -q
git -C "$repo" config user.email ci@example.invalid
git -C "$repo" config user.name "check 18 test"
git -C "$repo" commit -qm base --allow-empty
git -C "$repo" add -A
git -C "$repo" commit -qm card
out=$(cd "$repo" && env PATH="$noyaml:$PATH" BASH=bash STATIC_SKIP_SELFTESTS=1 GITHUB_STEP_SUMMARY=/dev/null \
    bash tools/ci/static_checks.sh HEAD~1 2>&1 | grep 'static check 18' || true)
nerr=$(grep -cE '^::error .*static check 18' <<<"$out")
nwarn=$(grep -cE '^::warning .*static check 18' <<<"$out")
if [ "$nerr" != 0 ]; then
    bad "missing PyYAML warns and does not error" "$nerr ::error line(s): $(grep -E '^::error .*static check 18' <<<"$out" | head -1)"
elif [ "$nwarn" != 1 ]; then
    bad "missing PyYAML warns and does not error" "expected 1 ::warning, got $nwarn; check-18 lines: ${out:-<none>}"
else
    ok "missing PyYAML warns and does not error"
fi

[ "$fails" = 0 ] || exit 1
exit 0
