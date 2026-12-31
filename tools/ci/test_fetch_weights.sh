#!/usr/bin/env bash
set -u

SCRIPT="$(cd "$(dirname "$0")" && pwd)/../llm/fetch_weights.sh"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

fails=0
cases=0

sha() {
  if command -v sha256sum >/dev/null 2>&1; then
    sha256sum "$1" | awk '{print $1}'
  else
    shasum -a 256 "$1" | awk '{print $1}'
  fi
}

# Setup fixture
mkdir -p "$tmp/fix/w/sub"
printf 'alpha' > "$tmp/fix/w/a.bin"
printf 'beta' > "$tmp/fix/w/sub/b.bin"
printf 'gamma' > "$tmp/fix/w/ad.rba"
printf 'delta' > "$tmp/fix/w/x.rbm"
printf 'schema-bytes' > "$tmp/fix/w/schema.txt"

sha_a="$(sha "$tmp/fix/w/a.bin")"
sha_b="$(sha "$tmp/fix/w/sub/b.bin")"
sha_ad="$(sha "$tmp/fix/w/ad.rba")"
sha_x="$(sha "$tmp/fix/w/x.rbm")"
sha_schema="$(sha "$tmp/fix/w/schema.txt")"

cat > "$tmp/manifest.txt" <<EOF
# c

schema w/schema.txt $sha_schema
adapter w/ad.rba $sha_ad
file w/a.bin $sha_a
file w/sub/b.bin $sha_b
EOF

# Build URL
p="$tmp/fix"
command -v cygpath >/dev/null 2>&1 && p="$(cygpath -m "$p")"
case "$p" in
  [A-Za-z]:*) url="file:///$p" ;;
  *) url="file://$p" ;;
esac

# Case 1: fetch-good
cases=$((cases + 1))
rm -rf "$tmp/target1"
mkdir -p "$tmp/target1"
if bash "$SCRIPT" --base-url "$url" "$tmp/manifest.txt" "$tmp/target1" > /dev/null 2>&1; then
  if [ "$(cat "$tmp/target1/w/a.bin")" = "alpha" ] && [ "$(cat "$tmp/target1/w/sub/b.bin")" = "beta" ] && [ "$(cat "$tmp/target1/w/ad.rba")" = "gamma" ]; then
    echo "ok   fetch-good"
  else
    echo "FAIL fetch-good (content mismatch)"
    fails=$((fails + 1))
  fi
else
  echo "FAIL fetch-good (exit code)"
  fails=$((fails + 1))
fi

# Case 2: refetch-idempotent (rerun on same target, corrupt source, should skip)
cases=$((cases + 1))
printf 'CORRUPT' > "$tmp/fix/w/a.bin"
if bash "$SCRIPT" --base-url "$url" "$tmp/manifest.txt" "$tmp/target1" > /dev/null 2>&1; then
  if [ "$(cat "$tmp/target1/w/a.bin")" = "alpha" ]; then
    echo "ok   refetch-idempotent"
  else
    echo "FAIL refetch-idempotent (content mismatch)"
    fails=$((fails + 1))
  fi
else
  echo "FAIL refetch-idempotent (exit code)"
  fails=$((fails + 1))
fi

# Case 3: check-present
cases=$((cases + 1))
rm -rf "$tmp/target3"
mkdir -p "$tmp/target3/w/sub"
# Restore original alpha and copy both files
printf 'alpha' > "$tmp/fix/w/a.bin"
cp "$tmp/fix/w/a.bin" "$tmp/target3/w/a.bin"
cp "$tmp/fix/w/sub/b.bin" "$tmp/target3/w/sub/b.bin"
cp "$tmp/fix/w/ad.rba" "$tmp/target3/w/ad.rba"
if bash "$SCRIPT" --check --base-url "$url" "$tmp/manifest.txt" "$tmp/target3" > /dev/null 2>&1; then
  echo "ok   check-present"
else
  echo "FAIL check-present (exit code)"
  fails=$((fails + 1))
fi

# Case 4: check-missing
cases=$((cases + 1))
rm -f "$tmp/target3/w/sub/b.bin"
if bash "$SCRIPT" --check --base-url "$url" "$tmp/manifest.txt" "$tmp/target3" > /dev/null 2>&1; then
  echo "FAIL check-missing (should have failed)"
  fails=$((fails + 1))
else
  echo "ok   check-missing"
fi

# Case 5: tampered (bad hash in manifest, fresh target)
cases=$((cases + 1))
zeros="$(printf '0%.0s' {1..64})"
cat > "$tmp/manifest-bad.txt" <<EOF
file w/a.bin $zeros
file w/sub/b.bin $sha_b
EOF
rm -rf "$tmp/target5"
if bash "$SCRIPT" --base-url "$url" "$tmp/manifest-bad.txt" "$tmp/target5" > /dev/null 2>&1; then
  echo "FAIL tampered (should have failed)"
  fails=$((fails + 1))
else
  parts="$(find "$tmp/target5" -name '*.part' 2>/dev/null)"
  if [ -z "$parts" ]; then
    echo "ok   tampered"
  else
    echo "FAIL tampered (leftover .part files)"
    fails=$((fails + 1))
  fi
fi

# Case 6: env-override
cases=$((cases + 1))
rm -rf "$tmp/target6"
if RAYLIBGAME_WEIGHTS_URL="$url" bash "$SCRIPT" "$tmp/manifest.txt" "$tmp/target6" > /dev/null 2>&1; then
  echo "ok   env-override"
else
  echo "FAIL env-override (exit code)"
  fails=$((fails + 1))
fi

# Case 7: no-url (should fail)
cases=$((cases + 1))
rm -rf "$tmp/target7"
if env -u RAYLIBGAME_WEIGHTS_URL bash "$SCRIPT" "$tmp/manifest.txt" "$tmp/target7" > /dev/null 2>&1; then
  echo "FAIL no-url (should have failed)"
  fails=$((fails + 1))
else
  echo "ok   no-url"
fi

# Case 8: crlf (manifest with \r\n line endings)
cases=$((cases + 1))
rm -rf "$tmp/target8"
mkdir -p "$tmp/target8"
printf '# c\r\n\r\nschema w/schema.txt %s\r\nadapter w/ad.rba %s\r\nfile w/a.bin %s\r\nfile w/sub/b.bin %s\r\n' "$sha_schema" "$sha_ad" "$sha_a" "$sha_b" > "$tmp/manifest-crlf.txt"
if bash "$SCRIPT" --base-url "$url" "$tmp/manifest-crlf.txt" "$tmp/target8" > /dev/null 2>&1; then
  if [ "$(cat "$tmp/target8/w/a.bin")" = "alpha" ] && [ "$(cat "$tmp/target8/w/sub/b.bin")" = "beta" ] && [ "$(cat "$tmp/target8/w/ad.rba")" = "gamma" ]; then
    echo "ok   crlf"
  else
    echo "FAIL crlf (content mismatch)"
    fails=$((fails + 1))
  fi
else
  echo "FAIL crlf (exit code)"
  fails=$((fails + 1))
fi

# Case 9: adapter-missing (adapter file absent, --check must fail)
cases=$((cases + 1))
rm -rf "$tmp/target9"
mkdir -p "$tmp/target9/w/sub"
cp "$tmp/fix/w/a.bin" "$tmp/target9/w/a.bin"
cp "$tmp/fix/w/sub/b.bin" "$tmp/target9/w/sub/b.bin"
if bash "$SCRIPT" --check --base-url "$url" "$tmp/manifest.txt" "$tmp/target9" > /dev/null 2>&1; then
  echo "FAIL adapter-missing (should have failed)"
  fails=$((fails + 1))
else
  echo "ok   adapter-missing"
fi

# Case 10: base-kind
cases=$((cases + 1))
cat > "$tmp/manifest-base.txt" <<EOF
# base case
schema w/schema.txt $sha_schema
base w/x.rbm $sha_x
EOF
rm -rf "$tmp/target10"
if bash "$SCRIPT" --base-url "$url" "$tmp/manifest-base.txt" "$tmp/target10" > /dev/null 2>&1; then
  if [ "$(cat "$tmp/target10/w/x.rbm")" = "delta" ]; then
    if bash "$SCRIPT" --check --base-url "$url" "$tmp/manifest-base.txt" "$tmp/target10" > /dev/null 2>&1; then
      echo "ok   base-kind"
    else
      echo "FAIL base-kind (check rerun failed)"
      fails=$((fails + 1))
    fi
  else
    echo "FAIL base-kind (content mismatch)"
    fails=$((fails + 1))
  fi
else
  echo "FAIL base-kind (fetch exit code)"
  fails=$((fails + 1))
fi

rm -rf "$tmp/target10b"
mkdir -p "$tmp/target10b/w"
printf 'TAMPERED' > "$tmp/target10b/w/x.rbm"
if bash "$SCRIPT" --check --base-url "$url" "$tmp/manifest-base.txt" "$tmp/target10b" > /dev/null 2>&1; then
  echo "FAIL base-kind (tampered check passed)"
  fails=$((fails + 1))
fi

# Case 11: schema-line (valid schema line skipped, not downloaded; malformed schema line rejected)
cases=$((cases + 1))
cat > "$tmp/manifest-schema.txt" <<EOF
schema w/schema.txt $sha_schema
file w/a.bin $sha_a
EOF
rm -rf "$tmp/target11"
if bash "$SCRIPT" --base-url "$url" "$tmp/manifest-schema.txt" "$tmp/target11" > /dev/null 2>&1 && [ "$(cat "$tmp/target11/w/a.bin")" = "alpha" ] && [ ! -e "$tmp/target11/w/schema.txt" ]; then
  printf 'schema 1\n' > "$tmp/manifest-schema-bad.txt"
  if bash "$SCRIPT" --base-url "$url" "$tmp/manifest-schema-bad.txt" "$tmp/target11" > /dev/null 2>&1; then
    echo "FAIL schema-line (malformed schema accepted)"
    fails=$((fails + 1))
  else
    echo "ok   schema-line"
  fi
else
  echo "FAIL schema-line (fetch or schema file present)"
  fails=$((fails + 1))
fi

echo "test_fetch_weights: $cases cases, $fails failures"
exit $fails
