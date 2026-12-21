#!/usr/bin/env bash
set -u
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
MANIFEST_SH="$SCRIPT_DIR/../manifest.sh"
FIXTURE_DIR="$SCRIPT_DIR/../fixture"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
fails=0; cases=0
digest_file() {
  if command -v sha256sum >/dev/null 2>&1; then sha256sum "$1" | awk '{print $1}'
  else shasum -a 256 "$1" | awk '{print $1}'; fi
}
g1_hex=$(digest_file "$FIXTURE_DIR/prompt-g1.txt")
t1_hex=$(digest_file "$FIXTURE_DIR/prompt-t1.txt")
# Case 1: digest oracle
cases=$((cases + 1))
echo "digest prompt-g1.txt $g1_hex"
echo "digest prompt-t1.txt $t1_hex"
# Case 2: ok-shipped
cases=$((cases + 1))
if bash "$MANIFEST_SH" "$FIXTURE_DIR/manifest.jsonl" > "$tmp/out1" 2>&1; then
  if [ "$(cat "$tmp/out1")" = "OK 2 probes" ]; then echo "ok   ok-shipped"
  else echo "FAIL ok-shipped (wrong output)"; fails=$((fails + 1)); fi
else echo "FAIL ok-shipped (exit code)"; fails=$((fails + 1)); fi
# Case 3: ok-temp
cases=$((cases + 1))
cp "$FIXTURE_DIR/prompt-g1.txt" "$tmp/"
cp "$FIXTURE_DIR/prompt-t1.txt" "$tmp/"
cat > "$tmp/manifest2.jsonl" <<EOF
{"id":"g1","class":"G","prompt_file":"prompt-g1.txt","sha256":"$g1_hex"}
{"id":"t1","class":"T","prompt_file":"prompt-t1.txt","sha256":"$t1_hex"}
EOF
if bash "$MANIFEST_SH" "$tmp/manifest2.jsonl" > "$tmp/out2" 2>&1; then
  if [ "$(cat "$tmp/out2")" = "OK 2 probes" ]; then echo "ok   ok-temp"
  else echo "FAIL ok-temp (wrong output)"; fails=$((fails + 1)); fi
else echo "FAIL ok-temp (exit code)"; fails=$((fails + 1)); fi
# Case 4: ok-tampered
cases=$((cases + 1))
cat > "$tmp/manifest3.jsonl" <<EOF
{"id":"g1","class":"G","prompt_file":"prompt-g1.txt","sha256":"ffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff"}
{"id":"t1","class":"T","prompt_file":"prompt-t1.txt","sha256":"$t1_hex"}
EOF
if bash "$MANIFEST_SH" "$tmp/manifest3.jsonl" > "$tmp/out3" 2>&1; then
  echo "FAIL ok-tampered (should have failed)"; fails=$((fails + 1))
else
  if [[ "$(head -1 "$tmp/out3")" == FAIL\ g1:* ]]; then echo "ok   ok-tampered"
  else echo "FAIL ok-tampered (wrong output)"; fails=$((fails + 1)); fi
fi
# Case 5: ok-bad-json
cases=$((cases + 1))
cat > "$tmp/manifest4.jsonl" <<EOF
{oops
{"id":"t1","class":"T","prompt_file":"prompt-t1.txt","sha256":"$t1_hex"}
EOF
if bash "$MANIFEST_SH" "$tmp/manifest4.jsonl" > "$tmp/out4" 2>&1; then
  echo "FAIL ok-bad-json (should have failed)"; fails=$((fails + 1))
else
  if [ "$(cat "$tmp/out4")" = "FAIL line 1: invalid JSON or bad field" ]; then echo "ok   ok-bad-json"
  else echo "FAIL ok-bad-json (wrong output)"; fails=$((fails + 1)); fi
fi
# Case 6: ok-missing-prompt
cases=$((cases + 1))
cat > "$tmp/manifest5.jsonl" <<EOF
{"id":"g1","class":"G","prompt_file":"prompt-x.txt","sha256":"$g1_hex"}
EOF
if bash "$MANIFEST_SH" "$tmp/manifest5.jsonl" > "$tmp/out5" 2>&1; then
  echo "FAIL ok-missing-prompt (should have failed)"; fails=$((fails + 1))
else
  if [[ "$(head -1 "$tmp/out5")" == FAIL\ g1:* ]]; then echo "ok   ok-missing-prompt"
  else echo "FAIL ok-missing-prompt (wrong output)"; fails=$((fails + 1)); fi
fi
echo "digest prompt-g1.txt $g1_hex"
echo "digest prompt-t1.txt $t1_hex"
echo "test-manifest: $cases cases, $fails failures"
exit $fails
