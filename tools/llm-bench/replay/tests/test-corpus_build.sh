#!/usr/bin/env bash
# Fixture tests for corpus_build.sh: exercises selection, validation, and edge cases.
set -u

SCRIPT="$(cd "$(dirname "$0")/.." && pwd)/corpus_build.sh"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT

cases=0
fails=0

# --- fixtures ---
mkdir -p "$tmp/specs"
printf 'Alpha planet description\n' > "$tmp/specs/alpha.md"
printf 'Beta planet description\n' > "$tmp/specs/beta.md"
printf 'Gamma planet description\n' > "$tmp/specs/gamma.md"

# Case 1: select — list gamma then alpha, rc=0, corpus holds exactly those two.
cases=$((cases + 1))
printf 'gamma\nalpha\n' > "$tmp/list1.txt"
rm -rf "$tmp/corpus1"
bash "$SCRIPT" "$tmp/specs" "$tmp/list1.txt" "$tmp/corpus1" >"$tmp/out" 2>"$tmp/err"; rc=$?
out="$(cat "$tmp/out")"
err="$(cat "$tmp/err")"
ok=1
if [ "$rc" != 0 ]; then ok=0; fi
# corpus_build.sh internally calls manifest.sh which also prints to stdout;
# check the last line for the script's own verdict.
last_line="$(printf '%s' "$out" | tail -1)"
if [ "$last_line" != "OK 2 specs" ]; then ok=0; fi
if [ ! -f "$tmp/corpus1/alpha.md" ]; then ok=0; fi
if [ ! -f "$tmp/corpus1/gamma.md" ]; then ok=0; fi
if [ -f "$tmp/corpus1/beta.md" ]; then ok=0; fi
if [ "$ok" = 1 ]; then
  # manifest.sh verify prints "OK 2 probes"
  manifest="$(cd "$(dirname "$0")/.." && pwd)/manifest.sh"
  mout="$(bash "$manifest" "$tmp/corpus1/MANIFEST" 2>&1)"; mrc=$?
  if [ "$mrc" != 0 ] || [ "$mout" != "OK 2 probes" ]; then ok=0; fi
  # First MANIFEST line contains "id":"alpha"
  first_line="$(head -1 "$tmp/corpus1/MANIFEST")"
  case "$first_line" in *'"id":"alpha"'*) ;; *) ok=0 ;; esac
fi
if [ "$ok" = 1 ]; then
  printf 'ok select\n'
else
  printf 'FAIL select: rc=%s out="%s" err="%s"\n' "$rc" "$out" "$err"
  fails=$((fails + 1))
fi

# Case 2: missing — list beta then delta (delta not in specs). rc=3, err contains "FAIL missing: delta".
cases=$((cases + 1))
printf 'beta\ndelta\n' > "$tmp/list2.txt"
rm -rf "$tmp/corpus2"
bash "$SCRIPT" "$tmp/specs" "$tmp/list2.txt" "$tmp/corpus2" >"$tmp/out" 2>"$tmp/err"; rc=$?
err="$(cat "$tmp/err")"
ok=1
if [ "$rc" != 3 ]; then ok=0; fi
case "$err" in *"FAIL missing: delta"*) ;; *) ok=0 ;; esac
if [ "$ok" = 1 ]; then
  printf 'ok missing\n'
else
  printf 'FAIL missing: rc=%s err="%s"\n' "$rc" "$err"
  fails=$((fails + 1))
fi

# Case 3: exists — rerun the select list on the same corpus dir. rc=2, err contains "corpus exists".
cases=$((cases + 1))
bash "$SCRIPT" "$tmp/specs" "$tmp/list1.txt" "$tmp/corpus1" >"$tmp/out" 2>"$tmp/err"; rc=$?
err="$(cat "$tmp/err")"
ok=1
if [ "$rc" != 2 ]; then ok=0; fi
case "$err" in *"corpus exists"*) ;; *) ok=0 ;; esac
if [ "$ok" = 1 ]; then
  printf 'ok exists\n'
else
  printf 'FAIL exists: rc=%s err="%s"\n' "$rc" "$err"
  fails=$((fails + 1))
fi

# Case 4: identical — fresh specs4 dir with alpha,gamma; rc=0 and cmp each copy against source.
cases=$((cases + 1))
mkdir -p "$tmp/specs4"
printf 'Alpha planet description\n' > "$tmp/specs4/alpha.md"
printf 'Gamma planet description\n' > "$tmp/specs4/gamma.md"
printf 'alpha\ngamma\n' > "$tmp/list4.txt"
rm -rf "$tmp/corpus4"
bash "$SCRIPT" "$tmp/specs4" "$tmp/list4.txt" "$tmp/corpus4" >"$tmp/out" 2>"$tmp/err"; rc=$?
ok=1
if [ "$rc" != 0 ]; then ok=0; fi
cmp -s "$tmp/corpus4/alpha.md" "$tmp/specs4/alpha.md" || ok=0
cmp -s "$tmp/corpus4/gamma.md" "$tmp/specs4/gamma.md" || ok=0
if [ "$ok" = 1 ]; then
  printf 'ok identical\n'
else
  printf 'FAIL identical: rc=%s\n' "$rc"
  fails=$((fails + 1))
fi

# Case 5: crlf — list file with CRLF line endings. rc=0, corpus holds alpha.md and gamma.md.
cases=$((cases + 1))
printf 'gamma\r\nalpha\r\n' > "$tmp/list5.txt"
rm -rf "$tmp/corpus5"
bash "$SCRIPT" "$tmp/specs" "$tmp/list5.txt" "$tmp/corpus5" >"$tmp/out" 2>"$tmp/err"; rc=$?
err="$(cat "$tmp/err")"
ok=1
if [ "$rc" != 0 ]; then ok=0; fi
if [ ! -f "$tmp/corpus5/alpha.md" ]; then ok=0; fi
if [ ! -f "$tmp/corpus5/gamma.md" ]; then ok=0; fi
if [ "$ok" = 1 ]; then
  printf 'ok crlf\n'
else
  printf 'FAIL crlf: rc=%s err="%s"\n' "$rc" "$err"
  fails=$((fails + 1))
fi

# Case 6: quote — fixture specs/qu"ote.md; list containing the single name qu"ote.
cases=$((cases + 1))
printf 'Quoted planet\n' > "$tmp/specs/qu\"ote.md"
printf 'qu"ote\n' > "$tmp/list6.txt"
rm -rf "$tmp/corpus6"
bash "$SCRIPT" "$tmp/specs" "$tmp/list6.txt" "$tmp/corpus6" >"$tmp/out" 2>"$tmp/err"; rc=$?
err="$(cat "$tmp/err")"
ok=1
if [ "$rc" != 0 ]; then ok=0; fi
# manifest.sh verify prints "OK 1 probes"
manifest="$(cd "$(dirname "$0")/.." && pwd)/manifest.sh"
mout="$(bash "$manifest" "$tmp/corpus6/MANIFEST" 2>&1)"; mrc=$?
if [ "$mrc" != 0 ] || [ "$mout" != "OK 1 probes" ]; then ok=0; fi
# jq -r '.id' of the single MANIFEST line equals qu"ote
jq_id="$(head -1 "$tmp/corpus6/MANIFEST" | jq -r '.id' 2>/dev/null)"
if [ "$jq_id" != 'qu"ote' ]; then ok=0; fi
# The corpus file qu"ote.md exists
if [ ! -f "$tmp/corpus6/qu\"ote.md" ]; then ok=0; fi
if [ "$ok" = 1 ]; then
  printf 'ok quote\n'
else
  printf 'FAIL quote: rc=%s err="%s"\n' "$rc" "$err"
  fails=$((fails + 1))
fi

# Case 7: traversal — two lists: one containing ../x, one containing a/b.
# Each: rc=5, err contains "FAIL bad name", and the corpus dir does not exist.
cases=$((cases + 1))
ok=1
printf '../x\n' > "$tmp/list7a.txt"
rm -rf "$tmp/corpus7a"
bash "$SCRIPT" "$tmp/specs" "$tmp/list7a.txt" "$tmp/corpus7a" >"$tmp/out" 2>"$tmp/err"; rc=$?
err="$(cat "$tmp/err")"
if [ "$rc" != 5 ]; then ok=0; fi
case "$err" in *"FAIL bad name"*) ;; *) ok=0 ;; esac
if [ -d "$tmp/corpus7a" ]; then ok=0; fi

printf 'a/b\n' > "$tmp/list7b.txt"
rm -rf "$tmp/corpus7b"
bash "$SCRIPT" "$tmp/specs" "$tmp/list7b.txt" "$tmp/corpus7b" >"$tmp/out" 2>"$tmp/err"; rc=$?
err="$(cat "$tmp/err")"
if [ "$rc" != 5 ]; then ok=0; fi
case "$err" in *"FAIL bad name"*) ;; *) ok=0 ;; esac
if [ -d "$tmp/corpus7b" ]; then ok=0; fi

if [ "$ok" = 1 ]; then
  printf 'ok traversal\n'
else
  printf 'FAIL traversal: rc=%s err="%s"\n' "$rc" "$err"
  fails=$((fails + 1))
fi

# Case 8: empty — list of blank lines only. rc=6, err contains "FAIL: empty list", corpus dir does not exist.
cases=$((cases + 1))
printf '\n\n' > "$tmp/list8.txt"
rm -rf "$tmp/corpus8"
bash "$SCRIPT" "$tmp/specs" "$tmp/list8.txt" "$tmp/corpus8" >"$tmp/out" 2>"$tmp/err"; rc=$?
err="$(cat "$tmp/err")"
ok=1
if [ "$rc" != 6 ]; then ok=0; fi
case "$err" in *"FAIL: empty list"*) ;; *) ok=0 ;; esac
if [ -d "$tmp/corpus8" ]; then ok=0; fi
if [ "$ok" = 1 ]; then
  printf 'ok empty\n'
else
  printf 'FAIL empty: rc=%s err="%s"\n' "$rc" "$err"
  fails=$((fails + 1))
fi

printf 'test-corpus_build: %d cases, %d failures\n' "$cases" "$fails"
exit "$fails"
