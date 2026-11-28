#!/bin/bash
# Summarize a log or tool output with the local model before it reaches a Claude session (#2213).
#   tools/local_summarize.sh <file | -> [focus]        e.g.  tools/local_summarize.sh build/logs/x.log "why the build failed"
# Prints a <=15-line summary (outcome, first error, failing tests, exact messages with file:line) and the log's path.
# The input is prefiltered first (error/FAIL/warning lines with context, the head and the tail), so any size works.
# Falls back to that prefilter alone (no model) when the model is busy or down. Env: LOCAL_LLM (default the deweyserver
# llama.cpp endpoint), LOCAL_SUMMARIZE_TIMEOUT (seconds, default 90).
set -uo pipefail
src=${1:?usage: local_summarize.sh <file|-> [focus]}; focus=${2:-}
API=${LOCAL_LLM:-http://192.168.4.29:8095}; TO=${LOCAL_SUMMARIZE_TIMEOUT:-90}
# the server's API key: LOCAL_LLM_KEY, or the file the setup copied to this PC
KEY=${LOCAL_LLM_KEY:-$(cat "$HOME/.config/deweyserver/llm-api-key" 2>/dev/null)}
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
if [ "$src" = - ]; then cat > "$tmp/in"; label="stdin"; else cp "$src" "$tmp/in" || exit 1; label="$src"; fi
lines=$(wc -l < "$tmp/in")
# Prefilter: keep the signal lines (with 2 lines of context), the first 40 and the last 120 lines; ~60K chars at most.
perl -e '
  my @l = <STDIN>; my $n = @l; my %keep;
  $keep{$_} = 1 for 0 .. ($n < 40 ? $n - 1 : 39), ($n > 120 ? $n - 120 : 0) .. $n - 1;
  for my $i (0 .. $n - 1) {
    next unless $l[$i] =~ /error|FAIL|fatal|assert|panic|exception|undefined reference|warning:|Segmentation|Abort|timed? ?out|exit [1-9]|verdict|PASSED|FAILED|\bpassed\b|\bfailed\b/i;
    $keep{$_} = 1 for ($i > 1 ? $i - 2 : 0) .. ($i + 2 < $n ? $i + 2 : $n - 1);
  }
  my ($out, $last) = ("", -2);
  for my $i (sort { $a <=> $b } keys %keep) { $out .= "[...]\n" if $i != $last + 1; my $s = $l[$i]; $s = substr($s, 0, 400) . "\n" if length $s > 400; $out .= $s; $last = $i; }
  $out = substr($out, 0, 30000) . "\n[...]\n" . substr($out, -30000) if length $out > 60000;
  print $out;' < "$tmp/in" > "$tmp/filtered"
fallback() {
  echo "(local model unavailable: $1; prefiltered lines follow)"
  grep -nE -i 'error|FAIL|fatal|assert|undefined reference|exit [1-9]' "$tmp/filtered" | head -12; tail -5 "$tmp/filtered"
  echo "(full: $label, $lines lines)"; exit 0
}
perl -MJSON::PP -e '
  local $/; open my $f, "<", $ARGV[0] or die; my $log = <$f>;
  my $focus = $ARGV[1] ne "" ? "Focus: $ARGV[1]\n" : "";
  print JSON::PP->new->encode({ messages => [
    { role => "system", content => "You summarize build, test and CI logs for a developer who has not seen them. At most 15 lines. Start with the outcome (passed / failed / still running) and counts. Then the FIRST error and every distinct failing test or check, each with its exact message and file:line as printed. Quote, never paraphrase, error text. No advice, no speculation, nothing that is not in the log." },
    { role => "user", content => "${focus}Log ($ARGV[2] lines, prefiltered; [...] marks cut lines):\n$log" } ],
    temperature => 0.1, max_tokens => 700, chat_template_kwargs => { enable_thinking => JSON::PP::false } });' \
  "$tmp/filtered" "$focus" "$lines" > "$tmp/req.json"
curl -s -m "$TO" "$API/v1/chat/completions" -H 'Content-Type: application/json' -H "Authorization: Bearer $KEY" -d @"$tmp/req.json" > "$tmp/resp.json" 2>/dev/null || fallback "no answer in ${TO}s"
perl -MJSON::PP -e 'local $/; my $j = eval { decode_json(<STDIN>) } or exit 1; my $c = $j->{choices}[0]{message}{content} // exit 1; $c =~ s/<think>.*?<\/think>\s*//s; print $c, "\n";' < "$tmp/resp.json" || fallback "bad response"
echo "(local model summary of $label, $lines lines; read the log for detail)"
