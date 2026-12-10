#!/bin/bash
# (#2467) cycle_session.sh restart's health check, against a stub `claude`: a restarted session whose transcript shows a
# tool call is "working" (exit 0); one that never makes a call (blocked on a prompt) is reported (exit 4).
#   bash tools/coord/cycle_session.tests.sh        exit 0 = both cases behaved
root=$(cd "$(dirname "$0")/../.." && pwd)
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
mkdir -p "$tmp/bin" "$tmp/home/.claude/projects/p" "$tmp/wd"
fail=0
# The stub: `agents --json` lists the old session (id old1) and, once started, the new one (new1); stop/rm/start succeed.
cat > "$tmp/bin/claude" <<EOF
#!/bin/bash
case "\$1" in
  agents) if [ -f "$tmp/started" ]; then
            echo '[{"kind":"background","id":"new1","sessionId":"snew","name":"Stubby","status":"idle","state":"x","cwd":"$tmp/wd"}]'
          else
            echo '[{"kind":"background","id":"old1","sessionId":"sold","name":"Stubby","status":"idle","state":"x","cwd":"$tmp/wd"}]'
          fi ;;
  stop|rm) ;;
  *) touch "$tmp/started" ;;
esac
EOF
chmod +x "$tmp/bin/claude"
echo '{"type":"assistant","message":{"usage":{"input_tokens":1},"model":"claude-x"}}' > "$tmp/home/.claude/projects/p/sold.jsonl"
run() { HOME="$tmp/home" PATH="$tmp/bin:$PATH" CYCLE_HEALTH_WAIT=${2:-12} bash "$root/tools/coord/cycle_session.sh" restart old1 > "$tmp/out.txt" 2>&1; }
check() { if [ "$2" -eq "$3" ]; then echo "ok   $1"; else echo "FAIL $1: exit $2, wanted $3"; sed 's/^/     /' "$tmp/out.txt"; fail=1; fi; }

rm -f "$tmp/started"
{ echo '{"type":"assistant","message":{"content":[{"type":"tool_use","name":"Bash"}]}}'; echo '{"type":"user","message":{"content":[{"type":"tool_result","content":"ok"}]}}'; } > "$tmp/home/.claude/projects/p/snew.jsonl"
run x 12; check "a tool call with its result -> healthy" $? 0

rm -f "$tmp/started"; echo '{"type":"assistant","message":{"content":[{"type":"tool_use","name":"Bash"}]}}' > "$tmp/home/.claude/projects/p/snew.jsonl"
run x 3; check "a tool call with no result (a permission prompt) -> reported" $? 4

rm -f "$tmp/started"; echo '{"type":"user","message":"hello"}' > "$tmp/home/.claude/projects/p/snew.jsonl"
run x 3; check "the new session made no tool call -> reported" $? 4

# (#2560) request writes the marker the Stop guard honours; restart removes it
mkdir -p "$tmp/wd/build"; rm -f "$tmp/started"
HOME="$tmp/home" PATH="$tmp/bin:$PATH" bash "$root/tools/coord/cycle_session.sh" request old1 > "$tmp/out.txt" 2>&1
check "request exits 0" $? 0
[ -f "$tmp/wd/build/restart-requested" ]; check "request writes build/restart-requested" $? 0
echo '{"type":"user","message":"hello"}' > "$tmp/home/.claude/projects/p/snew.jsonl"
run x 3
[ ! -f "$tmp/wd/build/restart-requested" ]; check "restart removes the marker" $? 0

# (#2469) restart --when-idle: busy for the first 3 reads, then idle: waits, needs two idle reads in a row, then restarts
mkdir -p "$tmp/bin2"
cat > "$tmp/bin2/claude" <<'EOF'
#!/bin/bash
case "$1" in
  agents) n=$(cat "$TMPD/busy" 2>/dev/null || echo 0)
          if [ "$n" -gt 0 ]; then st=busy; echo $((n - 1)) > "$TMPD/busy"; else st=idle; fi
          if [ -f "$TMPD/started" ]; then echo '[{"kind":"background","id":"new1","sessionId":"snew","name":"Stubby","status":"idle","state":"x","cwd":"'"$TMPD"'/wd"}]'
          else echo '[{"kind":"background","id":"old1","sessionId":"sold","name":"Stubby","status":"'"$st"'","state":"x","cwd":"'"$TMPD"'/wd"}]'; fi ;;
  stop|rm) ;;
  *) touch "$TMPD/started" ;;
esac
EOF
chmod +x "$tmp/bin2/claude"
wi() { TMPD="$tmp" HOME="$tmp/home" PATH="$tmp/bin2:$PATH" CYCLE_IDLE_POLL=0 CYCLE_HEALTH_WAIT=3 bash "$root/tools/coord/cycle_session.sh" restart old1 "$@" > "$tmp/out.txt" 2>&1; }
rm -f "$tmp/started"; echo 3 > "$tmp/busy"; wi --when-idle 1
grep -q "waiting up to 1 min" "$tmp/out.txt" && [ -f "$tmp/started" ]; check "busy for 3 reads, --when-idle waits then restarts" $? 0
rm -f "$tmp/started"; echo 3 > "$tmp/busy"; wi
rc=$?; check "busy without --when-idle is refused (exit 3)" $rc 3
rm -f "$tmp/started"; echo 100000 > "$tmp/busy"; echo '{"type":"user","message":"x"}' > /dev/null; TMPD="$tmp" HOME="$tmp/home" PATH="$tmp/bin2:$PATH" CYCLE_IDLE_POLL=1 bash "$root/tools/coord/cycle_session.sh" restart old1 --when-idle 0 > "$tmp/out.txt" 2>&1
check "never idle within the limit -> not restarted (exit 3)" $? 3
exit $fail
