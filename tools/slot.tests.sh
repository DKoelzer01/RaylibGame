#!/bin/bash
# (#4012) slot.sh queue heartbeat: entries with a 60+ s-stale 6th field are dropped by any call.
#   bash tools/slot.tests.sh        exit 0 = every case behaved
root=$(cd "$(dirname "$0")/.." && pwd)
tmp=$(mktemp -d); trap 'kill $(jobs -p) 2>/dev/null; rm -rf "$tmp"' EXIT
git init -q "$tmp/repo"; cd "$tmp/repo" || exit 1
fail=0
check() { if [ "$2" -eq "$3" ]; then echo "ok   $1"; else echo "FAIL $1: got $2, wanted $3"; fail=1; fi; }
waitgo() { local f=$1 i=0; while [ $i -lt 20 ]; do i=$((i+1)); sleep 1; grep -q '^GO:' "$f" 2>/dev/null && return 0; done; return 1; }
t=$(date +%s)
# 1. a stale head (120 s old) must not block the live requester behind it
echo "dead-session|15|run|dead work|$((t-120))|$((t-120))" > .machine-queue
SLOT_NAME=live SLOT_DISK_WARN_GB=0 bash "$root/tools/slot.sh" request 5 test > "$tmp/go.txt" 2>&1 & live=$!
waitgo "$tmp/go.txt"; check "live requester gets GO past a stale head" $? 0
grep -q dead-session .machine-queue 2>/dev/null; check "stale entry dropped from the queue" $? 1
# 2. a fresh head is kept and blocks; the waiting line stays fresh
echo "other|15|run|other work|$t|$t" > .machine-queue
SLOT_NAME=live2 SLOT_DISK_WARN_GB=0 bash "$root/tools/slot.sh" request 5 test2 > "$tmp/go2.txt" 2>&1 & live2=$!
sleep 3
grep -q '^GO:' "$tmp/go2.txt" 2>/dev/null; check "requester behind a fresh head not granted" $? 1
awk -F'|' -v t="$t" '$1=="live2" && NF==6 && $6 >= t-60 {f=1} END {exit f?0:1}' .machine-queue
check "waiting line has a fresh 6th heartbeat field" $? 0
SLOT_NAME=live SLOT_DISK_WARN_GB=0 bash "$root/tools/slot.sh" free > /dev/null 2>&1
SLOT_NAME=other SLOT_DISK_WARN_GB=0 bash "$root/tools/slot.sh" free > /dev/null 2>&1
waitgo "$tmp/go2.txt"; check "requester gets GO once head removed" $? 0
# 3. a 5-field line (older slot.sh) parses: status lists it and stamps the heartbeat
echo "old|10|quiet|old work|$((t-5))" > .machine-queue
SLOT_NAME=live3 SLOT_DISK_WARN_GB=0 bash "$root/tools/slot.sh" status > "$tmp/st.txt" 2>&1
check "status reads a 5-field queue line" $? 0
grep -q '^  1\. old 10 min quiet: old work' "$tmp/st.txt"; check "status lists the 5-field entry" $? 0
awk -F'|' '$1=="old" && NF==6 {f=1} END {exit f?0:1}' .machine-queue
check "5-field line stamped with a heartbeat" $? 0
# 4. (#2433) quiet-mine: true only for the holder of a quiet slot
rm -f .machine-queue .machine-lock
s() { SLOT_NAME=$1 SLOT_DISK_WARN_GB=0 bash "$root/tools/slot.sh" "${@:2}" > /dev/null 2>&1; }
s me take 5 quiet bench; s me quiet-mine; check "quiet-mine for the quiet holder" $? 0
s them quiet-mine; check "quiet-mine for another session" $? 1
s me take 5 bench; s me quiet-mine; check "quiet-mine for a hold that is not quiet" $? 1
exit $fail
