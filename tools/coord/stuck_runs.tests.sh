#!/bin/bash
# (#5776) stuck_runs.sh against a stub `gh` with fixture JSON, offline. bash tools/coord/stuck_runs.tests.sh; exit 0 = ok
root=$(cd "$(dirname "$0")/../.." && pwd)
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
mkdir -p "$tmp/bin"
fail=0
cat > "$tmp/bin/gh" <<EOT
#!/bin/bash
[ -e "$tmp/down" ] && exit 1
if [ "\$2" = view ]; then cat "$tmp/run_\$3.json"; exit; fi
case "\$*" in *"--status queued"*) cat "$tmp/queued.json" ;; *) cat "$tmp/active.json" ;; esac
EOT
chmod +x "$tmp/bin/gh"
listed() { printf '{"databaseId":%s,"headBranch":"%s","createdAt":"2026-01-01T%s:00Z","startedAt":"2026-01-01T%s:00Z"}' "$1" "$2" "$3" "$3"; }
job() { printf '{"name":"%s","status":"%s","startedAt":"%s"}' "$1" "$2" "$3"; }
run() { PATH="$tmp/bin:$PATH" STUCK_NOW=2026-01-01T12:00:00Z STUCK_RUNNING=$1 bash "$root/tools/coord/stuck_runs.sh"; }
check() { if [ "$2" = "$3" ]; then echo "ok   $1"; else echo "FAIL $1: got '$3'"; fail=1; fi; }

# run 1: queued since 10:00; run 2: queued 10 minutes; run 3: newer than 1, its job started at 11:00
echo "[$(listed 1 old 10:00),$(listed 2 young 11:50)]" > "$tmp/queued.json"
echo "[$(listed 3 newer 10:30)]" > "$tmp/active.json"
echo "{\"jobs\":[$(job 'CI ok' queued 0001-01-01T00:00:00Z),$(job Linux queued 2026-01-01T10:05:00Z)]}" > "$tmp/run_1.json"
echo "{\"jobs\":[$(job Static queued 2026-01-01T11:50:00Z)]}" > "$tmp/run_2.json"
echo "{\"jobs\":[$(job Static in_progress 2026-01-01T11:00:00Z)]}" > "$tmp/run_3.json"
line='PR checks run 1 (old) is stuck: "CI ok" queued 120 min (+1 more jobs); '
check "overtaken by a newer run, runners all busy" "${line}newer runs' jobs have started" "$(run 1)"

echo "[$(listed 3 older 09:00)]" > "$tmp/active.json"
echo "{\"jobs\":[$(job Static in_progress 2026-01-01T09:00:00Z)]}" > "$tmp/run_3.json"
check "nothing overtook it and runners are busy: silent" "" "$(run 1)"
check "nothing overtook it but runners are free" "${line}only 1 jobs running" "$(run 30)"

# FIFO backlog: run 3 is newer than run 1 but was created before run 1's job was queued
echo "[$(listed 3 newer 10:02)]" > "$tmp/active.json"
echo "{\"jobs\":[$(job Linux queued 2026-01-01T10:05:00Z)]}" > "$tmp/run_1.json"
echo "{\"jobs\":[$(job Static in_progress 2026-01-01T11:00:00Z)]}" > "$tmp/run_3.json"
check "a run created before the job was queued does not overtake it" "" "$(run 1)"

echo "[$(listed 2 young 11:50)]" > "$tmp/queued.json"; echo "[]" > "$tmp/active.json"
check "a run queued 10 minutes is not reported" "" "$(run 30)"

touch "$tmp/down"; run 30 > /dev/null 2>&1; rc=$?
check "a gh failure is not silence" yes "$([ $rc != 0 ] && echo yes || echo no)"
exit $fail
