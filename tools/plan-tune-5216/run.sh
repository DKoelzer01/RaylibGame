#!/bin/bash
# #5216 prompt tuning: all variants on the 16 tuning cases, then the best one (two if within 1) on the 40 scored cases.
# Resumes from rows-*.jsonl in this worktree's folder. -O3 sandbox build (RB_RELEASE=1), serial path, one greedy run.
W=/home/claude/lanes/coordinator-6/wt/tune-5216
T=$W/tools/plan-tune-5216
R=$W/results
BR=tune/plan-prompt-5216
mkdir -p "$R"; cd "$W" || exit 1
exec 9> "$R/lock"; flock -n 9 || { echo "already running"; exit 1; }
log() { echo "$(date -u +%FT%TZ) $*"; }

# pending <set> <variant> <cases file>: ids without a row
pending() {
  python3 -I -c '
import json,os,sys
have={json.loads(l)["id"] for l in open(sys.argv[1])} if os.path.exists(sys.argv[1]) else set()
print(" ".join(c["id"] for c in map(json.loads,open(sys.argv[2])) if c["id"] not in have))' "$R/rows-$1-$2.jsonl" "$3"
}

empty=0
# run_set <set> <repo-relative cases file> <variants...>: sandbox runs until every case has a row
run_set() {
  local set=$1 cases=$2; shift 2
  while :; do
    local body="" v ids
    for v in "$@"; do
      ids=$(pending "$set" "$v" "$W/$cases")
      [ -n "$ids" ] && body+="ev $v $ids; "
    done
    [ -z "$body" ] && return 0
    # sandbox blackout 05:00-08:00 UTC; a run takes up to ~30 min
    while h=$(date -u +%H%M); [ $((10#$h)) -ge 430 ] && [ $((10#$h)) -lt 800 ]; do sleep 300; done
    local fn='ev() { v=$1; shift; while [ $# -gt 0 ]; do a=$1; b=${2:-$1}; shift; [ $# -gt 0 ] && shift; grep -F -e "\"id\":\"$a\"" -e "\"id\":\"$b\"" '"$cases"' > /tmp/c.jsonl; rm -rf /tmp/ev; mkdir -p /tmp/ev; RG_PLAN_PROMPT=tools/plan-tune-5216/$v.txt "$L" eval /tmp/q.rbm --cases /tmp/c.jsonl --out /tmp/ev --threads 4 > /dev/null || exit 1; sed "s/^/EV '"$set"' $v /" /tmp/ev/eval_results.jsonl; echo "t=$SECONDS"; done; }; '
    local cmd='curl -fsSL --retry 3 -o /tmp/q.gguf https://huggingface.co/Qwen/Qwen3-0.6B-GGUF/resolve/main/Qwen3-0.6B-Q8_0.gguf && echo "9465e63a22add5354d9bb4b99e90117043c7124007664907259bd16d043bb031  /tmp/q.gguf" | sha256sum -c - && cmake --build "$OUT/build" -j "$JOBS" --target llmrun rbmconvert > /tmp/conv.log 2>&1 && B=$(find "$OUT/build" "$OUT/bin" . -name rbmconvert -type f -perm -u+x | head -1) && L=$(find "$OUT/build" "$OUT/bin" . -name llmrun -type f -perm -u+x | head -1) && "$B" /tmp/q.gguf /tmp/q.rbm || exit 1; '
    log "sandbox run ($set): $body"
    local out rc full
    out=$(RB_RELEASE=1 "$HOME/rg-sandbox/rb.sh" "$BR" -- "$cmd$fn$body" 2>&1); rc=$?
    full=$(sed -n 's/^(full log: \(.*\))$/\1/p' <<< "$out")
    log "exit $rc log $full"
    local got=0
    if [ -n "$full" ]; then
      got=$(python3 -I -c '
import json,sys
n=0
for line in open(sys.argv[1],errors="replace"):
    p=line.rstrip("\n").split(" ",3)
    if len(p)==4 and p[0]=="EV":
        try: d=json.loads(p[3])
        except ValueError: continue
        if d.get("gen_ok"):
            open(sys.argv[2]+"/rows-"+p[1]+"-"+p[2]+".jsonl","a").write(p[3]+"\n"); n+=1
print(n)' "$full" "$R")
    fi
    log "got $got rows"
    python3 -I "$T/score.py" "$R"
    if [ "$rc" = 3 ]; then   # all sandbox slots busy for 30 min: not a failure
      sleep 60
    elif [ "$got" = 0 ]; then
      empty=$((empty+1))
      [ $empty -ge 4 ] && { log "FAILED: 4 runs without rows"; tail -30 <<< "$out"; exit 1; }
      sleep 300
    else
      empty=0
    fi
  done
}

run_set tune tools/plan-tune-5216/cases.jsonl v0 v1 v2 v3 v4 v5
# best by all4, then size+storeys+budget; v0 is the control and is not rescored
pick=$(python3 -I -c '
import importlib.util,sys
s=importlib.util.spec_from_file_location("score",sys.argv[1]); m=importlib.util.module_from_spec(s); s.loader.exec_module(m)
r=sorted(((n["all4"],n["size"]+n["storeys"]+n["budget"],v) for v in ["v1","v2","v3","v4","v5"] for n in [m.score("tune",sys.argv[2]+"/rows-tune-"+v+".jsonl")]),reverse=True)
print(r[0][2], r[1][2] if r[0][0]-r[1][0]<=1 and r[1][0]>0 else "")' "$T/score.py" "$R")
log "picked for the 40: $pick"
run_set scored resources/ai/evals/plan-building-v1.jsonl $pick
log "DONE"
python3 -I "$T/score.py" "$R"
