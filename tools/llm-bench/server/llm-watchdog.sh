#!/bin/bash
# llm-watchdog.sh (#2895, user rule 2026-12-01: every code edit goes through code_worker): every 5 min from cron.
#  - art mode longer than ART_MAX_MIN: switch it off (code_worker needs llm-small);
#  - llm-small, llm-embed or llm-rerank not answering /health: start it again (not llm-small in art or local mode, #2929);
#  - still down after a restart: one board post (inbox of dewey, read by the Coordinator), and one when it recovers.
# Deployed as ~/llm/llm-watchdog.sh; log ~/llm/watchdog.log; state ~/llm/watchdog.state (services reported down).
set -u
cd ~/llm
LOG=~/llm/watchdog.log; ST=~/llm/watchdog.state; DB=~/mcp-stack/data/mcp.db
ART_MAX_MIN=${ART_MAX_MIN:-60}
say() { echo "$(date -u '+%F %T') $*" >> $LOG; }
post() {  # post <subject> <body>: a board message from llm-watchdog to dewey
  python3 - "$DB" "$1" "$2" <<'EOF'
import sqlite3, sys, time
c = sqlite3.connect(sys.argv[1], timeout=10)
with c:
    now = time.time()
    cur = c.execute("INSERT INTO messages(sender,recipient,subject,body,reply_to,created) VALUES (?,?,?,?,?,?)",
                    ("llm-watchdog", "dewey", sys.argv[2], sys.argv[3], None, now))
    c.execute("INSERT OR IGNORE INTO message_reads VALUES (?,?,?)", (cur.lastrowid, "llm-watchdog", now))
EOF
}
healthy() { for i in 1 2 3; do curl -sf -m 5 "localhost:$1/health" >/dev/null 2>&1 && return 0; sleep 10; done; return 1; }
running() { [ "$(docker inspect -f '{{.State.Running}}' "$1" 2>/dev/null)" = true ]; }
touch $ST

if running comfyui; then
  up=$(( ($(date +%s) - $(date -d "$(docker inspect -f '{{.State.StartedAt}}' comfyui)" +%s)) / 60 ))
  if [ $up -ge $ART_MAX_MIN ]; then
    say "art mode on for $up min: switching it off for code_worker"
    ~/llm/art-mode.sh off >> $LOG 2>&1
    post "Art mode switched off" "ComfyUI ran $up min (limit $ART_MAX_MIN); llm-small is back for code_worker (#2895)."
  fi
fi

for svc in "llm-small 8095 small" "llm-embed 8096 embed" "llm-rerank 8097 embed"; do
  set -- $svc; name=$1; port=$2; prof=$3
  if [ $name = llm-small ] && running comfyui; then continue; fi
  if [ $name = llm-small ] && [ -f ~/llm/LOCAL_MODE ]; then continue; fi
  if healthy $port; then
    if grep -qx "$name" $ST; then
      sed -i "/^$name\$/d" $ST; say "$name recovered"
      post "$name is back" "$name answers /health again (llm-watchdog, #2895)."
    fi
    continue
  fi
  say "$name not answering: starting it"
  docker compose --profile $prof up -d $name >> $LOG 2>&1
  for i in $(seq 1 18); do sleep 5; curl -sf -m 5 "localhost:$port/health" >/dev/null 2>&1 && break; done
  if curl -sf -m 5 "localhost:$port/health" >/dev/null 2>&1; then
    say "$name restarted and healthy"
  elif ! grep -qx "$name" $ST; then
    echo $name >> $ST; say "$name DOWN after a restart"
    post "$name is DOWN" "$name did not answer /health after a restart; code_worker $( [ $name = llm-small ] && echo 'jobs fail' || echo 'code_search degrades' ) until it is back. Last log: $(docker logs --tail 3 $name 2>&1 | tr '\n' ' ' | cut -c1-300)"
  fi
done
