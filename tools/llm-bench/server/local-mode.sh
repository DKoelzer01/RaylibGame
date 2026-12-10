#!/bin/bash
# local-mode.sh on [model] [--force] | off | status (#2929): give both GPUs to a large local chat model (router :8098)
# for work without Claude sessions; code_worker and the CI runners' GPU jobs pause meanwhile.
#   on:  refuses while llm-small is answering (unless --force); pauses the CI runners (~/runner-stack/PAUSE: they take no
#        new job) and waits up to 30 min for their running job to end; writes ~/llm/LOCAL_MODE (code_worker waits, the
#        watchdog leaves llm-small alone); stops llm-small and ComfyUI; starts llm-router and loads [model].
#   off: stops llm-router, removes LOCAL_MODE and PAUSE, starts llm-small again.
# Deployed as ~/llm/local-mode.sh.
set -u
cd ~/llm 2>/dev/null || true
K=$(cat secrets/api-key 2>/dev/null)
MODEL=qwen3.6-35b-a3b; [ -n "${2:-}" ] && [ "${2:-}" != --force ] && MODEL=$2
FORCE=0; for a in "$@"; do [ "$a" = --force ] && FORCE=1; done
R=localhost:8098
busy() { curl -s -m 5 -H "Authorization: Bearer $K" localhost:8095/slots | jq -e 'any(.[]; .is_processing)' >/dev/null 2>&1; }
up() { curl -s -m 5 "$1" >/dev/null 2>&1; }
ci_jobs() { n=0; for c in $(docker ps --format '{{.Names}}' | grep '^deweyserver-[0-9]*-'); do docker exec "$c" pgrep -f Runner.Worker >/dev/null 2>&1 && n=$((n+1)); done; echo $n; }
idle_runners_stop() { for c in $(docker ps --format '{{.Names}}' | grep '^deweyserver-[0-9]*-'); do docker exec "$c" pgrep -f Runner.Worker >/dev/null 2>&1 || docker stop -t 10 "$c" >/dev/null; done; }
case "${1:-status}" in
  on)
    if busy && [ "$FORCE" = 0 ]; then echo "llm-small is answering a request (a code_worker job?); try again later (or --force)"; exit 1; fi
    touch ~/runner-stack/PAUSE; echo "CI runners paused (no new jobs)"
    for i in $(seq 1 180); do [ "$(ci_jobs)" = 0 ] && break; [ $i = 1 ] && echo "waiting for $(ci_jobs) CI job(s) to finish (up to 30 min)"; sleep 10; done
    [ "$(ci_jobs)" != 0 ] && { echo "CI jobs still running after 30 min; local mode not started (runners stay paused: local-mode.sh off to resume)"; exit 1; }
    idle_runners_stop
    echo "$MODEL $(date -u +%FT%TZ)" > ~/llm/LOCAL_MODE
    docker stop llm-small >/dev/null 2>&1; docker compose -f ~/comfyui-stack/docker-compose.yml stop comfyui >/dev/null 2>&1
    docker compose --profile local up -d llm-router >/dev/null 2>&1 || { echo "llm-router failed to start"; exit 1; }
    for i in $(seq 1 24); do up $R/health && break; sleep 5; done
    curl -s -m 600 -H "Authorization: Bearer $K" -H "Content-Type: application/json" $R/models/load -d "{\"model\":\"$MODEL\"}" >/dev/null
    echo "local mode on: $MODEL at http://192.168.4.29:8098 (web UI there; claude-local on the PC). Off: ~/llm/local-mode.sh off"
    ;;
  off)
    docker compose --profile local stop llm-router >/dev/null 2>&1; rm -f ~/llm/LOCAL_MODE ~/runner-stack/PAUSE; docker compose --profile small up -d llm-small >/dev/null 2>&1; for i in $(seq 1 36); do docker logs llm-small 2>&1 | grep -q "listening on" && break; sleep 5; done; echo "local mode off: llm-small $(docker inspect -f '{{.State.Status}}' llm-small), CI runners resumed, code_worker resumes within a minute"
    ;;
  status)
    echo "local mode: $( [ -f ~/llm/LOCAL_MODE ] && echo "on ($(cat ~/llm/LOCAL_MODE))" || echo off)," "llm-small: $(docker inspect -f '{{.State.Status}}' llm-small 2>/dev/null || echo absent)," "llm-router: $(docker inspect -f '{{.State.Status}}' llm-router 2>/dev/null || echo absent)," "CI: $( [ -f ~/runner-stack/PAUSE ] && echo paused || echo running) ($(ci_jobs) job(s))"
    ;;
  *) echo "usage: local-mode.sh on [model] [--force] | off | status"; exit 2 ;;
esac
