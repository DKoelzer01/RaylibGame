#!/bin/bash
# art-mode.sh on|off|status (#2895): give the 5060 Ti to ComfyUI or back to the local chat model.
#   on:  refuses while the chat model is answering (a code_worker job or a session), then stops llm-small and starts
#        ComfyUI. code_worker jobs fail while art mode is on: switch it off when done.
#   off: stops ComfyUI and serves llm-small again. llm-embed and llm-rerank (code_search) stay up in both modes.
# Deployed as ~/llm/art-mode.sh.
set -u
cd ~/llm
K=$(cat secrets/api-key)
busy() { curl -s -m 5 -H "Authorization: Bearer $K" localhost:8095/slots | jq -e 'any(.[]; .is_processing)' >/dev/null 2>&1; }
up() { curl -s -m 5 "$1" >/dev/null 2>&1; }
case "${1:-status}" in
  on)
    if busy && [ "${2:-}" != "--force" ]; then echo "the chat model is answering a request; try again later (or --force)"; exit 1; fi
    docker stop llm-small >/dev/null 2>&1
    docker compose -f ~/comfyui-stack/docker-compose.yml up -d comfyui >/dev/null 2>&1 || { echo "comfyui failed to start"; exit 1; }
    for i in $(seq 1 60); do up localhost:8188/system_stats && break; sleep 5; done
    up localhost:8188/system_stats && echo "art mode on: ComfyUI at localhost:8188 (llm-small stopped)" || echo "ComfyUI not answering yet: docker logs comfyui"
    ;;
  off)
    docker compose -f ~/comfyui-stack/docker-compose.yml stop comfyui >/dev/null 2>&1
    docker compose --profile small up -d llm-small >/dev/null 2>&1
    for i in $(seq 1 36); do docker logs llm-small 2>&1 | grep -q "listening on" && break; sleep 5; done
    echo "art mode off: llm-small $(docker inspect -f '{{.State.Status}}' llm-small)"
    ;;
  status)
    echo "llm-small: $(docker inspect -f '{{.State.Status}}' llm-small 2>/dev/null || echo absent)," \
         "comfyui: $(docker inspect -f '{{.State.Status}}' comfyui 2>/dev/null || echo absent)," \
         "5060 Ti $(nvidia-smi -i GPU-f9ec4128-b1e9-f6a3-058c-eff452bfd490 --query-gpu=memory.used --format=csv,noheader)"
    ;;
  *) echo "usage: art-mode.sh on [--force] | off | status"; exit 2 ;;
esac
