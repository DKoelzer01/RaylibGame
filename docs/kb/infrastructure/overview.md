---
id: infrastructure.overview
title: deweyserver: what runs there and who uses it
kind: overview
area: infrastructure
confidence: code-verified
sources: ["deweyserver ~/llm/docker-compose.yml", "deweyserver ~/mcp-stack/docker-compose.yml", "memory #31", "memory #38", "memory #39", "CLAUDE.md#The machine slot"]
paths: [tools/llm-bench/README.md, tools/sandbox.sh, tools/coord/waker.ps1]
verified: 2026-12-04 dbee6a5e Deweyserver Infrastructure
status: draft
---
deweyserver (192.168.4.29 on the LAN, `deweyserver` over ssh and Tailscale) is the home server that runs everything the
sessions use besides the user's PC. User `claude` owns the stacks; root needs the user's OK per action.

**GPUs:** RTX 5060 Ti 16 GB (`$G5060`, the local-model card) and RTX 3070 Ti 8 GB (`$G3070`, CI's GPU jobs). A 2080
SUPER is waiting for a PCIe splitter (2026-12-03). UUIDs are in `~/llm/bench/overnight-2975.sh` (G3070=, G5060=).

**Local models (`~/llm`, docker compose):**
- `llm-small` :8095, the code_worker model (Qwen3.5-9B Q4_K_M today, 4 x 48K slots, on the 5060 Ti).
- `llm-embed` :8096 (Qwen3-Embedding-0.6B) and `llm-rerank` :8097 (Qwen3-Reranker-0.6B), about 4 GB of the 5060 Ti;
  they power notes_search, code_search, issue_similar.
- `llm-router` :8098, big models on both cards; runs only in local mode (see infrastructure.gpu-modes).
- `llm-proxy` :8099 (LiteLLM) in front of the router; traces to Langfuse :3040 (memory #38). claude-local goes here.
- `llm-watchdog.sh` (cron, 5 min) restarts small/embed/rerank and posts to the board inbox when one stays down.

**MCP and bots (`~/mcp-stack`):** `mcp` (the deweyserver MCP: memory, board, code_*, issue_*, notes_search, ci_summary,
code_worker...), `rgindex` (refreshes the code/issue/notes indexes every 15 min from staging, ladder, develop),
`mergebot` (labels `ready` -> auto-merge, batch red reports), `ts-mcp` (Tailscale). Deploy recipe: infrastructure.mcp-deploy.

**CI:** self-hosted runners in `~/runner-stack` (cache-1..3); `~/runner-stack/PAUSE` stops them taking new jobs.

**Storage:** NVMe root (home, `~/llm-nvme` for big model files) and `/mnt/storage`, an 8 TB SMR disk shared as
`\\deweyserver\files` (Z: on the PC). Sustained writes there hurt SMB clients: download to NVMe first (memory #39).

Do not: run anything as root without the user's OK; restart llm-small while code_worker jobs run; load a model over Z:
by memory map on the PC (crashes on a reconnect, memory #39).
