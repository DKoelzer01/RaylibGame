---
id: infrastructure.fit-before-queue
title: Check weights plus KV for all slots fit before queueing a run
kind: gotcha
area: infrastructure
topics: [benches, VRAM]
sources: ["#2974", "light-retry2-2984 header"]
paths: []
confidence: code-verified
verified: 2026-12-04 dbee6a5e Deweyserver Infrastructure
status: draft
---
Ministral 3 14B Q5 and Granite 4.2 8B Q8 at 2 x 48K need 16.7-17.8 GB (KV 8.2 GB + weights) and did not load on the 16.3 GB 5060 Ti, even with llm-embed/llm-rerank (~4 GB) stopped; two queued retries failed before anyone did the sum (2026-12-04). KV per slot: see infrastructure.local-models. When it is tight, add a fallback load (--n-cpu-moe, or a smaller context).
