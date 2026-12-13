---
id: infrastructure.gotcha-batch-merge-markers
title: A leftover conflict marker fails every later chunk's build: resolve the whole set in one chunk
kind: gotcha
area: infrastructure
topics: [code-worker, batches, merge]
sources: ["tools/llm-bench/worker.sh", "#868"]
paths: [tools/llm-bench/worker.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-13 9d5cc0dc kb-core-infra-cards-3893c
status: draft
---
game_tests links the whole engine: one leftover conflict marker in ANY compiled file fails the build of every chunk that follows it in the batch - the broken file rides along on the batch head. Rules for conflict-resolution chunks in a batch:
- The whole marker set in ONE chunk (the tool cap is 6 files); a set spanning more files splits by file and goes first in the batch.
- Pin every block's resolution in the spec: which side wins per hunk, never "resolve the conflicts".
- After resolving, grep the call sites of every signature the other side changed: a marker resolved textually but semantically wrong (changed parameter list, renamed symbol) still breaks the build or the hidden game_tests report.
