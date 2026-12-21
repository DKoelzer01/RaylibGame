---
id: tools-and-ci.gotcha-agent-container-rules-path
title: The agent cannot read worker-rules.md inside the container, so the #3943 strip is a no-op
kind: gotcha
area: tools-and-ci
topics: [code_worker, agent]
sources: [tools/llm-bench/run.sh, tools/llm-bench/bin/mini_agent.py:__init__, tools/llm-bench/worker.sh]
paths: [tools/llm-bench/run.sh, tools/llm-bench/bin/mini_agent.py, tools/llm-bench/worker.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-13 8d1bcd14 delegate-4061
status: draft
---
worker.sh fetches worker-rules.md from origin/staging and appends its model-rules block to every job spec. mini_agent.py (#3943) strips that block before extracting test names, reading worker-rules.md relative to its own file (dirname(__file__)/../worker-rules.md). But run.sh mounts only $B/bin read-only at /bench, so that path is /worker-rules.md inside the container and does not exist: the open fails, the strip silently does nothing and the rules block stays in the spec text. Today the effect is small: the block's literal example tokens (a TEST(...) and SCENARIO(...) pair) are filtered by the name checks and wants_new is true anyway. Fix direction: mount $B/worker-rules.md or pass the block another way; do not assume the strip happened.
