---
id: infrastructure.pgrep-patterns
title: Queue scripts that wait with pgrep -f can match the wrong process
kind: gotcha
area: infrastructure
topics: [deweyserver, scripts]
sources: ["#2985"]
paths: []
confidence: code-verified
verified: 2026-12-04 dbee6a5e Deweyserver Infrastructure
status: draft
---
A script that waits with `while pgrep -f 'a.sh|b.sh'` also matches the ssh wrapper whose command line names those scripts, and any script whose name contains the pattern (`needle-retry-2984.sh` vs `needle-retry2-2984.sh` almost deadlocked two retries, 2026-12-04). Give queued scripts names no pattern overlaps, anchor on `^/bin/bash /home/claude/llm/bench/<name>.sh` when counting them, and when you drop a script, re-point everything that waited on it.
