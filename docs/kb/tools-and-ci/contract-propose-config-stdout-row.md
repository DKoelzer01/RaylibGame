---
id: tools-and-ci.contract-propose-config-stdout-row
title: propose_config.sh prints the candidate config row on stdout; exit 2 on a malformed tried.jsonl line
kind: contract
area: tools-and-ci
topics: [llm-bench, replay, rsi, propose, contract]
sources: [tools/llm-bench/replay/propose_config.sh, tools/llm-bench/replay/tests/test-propose-config.sh]
paths: [tools/llm-bench/replay/propose_config.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-tools-cards-3893r
status: draft
---

propose_config.sh <allowlist.jsonl> <current.json> <state-dir> <round> (tools/llm-bench/replay)
prints the CANDIDATE row on stdout: current.json with the one chosen knob overridden, and writes the
same row to <state-dir>/candidate.json. The record {round, knob, old, new} goes only to
<state-dir>/proposals.jsonl and <state-dir>/tried.jsonl. Exit codes: 0 proposed; 1 usage, missing
input file, bad allowlist line (the message names the 1-based line; a knob name containing a code
point below 32 or 127 is rejected), bad round, or non-object current.json; 2 a malformed line in
tried.jsonl (message "invalid tried.jsonl line: <N>"), never silently ignored; 3 config space
exhausted, nothing written. Only gate none pairs are considered, in allowlist order; the first
untried knob-value pair wins.
