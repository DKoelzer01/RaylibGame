---
id: tools-and-ci.contract-rsi-loop-a-round-semantics
title: "RSI loop A (tools/llm-bench/replay/loop_a.sh): gates, per-round steps, rollback continues"
kind: contract
area: tools-and-ci
topics: [llm-bench, replay, rsi, loop-a, ledger]
sources: [tools/llm-bench/replay/loop_a.sh, tools/llm-bench/replay/tests/test-loop-a.sh, "#3893"]
paths: [tools/llm-bench/replay/loop_a.sh, tools/llm-bench/replay/tests/test-loop-a.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-15 098504d4 kb-rsi-loop-a-cards-3893
status: draft
---

loop_a.sh runs overnight configuration rounds under two caps, RSI_MAX_ROUNDS (default 20) and RSI_MAX_HOURS (default 6), checked by the ledger caps step at each round start. Refusal gates come first and exit before the state directory is created: RSI_ALLOWLIST_SIGNED anything but yes, or a missing RSI_ALLOWLIST file, exits 8; an empty RSI_APPLY_CMD, RSI_RESTORE_CMD or RSI_BENCH_CMD exits 7; a missing RSI_MANIFEST or RSI_BASELINE file exits 1 (a missing RSI_ALLOWLIST is already caught by the exit 8 gate); allowlist validation through config_space.sh passes exit 2 through and turns any other non-zero into exit 1.

Each round, in order: the caps check breaks the loop unless it exits 0 and prints ok; current.json is copied to snap.json; propose runs, where exit 3 means config space exhausted and stops the loop and any other non-zero exits 1; the apply command runs; run_round.sh benches the round; gate.sh compares the baseline with the round's bench result in rounds/R.json. An apply failure restores snap.json, appends a ledger line with reason apply failed and continues to the next round. A run_round (bench) failure, or a gate.sh exit other than 0 or a first line other than keep or rollback, restores snap.json, appends a rollback line, prints ledger summary and exits 0. A gate rollback verdict is a normal result, not an error: the loop restores and continues; keep copies candidate.json over current.json. The EXIT, INT and TERM trap restores snap.json while NEED_RESTORE is 1, and INT or TERM exits 1; the loop exports RSI_LOOP_A_PID. Because a rollback verdict continues, a single-round test sets RSI_MAX_ROUNDS=1 so the next caps check stops the loop after one ledger line.
