---
id: tools-and-ci.gotcha-rsi-cmd-vars-single-word
title: "RSI command variables in loop_a.sh run as one word: pass an executable path"
kind: gotcha
area: tools-and-ci
topics: [llm-bench, replay, rsi, loop-a, bash]
sources: [tools/llm-bench/replay/loop_a.sh, tools/llm-bench/replay/run_round.sh, tools/llm-bench/replay/tests/test-loop-a.sh, "#3893"]
paths: [tools/llm-bench/replay/loop_a.sh, tools/llm-bench/replay/tests/test-loop-a.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-15 098504d4 kb-rsi-loop-a-cards-3893
status: draft
---

loop_a.sh invokes RSI_APPLY_CMD and RSI_RESTORE_CMD quoted as one word: `"$RSI_APPLY_CMD" "$RSI_STATE/candidate.json"` and `"$RSI_RESTORE_CMD" "$RSI_STATE/snap.json"`. run_round.sh does the same with the exported RSI_BENCH_CMD: `"$RSI_BENCH_CMD" "$prompt_file"`. The shell looks up the whole value as a single command name, so a multi-word value with arguments fails with rc 127 (no such command or file). The comment above the loop_a.sh check says callers pass an executable path, never a multi-word command string; tools/llm-bench/replay/tests/test-loop-a.sh passes stub executable script paths the same way. An empty or unset value exits 7 with the message `<NAME> not set` (for example RSI_APPLY_CMD not set) before the state directory is created.
