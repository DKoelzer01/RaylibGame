---
id: tools-and-ci.contract-rsi-replay-gate
title: "RSI replay gate (tools/llm-bench/replay/gate.sh): flat rows, two tolerances, rollback exits 0"
kind: contract
area: tools-and-ci
topics: [llm-bench, replay, rsi, gate, code_worker]
sources: [tools/llm-bench/replay/gate.sh, tools/llm-bench/replay/run_round.sh, tools/llm-bench/replay/baseline_row.sh, tools/llm-bench/replay/tests/test-gate.sh, tools/llm-bench/replay/tests/test-manifest.sh, "#4220", "#3893"]
paths: [tools/llm-bench/replay/gate.sh, tools/llm-bench/replay/tests/test-gate.sh, tools/llm-bench/replay/run_round.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1c36ae1f kb-tools-batch3
status: draft
---

gate.sh takes two flat JSON rows as arguments `<baseline.json> <candidate.json>`. The candidate row must have g_identical (boolean), t_median_toks (number) and q_pass (number); the baseline row must have t_median_toks and q_pass. jq -e type checks run before any value is read. The verdict is three gates in order: candidate g_identical is true; candidate t_median_toks (tokens per second, higher is better) is at most RSI_T_TOL_PCT percent (default 2) below the baseline; candidate q_pass is at most RSI_Q_TOL (default 1) below the baseline. A row's noise_floor_pct is optional and type-checked, but no gate reads it. The comparisons are awk float math with values passed via -v. Rollback is a normal verdict: the script exits 0 for both keep and rollback. stdout line 1 is exactly keep or rollback; line 2 starts with reason:. Exit 2 is for a usage error, missing file, invalid JSON, a wrong-typed field or a non-numeric tolerance, with the message on stderr. Its tests are standalone bash scripts next to the tool under tools/llm-bench/replay/tests/ (test-gate.sh, test-manifest.sh): mktemp fixtures, case and fail counters, exit with the fail count, and no runner registers them; run one directly with bash tools/llm-bench/replay/tests/test-gate.sh. run_round.sh (same directory) takes <manifest.jsonl> <out.json>: exit 2 on usage error, missing manifest or bad line; exit 7 when RSI_BENCH_CMD is unset or empty. Lines are JSON {class: G|T|Q, prompt_file}; G and T run 3 times, Q once. The bench is invoked as one word plus the prompt path; its stdout is parsed as key=value lines out=, toks=, pass= (first per run). Its row is compact JSON {g_identical, t_median_toks, q_pass}, the shape gate.sh consumes.

What g_identical does not prove: run_round.sh compares a G prompt's 3 outputs with each other only, never with a recorded baseline stream, so a candidate whose 3 runs drift together away from production still passes. To claim token identity against the baseline, record its streams and diff them. A baseline row is built from two or more round rows by `baseline_row.sh` (same directory): median t_median_toks and q_pass, plus noise_floor_pct from the `noise_floor:` line of `noise_floor.sh` (not its `threshold:` line). The header comments of both scripts still describe a floor-widened threshold that gate.sh no longer applies. `baseline.sh` writes a version record, not a gate row.
