---
id: tools-and-ci.gotcha-too-large-agent-variance
title: code_worker too_large near the cap can be agent variance, not a spec change
kind: gotcha
area: tools-and-ci
topics: [code_worker, specs, ci]
sources: ["tools/llm-bench/run.sh", "tools/llm-bench/worker.sh", "tools/llm-bench/replay/loop_a.sh", "job 20261215-110538465-9981", "job 20261215-111616314-ec4e", "#3893", "#4220"]
paths: [tools/llm-bench/run.sh, tools/llm-bench/worker.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-16 e3a757f9 lw23-kb-card-1548
status: draft
---
A code_worker job ending too_large does not imply the spec grew. The cap counts the agent's diff, not the spec: run.sh:99 sums added+deleted lines from `git diff --numstat` into lines_changed, worker.sh:11 sets MAX_LINES=300 and worker.sh:225 marks too_large when lines_changed > MAX_LINES, so a more verbose implementation of the same spec (extra comments, temp files) can cross the cap. Evidence: job 20261215-110538465-9981 passed at 260 lines; job 20261215-111616314-ec4e ended too_large at 302 lines, same byte-identical 4,868-character spec (unverified: from the proposal record) (batches rsi-loop-a-slice4-fix-339 and rsi-loop-a-slice4-fix2-339, replay driver tools/llm-bench/replay/loop_a.sh, #4220 slice 4). What to do: when the spec is unchanged, resubmitting it verbatim is a valid retry; the durable fix is pinning a tighter output shape (e.g. 'keep the script under ~260 lines') in the spec. A too_large chunk applies nothing and is recorded left out of its batch (worker.sh:242, worker.sh:273).
