---
id: infrastructure.recipe-llmsched-unit-tests
title: Writing LlmSched unit tests: the LlmSchedTest fixture
kind: recipe
area: infrastructure
topics: [llm, tests, scheduler]
sources: [src/engine/llm/llm_sched.cpp, "#3122"]
paths: [src/engine/llm/llm_sched.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 ddcb6fa9 kb-review-6
status: draft
---
The scheduler tests live in the `RAYLIBGAME_UNIT_TESTS` block of `src/engine/llm/llm_sched.cpp`, as `TEST_F(LlmSchedTest, ...)`
(`PriorityOrder`, `ServeBenchRows`, `ChunkedPromptInterleaves`, and more).
1. The fixture's `SetUp` builds a tiny model: `Synth_Rbm(1, &buf, &err)`, `Rbm_Parse(buf.data(), buf.size(), false, &file, &err)`,
   `Llm_ModelLoad(file, &model, &err)`; members `buf`, `file`, `model`.
2. Drive the scheduler deterministically with the `RunAll` helper: a `StepOnce()`/drain loop that stops when `StepOnce()` is false.
3. Prompts use token ids like `10 + i` and `kLlmPathRef`. `LlmSched::Submit` numbers requests 1..N in submission order, so a
   result's class is `(res.id - 1) / requestsPerClass`.
Defaults to remember: `infrastructure.invariant-llmsched-defaults`.
