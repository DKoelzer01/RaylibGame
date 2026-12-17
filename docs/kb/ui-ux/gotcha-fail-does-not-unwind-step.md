---
id: ui-ux.gotcha-fail-does-not-unwind-step
title: c.fail() does not unwind the step lambda, so the code after it still runs
kind: gotcha
area: ui-ux
topics: [scenarios, testing, harness]
sources: ["src/space/scenario.cpp:ScenarioCtx::fail", "src/space/scenario.cpp:Scenario_Frame", "src/space/scenario.cpp:Finish", "#4032"]
paths: [src/space/scenario.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-uiux-cards-3893zn
status: draft
---
`ScenarioCtx::fail` (src/space/scenario.cpp) calls `Finish`, which sets the run's verdict and `R.finished` and prints the
verdict line; it does not interrupt the step that is running. `Scenario_Frame` reads `R.finished` only after `st.run(c)`
has returned, so every statement after a `c.fail()` in the same step lambda still executes, including statements after a
helper that called `c.fail`. A wait helper that fails on its own timeout must return a bool, and the step must return
before it touches the state the helper was guarding. A failed `c.check` ends nothing: `Record` only appends to `R.checks`
and returns the verdict, later steps run, and the pass or fail tally is taken from those checks when the last step
finishes. Related: `ui-ux.scenario-harness`.
