---
id: tools-and-ci.invariant-step-timeout-fits-job
title: A scenario step's timeout-minutes must fit inside its job's timeout-minutes budget
kind: invariant
area: tools-and-ci
topics: [ci, runner, scenarios]
sources: [".github/workflows/selfhosted.yml", "#3408"]
paths: [".github/workflows/selfhosted.yml"]
confidence: code-verified
verified: 2026-12-13 8d1bcd14 Tools and CI
status: draft
---
In .github/workflows/selfhosted.yml both jobs and their steps carry timeout-minutes, and the linux-gpu job's budget is
tier-dependent (a smaller cap on the affected tier, a larger one otherwise; #3408). When a step's timeout is raised or
a step is added, the sum of the worst-case timeouts of all steps before it plus the new step timeout must stay under
the job's timeout-minutes, or the job cap kills the step first and the raised value never takes effect.

A step timeout is a backstop only: the scenario harness's own per-scenario timeouts still end a hung scenario inside
the step, so raising it does not hide a hang beyond the added minutes.

Never restate the numbers here: read them at the timeout-minutes lines of selfhosted.yml.
