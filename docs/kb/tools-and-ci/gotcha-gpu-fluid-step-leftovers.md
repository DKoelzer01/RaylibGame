---
id: tools-and-ci.gotcha-gpu-fluid-step-leftovers
title: The GPU fluid scenarios step is gone; its leftover log references in selfhosted.yml are inert
kind: gotcha
area: tools-and-ci
topics: [ci, runner, fluid, scenarios]
sources: [".github/workflows/selfhosted.yml", "tools/ci/mark_failures.sh", "src/space/scenario.cpp", "#3993", "#3987", "#3537"]
paths: [".github/workflows/selfhosted.yml", "tools/ci/mark_failures.sh"]
confidence: code-verified
supersedes: []
verified: 2026-12-13 8d1bcd14 Tools and CI
status: draft
---
The linux-gpu job's "GPU fluid scenarios" step was removed (#3993, part of #3987). Its log references still exist in
.github/workflows/selfhosted.yml - the job's rm -f cleanup list, the mark_failures.sh arguments of the Failures step,
the GPU artifact upload's path list - and are inert: tools/ci/mark_failures.sh skips any argument that is not an
existing file or folder, and no step writes those logs any more.

Scenario-selection consequence: scenarios flagged needsGpuFluid (src/space/scenario.h; the GPU twins of
fluid/column-records and water/height-surface, GpuFluidFilterKeeps in scenario.cpp) have no GPU runner step, and the
cpu job leaves them out via RAYLIBGAME_SCENARIO_GPU_FLUID=skip (#3537); their -cpu twins still run.

The GPU fluid sim itself is deleted (#4907, PR #4925), so the flag is now a filter with nothing GPU behind it.

Do not report these leftovers as bugs; do not re-add the step without a user decision.
