---
id: water.gotcha-soak-dry-no-cpu-pin
title: "water/soak-dry does not pin FLUID_CPU: CI verdicts mix the CPU and GPU fluid paths and carry no held percentages"
kind: gotcha
area: water
topics: [fluids, soak, scenarios, ci]
sources: [tests/scenarios/water_soak_dry.cpp, src/engine/fluid.cpp:kGpuSubstepSeconds, ".github/workflows/selfhosted.yml", "#3681"]
paths: [tests/scenarios/water_soak_dry.cpp, .github/workflows/selfhosted.yml]
confidence: code-verified
supersedes: []
verified: 2026-12-17 d1cae81e lw23-kb-card-1702
status: draft
---
**Obsolete (12-19, #4907):** the GPU fluid sim and `kGpuSubstepSeconds` are deleted and FLUID_CPU no longer selects anything; water is CPU only (`water.cpu-only-fluid-sim`), so there is no path to pin and no GPU/CPU mix in a verdict. Kept only for the #3681 soak numbers (taken on the CPU path, soil 45%, rock 71% held).

Historical text: water/soak-dry (tests/scenarios/water_soak_dry.cpp) sets only RAYLIBGAME_SOAK=1 and RAYLIBGAME_SPAWN_SCORE=0 in its env, never FLUID_CPU, so it runs on whichever fluid path the environment gives: GPU compute when available (default), else the CPU fallback (water.switch-fluid-cpu). The runner's extra GPU job selects tag:fluid scenarios with pictures, and this scenario is tagged fluid, so hosted PASS verdicts say nothing about which path ran. A verdict also never carries the metric lines the SOAK-default decision needs: "water over the soil patch at 60 s (L of the 25 L pour)" and the rock one. The GPU path runs twice the CPU's substeps (kGpuSubstepSeconds), so its soak rate is not assumed equal to the CPU measurement (#3681: soil 45%, rock 71% held, taken with FLUID_CPU=1). A default-flip decision needs an explicit-path run whose log shows "Fluid: GPU compute" or "Fluid: CPU (no compute)" and quotes both metric lines.
