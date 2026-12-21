---
id: tools-and-ci.contract-scenario-skip-verdict
title: "Scenario verdicts are free strings; SKIP is a third non-failing outcome on software renderers (#4964)"
kind: contract
area: tools-and-ci
topics: [scenarios, verdicts, ci, gpu]
sources: [src/space/scenario.cpp:SoftwareRendererSkips, src/space/scenario.cpp:Scenario_Frame, src/space/scenario.cpp:Scenario_Shutdown, src/space/scenario.cpp:RunMany, "kb proposal 1956", "#4964"]
paths: [src/space/scenario.cpp, tests/scenarios/visual_mana_field.cpp, tests/scenarios/visual_translucent_glass.cpp, tests/scenarios/visual_contact_shadows.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-20 a730d9d2 kb-tools-ci-cards-1221
status: draft
---
The scenario runner has no verdict enum: Finish(verdict, reason) (src/space/scenario.cpp) stores any string and ResultsJson writes it as "verdict" in results.json. Every consumer that parses verdict strings must handle a new value (tools-and-ci.failure-marking).

SKIP (#4964) is a third, non-failing outcome: SoftwareRendererSkips(renderer, def) matches GL_RENDERER case-insensitively (casing varies: LLVMPIPE, SwiftShader) for llvmpipe, softpipe, swiftshader or "software rasterizer"; when it matches, a scenario named perf/* or tagged "gpu-only" ends with verdict SKIP, reason "software renderer" - its numbers on a software rasterizer are meaningless, not a failure. The check runs once, in Scenario_Frame when the world is ready, right after R.gpu = GL_Caps().renderer.

Exit code and counting: Scenario_Shutdown returns 0 for PASS or SKIP (1 for any other verdict) - the older card tools-and-ci.gotcha-exit-code-gates-scenario-verdict predates SKIP. RunMany (the multi-scenario driver) counts a SKIP child as neither passed nor failed and prints `scenario: === NAME SKIP in N s`.

The "gpu-only" tag marks fill-heavy visual scenarios: visual/mana-field, visual/translucent-glass, visual/contact-shadows. The tag appears in no workflow or CI script. TEST(ScenarioGpuSkip, Predicate) (the RAYLIBGAME_UNIT_TESTS block in src/space/scenario.cpp) pins the predicate: a hardware or empty renderer skips nothing.

Tests: none - docs-only card; test_cmd is the envelope's build-only gate, so spec_lint's no-test and test_cmd warnings are deliberate.
