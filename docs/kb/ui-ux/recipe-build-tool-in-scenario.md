---
id: ui-ux.recipe-build-tool-in-scenario
title: "Recipe: place parts through the build tool in a scenario"
kind: recipe
area: ui-ux
topics: [scenarios, building, input]
sources: ["tests/scenarios/build_ladder_stack.cpp", "src/space/buildtool.cpp:BuildTool_Update", "#1640"]
paths: [tests/scenarios/build_ladder_stack.cpp, src/space/buildtool.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 c397ab50 coordinator-22
status: draft
---
Pattern (tests/scenarios/build_ladder_stack.cpp): `s.world = ScenarioWorld::Sandbox`, wait for `c.T >= 1.0 && WorldIdle()`, set `terrainTool.creative = true`.
- Aim with `c.camera(eye, target, up)` in body-local points and give it one frame; the build tool aims from that camera.
- The game's own update turns the build tool off while flying, so before each call set `buildTool.active = true` and `buildTool.part` again, then `PlayerInput in; in.press(Act::Secondary); BuildTool_Update(c.world, in, true);`.
- `BuildTool_AimPlacement(&newOrigin, &origin)` (returns the aimed plot, null for a new one) and `BuildTool_AimOrient()` tell what was aimed at; check the result with `plot->partAt(cell)`.
