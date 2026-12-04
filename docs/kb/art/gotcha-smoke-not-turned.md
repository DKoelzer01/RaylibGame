---
id: art.gotcha-smoke-not-turned
title: Chimney smoke does not turn with a .glb machine's facing (#2685 open; its fix was written but never reached staging)
kind: gotcha
area: art
topics: [machines, smoke, facing, particles]
sources: [src/space/machinemodels.cpp:Machine_SmokePoints, src/space/machinemodels.cpp:Stacks, src/space/machinemodels.cpp:StacksAll, src/space/machinemodels.cpp:Machines_SubmitArt, src/space/ambience.cpp, "#2685", "PR #2678", "commit 6a1f7d34 on origin/art-2672-early-parts"]
paths: [src/space/machinemodels.cpp, tests/scenarios/visual_art_early_parts.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 0f04f969 Art
status: reviewed
---
Symptom: a kiln, coke oven, blast furnace, boiler or steam macerator drawn by its `.glb` and turned from the default
facing has its chimney on one corner and its smoke over another (about 0.3 m off on a kiln).

Cause: `Machine_SmokePoints` adds the chimney offsets (`StacksAll` through `Stacks`, plot axes from the floor
centre) to `s.floorPlot` unturned. The `.glb` yaws with the part's front (`Machines_SubmitArt`); the smoke does not.
A code-drawn chimney does not turn, so code-drawn machines are right.

Status (Art, 2026-12-04): **not fixed on staging.** The fix is commit 6a1f7d34 on `origin/art-2672-early-parts`
(the turn, plus a turned-kiln check in `visual/art-early-parts`); it missed the merge of PR #2678, whose body
describes it (`art.gotcha-commit-after-merge`). #2685 is Ready again.

What to do: cherry-pick that commit into a new PR, or redo it: only when `PartArt` draws the part, turn the offset by
the spot's front (plot = x*R + z*F, F = `s.f.front`, R = (F.z, 0, -F.x)). A model's chimney sits at `StacksAll`'s
offsets in plot terms.
