---
id: art.gotcha-smoke-not-turned
title: Chimney smoke does not turn with a .glb machine's facing (#2685 open; the fix claimed in PR #2678 is not on staging)
kind: gotcha
area: art
topics: [machines, smoke, facing, particles]
sources: [src/space/machinemodels.cpp:Machine_SmokePoints, src/space/machinemodels.cpp:Stacks, src/space/machinemodels.cpp:StacksAll, src/space/machinemodels.cpp:Machines_SubmitArt, "#2685", "PR #2678"]
paths: [src/space/machinemodels.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 e4296734 art-verify
status: draft
---
Symptom: a kiln, coke oven, blast furnace, boiler or steam macerator drawn by its `.glb` and placed facing anything
but the default has its chimney on one corner and its smoke rising from another.

Cause: `StacksAll` gives chimney offsets in plot axes from the floor centre. `Machine_SmokePoints` takes them through
`Stacks` (drops chimneys with no room above) and adds them to `s.floorPlot` unturned. The `.glb` yaws with the part's
front (`Machines_SubmitArt`), so its baked chimney moves and the smoke does not.

Do not trust the tracker: #2685 carries `fixed in open PR`, and merged PR #2678 says it turns the offsets and checks
a turned kiln in `visual/art-early-parts`. Staging e4296734 has neither the turn nor any smoke check.

What to do: turn the offset by the spot's front (F = `s.f.front`, R = (F.z, 0, -F.x), the issue's formula) only when
`PartArt` draws the part; code-drawn chimneys do not turn.
