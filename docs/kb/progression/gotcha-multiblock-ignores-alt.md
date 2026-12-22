---
id: progression.gotcha-multiblock-ignores-alt
title: A structure runs an alternate only when chosen, and the E key cannot choose it
kind: gotcha
area: progression
topics: [multiblocks, recipes, caches]
sources: [src/engine/factory.cpp:MbStart, src/engine/factory.cpp:TickPlot, resources/data/machine_recipes.txt, resources/data/multiblocks.txt, "#2072", "#1429", "#3005", src/engine/factory.cpp:Factory::SetAlt, src/space/buildtool.cpp:TeamAltsFor]
paths: [src/engine/factory.cpp, resources/data/machine_recipes.txt, resources/data/multiblocks.txt, src/space/buildtool.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 42c3d624 kb-review-set-B
status: draft
---
`MbStart` (src/engine/factory.cpp) makes two passes over the structure machine's rows: first the rows of the alternate
chosen on the controller (`r.alt == c.alt`), then the base rows (`alt < 0`) as fallback. Another alternate's rows never
run, so an `alt` row for `coke_oven`, `macerator` or `boiler` is safe and needs no base-row workaround (#3005 fixed).
`Factory::SetAlt` accepts a formed controller and checks the structure machine's rows. Test:
`Factory.AStructureRunsItsChosenAlternateOnlyWhenChosen`.

**Trap.** The in-game choice is the E key in `buildtool.cpp`, which asks `TeamAltsFor(machineAim.type)`; for a controller
that type is `MbController`, which has no recipe rows, so no alternate is offered (read from the code, not run).
