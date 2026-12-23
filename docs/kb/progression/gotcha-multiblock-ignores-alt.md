---
id: progression.gotcha-multiblock-ignores-alt
title: A multiblock runs a cache alternate row only when its controller chose that alternate
kind: gotcha
area: progression
topics: [multiblocks, recipes, caches]
sources: [src/engine/factory.cpp:MbStart, src/engine/factory.cpp:TickPlot, src/engine/factory.cpp:SetAlt, src/space/buildtool.cpp:TeamAltsFor, resources/data/machine_recipes.txt, resources/data/multiblocks.txt, "#2072", "#1429", "#3005"]
paths: [src/engine/factory.cpp, resources/data/machine_recipes.txt, resources/data/multiblocks.txt, src/space/buildtool.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 ce0e85ca kb-batch-11
status: reviewed
---
**Was the trap (#3005, fixed).** `MbStart`, which starts a formed structure's jobs, used to start an `alt <id>` row of
`machine_recipes.txt` whether or not the alternate was chosen.

**Now.** `MbStart` makes two passes over the structure machine's rows. Pass 0 starts only rows of the alternate the
controller chose (`c.alt >= 0 && r.alt == c.alt`); pass 1 starts only base rows (`r.alt < 0`). Within a pass the first
row in table order whose pooled inputs and output room fit starts. A non-chosen alternate's rows never run, and base rows
are the fallback when the chosen alternate's inputs are short. A single machine's test is `r.alt < 0 || r.alt == m.alt`
(`TickPlot`).

**Choosing.** `Factory::SetAlt` accepts a formed structure's controller and checks the id against the rows of the
structure's machine (`m.mbMachine`); an unformed controller keeps its own type, which has no rows. An `alt` row for a
structure machine (`coke_oven`, `macerator`, `boiler`) is therefore safe without a base-row workaround.

**Trap.** The in-game choice is the E key in `buildtool.cpp`, which asks `TeamAltsFor(machineAim.type)`; for a controller
that type is `MbController`, which has no recipe rows, so no alternate is offered (read from the code, not run).

**Guard.** `Factory.AStructureRunsItsChosenAlternateOnlyWhenChosen`.
