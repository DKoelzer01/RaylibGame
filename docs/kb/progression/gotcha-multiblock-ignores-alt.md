---
id: progression.gotcha-multiblock-ignores-alt
title: A multiblock starts cache alternate rows without the alternate being chosen
kind: gotcha
area: progression
topics: [multiblocks, recipes, caches]
sources: [src/engine/factory.cpp:MbStart, src/engine/factory.cpp:TickPlot, resources/data/machine_recipes.txt, resources/data/multiblocks.txt, "#2072", "#1429", "#3005"]
paths: [src/engine/factory.cpp, resources/data/machine_recipes.txt, resources/data/multiblocks.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b5be3c6c Progression
status: reviewed
---
**Trap.** A single machine runs an `alt <id>` row of `machine_recipes.txt` only when that alternate is chosen for it
(`TickPlot`: `r.alt < 0 || r.alt == m.alt`). `MbStart`, which starts a formed structure's jobs, has no such test: it
takes the first row of its `machine`, in table order, whose inputs are in the hatches and whose outputs fit, alternate
or not.

**Why nothing shows today.** The only alternate on a structure's machine is `coke_oven ... alt packed_coke` (5 coal);
the base row (2 coal) comes first and always fits when the alternate does. Read from the code, not run.

**Symptom after a data change.** An alternate whose inputs differ from every base row of `coke_oven` or `macerator` runs in every structure.

**What to do.** Bug #3005 (MbStart starts alternate rows without the alternate being chosen). Until it is fixed, do not
add an `alt` row for a machine a structure runs (`coke_oven`, `macerator`, `boiler`) unless a base row with a subset of its inputs comes first.
