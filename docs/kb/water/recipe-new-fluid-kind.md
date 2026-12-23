---
id: water.recipe-new-fluid-kind
title: How to add a fluid kind (data first, no new code path)
kind: recipe
area: water
topics: [fluids, kinds, data, bucket, recipe]
sources: [resources/data/fluids.txt, src/engine/fluid.cpp:Fluid::LoadKinds, src/engine/fluid.cpp:Fluid::BucketKind, src/space/itemicons.cpp, tests/scenarios/fluid_lava_spread.cpp, tests/scenarios/fluid_lava_bucket.cpp, "docs/notes/decisions.md Generic fluids (user, 2026-11-12)", "#1469"]
paths: [resources/data/fluids.txt, resources/data/items.txt, src/engine/fluid.cpp, src/engine/terraintool.cpp, src/space/itemicons.cpp]
confidence: doc-derived
supersedes: []
verified: 2026-12-22 9d9b1628 kb-factcheck-water2
status: reviewed
---
Lava (#1469) is the worked example. Read `water.fluid-kinds` and `water.kinds-never-mix` first.

1. **Append one line** at the end of `resources/data/fluids.txt`:
   `id | Name | r,g,b | opacity | glow | viscosity | min spread | bucket item and count`. Never insert or reorder:
   saves store the kind number, its position (`water.contract-saves`). At most 8 kinds; 4 are taken.
2. **Pick the numbers from the existing rows:** viscosity 4 or more (lower is raised to 4; water 5, lava 50); min
   spread in cell fill units, 1/255 of a cell, ~1 mm at 0.25 m cells (water 10, lava 40). Mark guessed values GUESS in
   the comment above the line.
3. **Bucket (the user's ruling: fluids are carried only in a bucket, `water.decision-bucket-only`):** name the bucket
   item `<id>_bucket` with count 1. `Fluid::BucketKind` recognises a kind's bucket item ending in `_bucket`, and
   `TerrainTool_Bucket` (`src/engine/terraintool.cpp`) scoops and pours it. Check the input gates that call it: RMB in
   `TerrainTool_Update` and the off-hand key in `src/space/main.cpp` name bucket items by id. Add the item to
   `resources/data/items.txt` and its icon in `src/space/itemicons.cpp` (the `lava_bucket` line: a bucket filled with the
   kind's colour). `- 0` on a non-water kind = nothing scoops it (as `essence`).
4. **No kernel and no shader change.** The kernels move every kind by the same rules; `resources/water.fs` takes
   colour, opacity and glow from the kind table. If the kind seems to need its own rule, stop: that is a design
   question (one model, ruling 2026-11-12). An interaction between kinds goes on the host like `CrustLava`, not in the
   kernels.
5. **Tests:** a spread scenario with a water reference (copy `fluid/lava-spread`), a volume control
   (as `fluid/lava-water-control`), and a bucket scenario if it has a bucket (copy `fluid/lava-bucket`). Look the kind
   up with `Fluid::KindByName`.
6. **Other areas:** a new item touches Progression's item data; tell the coordinator if recipes or machines should
   use the fluid. A capture of the kind's look (the `capture` skill) goes in the PR.

Do not: give the fluid a raw item form (crude oil's `crude_oil 4` predates the ruling); hard-code the kind number
anywhere; reuse the reserved `essence` kind for something else (#1254).
