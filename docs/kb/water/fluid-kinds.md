---
id: water.fluid-kinds
title: Fluid kinds: fluids.txt, buckets, lava and the lava-meets-water rule
kind: subsystem
area: water
topics: [fluids, kinds, lava, bucket, data]
sources: [src/engine/fluid.h:Fluid::Kind, src/engine/fluid.cpp:Fluid::LoadKinds, src/engine/fluid.cpp:Fluid::BucketKind, src/engine/fluid.cpp:CrustLava, src/engine/fluid.cpp:KindFriction, resources/data/fluids.txt, src/engine/terraintool.cpp, "docs/notes/decisions.md Generic fluids 2026-11-12", "#1469", "#2291"]
paths: [src/engine/fluid.h, src/engine/fluid.cpp, resources/data/fluids.txt, src/engine/terraintool.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 fa7f157d water-session
status: reviewed
---
**One model, a table of kinds.** `resources/data/fluids.txt`, one line a kind, `|`-separated:
`id | name | r,g,b | opacity | glow | viscosity | min spread | bucket item and count`, optionally followed by
` | absorb r,g,b | foam r,g,b` (the water.fs tint, #4179). The kind number is the line's
order; up to 8 kinds (3 flag bits). The `water` line replaces kind 0, others are appended. On staging:

| kind | id | viscosity | min spread (/255 m) | bucket |
|---|---|---|---|---|
| 0 | `water` | 5 | 10 | `- 0` (the water bucket) |
| 1 | `crude_oil` | 9 | 16 | `crude_oil 4` (a raw item) |
| 2 | `essence` | 4 | 8 | `- 0` (reserved, #1254: nothing pours or scoops it yet) |
| 3 | `lava` | 50 | 40 | `lava_bucket 1` |

- viscosity: sideways flow per step = difference / viscosity; friction follows it (`KindFriction`). `LoadKinds` raises
  a viscosity under 4 to 4 with a warning: the GPU kernel conserves volume only from 4 up.
- min spread: films thinner than this stay put (and then dry, see `water.fluid-step`).
- `Fluid::LoadKinds(path)` runs once at startup (`src/space/main.cpp`); water alone if the file is missing.
  `Fluid::KindByName(id)` returns -1 if unknown. Look a kind up by name; do not hard-code "lava is 2".
- The file's own comment "No bucket yet" on lava is stale.

**API.** `Fluid::Take(body, local, m3, radius, kind)` and `Fluid::Pour(body, local, m3, kind)`; `FluidAt(..., kind)`,
`KindAt` (the most plentiful non-water kind near a point, or -1). Water volumes: `WaterAt`.

**Buckets.** One bucket = 1 m^3. `Fluid::BucketKind(item)`: "water_bucket" -> 0; a kind whose bucket item ends in
"_bucket" -> that kind; anything else -> -1. `src/engine/terraintool.cpp` scoops when `Fluid::Take(..., 1.0f, 1.5f,
kind)` returns at least 0.5 m^3 and pours the kind the bucket holds. Crude oil is still scooped as 4 raw `crude_oil`
items (the bucket-only ruling is not applied to oil: `water.decision-bucket-only`).

**Lava + water.** Done on the host, not in the kernels (no parity risk): `CrustLava` (called first in `Fluid::Update`)
scans the published snapshot every 0.5 s of **wall time** (`GetTime()`), finds cells of the kind named "lava" with a
face neighbour holding at least a film limit of water (`kindMinSpread[0]`), and applies up to 24 terrain edits a pass
that fill the cell with `VoxelMaterial::Basalt` (radius 0.55 cell). The ruling on #1469 says "a new Obsidian terrain
material"; `obsidian` exists only as an item and an ore (`resources/data/items.txt`, `ores.txt`), not as a
`VoxelMaterial`. Basalt is the placeholder until that material exists (`water.decision-bucket-only`). The wall-clock
scan is a trap for tests: `water.gotcha-crust-lava-wall-clock`.

**Drawing.** Water keeps its own look (`fluidColors[0].a = 0`); other kinds use their colour, opacity and glow. The tint is per-kind data too (#4179): `Kind::absorb`/`Kind::foam` from the optional columns, bound as `fluidAbsorb[8]`/`fluidFoam[8]`; a line without them keeps the `LoadKinds` defaults (the constants water.fs used to hard-code).

Not built: heat damage from fluid lava, generated lava bodies (#1469). The heat in `src/space/survival.cpp` is the
volcano's `VoxelMaterial::Lava` crust underfoot (#1591), a terrain material, not this fluid kind.
Adding a kind: `water.recipe-new-fluid-kind`.

Do not: add per-fluid code paths (one model: ruling 2026-11-12); reorder or insert lines in fluids.txt (saves store
the kind number, see `water.contract-saves`); let kinds mix (`water.kinds-never-mix`).
