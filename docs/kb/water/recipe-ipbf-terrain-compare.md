---
id: water.recipe-ipbf-terrain-compare
title: Compare S0 cells with IPBF particles on a custom bed
kind: recipe
area: water
topics: [ipbf, swe, scenarios]
sources: [tests/scenarios/water_contact_spots.cpp, "src/engine/ipbf_solver_test.cpp:IpbfTerrain.SlopedPoolContact", src/engine/ipbf_terrain.h]
paths: [tests/scenarios/water_contact_spots.cpp, src/engine/ipbf_solver_test.cpp, src/engine/ipbf_terrain.h, src/engine/ipbf_solver.cpp, src/engine/swe_scenes.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kbw-set-4
status: draft
---
1. Copy `tests/scenarios/water_contact_spots.cpp` (`Spot`, `MakeRig`, `DefineContact`): an `Ipbf::Heightfield` bed.
2. S0: rock where the cell centre is below the bed, then `fillToLevelUm`.
3. IPBF: an `Ipbf::Domain` with the same solids and `sdf = MakeHeightfieldSdf(hf)`; seed particles where
   sdf >= 0.5 `kSpacing`.
4. Gap metrics `ContactGap` / `GapStats` are in `src/engine/ipbf_terrain.h`.

`Ipbf::SceneE` has no sdf hook (`SceneE::Make()` returns a fixed domain). For its waterfall on another bed, take
`Make()`'s domain, set `sdf`, and repeat the pool seeding and inflow of `SceneE::SceneE` / `SceneE::step` (as
`IpbfTerrain.SlopedPoolContact` does). S0's twin is `swe::MakeScene('E')`.

Source: tests/scenarios/water_contact_spots.cpp:42-52, 105-140; src/engine/ipbf_solver_test.cpp:885-920;
src/engine/ipbf_solver.cpp:979-1047; src/engine/ipbf_terrain.h:14-32.
