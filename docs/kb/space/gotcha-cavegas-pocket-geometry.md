---
id: space.gotcha-cavegas-pocket-geometry
title: "CaveGas_InPocket's layer rule: methane fills the upper part of a pocket's sphere, CO2 the lower"
kind: gotcha
area: space
topics: [cave-gas, methane, co2, survival]
sources: [src/space/cavegas.cpp:CaveGas_InPocket, src/space/cavegas.cpp:CaveGas_Update, src/space/cavegas.h:CaveGasStats, src/space/cavegas.h:CaveGas_TestAdd]
paths: [src/space/cavegas.cpp, src/space/cavegas.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 46de9de1 coordinator-15 fact-check
status: draft
---
**Symptom.** A methane pocket has no gas at the bottom of its sphere (a flame there does not ignite it), a CO2 pocket none at the top (no haze there; the suit warning still shows, as `CaveGas_Update`'s edge distance is 0 anywhere inside the sphere).

**Cause.** `CaveGas_InPocket` (src/space/cavegas.cpp) admits a point only inside the pocket's sphere AND by a layer rule on `h = Dot(local - centre, p.up)`: CO2 (heavy) takes `h < kLayer * p.radius` - its gas lies below centre + kLayer r; methane (light) takes `h > -kLayer * p.radius` - above centre - kLayer r. `kLayer`, `kBurnTime` and `kBlastWindow` are named constants in cavegas.cpp. Ignition (`CaveGas_Update`, authority only) tests the local player's head (torch held), the scanned placed torches and campfires, and a joined player's head (torch held) through the same `CaveGas_InPocket`. The local head and placed flames are not tested while the authority's local player is dead or has no nearest body (or one without a `PlanetField`, with no test pockets), as `CaveGas_Update` returns first; a joined player's head is tested before that return (#5567); placed flames are tested only against pockets near that player. Who ignites and what replicates: `space.gotcha-cavegas-blast-replication`.

**Snapshot for scenarios and tests.** `CaveGas_Stats()` (cavegas.h) returns `CaveGasStats` - `pockets`, `blasts` (incremented per blast), `puffs`, `warnKind`, `warnDist`, `edgeDist`, `hissing`. `CaveGas_Reset()` (a new world) clears the burnt and the injected test pockets, and `CaveGas_TestAdd(const Planetoid&, const CaveGasPocket&)` injects one. Assert on `blasts` after a scripted ignition, not on fx.
