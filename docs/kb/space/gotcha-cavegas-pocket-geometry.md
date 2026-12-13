---
id: space.gotcha-cavegas-pocket-geometry
title: CaveGas_InPocket's layer rule: a methane pocket ignites from above its centre line, a CO2 one from below
kind: gotcha
area: space
topics: [cave-gas, methane, co2, survival]
sources: [src/space/cavegas.cpp:CaveGas_InPocket, src/space/cavegas.cpp:CaveGas_Update, src/space/cavegas.h:CaveGasStats, src/space/cavegas.h:CaveGas_TestAdd]
paths: [src/space/cavegas.cpp, src/space/cavegas.h]
confidence: code-verified
supersedes: []
verified: 2026-12-13 kb-progression-terrain-cards-3893d
status: draft
---
**Symptom.** Two pockets of the same radius ignite from opposite sides: a methane pocket ignores ignition points near its floor, a CO2 pocket near its ceiling.

**Cause.** `CaveGas_InPocket` (src/space/cavegas.cpp) admits a point only inside the pocket's sphere AND by a layer rule on `h = Dot(local - centre, p.up)`: CO2 (heavy) takes `h < kLayer * p.radius` - its gas lies below centre + kLayer r; methane (light) takes `h > -kLayer * p.radius` - above centre - kLayer r. `kLayer`, `kBurnTime` and `kBlastWindow` are named constants in cavegas.cpp. Ignition (`CaveGas_Update`) tests the player's head and the scanned flames through the same `CaveGas_InPocket`; who ignites and what replicates: `space.gotcha-cavegas-blast-replication`.

**Snapshot for scenarios and tests.** `CaveGas_Stats()` (cavegas.h) returns `CaveGasStats` - `pockets`, `blasts` (incremented per blast), `puffs`, `warnKind`, `warnDist`, `edgeDist`, `hissing`. `CaveGas_Reset()` clears a world's pockets, and `CaveGas_TestAdd(const Planetoid&, const CaveGasPocket&)` injects one. Assert on `blasts` after a scripted ignition, not on fx.
