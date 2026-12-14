---
id: water.subsystem-falls-and-mist
title: Falling water: baked river fall sheets vs simulated density columns; mist only from the baked ones
kind: subsystem
area: water
topics: [waterfalls, mist, particles, rendering, rivers]
sources: [src/space/waterfalls.cpp:Waterfalls_Update, src/engine/rivers.h:Fall, src/engine/particles.cpp, "#641", "#614", "#1242", "#1126", "#2581", "#2140"]
paths: [src/space/waterfalls.cpp, src/engine/particles.cpp, src/engine/particles.h, src/engine/rivers.h]
confidence: code-verified
supersedes: []
verified: 2026-12-14 123426a8 kb-water-cards
status: draft
---
**A fall has two representations.**
- Baked: a `RiverNetwork::Fall` (rivers.h) is drawn by `Waterfalls_Update` (waterfalls.cpp) as a parabolic-arc
  sheet - launch speed `kThrow`, camera-distance LOD (`kNearRange`/`kStaticRange`/`kFarRange`), foam (#641), splash
  audio (#1242), intensity from `PowerOf` (#614). It ignores the sim.
- Simulated: free-fall water is a static density slab - `WaterField::surface()` reports "not over a ledge", the
  mesher builds the column (`MeshChunkWater`, voxel.cpp), `Brick::flow` is horizontal-only and water.fs foam keys
  off horizontal speed. A dam break or spring on a ledge falls as a still, dark column.
**Mist and spray** live in the particle pool (particles.h/.cpp): fixed size (`kMax`, oldest replaced), body-local,
main-thread; kinds `Smoke` (mist) and `Splash` (spray); near-camera fade (#1126); drawn late (#2581);
`Particles_Count`/`Particles_DrawnCount` (#2140). The only emitter is `Waterfalls_Update` (cadence `nextMist`,
range `kMistRange`, `PowerOf` intensity, audio #1242): a simulated fall emits nothing.
