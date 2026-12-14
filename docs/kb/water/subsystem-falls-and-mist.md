---
id: water.subsystem-falls-and-mist
title: Falls and mist: the waterfall sheets, their mist and spray, and where fall water is not a drawn surface
kind: subsystem
area: water
topics: [rendering, particles, rivers, falls]
sources: [src/space/waterfalls.cpp:Waterfalls_Update, src/space/waterfalls.cpp:PowerOf, src/engine/waterfield.cpp:ChunkSampler::surface, src/space/main.cpp, "#612", "#614", "#641", "#1242", "#4179"]
paths: [src/space/waterfalls.cpp, src/space/waterfalls.h, src/engine/waterfield.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-14 f7db6968 kb-water-fixups-4179
status: draft
---

**Falls and mist: the visual layer over the river network.**

- `Waterfalls_Update` (waterfalls.cpp:78, called every frame from main.cpp:11726) picks the falls of the body's
  `RiverNetwork` within kFarRange (2500 m) of the camera, re-picked every 0.5 s (nextPick), nearest first: at most
  kMaxNear (24) animated plus kMaxFar (96) static sheets; `Waterfalls_Draw3D` draws them with waterfall.vs/fs and a
  plunge-pool foam disc (#612, #614, #641).
- Mist and spray: `Waterfalls_Update` is the only fall-mist/spray emitter. Every 0.12 s (nextMist) it bursts
  `ParticleKind::Smoke` mist and `ParticleKind::Splash` spray at the foot of each fall whose foot is within
  kMistRange (150 m) of the camera, scaled by `PowerOf` (#614): 0 for a 2 m drop of a 1 m stream, 1 for a 20 m drop
  of a 14 m-wide river; mist needs power > 0.15. Other Smoke and Splash bursts come from elsewhere (ambience.cpp,
  terraintool.cpp, main.cpp; fishing.cpp's local `Splash()` emits a water-coloured Dust), so particle kind alone
  does not find fall effects.
- The roar: up to kSounding (3) audio emitters on the nearest sounding falls within 220 m (#1242, Audio_V2,
  bed_waterfall).
- Fall water is not a drawn surface: `ChunkSampler::surface` (waterfield.cpp:245) does not run a surface over a
  ledge - the cell below open is "falling, not lying there" (waterfield.cpp:270) - the visible fall is these
  sheets, driven by `RiverNetwork::Fall`, not by the water surface (#4179 tracks seeing water actually fall with
  velocity, mist and foam).
- `RAYLIBGAME_WATERFALLS=0` turns the whole system off (A/B, read once, waterfalls.cpp:80).
