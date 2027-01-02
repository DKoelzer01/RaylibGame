---
id: water.subsystem-falls-and-mist
title: "Falls and mist: the waterfall sheets, their mist and spray, and where a water surface stops at a ledge"
kind: subsystem
area: water
topics: [rendering, particles, rivers, falls]
sources: [src/space/waterfalls.cpp:Waterfalls_Update, src/space/waterfalls.cpp:PowerOf, src/engine/waterfield.cpp:ChunkSampler::surface, src/space/main.cpp, "#612", "#614", "#641", "#1242", "#4179"]
paths: [src/space/waterfalls.cpp, src/space/waterfalls.h, src/engine/waterfield.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 9d9b1628 kb-factcheck-3893-g2
status: draft
---

**Falls and mist: the visual layer over the river network.**

- `Waterfalls_Update` (called from main.cpp every frame outside loading) picks the falls of the start body's
  `RiverNetwork` (`StartBody`: the scene's first object) within kFarRange (2500 m) of the camera, re-picked every 0.5 s
  (nextPick), nearest first: at most kMaxNear (24) within kStaticRange (420 m), kMaxNear + kMaxFar (120) in all.
  `Waterfalls_Draw3D` draws them with waterfall.vs/fs; within 420 m the sheet has the finer grid and a plunge-pool
  foam disc (#612, #614, #641).
- Mist and spray: `Waterfalls_Update` is the only fall-mist/spray emitter. Every 0.12 s (nextMist) it bursts
  `ParticleKind::Smoke` mist and `ParticleKind::Splash` spray at the foot of each fall whose foot is within
  kMistRange (150 m) of the camera, scaled by `PowerOf` (#614, 0..1 from drop and width; 1 for a 20 m drop of a
  14 m-wide river); mist needs power > 0.15 and is then drawn by chance, more often the higher the power. Other Smoke
  and Splash bursts come from elsewhere (ambience.cpp, terraintool.cpp, main.cpp and others; fishing.cpp's local
  `Splash()` emits a water-coloured Dust), so particle kind alone does not find fall effects.
- The roar: up to kSounding (3) audio emitters on the nearest sounding falls within 220 m (#1242, `Audio_Active()`:
  v2 with an open device; bed_waterfall).
- S0 (#6029): a fall whose lip is inside the S0 test spot's box (while drawn: on under S0, `RAYLIBGAME_FALLS_DRAW=0` off) or the walking window
  while it stands in for the old water (`s0world::CoverNow`) plays none of this, wet or dry (`S0HoldsFall`): no sheet,
  foam disc, spray, mist or roar. S0 draws its own sheets in the test spot's box, else in the walking window (#5985).
  S0's own roar (#6031, `s0sound`): bed_waterfall at the 3 nearest falls of S0's drop list, loudness from flow x
  drop, smoothed, silent when dry. Where S0 holds the water (`s0sound::Holds`) the river sound and the old sim's flow
  sound (watercaves.cpp) are silent too, each emitter by its own point; a window column not loaded is not held.
- At a ledge `ChunkSampler::surface` (waterfield.cpp) does not carry a neighbour's surface into a dry open cell whose
  cell below is open ("falling, not lying there"). These sheets are driven by `RiverNetwork::Fall`, not by the water
  surface (#4179 tracks seeing water actually fall with velocity, mist and foam).
- `RAYLIBGAME_WATERFALLS=0` turns `Waterfalls_Update` off, and with nothing picked nothing draws (A/B, read once).
