---
id: ui-ux.subsystem-steamaudio-phonon-surface
title: "Steam Audio: the phonon features the game uses (HRTF, custom-scene direct simulation, parametric reverb)"
kind: subsystem
area: ui-ux
topics: [audio]
sources: ["src/engine/steamaudio.cpp:StartSimulation", "src/engine/steamaudio.cpp:ClosestHit", src/engine/steamaudio.h, "#1293", "#1294", "#1319"]
paths: [src/engine/steamaudio.cpp, src/engine/steamaudio.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 f2a87f10 coordinator-22
status: draft
---
What `src/engine/steamaudio.cpp` asks of phonon, for judging a different build or version (#1319):

1. **HRTF.** `IPL_HRTFTYPE_DEFAULT`, with a binaural effect and a direct effect per voice. The direct effect applies air
   absorption, plus occlusion and transmission when the simulation has a result.
2. **Occlusion and transmission.** A scene of type `IPL_SCENETYPE_CUSTOM` with the game's own `ClosestHit` and `AnyHit` ray
   callbacks, and a simulator run with `IPL_SIMULATIONFLAGS_DIRECT` only, raycast occlusion.
3. **Reverb.** A reflection effect of type `IPL_REFLECTIONEFFECTTYPE_PARAMETRIC`.

No Embree scene, mesh or convolution reverb is used. The simulator settings do name
`IPL_REFLECTIONEFFECTTYPE_CONVOLUTION`, but no reflections are simulated, so it has no effect on what runs.

So a phonon built with Embree off should cover these calls (not tried). Whether IPP off changes HRTF or FFT cost is
unknown: the steam-audio source is not in this repo.
