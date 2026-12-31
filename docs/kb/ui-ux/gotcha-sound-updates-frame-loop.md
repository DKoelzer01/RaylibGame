---
id: ui-ux.gotcha-sound-updates-frame-loop
title: Sound updates run only in the frame loop (main.cpp), gated on !gHeadless; unit tests never compile it
kind: gotcha
area: ui-ux
topics: ["audio", "main-loop", "testing"]
sources: ["src/space/main.cpp", "CMakeLists.txt:add_game"]
paths: ["src/space/main.cpp", "CMakeLists.txt"]
confidence: code-verified
supersedes: []
verified: 2026-12-28 701cb44bc coordinator-24
status: draft
---

All per-frame sound work lives in the frame loop of src/space/main.cpp, after EndDrawing: `Audio_SetListener` (the camera, in global coordinates) and `Audio_SetWorld` run every frame; then the per-system updates — Footsteps_Update, PlayerSounds_Update, RemoteActionSounds_Update, Soundscape_Update, SpaceSound_Engines, WaterCaves_Update, MachineSounds_Update, Music_Update, UiSounds_Update, CreatureSounds_Update — each only when `!gHeadless`; `Audio_Update()` closes the block. MachineSounds_Update's stall and done cues are the audio side of the machine-stalled state whose look comes from Factory::StalledParts/UnpoweredParts via MachineLook_Of (machinemodels.cpp).

Consequences:
- **Headless runs have no sound updates at all.** --headless (and --host, the bench server) skips every gated call, so a headless scenario sees no step noise, machine cues or music state; a check of sound must run with a window, or check the pure state the updates would have produced.
- **Unit tests never see the frame loop.** CMakeLists.txt's add_game excludes main.cpp from the game's object library (the exe gets it; game_tests links the objects without it), so the sequence above exists only in the game binary.
- **Order matters:** listener/world setup first, then the per-system updates, then Audio_Update; a new sound system belongs in that block, behind the same !gHeadless gate.
