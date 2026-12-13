---
id: core.gotcha-unit-test-audio-particles
title: Audio and particle emission are unit-test-safe without guards; only Draw paths need a GL context
kind: gotcha
area: core
topics: [unit-tests, audio, particles]
sources: ["src/engine/audio.cpp:Audio_PlayOn", "src/engine/particles.cpp:Particles_Emit", "#789"]
paths: [src/engine/audio.cpp, src/engine/particles.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 9d5cc0dc kb-core-infra-cards-3893c
status: draft
---
`Audio_PlayOn` (src/engine/audio.cpp) early-returns while the audio device is not ready, and `Particles_Emit` (src/engine/particles.cpp) only touches the static pool (via `Slot()`) and the static `kInfo` table (sky colour, `RandUnit`) - neither calls GL nor needs init. World-code unit tests (game_tests, no window) can therefore exercise sound and dust paths without guards. Only the Draw/rlgl paths and anything needing a GL context stay out of unit tests (core.recipe-unit-tests).
