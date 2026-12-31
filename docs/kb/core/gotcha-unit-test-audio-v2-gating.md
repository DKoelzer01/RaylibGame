---
id: core.gotcha-unit-test-audio-v2-gating
title: Audio v2 APIs are dead in game_tests; the unit-test block drives internals and audio/directions covers the stereo path offline
kind: gotcha
area: core
topics: [unit-tests, audio, headless]
sources: ["src/engine/audio.cpp:V2Ready", "src/engine/audio.cpp:Audio_Init", "tests/scenarios/audio_directions.cpp", "#1273", "src/engine/audio.cpp:Audio_HasProcedural", "#4024"]
paths: [src/engine/audio.cpp, tests/scenarios/audio_directions.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-core-cards-3893zm
status: draft
---
V2Ready() (src/engine/audio.cpp) is ready && Audio_V2(), and Audio_Init early-returns on RAYLIBGAME_HEADLESS_PLATFORM, on Headless() and when the audio device is not ready, so ready stays false in game_tests. Audio_DebugVoiceLR then returns false, Audio_PcmSourceCreate returns -1, and the other Audio_PcmSource* functions no-op via LiveSourceVoice. Audio_DebugLR is ungated: it only stores the flag. The RAYLIBGAME_UNIT_TESTS block in audio.cpp mostly drives the internals directly (BeginRingVoice, FillVoice, StopRingSource). `AudioNoDevice.*` calls the public gated API after forcing Audio_Init's no-device path (`Audio_DebugFailDevice`), and expects no-ops; `AudioNoSteamAudio.*` makes `SteamAudio::Load` fail with `SteamAudio::DebugLibraryName`. The audio/directions scenario (tests/scenarios/audio_directions.cpp) covers the stereo path with no device: SteamAudio::Load(true), CreateVoice(0), xorshift white noise through 60 blocks with the first 20 skipped, per-ear RMS against a 3 dB threshold, and no GTEST_SKIP.

No seam records `Audio_Play` / `Audio_PlaySound` calls, so a unit test cannot assert that an event requested a sound. A cue test pins the name instead: `EXPECT_TRUE(Audio_HasProcedural("<name>"))` (pure CPU, works with audio off). For a cue that already exists on the base, such a test passes there too: it only guards against the name being renamed or removed.
