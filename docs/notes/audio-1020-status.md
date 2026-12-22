# Audio #1020 status: Steam Audio (HRTF, occlusion, reverb) + adaptive music

staging ad073a5b, checked 2026-12-14. Children #1292, #1293, #1294 and #1245 are all closed and merged to staging; #1020 stays open as the tracker. Evidence is file:symbol on staging.

## 1. Loader, HRTF, air absorption (#1292) - done
- `SteamAudio::Load`/`Shutdown` (src/engine/steamaudio.cpp) load phonon at run time; CMakeLists.txt copies deps/steamaudio's phonon.dll when present.
- Per voice `CreateVoice` + `Process`: binaural HRTF and the direct air-absorption EQ; audio.cpp's Steam path renders 256-frame blocks (`RenderBlock`, `AudioBlockFifo`).
- Debug UI: `Audio_SpatialBackend()` (audio.cpp) in debugui.cpp's Audio header. Tests: `AudioSpatial.*` (audiospatial.cpp); scenario tests/scenarios/audio_directions.cpp.

## 2. Occlusion + transmission (#1293) - done
- Own rays through the voxel world (user decision 2026-12-11, not Steam Audio geometry): the IPL callbacks `ClosestHit`/`AnyHit` (steamaudio.cpp) march `AudioScene` (`terrainHit`/`plotHit`, audioscene.cpp).
- `SimLoop` (steamaudio.cpp): `iplSimulator`, IPL_OCCLUSIONTYPE_RAYCAST + 2 transmission rays, own thread at ~10 Hz, period doubles when a tick exceeds 50 ms.
- `Audio_SetWorld` (audio.cpp) snapshots the scene at 4 Hz or after 4 m of listener movement; `Process` applies occlusion + frequency-dependent transmission with a ~25 ms glide. Off: RAYLIBGAME_AUDIO_OCCLUSION=0.

## 3. Listener-centric reverb (#1294) - done, playtest confirmed
- Every third SimLoop tick: `AudioScene::enclosure` -> `AudioReverbFromEnclosure` (audioscene.h) -> rt60/wet atomics.
- `AudioSendRing`; a reverb stream of its own (`ReverbCallback`, audio.cpp) -> `SteamAudio::ReverbProcess` (steamaudio.cpp). The debug UI shows enclosure %, RT60 and wet.

## 4. Adaptive music (#1245) - done, playtest confirmed
- resources/data/music.txt: pieces by place; a ~90 s procedural pad or a real resources/audio file; danger/discovery/achievement layers.
- music.cpp: `Music_Choose` scores places; `Music_Update` starts a piece 3-6 min in, then every 10-20 min; the danger emitter glides in over 1 s, out over 4 s and ducks the piece; discovery stings (a new biome, first below -10 m); achievement stings (main.cpp, survival.cpp); stings at most one a minute.
- Slider: the per-bus volume rows in menus.cpp.

## Gaps
- Without phonon there is no reverb (the step 2 fallback, by design). Occlusion without Steam Audio's simulation is the mixer's own ray per voice (`VoiceOcclusion`, audio.cpp, #1020); RAYLIBGAME_AUDIO_OCCLUSION=0 turns both off.
- `Music_Status()` (music.h) has no caller: the music debug string is never shown.
- Danger is fed only from creature threat (creaturesounds.cpp); player damage or combat does not raise it.
- #1319 (a smaller phonon; phonon.dll is 53 MB): open, blocked on an out-of-repo build.

## Next steps (one delegate envelope each)
1. Debug UI: show `Music_Status()` in debugui.cpp's Audio header beside `Audio_SpatialBackend()`.
2. Danger from combat: call `Music_SetDanger` from the player-hit path (pin the damage handler in src/space first).
3. Phonon-free occlusion fallback: apply `AudioScene::closestHit` directly (gain + low-pass) when Steam Audio is absent - needs the user decision below first.

## Open questions
- Should voxel occlusion/muffling work without phonon (own rays as a direct gain + low-pass), or is the phonon-gated implementation what the 2026-12-11 decision meant?
- #1319: the 53 MB shipping size stays blocked on the out-of-repo build.
