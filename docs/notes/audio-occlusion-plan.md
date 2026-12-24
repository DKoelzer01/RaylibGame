# Audio occlusion and cave/room reverb in our own mixer (#1020)

Geometry-based sound occlusion and cave/room reverb, in our own mixer: no GPL engine. Piper is ruled out (#3085); this
plan is the DIY (own CPU) path. All path:line facts below were verified on staging.

## What the mixer already supports

- Buses/gains: `AudioMixer` with a pool of 32 voices; per voice the gain is master x bus x duck, with ducking of music
  and ambience under alarms and combat (src/engine/audiomixer.h:20; `kVoices = 32` at src/engine/audiomixer.h:22).
- Positional: one-shots at a place `Audio_PlaySoundAt` and looping emitters `Audio_EmitterCreate(..., positional)`
  (src/engine/audio.h:49-62). Distance attenuation and dulling come from `AudioAttenuation{refDistance, maxDistance,
  rolloff, lowpassDistance}` (src/engine/audiospatial.h:18-23); each voice gets an `AudioSpatial{gain, pan, cutoffHz}`
  (src/engine/audiospatial.h:32-39); the low-pass is a one-pole `AudioOnePoleAlpha(cutoffHz, sampleRate)`
  (src/engine/audiospatial.h:45) driven per frame by `Audio_SetMuffle` (src/engine/audio.h:34, src/engine/audiospatial.h:32-34).
- Occlusion/reverb plumbing exists: `AudioScene::closestHit`/`anyHit` raycasts against the terrain field, the player's
  edits and the build plots' part cells (src/engine/audioscene.h:55-56); snapshots are taken at most every 0.25 s or
  after 4 m of listener motion (`Audio_SetWorld`, src/engine/audio.cpp:743-754, spec's "743"; called each frame from
  src/space/main.cpp:15310); the enclosure probe fires 64 rays up to 60 m (`AudioScene::enclosure`,
  src/engine/audioscene.cpp:156); `AudioEnclosure{hitFraction, meanDistance, absorption[3]}` describes how enclosed a
  place is (src/engine/audioscene.h:29-33); `AudioReverbFromEnclosure` turns it into per-band rt60[3] plus a wet level
  (src/engine/audioscene.cpp:178-187); the reverb's send bus is the `AudioSendRing` (src/engine/audiospatial.h:86).
- Steam Audio backend: occlusion #1293 (`RAYLIBGAME_AUDIO_OCCLUSION=0` turns the simulation off, src/engine/audio.cpp:633,
  src/engine/steamaudio.cpp:366) and a reverb stream #1294 (src/engine/audio.cpp:81-96, the send store at
  src/engine/audio.cpp:516-518, `SteamAudio::ReverbWet` at src/engine/audio.cpp:523).
- Cave ambience: the soundscape's underground layer `under = Smooth(3, 15, -heightAboveGround)`
  (src/space/soundscape.cpp:72, #1242), drip beds (`AudioSynth_Drip`, src/engine/audio.cpp:415; drips played at
  src/space/watercaves.cpp:187), and the cave music pad `music_pad_cave` (src/engine/audiosynth.cpp:414).

## Cheap occlusion estimate

One `anyHit` ray per source (src/engine/audioscene.h:56) over the AudioScene snapshot (src/engine/audioscene.h:38,
taken by `Audio_SetWorld` at 4 Hz / 4 m, src/engine/audio.cpp:743). If the ray crosses solid material, map that to a
cutoff through `AudioSpatial::cutoffHz` + `AudioOnePoleAlpha` (src/engine/audiospatial.h:35,45): 20 kHz (`kAudioNoFilterHz`,
src/engine/audiospatial.h:16) down to 1.5 kHz, and to a gain: 1.0 down to 0.35, multiplied into the voice gain
(src/engine/audio.cpp:514). Re-raycast per source at most every 0.25 s, or after the source or the listener moved 2 m.
Run only when `SteamAudio::Simulating()` is false (src/engine/steamaudio.h:48, src/engine/steamaudio.cpp:469), so it
never doubles up on the #1293 simulation. The source's place comes from the same voice scan the #1293 loop already does:
emitter position or `Audio_AnchorPos` (src/engine/audio.cpp:732-736).

## Reverb send from an enclosure measure

**Dropped (Planner ruling, board 6487):** the mixer gets no wet send of its own; only Steam Audio's reverb exists. The
rest of this section is kept as the record of the idea.

`AudioScene::enclosure` around the listener every 0.25 s (64 rays, 60 m, src/engine/audioscene.cpp:156; the snapshot is
at most that old too, src/engine/audio.cpp:743-754). The upward-ray open-sky ratio (the enclosure's `hitFraction` is
0.5 on open ground, 1.0 closed in, src/engine/audioscene.h:30) plus `hitFraction`/`meanDistance` pick 1 of 3 presets
(open, cave, tunnel), each a fixed rt60[3] + wet. The wet level rides the existing send path: `dsp[v].send` ->
`AudioSendRing` (src/engine/audio.cpp:516-518, src/engine/audiospatial.h:86), with the ring's own resync and the
reverb stream as in #1294 (src/engine/audio.cpp:81-96). `AudioReverbFromEnclosure` (src/engine/audioscene.cpp:178) stays
the continuous fallback when Steam Audio's reverb is off.

## Budgets

- <= 8 rays per source per frame (the occlusion estimate above is 1 ray, cached 0.25 s / 2 m).
- 64 enclosure rays per 0.25 s (one `AudioScene::enclosure` call, src/engine/audioscene.cpp:156).
- Total <= 0.5 ms per frame of CPU.
- Measure with `PROFILE_SCOPE` as the audio update does (src/engine/audio.cpp:728, "audio:update" at src/engine/audio.cpp:677).

## Where it hooks in

- The #1293 occlusion loop in `Audio_Update` (src/engine/audio.cpp:726-740): the DIY raycasts go in the else-branch of
  `SteamAudio::Simulating()` (src/engine/audio.cpp:727), reusing its per-voice position scan (src/engine/audio.cpp:730-737).
- The reverb send: `ApplyVoice`'s send block at src/engine/audio.cpp:516-518 (the `dsp[v].send.store` at
  src/engine/audio.cpp:523), which the DIY wet level replaces when Steam Audio's reverb is off.
- The snapshot gate `if (!V2Ready() || !SteamAudio::Simulating()) return;` (src/engine/audio.cpp:745) must open for the
  DIY path too: the estimate reads the same `worldScene` (src/engine/audio.cpp:77) that `Audio_SetWorld` fills
  (src/engine/audio.cpp:753).

## Tests

Scenarios under tests/scenarios/ using the audio_directions probe pattern: emitters plus `Audio_DebugVoiceLR`'s left and
right RMS (src/engine/audio.h:73-79, tests/scenarios/audio_directions.cpp:104-220; the live RMS read at
tests/scenarios/audio_directions.cpp:218-225).

- audio/occlusion-open-vs-cave: one source behind rock and the same source in the open at equal distance; expect the
  occluded one duller and quieter (RMS down, and the low-pass closed: compare against the open-ground case).
- audio/reverb-presets: cave (or a closed room) wetter than open ground (the send's RMS up with the same dry source).

Unit tests: extend the `TEST(AudioScene, ...)` block in src/engine/audioscene.cpp (src/engine/audioscene.cpp:238,251,263,
291; the open-ground-vs-closed-room case at src/engine/audioscene.cpp:291) with the new preset table and sampling
helpers.

## Steam Audio vs DIY

Steam Audio SDK (Apache-2.0) is already integrated behind availability checks (src/engine/audiomixer.h:4-7; load and
graceful fallback at src/engine/audio.cpp:624-633). The DIY path is the no-DLL fallback. Evaluate Steam Audio only for
HRTF quality; never a GPL engine.

## Blockers

None found: the mixer has both a low-pass hook (`AudioSpatial::cutoffHz` + `AudioOnePoleAlpha`,
src/engine/audiospatial.h:35,45) and a send hook (`AudioSendRing`, src/engine/audiospatial.h:86, #1294).

## Steps (ordered, each at most 3 files)

1. Per-source DIY occlusion raycast + cutoff/gain: src/engine/audio.cpp (the else-branch of src/engine/audio.cpp:726-740).
   Done (#5209). The ray stays when the Steam Audio library is missing (user, 2026-12-22, decisions.md "Sound occlusion
   keeps its own fallback ray"); with the library, Steam Audio is used.
2. Preset table + enclosure sampling: src/engine/audioscene.h, src/engine/audioscene.cpp.
3. ~~Wire the wet send: src/engine/audio.cpp (src/engine/audio.cpp:516-518).~~ Dropped (Planner ruling, board 6487:
   only Steam Audio's reverb exists).
4. Scenario: tests/scenarios/audio_occlusion.cpp. Done (#5209): audio/occlusion-open-vs-cave covers the fallback ray,
   which stays (user, 2026-12-22).
5. Tune the budgets vs tests/scenarios/perf_audio_water_cave.cpp (limits in tools/ci/perf_budgets.txt).

Docs-only chunk: no code, no new tests; the test only checks this file exists.
