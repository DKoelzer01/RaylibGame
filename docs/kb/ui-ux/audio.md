---
id: ui-ux.audio
title: Audio - the old engine, the v2 engine, and what plugs into it
kind: subsystem
area: ui-ux
topics: [audio, sound, music, subtitles]
sources: [src/engine/audio.h, src/engine/audiomixer.h, src/engine/audiospatial.h, src/engine/audioscene.h, src/engine/steamaudio.h, src/engine/subtitles.h, src/space/music.h, src/space/soundscape.h, src/space/footsteps.h, "#1003", "#1238", "#1239", "#1293", "#1020"]
paths: [src/engine/audio.h, src/engine/audio.cpp, src/engine/audiomixer.h, src/engine/audiospatial.h, src/engine/audioscene.h, src/engine/steamaudio.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
`src/engine/audio.h` is the one sound API. Two engines sit behind it:

- **Old engine (the default):** `enum class Sfx { Dig, Build, Craft, Jump, Pickup, Error, Fanfare, Count }`, one procedural Sound per effect, master volume only. `Audio_Play(Sfx)`.
- **v2 (#1238, plan #1003):** only when `Audio_V2()` is true (`RAYLIBGAME_AUDIO_V2=1`, `ui-ux.switch-audio-env`). Buses `AudioBus { Master, Effects, Creatures, Machines, Ambience, Music, UI, Voice }` with per-bus volume (`settings.busVolume`, one entry per bus: a `static_assert` in src/space/menus.cpp fails the build if a new bus does not resize it in src/space/menus.h; `AudioBus_Name` and `AudioBus_Key` in src/engine/audiomixer.cpp need the entry too), a pool of `kVoices = 32` voices with `AudioPriority { Low, Normal, High, Critical }` (a Critical sound is never dropped and ducks Music and Ambience only), and the asset slot: a file `resources/audio/<name>.wav|ogg|flac|mp3` replaces the procedural sound of that name.

**Calls:** `Audio_Init` (never opens a device on a dedicated server with `--headless` or in a headless platform build), `Audio_SetWorld(world)` then `Audio_Update` once a frame, `Audio_Play`, `Audio_PlayOn`, `Audio_PlayAt(Sfx, DVec3 posGlobal, ...)`, `Audio_Sound(name)`, `Audio_PlaySound`, `Audio_PlaySoundAt`, looping emitters `Audio_EmitterCreate/Destroy/SetPosition/SetFrame/SetPlaying/SetVolume/SetPitch`, `Audio_SetListener`, `Audio_SetMuffle`, `Audio_SetMasterVolume`, `Audio_SetBusVolume`, `Audio_DuckFor`.

**Positions** are global doubles (`DVec3`), and an emitter can be tied to a body's frame so it turns with the planet (#1239). Pure parts with unit tests: `audiomixer` (buses, ducking, voice stealing: `AudioMixer.*`), `audiospatial` (distance gain, pan, low-pass: `AudioSpatial.*`, `AudioEmitters.*`), `audiosynth` (procedural ambience loops, mono float 44.1 kHz), `audioscene` (#1293: rays against the density field and part cells for occlusion).

**Steam Audio (#1020, `steamaudio.h`):** HRTF, occlusion and reflections reverb, loaded at run time from `phonon.dll` / `libphonon.so`; absent library = the fallback panner, which still does occlusion with its own rays (`audio.cpp:VoiceOcclusion`, `Audio_OcclusionBlocked`; a few per frame, clip voices only; off with `RAYLIBGAME_AUDIO_OCCLUSION=0`). Reverb is Steam Audio only: `AudioScene::enclosure` feeds `AudioReverbFromEnclosure`; the fixed DIY presets (`AudioReverbPresetFromEnclosure`, `audioscene.h`) are not used by `audio.cpp`. Switches in `ui-ux.switch-audio-env`. The debug UI shows Audio_SpatialBackend() (audio.cpp): backend, occlusion-sim and reverb stats, and under it Music_Status() (src/space/music.cpp): the piece playing or "silence", seconds until the next may start, the danger level and the last sting with its age ("off" until Music_Update has run with v2 on). `debugui.cpp` declares Music_Status itself, because the engine has no include path to src/space (#1020).

**Game side (v2 only, each returns early without it):** `src/space/music` (#1245, `resources/data/music.txt`: rare pieces by place, a danger layer, stings), `soundscape` (#1241, beds by biome from `resources/data/ambience.txt`), `footsteps` (#1240, sounds named `step_<surface>`), `machinesounds` (#1243, the Machines bus), `creaturesounds` (#1246, `creature_<event>_<faction>`; telegraphs are Critical), `src/engine/subtitles` (#1244, `resources/data/subtitles.txt`; setting 0 off, 1 important (default), 2 all).

**Ambience variants:** a row of `ambience.txt` whose key contains a dot is a biome variant key from `resources/data/biomes.txt`; `Ambience_Parse` (src/space/soundscape.cpp) rejects an unknown key, and a variant row replaces its biome's bed where `AmbienceInputs::variant` matches. Procedural bed names are in `AudioSynth_BedRecipe` (src/engine/audiosynth.cpp).

**Voice receive (#3134):** `src/engine/voiceplayback` is pure logic (no Opus or device): `VoiceJitterBuffer` (reorders by sequence, silence on underrun), `VoiceDistanceGain` (the range ruling) and `VoicePlaybackSource`, which takes an injected decoder, sink and position callback. Tests are in the same file.

**Multiplayer:** creature sound events reach joined clients in the `CreatureFx` message (#1364). **Tests:** `ui-ux.test-map-harness-audio`.

**Threads:** each v2 voice is an `AudioStream` whose callback runs on miniaudio's audio thread (`audio.cpp`: `VoiceDsp` is shared with it through atomics; the reverb stream has `ReverbCallback`). Steam Audio adds a simulation thread (`steamaudio.cpp`: inputs under `inMutex`/`inCv`, results read by the audio thread through atomics). Never touch world or game state from a callback; pass values in through atomics as the existing code does.
V2 voices pull samples in exactly two places in `audio.cpp`: `FillVoice` (no Steam Audio: mono, straight from
`VoiceDsp::data`) and `RenderBlock` (Steam path: 256-frame blocks through `AudioBlockFifo`, likewise from
`VoiceDsp::data`); `VoiceState::kind` (`VKind { None, Pcm, Stream }`) picks the path and `StartVoice` sets
`VoiceDsp::data/len` from `SoundDef::pcm`. (#3206) The generated-PCM source (`Audio_PcmSource*`) (TTS, voice chat) is a further
kind that pulls from a lock-free SPSC ring (`AudioPcmRing`, `src/engine/audiopcmsource.h`) instead of a clip — the
producer thread pushes, the audio thread pops and zero-fills underruns (counted); positional sound rides
`ApplyVoice`/`Audio_Spatialize` unchanged and the caption hook is `Subtitles_Event` (subtitles.h), not
`Subtitles_OnSound`, which looks a sound name up in subtitles.txt.

Voice chat (#3134) plays through the generated-PCM voice kind (#3206): `ui-ux.subsystem-voice-playback`. `src/space/ambience.h` is weather particles (rain splashes, fireflies), not sound, although `tools/ci/scenario_map.txt` lists it with the audio files. #1724 (positional sounds always seem to come from the west) is labelled fixed on staging (`ui-ux.state`).

**Files.** `src/engine`: `audio` (API, device, both engines), `audiomixer`, `audiospatial`, `audioscene` (also converts the listener to body-local), `audiosynth`, `steamaudio`, `subtitles`. `src/space`: `music`, `soundscape`, `footsteps` (raises noise events for creature hearing, #1223, even with the old engine), `machinesounds`, `creaturesounds`. Callers in other areas' files: `weather.cpp`, `waterfalls.cpp`, `watercaves.cpp`, `menus.cpp` (volume rows), `src/engine/debugui.cpp`. Cave audio itself lives in `src/space/watercaves.cpp` (`WaterCaves_Update`'s 1 Hz `Caves()` block): drips, mouth wind and the volcano rumble (#1242, #1063) and, since #1357, up to two `water` emitters on the nearest wet cave passages (`PlanetField::wetPassagesNear`); `soundscape.cpp` is biome beds only. Tool: `tools/fetch_steamaudio.sh` -> `deps/steamaudio`.
