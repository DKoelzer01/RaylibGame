# Audio plan: status and roadmap (#1003 audio plan)

Draft for review, 2026-12-14; design text in design/audio.md; tracking issue #1003 (audio plan).

## What audio exists today (staging)

One API, `src/engine/audio.h`, two engines. The old one is the default: procedural `Sfx` effects, master volume only. v2 runs only with `RAYLIBGAME_AUDIO_V2=1`:

- Mixer (#1238 audio engine): 7 buses (Master, Effects, Creatures, Machines, Ambience, Music, UI) with per-bus volume in Settings; 32 voices, priorities Low/Normal/High/Critical (Critical never drops, ducks Music and Ambience only); asset slot: `resources/audio/<name>.wav|ogg|flac|mp3` replaces the procedural sound of that name.
- Positional sound (#1239 positional sound): global double positions (DVec3), distance gain, pan, low-pass with distance; emitters can tie to a body's frame and turn with the planet.
- Steam Audio (#1020 Steam Audio and adaptive music): HRTF, occlusion, reflections reverb from `phonon.dll` / `libphonon.so` (`tools/fetch_steamaudio.sh`), fallback panner when the library is absent; occlusion rays cast against the density field and part cells (`audioscene`). Switches `RAYLIBGAME_STEAM_AUDIO`, `RAYLIBGAME_AUDIO_OCCLUSION`, `RAYLIBGAME_AUDIO_REVERB` (leading `0` off).
- Ambience and caves (game-side systems return early without v2): biome beds, weather, height, vacuum from `resources/data/ambience.txt` (#1241 ambience beds); cave drips, wind at mouths, volcanic rumble (#1242 water and caves).
- Footsteps by material (#1240 footsteps; raises noise events for creature hearing even on the old engine); machine hums by type and tier with idle, stalled and batch-done cues and a factory bed (#1243 machine sounds); creature sounds `creature_<event>_<faction>` with Critical telegraphs (#1246 creature sounds); music: rare pieces by place, a danger layer, stings from `resources/data/music.txt` (#1245 music system).
- Subtitles with direction arrows (#1244 subtitles; `resources/data/subtitles.txt`; setting 0 off, 1 important (default), 2 all).
- Multiplayer: creature sound events reach joined clients in the `CreatureFx` message (#1364 creature fx); otherwise no new audio messages (voice chat will reverse this).
- Tests check the mixer's and spatialiser's numbers only; no test plays sound through a device (`AudioMixer.*`, `AudioSpatial.*`, `AudioEmitters.*`, `Subtitles.*`, plus audiosynth, audioscene, music, soundscape, footsteps; scenario `audio/directions`, nightly). Sound quality needs a playtest with `RAYLIBGAME_AUDIO_V2=1`.

## Decisions that frame the plan

- Procedural first; CC0 recordings for ambience beds and real pieces for music through the asset slot (2026-11-19, #1003 audio plan).
- Steam Audio adopted now, not evaluated later; a simple fallback stays for builds without it.
- Voice chat reversed into scope 2026-12-08 (#3134 voice chat): proximity voice between players, talking to NPCs by voice (#3135 talk to NPCs), TTS and speech-to-text on the in-engine model runtime (#3104 model runtime). No GPL engines: Piper ruled out (#3085 NPC voices).
- No text pop-ups narrating events (#4024 remove event toasts; ruling 2026-12-12): creature and combat events read by seeing them, hearing them and Subtitles captions.
- Every important sound gets a matching visual cue (#1017 accessibility baseline).
- `RAYLIBGAME_AUDIO_V2` becomes the default once E1-E3 (audit, machine cues, captions) have merged and a capture sounds right (user, 2026-12-11, #1003 comment); otherwise the v2 default is the user's call.
