# Audio plan: status and roadmap (#1003 audio plan)

Draft for review, 2026-12-14; design text in design/audio.md; tracking issue #1003 (audio plan).

## What audio exists today (staging)

One API, `src/engine/audio.h`, two engines. v2 is the default; `RAYLIBGAME_AUDIO_V2=0` runs the old one (procedural `Sfx` effects, master volume only). The user accepted the synth sounds for now on eight listening clips of the v2 mixer (2026-12-31, decisions.md, board 16410), so the listening verdict no longer holds the default; recorded effects follow (#6722). v2 has:

- Mixer (#1238 audio engine): 8 buses (Master, Effects, Creatures, Machines, Ambience, Music, UI, Voice) with per-bus volume in Settings; 32 voices, priorities Low/Normal/High/Critical (Critical never drops, ducks Music and Ambience only); asset slot: `resources/audio/<name>.wav|ogg|flac|mp3` replaces the procedural sound of that name.
- Positional sound (#1239 positional sound): global double positions (DVec3), distance gain, pan, low-pass with distance; emitters can tie to a body's frame and turn with the planet.
- Steam Audio (#1020 Steam Audio and adaptive music): HRTF, occlusion, reflections reverb from `phonon.dll` / `libphonon.so` (`tools/fetch_steamaudio.sh`), fallback panner when the library is absent; occlusion rays cast against the density field and part cells (`audioscene`). Switches `RAYLIBGAME_STEAM_AUDIO`, `RAYLIBGAME_AUDIO_OCCLUSION`, `RAYLIBGAME_AUDIO_REVERB` (leading `0` off).
- Ambience and caves (game-side systems return early without v2): biome beds, weather, height, vacuum from `resources/data/ambience.txt` (#1241 ambience beds); cave drips, wind at mouths, volcanic rumble (#1242 water and caves).
- Footsteps by material (#1240 footsteps; raises noise events for creature hearing even on the old engine); machine hums by type and tier with idle, stalled and batch-done cues and a factory bed (#1243 machine sounds); creature sounds `creature_<event>_<faction>` with Critical telegraphs (#1246 creature sounds); music: rare pieces by place, a danger layer, stings from `resources/data/music.txt` (#1245 music system).
- Subtitles with direction arrows (#1244 subtitles; `resources/data/subtitles.txt`; setting 0 off, 1 important (default), 2 all).
- Multiplayer: creature sound events reach joined clients in the `CreatureFx` message (#1364 creature fx); otherwise no new audio messages (voice chat will reverse this).
- Tests check the mixer's and spatialiser's numbers only; no test plays sound through a device (`AudioMixer.*`, `AudioSpatial.*`, `AudioEmitters.*`, `Subtitles.*`, plus audiosynth, audioscene, music, soundscape, footsteps; scenario `audio/directions`, nightly). Sound quality needs a playtest.

## Decisions that frame the plan

- Procedural first; CC0 recordings for ambience beds and real pieces for music through the asset slot (2026-11-19, #1003 audio plan).
- Steam Audio adopted now, not evaluated later; a simple fallback stays for builds without it.
- Voice chat reversed into scope 2026-12-08 (#3134 voice chat): proximity voice between players, talking to NPCs by voice (#3135 talk to NPCs), TTS and speech-to-text on the in-engine model runtime (#3104 model runtime). No GPL engines: Piper ruled out (#3085 NPC voices).
- No text pop-ups narrating events (#4024 remove event toasts; ruling 2026-12-12): creature and combat events read by seeing them, hearing them and Subtitles captions.
- Every important sound gets a matching visual cue (#1017 accessibility baseline).
- `RAYLIBGAME_AUDIO_V2` becomes the default once E1-E3 have merged and a capture sounds right (user, 2026-12-11, #1003 comment); otherwise the v2 default is the user's call. The merge requirement (which PRs count is derived, no source lists them):
  - E1: procedural-sound registry audit (PR #3864) - merged.
  - E2: machine cues - merged (PRs #4211 machine hum by work rate, #3950 stall and unpowered reasons on joined clients, #4305 work rate on joined clients).
  - E3: captions, the #4024 remainder (PRs #4073, #4081, #4098, then #5292). #5292 brings the audio event captions; #4024 stays open with a remainder (tool-broke toasts, caption scenarios). Whether that remainder gates the v2 default is an open question to the Planner (board 16729).
- The sound half of that ruling: the user accepted the eight listening clips as synth for now (2026-12-31). Planner's reading (board 16410): the listening verdict no longer holds the flip, and the new falls and river sounds are judged in a playtest and do not hold it. Recorded effects (#6722) come after the flip.

## What is open (issues labelled audio)

- #1020 (Steam Audio occlusion, reverb, HRTF + adaptive music) - Tracking, P2; integration on staging; what closes it is not stated.
- #3206 (generated-PCM source in the mixer, positional, for TTS and voice chat) - Ready, P1; no call plays generated PCM today; the pieces voice builds on.
- #4024 (remove creature and combat event toasts; caption only through Subtitles) - open, bug; slices merged (PRs #4073, #4081, #4098); #5292 (audio event captions) is open with the remainder (tool-broke toasts, caption scenarios); the creature-event toasts in `src/space/animals.cpp` now read by caption; meteor, landing, overheat, shade and fishing events also read by caption; scenarios per event family are not written.
- #3134 (proximity voice chat: positional, Opus codec, mute and block tools) - Backlog, L; in scope since 2026-12-08; engine fit (bus, positional voices, network messages) not designed.
- #3085 (NPC voices by local TTS, spoken commands by STT, optional) - Backlog; Piper ruled out (no GPL engines); runs on the model runtime (#3104 model runtime).
- #1987 (biome variants 11: variant names in the UI and ambience overrides) - Backlog, P2; audio part: per-variant `ambience.txt` / `music.txt` overrides.
- #1355 (replicate machine stall cues to multiplayer clients) - open; done on staging by PR #3950 (stall reasons) and PR #4305 (work rates).
- #1319 (a smaller Steam Audio build without Embree and IPP) - Backlog, P3, optional; the official DLL works as is.

## Done since the first draft

- #1356 (machine hum pitch and loudness by work rate): PR #4211 (machine hum work rate) merged; the issue is still open, labelled fixed in open PR.
- #1357 (running water along cave stream passages): PR #4230 (cave stream water emitters) merged; `watercaves.cpp` has stream emitters; the issue is still open.

## Proposed order

1. #4024 (remove event toasts): finish the remainder; captions replace narration; #5292 brings the audio event captions. Whether the remainder gates the v2 default is an open question to the Planner (board 16729).
2. After E3 (#5292 captions) and that answer: the v2 default; then recorded effects (#6722).
3. #3206 (generated-PCM source): prerequisite for everything voice.
4. #3134 (voice chat): design bus, positional voices and network messages; then build with mute and block tools.
5. #3085 (NPC voices, spoken commands) after #3206 (generated-PCM source) and the model-runtime work.
6. #1020 (Steam Audio evaluation): state what closes it; #1319 (smaller phonon build) only if DLL size matters.
7. #1987 (biome variant ambience overrides) when the biome variants land.

## Open questions

- What does #1020 (Steam Audio and adaptive music) still need before it closes? Its sources do not say.
- design/audio.md (audio design) keeps a build-status table dated 2026-12-08; this file is the status and roadmap going forward; keep them in step.
