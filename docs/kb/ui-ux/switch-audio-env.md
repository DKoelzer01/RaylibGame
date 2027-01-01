---
id: ui-ux.switch-audio-env
title: Audio env switches - AUDIO_V2 (off only for a leading 0), STEAM_AUDIO, AUDIO_OCCLUSION, AUDIO_REVERB, MUSIC_SOON
kind: switch
area: ui-ux
topics: [audio, env]
sources: [src/engine/audio.cpp:Audio_V2, src/engine/steamaudio.cpp, src/space/music.cpp, src/engine/audio.h, "#1238", "#1020"]
paths: [src/engine/audio.cpp, src/engine/steamaudio.cpp, src/space/music.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
None of these uses `EnvFlag()`; each tests the value's first character.

- `RAYLIBGAME_AUDIO_V2`: on by default; off only when the value starts with `0` (`audio.cpp:Audio_V2Wanted`, read once) = the old engine. `false` or `off` leave v2 on. It gates all of v2 (#1238): buses, the 32-voice pool, positional sound, music, soundscape, sound-driven subtitles, machine and creature sounds, the bus volume rows. With no audio device v2 calls do nothing, and the machine, water and cave, ambience and waterfall sound systems skip their world queries (`Audio_Active()`).
- `RAYLIBGAME_STEAM_AUDIO`: a leading `0` turns Steam Audio off; default on when v2 runs and the library is found.
- `RAYLIBGAME_AUDIO_OCCLUSION`, `RAYLIBGAME_AUDIO_REVERB`: a leading `0` turns that off; default on.
- `RAYLIBGAME_MUSIC_SOON`: `1` plays a music piece 10 s in (playtests).

**Symptom of a wrong value:** only the seven old effects play (no music, ambience, creature or machine sounds): `RAYLIBGAME_AUDIO_V2=0` is set somewhere. Footsteps still raise noise events for creature hearing on the old engine (header claim).
