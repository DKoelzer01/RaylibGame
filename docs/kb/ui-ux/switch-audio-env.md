---
id: ui-ux.switch-audio-env
title: Audio env switches - AUDIO_V2 (on only for a leading 1), STEAM_AUDIO, AUDIO_OCCLUSION, AUDIO_REVERB, MUSIC_SOON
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

- `RAYLIBGAME_AUDIO_V2`: on only when the value starts with `1` (`audio.cpp:Audio_V2`, read once). Default off = the old engine. `true` or `on` leave it off. It gates all of v2 (#1238): buses, the 32-voice pool, positional sound, music, soundscape, subtitles, machine and creature sounds, the bus volume rows.
- `RAYLIBGAME_STEAM_AUDIO`: a leading `0` turns Steam Audio off; default on when v2 runs and the library is found.
- `RAYLIBGAME_AUDIO_OCCLUSION`, `RAYLIBGAME_AUDIO_REVERB`: a leading `0` turns that off; default on.
- `RAYLIBGAME_MUSIC_SOON`: `1` plays a music piece 10 s in (playtests).

**Symptom of a wrong value:** music, footsteps, creature sounds and subtitles are silent although "v2 was switched on". Set `RAYLIBGAME_AUDIO_V2=1` exactly (in a scenario: `s.env`). Footsteps still raise noise events for creature hearing on the old engine (header claim).

The v2 default is the user's call.
