---
id: ui-ux.subsystem-voice-playback
title: Voice chat receive - jitter buffer, distance gain, one PCM source per talker
kind: subsystem
area: ui-ux
topics: [audio, voice, multiplayer]
sources: [src/engine/voiceplayback.h:VoicePlaybackSource, src/engine/voiceplayback.cpp:VoiceDistanceGain, src/space/voiceruntime.h, src/space/voiceruntime.cpp, src/space/voicewiring.cpp, "src/engine/voiceplayback.cpp:VoicePlaybackSource::PushPacket", "#3134"]
paths: [src/engine/voiceplayback.h, src/engine/voiceplayback.cpp, src/space/voiceruntime.h, src/space/voiceruntime.cpp, src/space/voicewiring.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 714cae09 kb-uiux-3893-b3
status: draft
---
The receive path has three layers.

1. **Pure logic** (`src/engine/voiceplayback`: no Opus, raylib or device). `VoiceJitterBuffer`: 20 ms frames of 960
   samples at 48 kHz, ordered by seq, late and duplicate frames dropped, at most 10 buffered; an empty pop gives
   silence. `kTargetDepth = 3` is a target for callers, not enforced by the buffer. `VoicePlaybackSource`: up to
   `kVoiceMaxPlayers = 8` talkers, an injected decoder, sink and position callback; `Update` delivers one frame per
   20 ms of game time (at most 10 per player per call; excess time is dropped), only within range. `PushPacket`
   resets a player's jitter buffer when a seq is more than `kVoiceRestartGap` behind the newest accepted one (the
   sender's numbering restarted); a smaller step back goes to the buffer, which drops it if already played. Tests:
   `VoicePlaybackSource.CapsFramesPerUpdate`, `.RestartedStreamIsAccepted`. `VoiceDistanceGain`: 1 up to 5 m, smoothstep to 0 at
   50 m.
2. **Runtime** (`src/space/voiceruntime`): decodes with `VoiceCodec_Decode`, resamples 48000 to 44100 Hz and keeps one
   `Audio_PcmSource` per talker on `AudioBus::Voice`, priority Critical; an idle source is freed after
   `kVoiceIdleSeconds = 5` s. Its PCM calls are injectable (`VoiceRuntimePcmApi`) because audio v2 is dead in
   `game_tests`.
3. **Wiring** (`src/space/voicewiring`): mic capture, the `VoiceChat` message and the per-frame update from `main.cpp`.

`Audio_PcmSourceCreate` returns -1 without audio v2 or out of earshot, so nothing plays with v2 off.
