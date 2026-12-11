# Voice chat and talking to NPCs

State: Idea (features.md, 2026-12-08). Not designed: there is no design plan yet, only research notes and the user's
rulings below. Area: research. Flag: -. Tracking: #3134 (proximity voice chat), #3135 (talk to NPCs by voice),
#3136 (research: chatbot-like responsiveness), #3140 (runtime step 7d, responsiveness), #3085 (NPC voices, STT and TTS).

Sources (condensed here on 2026-12-08; the originals stay where they are):
- #3134 (proximity voice chat) issue body and comments
- #3135 (talk to NPCs by voice) issue body and comments
- #3136 (responsiveness research) issue body and comments (report summary, Q1-Q3 answers)
- #3140 (LLM runtime step 7d) issue body
- #3085 (NPC voices) issue title and body
- docs/project/vision.md, pillar 9; docs/notes/decisions.md, "Rulings 2026-11-23 (user)", Voice and NPC dialogue
  responsiveness entries

## What it is
Two linked ideas. Players hear each other by distance and direction in multiplayer (proximity voice chat). And players
talk to NPCs that have a language-model brain, typed or by voice, with NPCs that may also overhear player voice chat
and react. Both are in scope by the user's rulings of 2026-12-08, but no design plan exists; the shapes below are the
issues' proposals. Speech and dialogue run on the in-game model runtime (model-runtime.md).

## Proposed shape (from the issues, not a design)
Proximity voice chat (#3134):
- Positional through the existing audio (Steam Audio HRTF, #1292), muffled through walls. A radio item or suit comms
  could carry voice to the team over distance.
- Opus codec (BSD), about 16-32 kbps per speaker (guess); push-to-talk and voice activity detection; a jitter buffer;
  the host relays only to players in range (the existing network interest).
- Must-haves: per-player mute and volume, block and report, an off switch for all incoming voice, input device and
  level settings. Nothing is recorded or stored. Measure bandwidth and CPU for 4-8 players.

Talk to NPCs (#3135), for NPCs at mind levels 4-5 (#3089):
1. Speech-to-text on the speaker's own machine (a small Whisper-type model on the #3104 kernels).
2. The text goes through the #3105 safety layer.
3. The host's NPC brain answers.
4. Every nearby client speaks the reply in the NPC's voice (#3085), with subtitles.
- The NPC shows it is listening and thinking (turns to the speaker, a pause or gesture).
- Works without proximity chat: only the talk key is needed. Depends on #3085, #3105 and #3126 (the first LLM trader).

Responsiveness (#3136 research summary; all times guesses, nothing measured):
- Decode at 6-15 tokens/s already streams faster than people read (about 5 tokens/s); the real delay is reading the
  prompt on 2 threads, 1-2.7 s for a 60-80-token line.
- Targets: typed, first token 0.3 s p50 and 1 s p95; spoken, a reaction within 0.3 s of key release and the first word
  at 1.2 s p50 and 2.5 s p95 on the CPU; talk-over stop within 100 ms.
- Techniques taken into step 7d (#3140): live prefill of the player's line while they type or speak (from partial STT,
  with append and roll-back); prewarm of an NPC's persona and state on approach; clause streaming into subtitles and
  TTS; talk-over cancel; an addressee and interest gate (name mentioned, facing and distance, conversation state,
  persona) before any full reply, with turn-taking (most directly addressed, then the most eager; others may chime in
  within rate limits); a latency scenario reporting time to first token, first audio and end-to-end at p50 and p95.
- Other proposals: listening and thinking animations with barks; a short intent header plus at most 2 sentences;
  speculative decoding on the GPU only; skip full-duplex models for now.

## Decisions
- 2026-12-08 00:58 (user, #3134, #3135): proximity voice chat between players is in scope, reversing the audio plan's
  (#1003) "voice chat is out of scope". Players may talk to NPCs by voice. NPCs may overhear players' voice chat (as
  text after local STT, through #3105) and react. Dialogue should be "quite responsive, akin to modern ai chat bots".
  Speech-to-text and text-to-speech run on the #3104 runtime, not the GPL Piper engine (#3085).
- 2026-12-08 01:08 (user, #3136 Q1-Q3):
  - Q1: a third thread for STT and TTS is allowed if two threads give audio gaps.
  - Q2: push-to-talk is not aimed at one NPC; every LLM NPC in earshot hears the line and decides whether to reply
    (meant for it, or it wants to), with turn-taking when several want to speak.
  - Q3: overhearing is on, with no icon or indicator.
- 2026-12-08 00:05 (user): speech models, if adopted, ship in the install (see model-runtime.md).

## Build status and steps
Nothing built. #3134, #3135, #3136, #3140 and #3085 are open (gh api, 2026-12-08). #3140 is filed as step 7d of the
runtime plan and depends on runtime steps 1, 7a and 7b (#3116, #3122, #3123). No step list exists for voice chat or
for the talk-to-NPC flow beyond the issue bodies.

## Open questions
- No design plan: codec settings, voice activity detection, the radio item, and the NPC voice models are all
  unspecified. Which STT and TTS models (Whisper-type, Kokoro or others on the #3104 runtime) is not decided (#3085).
- Bandwidth and CPU for 4-8 players are to be measured (#3134).
- Licences of the voices are to be checked (#3085).

## Not reached
Share notes are not readable from here:
- `Z:\claude-media\notes\research\2026-12-08-responsive-npc-dialogue-research.md` (summary taken from the #3136
  comment)
- `Z:\claude-media\notes\research\2026-12-08-voice-npcs-and-proximity-chat.md`
