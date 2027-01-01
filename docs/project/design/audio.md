# Audio v2 and Steam Audio

State: Shipped (features.md). Area: ui-ux.
Flag: v2 is on by default; RAYLIBGAME_AUDIO_V2=0 runs the old engine; RAYLIBGAME_STEAM_AUDIO=0 turns
Steam Audio off inside v2. Tracking: #1003 (audio plan), #1238-#1246 (steps 1, 2, 4-8, 10, 11), #1020 (Steam Audio and
adaptive music).

Sources (condensed here on 2026-12-08; the originals stay where they are):
- Audio Plan (#1003): https://claude.ai/artifact/2DUKL3mr2JMLTfZRFN3ccA (sections 0-14; decisions in section 14)
- #1003, #1238-#1246 and #1020 issue bodies
- Knowledge cards ui-ux.audio, ui-ux.switch-audio-env, ui-ux.state (code-verified or doc-derived, 2026-12-04)
- docs/notes/decisions.md, voice rulings of 2026-12-08 (relayed by Game Feature Research); docs/project/vision.md

## What it is
A sound system where sound is information first and mood second: a stalled machine, an oxygen alarm, a creature's
wind-up and a cave mouth ahead each tell the player something, and ambience and music never mask them. Every sound has a
procedural version made at start-up, and a file of the same name replaces it. Sound is driven by the simulation (biome,
weather, time, water flow, machine state, enclosure, material underfoot), every important sound has a visual cue, and
the whole system has a CPU and voice budget. Steam Audio supplies HRTF, occlusion and physically based reverb.

## Design
Engine (source: Audio Plan sections 1-2, 11; kb ui-ux.audio)
- One API, `src/engine/audio.h`, with two engines behind it: the old one (seven synthesised effects, master volume
  only) and v2.
- Buses with their own Settings volume: Master, Effects, Creatures, Machines, Ambience, Music, UI. Music and ambience
  duck ~6 dB under alarms and combat (guess).
- 32 voices (guess) with priorities Low, Normal, High, Critical; alarms and telegraphs (Critical) never drop.
- Asset slot: `resources/audio/<name>.wav|ogg|flac|mp3` replaces the procedural sound of that name.
- Positional sound in double positions relative to the listener; an emitter can be tied to a body's frame so it turns
  with the planet. Attenuation per sound, panning, a low-pass with distance, Doppler off (guess). Looping emitters for
  hums, wind, rain and water fade with distance and state; long beds stream as OGG.
- Steam Audio (`steamaudio.h`): HRTF, occlusion and reflections reverb, loaded at run time from the phonon library;
  without it a simple fallback panner. Own occlusion rays against the density field and part cells (`audioscene`).
- Budget: under 0.5 ms main-thread CPU a frame (guess), mixing on miniaudio's thread, at most 16 occlusion rays a frame
  by priority; measured with the profiler's `audio:` zones. The dedicated server runs without audio.
- Threads: each voice's callback runs on the audio thread and Steam Audio has its own simulation thread; callbacks never
  touch world or game state (values pass through atomics).

Ambience (section 3)
- Beds by biome, day and night (`resources/data/ambience.txt`), crossfaded by the sun's height: forest and meadow,
  jungle, swamp, desert and badlands, savanna, taiga/tundra/alpine, sea shore.
- Weather on top: rain on leaves, water or ground; thunder synced to lightning with distance delay; muffled snow; wind.
- Height thins the bed to wind; in vacuum only suit and hull-contact sounds, muffled through the suit.
- Water from the fluid system: an emitter per fast stretch, loudness from flow (a diverted river goes quiet); falls and
  pours; the sea by distance to shore.
- Caves: drips from wet ceilings, distant water, wind at mouths and pits, lava rumble; reverb by enclosure; deep caves
  quiet so creatures stand out.

Player, machines, creatures, UI, music (sections 4-8)
- Footsteps by material (stone, dirt, grass, sand, gravel, snow, wood, metal, wading), landings by fall speed; others hear
  yours. Footstep loudness is the same number creatures' hearing uses (sneaking is quieter). Breath at low stamina,
  oxygen warning, jetpack, eating, hurt by damage type.
- Machines: a hum per type and tier, pitch and loudness from work rate or power draw; states working, idle (quieter),
  stalled (falling tone and periodic click), batch done (soft chime). Beyond ~8 per type (guess) emitters merge into one
  factory bed per area. Conveyors, pipes, HV cable buzz, generators.
- Creatures: a positional telegraph for every attack timed to the wind-up, so a cave creature can be found in the dark;
  idle, alert, hurt, death. Procedural first; species data names its sounds (`creature_<event>_<faction>`).
- UI: short, dry clicks, hovers, tab changes, crafting, pickups, errors, level-ups, quest done, chat, pings.
- Music: sparse and adaptive; calm pieces rarely (every 10-20 min, guess) chosen by place; layers fade in for discovery,
  danger and achievement; no constant soundtrack. Generative pads first, real pieces through the asset slot
  (`resources/data/music.txt`).

Accessibility (section 9)
- Sound subtitles with a direction arrow, setting off / important / all (`resources/data/subtitles.txt`).
- A red arc at the screen edge for creature telegraphs (shared with combat); alarms as HUD signs; mono; per-bus volume;
  a "reduce sudden loud sounds" option.

Multiplayer (section 10, as written)
- Sounds play locally from what is already replicated; no new audio messages. Creature sound events reach joined
  clients in the `CreatureFx` message (#1364).

## Decisions
- 2026-11-19 (Audio Plan section 14): assets procedural for effects, footsteps, hums and cues; CC0 recordings for
  ambience beds and real pieces for music through the asset slot. Steam Audio adopted now (not evaluated later): HRTF,
  occlusion and physically based reverb from the start; step 3 (own occlusion and reverb) becomes the Steam Audio
  integration, keeping a simple fallback for builds without it. Vacuum muffled through the suit. Music: rare calm pieces
  with a slider. Sound subtitles on for important sounds. Factory noise tamed by the factory bed, with a Machines slider.
- Voice chat: the plan's section 14 says out of scope (corrected 2026-11-21: the user rejected voice chat; players use
  their own tools), and section 10 and every step issue repeat it. **This is replaced:** on 2026-12-08 (00:58, relayed
  by Game Feature Research; decisions.md and docs/project/vision.md pillar 9) Dewey moved proximity voice chat between
  players into scope (#3134), reversing the audio plan. Players may talk to NPCs by voice (#3135); NPCs may overhear
  players' voice chat and react, with no icon or indicator; push-to-talk is not aimed at one NPC (every LLM NPC in
  earshot hears and decides whether to reply, with turn-taking); speech-to-text and text-to-speech run on the in-engine
  model runtime (#3104), not the GPL Piper engine; a third thread for speech is allowed if two threads give audio gaps.
  Voice chat is tracked as its own feature (features.md: "Voice chat, talk to NPCs (#3134-#3136)", Idea, not designed).
  The audio plan's "no new audio messages" rule will not hold for voice.
- 2026-11-23 (decisions.md, PR #1699): audio belongs to the UI/UX session.
- Vision pillar 10 (confirmed 2026-12-08): Steam Audio and sparse music are part of the look and feel.

## Build status and steps
v2 is on by default; `RAYLIBGAME_AUDIO_V2=0` keeps the old engine. The listening verdict behind the default (user,
2026-12-31, decisions.md "Sounds: synth for now, recorded effects wanted"): the synth sounds are accepted for now, on
eight listening clips of the v2 mixer; recorded effects follow (#6722). The 2026-12-11 condition also named E1 to E3:
E1 = #3864, E2 = #4211, #3950 and #4305, E3 = #5292 (captions), all merged; the rest of #4024 does not gate the
default (Planner, board 16730). Issue states from gh api, 2026-12-08:
| Step | Issue | State |
|---|---|---|
| 1 Engine: buses, voices, asset slot | #1238 | closed (done) |
| 2 Positional sound and emitters | #1239 | closed (done) |
| 3 Steam Audio integration (was: own occlusion and reverb) | #1020 | open; `steamaudio.*` and `audioscene` are on staging |
| 4 Footsteps by material | #1240 | closed (done) |
| 5 Ambience beds, weather, height, vacuum | #1241 | closed, playtest confirmed |
| 6 Water and caves | #1242 | closed, playtest confirmed |
| 7 Machines, state cues, factory bed | #1243 | closed (done) |
| 8 Subtitles and direction cues | #1244 | closed (done) |
| 9 Steam Audio evaluation | - | folded into step 3 by the 2026-11-19 decision |
| 10 Music system | #1245 | closed, playtest confirmed |
| 11 Creature sounds | #1246 | closed, playtest confirmed |
#1724 (positional sounds seemed to come from the west) is labelled fixed (kb state card).

## Open questions
- What #1020 still needs before it closes (its body asks to evaluate; the 2026-11-19 decision adopted Steam Audio, and
  the code is on staging): not stated in the sources read.
- How voice chat fits the audio engine (bus, positional voices, network messages): not designed (#3134-#3136).

## Not reached
- docs/notes/plans.md (cited by the kb cards for "voice chat out of scope"): not read; superseded on that point anyway.
- The voice research note on the deweyserver share
  (`Z:\claude-media\notes\research\2026-12-08-voice-npcs-and-proximity-chat.md`): not read from here.
