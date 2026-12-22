# Proximity voice chat: the audio-side plan (#3134)

State: design, no code. Area: Audio (coordinator-19). Tracking: #3134 (proximity voice chat); related #3135 (NPC voice), #3206 (PCM source), #1003 (audio plan). Rulings (user 2026-12-08, #3134): in scope - reverses the audio plan's "voice chat is out"; PTT, not aimed at one NPC; overhearing on, no icon (covers NPC-overhear indicators, not the mic).

## Hooks on staging today

- `AudioPcmRing` (src/engine/audiopcmsource.h, PR #4246): SPSC lock-free ring, mono float 44100 Hz, capacity 16384 (~0.37 s); Push from the producer, Pop zero-fills + counts underruns on the audio thread.
- `Audio_PcmSource*` (src/engine/audio.h, PR #4293, #3206): Create/Push/SetPosition/Stop/Destroy; positional playback rides `ApplyVoice`/`Audio_Spatialize` (Steam Audio HRTF #1020, occlusion #1293).
- `AudioBus` (src/engine/audiomixer.h): Master..Voice + Count; `busVolume[8]` (src/space/menus.h) round-trips settings.txt; menus.cpp loops bound by `AudioBus::Count` and has a static_assert on the array size - a new bus needs the array bumped in the same change or the build fails.
- No capture: raylib 5.5 (CMakeLists.txt fetch) is playback-only. Audio callbacks run on miniaudio's thread (docs/kb/ui-ux/audio.md): atomics only, never world state.

## Capture (microphone)

- Privacy: OFF until the player enables voice in settings; device opens only while enabled; never on headless (as `Audio_Init`). Nothing recorded or stored.
- raylib exposes no mic capture (verify at implementation). Vendor miniaudio.h for capture only (public domain; raylib's own backend): enumerate/select devices, 48 kHz mono float, one capture thread. Device loss: disable + indicator.
- Gate: push-to-talk (recommendation; open question 1); binding is UI. Encode on the capture thread: Opus, 20 ms frames (960 samples at 48 kHz); packets to a transport-registered send callback.

## Codec: Opus (libopus, BSD-3-Clause)

- Licence notice (#3134 follow-up): libopus (Opus) is BSD-3-Clause, Copyright (c) Xiph.Org Foundation and contributors. It is fetched at build time by CMake FetchContent from https://downloads.xiph.org/releases/opus/opus-1.5.2.tar.gz (CMakeLists.txt, pinned by hash) - it is NOT vendored in the repository; the full BSD-3 text ships in the fetched source (COPYING).
- The plan below originally said "add a row in part 1" of docs/project/reference-licences.md; that catalogue covers reference datasets only, not code libraries, and there is no third-party library notices document in the repo (THIRD_PARTY_NOTICES.md is referenced from src/engine/waterhf.cpp and resources/llm/PROVENANCE.txt but does not exist), so this notice lives here.
- Settings: 48 kHz (native; decoder cannot output 44.1 kHz), mono, 20 ms frames, 24 kbit/s default (tunable 12-32), DTX off.
- Bandwidth per talker: 24 kbit/s = 60 B per 20 ms packet, 50 pkt/s; ~35-45 kbit/s on the wire; 8 talkers ~300 kbit/s worst case. #3134 asks to measure bandwidth and CPU for 4-8 players (expect ~1-2% of one core per stream).

## Receive: jitter buffer -> ring -> positional voice

- Per remote speaker (session): decode at 48 kHz; jitter buffer target ~100 ms (60-200), ordered by seq; late packets dropped. Resample 48->44.1 kHz into that speaker's `AudioPcmRing`; one `Audio_PcmSource` per talker on the Voice bus, priority High, voice-tuned `AudioAttenuation` (ref ~3 m, maxDistance = hearing radius, open question 2).
- Position: each frame the replicated position from PlayerState (#327) -> `Audio_PcmSourceSetPosition` (body anchoring engine-side, #1724). No position on the wire.
- Lifecycle: `talk` flag (start/continue/end) creates/ends the voice; no packets 300 ms -> stop the source; `endOfStream` on talk-end.
- Voice bus: `AudioBus::Voice` before Count, extend name/key tables, `busVolume[7]`->`[8]` in the same change (old settings.txt keeps defaults). Voice does not duck.
- Mute: a session in the local mute/block list -> drop its packets, never create a voice.

## Net - what coordinator-16 (Multiplayer) must provide

- `NetMsg::VoiceChat`: enumerator after the last; reserve the next kNetProtocol (121; kNetProtocol is 120 today) in tools/ci/protocol_reservations.txt, bump + history comment (manual edit; checklist ui-ux.recipe-add-a-netmsg; `LimitOf` ~{60, 120}/s).
- `struct MsgVoiceChat`: `from` (sender session, as MsgChat), `seq` (per-sender monotonic), `talk` (0 continue, 1 start, 2 end), `opus` bytes (~60 B). No position.
- Delivery: low-latency, droppable (unreliable - coordinator-16's call); host relays only inside the hearing radius (precedent SpellFx #2597); client sends only while PTT held, NetGuard drops the excess.

## Tools (#3134 must-haves)

- Per-player mute + volume: roster UI (UI part), stored client-side, never in the world save.
- Block: client-side list by player UUID (settings.playerUuid, #346 player UUID); a blocked session never plays. Report: the UI part's roster row via the server's report channel; Audio honours the list.
- All-incoming off: "voice received: off/low/normal" setting + Voice bus volume row (UI part). Input device + level: settings rows, dropdown, meter (UI part).

## Open questions (user decisions)

1. Default gate: PTT vs open mic (VAD). Rec: PTT (2026-12-08 ruling, privacy); VAD later as an option.
2. Hearing/relay radius. Rec: 50 m (inside AudioAttenuation max 60 m; SpellFx 128-150 m is visual, too wide for voice).
3. Defaults: mic capture OFF until enabled (privacy); incoming voice ON in multiplayer (overhearing ruling), with the mute switch above.

## Build parts (4, disjoint files)

1. Audio - capture/encode/Voice bus: vendor third_party/opus, CMakeLists.txt, src/engine/voicechat.h (whole API + send/recv callbacks), src/engine/voicecapture.cpp, src/engine/audiomixer.h, src/space/menus.h (busVolume[8], voice fields). Tests: PTT gate, frame timing, device-list parse, settings round-trip.
2. Audio - receive/playback (bases on 1): src/engine/voiceplayback.cpp: decode, jitter buffer, resample, ring feed, PcmSource lifecycle, mute filter. Tests: jitter ordering/drop, resample, talk lifecycle.
3. Multiplayer - transport (coordinator-16; bases on 1's header): src/engine/netproto.h/.cpp, src/space/netguard.h/.cpp, src/space/hostserver.cpp, src/space/netclient.cpp, tools/ci/protocol_reservations.txt. Bump = reviewer manual edit.
4. UI - settings/tools (coordinator-18; bases on 1-3): src/space/menus.cpp rows (enable, device, meter, PTT key, incoming volume), roster mute/block, HUD speaking indicator.

Docs follow-up (rides with part 1): docs/project/features.md (#3134-#3136) and docs/project/design/voice-and-npc-dialogue.md say "not designed" - point them here.
