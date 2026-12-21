# Audio toast remainder after the #4024 slices (inventory, staging 4d472f8b)

Ruling (#4024): events are read by sight and sound, words only through Subtitles. Slices #4073, #4081, #4098 moved every creature-narration toast in src/space/animals.cpp to captions. What stays as toasts by user ruling: animals.cpp player-state lines (Too tired, Too young, Not yet, product harvest) and combat.cpp grave/death/no-room lines. Remaining event-narrating toasts (cue = Audio_Play at or near the site; caption = Subtitles_Event):

| file:line | event | cue | caption | fix |
|---|---|---|---|---|
| burdensymptoms.cpp:122 | shade Warn: "A shade is coming" | none at site (shade has creature_* sounds once spawned) | yes, :123 | delete toast |
| burdensymptoms.cpp:132 | shade Dismiss: "The shade loses you and fades" | none | none | caption at the shade pos, delete toast |
| fishing.cpp:63 | "Caught a X!" | Sfx::Pickup :64 | none | delete (inventory add + sound carry it) |
| fishing.cpp:77 | "Bite! RMB now" | reused hiss Sfx::Error :76 | none | caption; instruction text is an open question |
| fishing.cpp:80 | "It got away" | none | none | caption or delete (open question) |
| trapping.cpp:81 | snare held small game | Sfx::Pickup :82 | none | delete (inventory add + sound carry it) |
| events.cpp:145 | "A meteor came down N m away" | Sfx::Dig :144 | none | caption with the distance, delete toast |
| events.cpp:250 | "A meteor shower lights up the sky" | none (streaks are visual) | none | caption, delete toast |
| rocket.cpp:474 | "The X is overheating: N% damaged" | none (machinesounds.cpp has no overheat cue) | none | caption; numbers are an open question |
| rocket.cpp:656-658 | crash / hard landing / touchdown | Sfx::Build :659 | none | caption the outcome, delete toast |
| rocket.cpp:666 | "Impact: parts broken" | none on the bounce path | none | add cue + caption |
| gameui.cpp:500 | "The circle's strain breaks over you" (transmutation circle backlash) | none | none | caption, delete toast |

Adjacent, outside #4024 scope (equipment, not creature/combat/machine): toolwear.cpp:52/58/67/76 tool-worn-out and broke toasts; the broke lines have an Sfx::Error cue (:57, :75) but no caption.

## Suggested batches (each under 400 changed lines, at most 3 files)
1. Combat lane (coordinator-13): burdensymptoms.cpp shade pair - delete both toasts, add the Dismiss caption at the shade position (important=true); unit test on GameUI_TestToastCount. Files: src/space/burdensymptoms.cpp + its test.
2. UI lane (coordinator-18): fishing.cpp and trapping.cpp - delete the caught/snare toasts, caption bite and got-away. Files: src/space/fishing.cpp, src/space/trapping.cpp + tests.
3. Audio lane: events.cpp, rocket.cpp, gameui.cpp - captions for meteor, shower, landing, impact, overheat, circle strain, plus the missing cues (bite, meteor boom, impact crunch). Files: src/space/events.cpp, src/space/rocket.cpp, src/space/gameui.cpp.

## Open questions (design calls)
- fishing.cpp:53/77 teach controls ("RMB now"): keep as instruction toasts or move to captions?
- Meteor distance and overheat percentages/temperatures carry numbers with no sound or visual equivalent: caption them or lose the information?
- Should toolwear broke/worn-out toasts be folded into this rule (they narrate an equipment event)?
