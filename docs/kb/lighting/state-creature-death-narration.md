---
id: lighting.state-creature-death-narration
title: Creature-death narration rides the creature_death* wildcard caption, not the kill toast
kind: state
area: lighting
topics: [subtitles, creatures, narration, data]
sources: [resources/data/subtitles.txt, src/space/subtitles.cpp, src/space/animals.cpp:Kill, "#4024"]
paths: [resources/data/subtitles.txt, src/space/subtitles.cpp, src/space/animals.cpp]
confidence: code-verified
verified: 2026-12-13 kb-light-water-core-cards-3893e
status: draft
---
**The wildcard row.** `resources/data/subtitles.txt` carries the wildcard caption row `creature_death*` (level "all"), matching any species suffix.

**Prefix matching.** Subtitle table parsing (`src/space/subtitles.cpp`) treats a key ending in `*` as a prefix; lookup resolves a key to its best prefix match, so `creature_death*` covers every creature's death.

**For #4024-style toast removal:** removing a creature's kill or fall toast from `animals.cpp` `Kill()` does not leave the death without on-screen narration - the wildcard caption carries it, and the removed toast's own comment cited this caption as its reader.

**Check before claiming.** Before claiming narration is lost, verify the wildcard row exists in `subtitles.txt`.
