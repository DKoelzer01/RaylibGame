---
id: progression.gotcha-tome-research-table-gate
title: Tome pages that need research_table are reachable only by aspect purchase
kind: gotcha
area: progression
topics: [tome, magic, tiers]
sources: [resources/data/tome.txt, resources/data/caches.txt, resources/data/loot.txt, resources/data/quests.txt]
paths: [resources/data/tome.txt, resources/data/caches.txt, resources/data/loot.txt, resources/data/quests.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 591525d9 kbp2-g1
status: draft
---
In `resources/data/tome.txt` the pages `siphon`, `distillery`, `circle_rituals`, `shrine`, `insight` and `rot_mastery` say
`needs research_table` (`transmutation` needs only `first_sight`); the `research_table` page itself (branch alchemy, cost
order 4 crystal 2) says `needs first_sight`. `research_table` is in no `caches.txt` draw and no `loot.txt` row, and the
Arcane quest steps a0-a5 (`quests.txt`) carry `-` as reward, so buying the page with aspects (`Tome_Unlock`) is the route
to it.

**Consequence:** content on those pages (the siphon, the shrine, the distillery and the cauldron behind it) cannot come
before the research table in a tier plan. Check `tome.txt` for the current `needs` before relying on this card.
