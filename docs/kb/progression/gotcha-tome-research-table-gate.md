---
id: progression.gotcha-tome-research-table-gate
title: Tome pages that need research_table are reachable only by aspect purchase
kind: gotcha
area: progression
topics: [tome, magic, tiers]
sources: [resources/data/tome.txt, resources/data/caches.txt, resources/data/loot.txt, resources/data/quests.txt, "#3771"]
paths: [resources/data/tome.txt, resources/data/caches.txt, resources/data/loot.txt, resources/data/quests.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-12 ddcb6fa9 kb-review-6
status: draft
---
In `resources/data/tome.txt` the pages `siphon`, `distillery`, `transmutation`, `shrine`, `insight` and `rot_mastery` all say
`needs research_table`; the `research_table` page itself (branch alchemy, cost order 4 crystal 2) says `needs first_sight`.
`research_table` is in no `caches.txt` draw and no `loot.txt` row, and the Arcane quest steps a0-a5 (`quests.txt`) carry `-`
as reward, so aspect purchase (`aspects.txt`) is the only route to it (verified 2026-12-12).

**Consequence:** a tier plan that puts research_table content after T1/T2 content inverts prerequisites: the T1
transmutation circle (#2391), the T2 siphon (#1252) and the shrine (#2402) pages sit behind it. #3771 proposes changing
those `needs` to `first_sight` instead of adding cache or loot rows; check `tome.txt` for its current state before relying
on this card.
