---
id: core.gotcha-cast-refusal-toasts
title: Cast-refusal toasts: one DeckRefusalLine for both paths, burden-aware NoMana
kind: gotcha
area: core
topics: [spells, hud, magicsight]
sources: ["src/space/magicsight.cpp:DeckRefusalLine", "src/space/spellhost.h:SpellHostEvent", "#465", "#469"]
paths: [src/space/magicsight.cpp, src/space/spellhost.h, src/space/spellcastcore.h]
confidence: code-verified
supersedes: []
verified: 2026-12-12 2689f298 kb-cards-ui-core-inv
status: draft
---
Client cast feedback (magicsight.cpp): the remote result handler (magicsight.cpp, the NetCast result toast) and the local answer handler both route deck refusals through the shared `DeckRefusalLine`, so a refusal reads the same on both paths. The toasts distinguish EmptySlot, Fizzled, NoMana and Interrupted. The NoMana toast is burden-aware: `burdenOnly` on `SpellHostEvent` (spellhost.h, #2597) and on `SpellCastEvent` (spellcastcore.h) marks a NoMana where the step fits a full pool only without the burden surcharge, and the toast says so instead of a plain "no mana".

Why: DeckRefusalLine and the shared burden flag keep the wording identical across the two paths. Do not add a third refusal wording in one path only; extend DeckRefusalLine.
