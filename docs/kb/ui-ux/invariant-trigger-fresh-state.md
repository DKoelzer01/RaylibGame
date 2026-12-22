---
id: ui-ux.invariant-trigger-fresh-state
title: A trigger payload starts a fresh shot state; modifiers never cross a trigger
kind: invariant
area: ui-ux
topics: [magic, spells, compiler]
sources: [src/space/spellcompile.cpp:ExpandCarrier, src/space/spelldeck.cpp:Deck_Finish, "#3695", "decisions.md 2026-12-11"]
paths: [src/space/spellcompile.cpp, src/space/spelldeck.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 714cae09 coordinator-19
status: draft
---
`spellcompile.cpp:ExpandCarrier` expands each trigger payload with a new `Ctx` that carries over depth, level, scope, frame and echo use only, so no modifier before a carrier reaches what its triggers release (user ruling, decisions.md 2026-12-11, #3695). Test: `SpellCompile.ModifiersDoNotCrossATrigger`.

Same ruling: the wait after a deck's last step is the longer of cast delay and recharge (`Deck_Finish`), a payload's delay counts into the step's wind-up (`SpellCompile.PayloadDelayCountsIntoWindup`), and switching slots resets the deck position, not its ready tick (`SpellDeck.SlotSwitchResetsPositionNotReadyTick`).
