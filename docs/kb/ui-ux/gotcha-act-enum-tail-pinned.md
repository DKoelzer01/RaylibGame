---
id: ui-ux.gotcha-act-enum-tail-pinned
title: "The Act enum tail is pinned: insert a new action before MagicSight; appending after Ability breaks the build"
kind: gotcha
area: ui-ux
topics: [input, menus, bindings]
sources: [src/space/menus.cpp, src/engine/playerinput.h, src/engine/playerinput.cpp, "#3406"]
paths: [src/engine/playerinput.h, src/engine/playerinput.cpp, src/space/menus.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 4ecf5285 kb-uiux-triage-3893f
status: draft
---
**Symptom:** appending a new action enumerator after Ability breaks the build.

**Cause:** the tail of `Act` (src/engine/playerinput.h) is pinned in three places: a static_assert in src/space/menus.cpp ("the magic actions sit just before the ability key" - MagicSight, Cast, SpellPrev and SpellNext at Count-5 through Count-2, Ability at Count-1), and the PlayerInputSpellKeys and PlayerInputAbility tests in src/engine/playerinput.cpp, which assert the same relative positions.

**Do:** insert a new action before MagicSight, and add a new test instead of editing the pinned ones. The kDefault and kActs arrays in src/engine/playerinput.cpp are indexed by Act and must stay in enum order.
