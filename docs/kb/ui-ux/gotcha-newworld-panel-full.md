---
id: ui-ux.gotcha-newworld-panel-full
title: The New World panel has no spare row under the difficulty row
kind: gotcha
area: ui-ux
topics: [ui, menus, layout]
sources: [src/space/newworld.cpp:NewWorld_Draw, "#4284", "#637"]
paths: [src/space/newworld.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 714cae09 kb-uiux-3893-b3
status: draft
---
**Trap:** a new option added as its own row under Difficulty runs into the bottom buttons.

**Cause:** in `NewWorld_Draw` the panel height is a fixed share of the screen (`kPanelH`), the bottom row is placed from
the panel's bottom edge, and `Scale()` grows with screen height, so a larger screen adds no room.

**Do:** put a new control in the difficulty row (it already holds the XP and world length buttons) and share its
width. Clamp widths derived from the row with `std::max(0.0f, ...)`: the panel width shrinks on narrow windows.
