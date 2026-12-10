---
id: ui-ux.spell-editor
title: The spell editor - a pure model (spelleditor) drawn by spelltab
kind: subsystem
area: ui-ux
topics: [magic, spells, ui, editor]
sources: ["docs/notes/architecture.md#Spell editor and HUD plate (#2598)", src/space/spelleditor.cpp, src/space/spelltab.cpp, src/space/spellgraph.h, "#2598", "#2917"]
paths: [src/space/spelleditor.h, src/space/spelleditor.cpp, src/space/spelltab.cpp, src/space/spellstyle.h, src/space/spellicons.h]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
The Spells tab (`GameScreen::Spells`, shown only with magic) edits the spell graph of the held focus.

**Model:** `src/space/spelleditor.h/.cpp` has no ImGui. It holds pin kinds, geometry in cells, hit-testing, the wire rules, delete rules, loop marking, a compile check after every change, the texts shown, and drafts per (item, book, slot). Wire rules: a Flow output holds one wire (a new wire replaces the old one); Deliver and Event outputs hold any number. Node positions snap to cells 0-255 (`kGraphMaxCell`). A cycle marks its wires and blocks Inscribe.

**View:** `src/space/spelltab.cpp` draws it with ONE `InvisibleButton` under the whole canvas; the model does the hit-testing. Parameter fields are `DragInt` with NoInput, so there is no text field and Tab/E keep closing the window. The Delete key is guarded by `WantTextInput`. Colours and sizes come only from `spellstyle.h`, icons from `spellicons.h` (`resources/data/spellicons.txt`).

**Inscribe / Clear:** offline and on a host they call `SpellHost_ApplyEdit(inv, item, book, slot, program, team, allTokens, winding)`; on a joined client `NetClient_SendFocusEdit`. The server's `FocusSlot` answer rekeys a plain copy's drafts to its new book (`ui-ux.focus-books`). The server refuses an edit that uses a token the team has not unlocked (a chat line; scenario `magic/spell-join-gated`).

**HUD plate:** `MagicSight_DrawHUD` shows the slot number, the next step's carrier and effect icons, an auto name and a pip per step. A joined client is not told the deck position and shows step 1.

**Tests:** unit tests `SpellEditor.PinTypeCompatibility`, `WireReplacesOnAOneWirePin`, `DeleteRules`, `SnapsToCells0To255`, `CycleMarksItsWiresAndBlocksInscribe`, `PlaytestSpellBuiltByEdits` (13 in all), `SpellTab.DrawsAndInscribesAWand`; scenario `ui/spell-editor` makes model calls, inscribes and casts. No test drives the canvas mouse.

**Rules for changes:** put behaviour in the model with a unit test, keep `spelltab.cpp` to drawing; never add an ImGui text input to the canvas; never put a colour or size literal in `spelltab.cpp`. Undo exists (`SpellEditor_Undo`, `kEditorUndoMax = 50` in `spelleditor.h`); box select, zoom and keyboard navigation of #2917 were not looked for.
