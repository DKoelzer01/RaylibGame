---
id: lighting.item-data
title: Item data: the per-copy record on an inventory slot
kind: subsystem
area: lighting
topics: [items, inventory, saves, protocol]
sources: [src/engine/itemdata.h:ItemData::Sanitize, src/engine/itemdata.h:ItemData::Valid, src/engine/composed.cpp:Composed_Stats, src/engine/itemdata.h:ItemData::Get, src/engine/inventory.h:Inventory::held, src/engine/inventory.h:Inventory::count, "#1446", "docs/notes/decisions.md Rulings 2026-11-19 to 2026-11-21 Weapons"]
paths: [src/engine/itemdata.cpp, src/engine/itemdata.h, src/engine/inventory.h, src/engine/inventory.cpp]
confidence: code-verified
supersedes: [lighting.inv-item-data-sanitized]
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
An inventory slot can carry a small text record that belongs to that one copy of the item (#1446): `InvSlot::data`, in the form `key=value;key=value`.

**Keys in use.**
| key | meaning |
|---|---|
| `h` | head material |
| `g` | grip / handle material |
| `b` | binding material |
| `q` | quality in % |
| `s` | sockets |
| `w` | wear (uses spent) |
| `j` | gems set in the sockets, comma-separated (`j=ruby,sapphire`; read in `Composed_Stats`, not listed in itemdata.h) |

**API (src/engine/itemdata.h).** `ItemData::Get(data, key)`, `GetInt`, `Has`, `Set` (an empty value removes the key), `SetInt`, `Sanitize`, `Valid`.

**Rules.**
- An item with data never stacks: one slot, one copy.
- **Invariant: values hold no space, `;`, `=`, `|` or line break.** `Set` and `SetInt` sanitize (`Sanitize`); `Valid` checks a whole record. The record is embedded in save lines and protocol fields that use spaces, `|` and line ends as separators: a bad value splits the line in the wrong place and shows only after a load or on the other side of a connection. Free text (a player-given name) needs an encoding step first.
- `Inventory::count(id)` counts plain units only; `Inventory::held(id)` also counts copies with data (`lighting.gotcha-count-vs-held`).

**Inventory layout (inventory.h).** `kCols` 10, `kRows` 5, `kGrid` 50 (slots 0-49), `kHotbar` 10 (slots 50-59), `kSlots` 60; the off hand is cell 60 (`kOffHand = kSlots`), so `kCells` is 61.

**Who writes records.** `Composed_MakeData` / `Composed_FromParts` (tools and weapons), `Composed_AddWear`, `Composed_SetGem`, the anvil (`Composed_AnvilStrike`). Thrown weapons carry their record through the projectile (`ProjSpawn::itemData`) and land with it.

**Factory rule (user, 2026-11-22):** chests hold items with data for players; belts, inserters and machines refuse them, except an assembler in Disassemble mode.

**Adding a key:** pick one unused letter, document it in itemdata.h, keep values to letters, digits and simple punctuation, and check every place that copies a slot copies `data` too (a conveyor once duplicated an item with data out of a chest).

**Tests.** Unit: `ItemData.SetGetAndRemove`, `ItemData.ValuesAreSanitizedForSavesAndProtocol`. Scenario: `tools/composed-convert` (a save and load keeps the record: head `stone`).

**Do not:** build a record by string concatenation (use `Set`); compare items by id alone where the copy matters.

**Per-copy rarity and affixes (#3351).** The record gains `r=<0..5>` (0 Common .. 5 Legendary) and `a=<id>:<milli>,...` (milli = value x 1000), read with `Gear_RarityOf`, `Gear_AffixesOf`, `Gear_ModsOf` (gear.h); rows in `affixes.txt` (10 columns) and `gear_tiers.txt`. Stats read live affixes through `Composed_Stats().mods` and `ArmourStatsOf`; a worn-out copy switches them off (the record keeps them). Keep an armour record under 200 characters (save tokens are read with %255s). No protocol or save bump. Bench ops that change them: `lighting.gear-bench`.
