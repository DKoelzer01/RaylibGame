---
id: lighting.composed-tools
title: "Composed tools and weapons: one item per class, stats from parts"
kind: subsystem
area: lighting
topics: [items, tools, weapons, crafting, anvil]
sources: [src/engine/composed.h:Composed_Stats, src/engine/composed.h:Composed_MakeData, src/engine/composed.h:Composed_ConvertInventory, src/engine/tools.h:ToolOf, src/engine/tools.h:gToolDataOf, src/engine/inventory.cpp:Inventory::addInstance, resources/data/composed_classes.txt, resources/data/part_materials.txt, "#1449", "#1219", "docs/notes/decisions.md Rulings 2026-11-22"]
paths: [src/engine/composed.cpp, src/engine/composed.h, src/engine/tools.h, src/space/toolwear.h, resources/data/composed_classes.txt, resources/data/part_materials.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
Every tool and weapon is one item id per class (`tool_pickaxe`, `tool_hammer`, `weapon_sword`...) whose materials, quality and wear live in its item data record (#1449, #1219; `lighting.item-data`). The old per-tier ids (`iron_pickaxe`) are converted on load (`Composed_FromLegacy`, `Composed_ConvertInventory`).

**Data.** `resources/data/composed_classes.txt` (the classes and their parts) and `part_materials.txt` (per material: tier, hardness, toughness, density, sockets, a durability factor as handle or binding). Part items are named `<material>_<part>`: `bronze_pick_head`, `wood_handle`, `leather_binding`.

**Stats (`Composed_Stats` -> `ComposedStats`).**
- durability = 25 x head toughness x handle factor x binding factor x quality (an emerald gem: x1.25, GUESS);
- damage = (3 + 3 x head hardness) x quality;
- quality 75-130 % (`kComposedQualityMin`, `kComposedQualityMax`); machines make 100 %. Hand forging at the anvil scores 75-130 % (`Forge_Quality`), capped by the anvil and the smith's level; the Quick forge gives 95 (#1613, `lighting.forge-disassembly`). A forged head carries `q` and assembly passes it on; what is not forged is 100 %. Grades by `Forge_Grade` (forge.cpp): Crude below 90, Common below 110, Fine below 125, Masterwork from 125.
- Tool tier = the head material's tier clamped to 1-4; weight = 0.4 x head density + 0.3 x handle + 0.05 x binding.

**API (src/engine/composed.h).** `Composed_Load`, `Composed_Is(id)`, `Composed_Class`, `Composed_Material`, `Composed_Stats`, `Composed_MakeData`, `Composed_FromParts`, `Composed_HammerTier`, `Composed_AddWear`, `Composed_AnvilStrike`, `Composed_IsHeadPartOf`, `Composed_PartQuality`, `Composed_IsGem`, `Composed_SetGem`, `Composed_FromLegacy`, `Composed_LegacyId`, `Composed_ConvertInventory`, `Composed_DisplayName`, `Composed_PartsText`.

**Assembly (#1723).** `Composed_Assemble` builds a tool or weapon from parts: `lighting.composed-assembly`. `Inventory::addInstance` also credits `obtained[legacy id]` (when `credit`) and passes the legacy id to `onAdded`, so an assembled pickaxe still satisfies "get stone_pickaxe" assertions.

**Tools side (tools.h).** `ToolType {Hands, Pickaxe, Shovel, Axe, Hoe}`; `ToolSpec {type, tier}` with tier 0 hands, 1 stone, 2 iron, 3 steel, 4 titanium. `ToolOf(id)` and `ToolOf(id, data)`; the hook `gToolDataOf` (set to `ToolWear_HeldData`) supplies the held copy's record. `DigRuleFor` gates what a tool can dig. Plain-tool durabilities: stone 150, iron 400, steel 900, titanium 2000. Wear: composed copies carry `w` in their record; `ToolWearState` keeps wear per id for plain tools. The comment in tools.h that items are `<tier>_<type>` is older than composed classes.

**Rulings.** Taking a composed item apart gives the raw materials its parts were made of, scaled by tier yield and remaining durability, not the parts; only the disassembler does it, never the inventory window (`lighting.decision-gameplay-rulings`).

**Tests.** Unit: `Composed.DefaultPartsReproduceTodaysTools`, `.StatsFollowTheParts`, `.HammerTierAndWear`, `.ConvertInventoryMovesOldToolsAndTheirWear`, `.AssemblyFromPartItems`, `.NamesAndPartsForTheUi`, `.UnknownsAreNotValid`; `ToolWear.ComposedToolsWearInTheirOwnRecord`. Scenarios: `tools/composed-convert`, `combat/weapons-composed`, `visual/held-items`.

**Do not:** add a new per-tier tool id; test "has a pickaxe" with `count()`; change a material row without running `Composed.DefaultPartsReproduceTodaysTools` (it pins that default parts equal the old tools).

**Affixes in the stat block (#3351).** `Composed_Stats` has a `mods` member (`GearMods`): durability x (1 + durability affix), weapon damage x (1 + dmg_pct) while wear < durability. `Weapon_TimeScale` divides by 1 + atk_speed; `Weapon_GemEffect` multiplies poise by 1 + poise_dmg; `Weapon_StaminaScale` (melee.h) clamps 1 - stamina_cost to 0.5..1 and `MeleeFrame` applies it. `ArmourStatsOf` adds flat_armour and res_* (scaled by the slot share inside `Gear_ModsOf`), res_all, lighter; `Armour_Totals` holds the materials at 0.75 and lets the affix and unique bonuses raise that to 0.95, #3687 (`lighting.composed-armour`). `GearTip_Lines` (geartip.h) builds the compare lines. A copy above Common prints "quality NNN%" in `Composed_PartsText` instead of the grade word.
