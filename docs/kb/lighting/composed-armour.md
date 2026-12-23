---
id: lighting.composed-armour
title: "Composed armour: four classes, ArmourStats, worn records (#1220)"
kind: subsystem
area: lighting
topics: [armour, items, combat, saves]
sources: [src/space/armour.cpp:ArmourStats, src/space/armour.cpp:Armour_Totals, "#1220", "#3345"]
paths: [src/space/armour.h, src/space/armour.cpp, resources/data/armour_materials.txt, resources/data/composed_classes.txt, src/space/combat.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 8d1bcd14 kb-review
status: draft
---
Armour pieces are composed items: classes armour_head/chest/legs/feet (`composed_classes.txt`, role armour, head part plate). A copy's record uses the tool keys: h plate, g lining, b fittings, q quality 75-130, w wear. Parts are items `<material>_plate/_lining/_fittings` (iron_plate and steel_plate are the old plain items). `Composed_FromParts` has an armour branch (lining default fibre, fittings default the plate).

**Stats.** `ArmourStats(slot, plate, lining, fittings, q)` (armour.h) is the ONE function (flat, resist[6], poise, weight, durability); `armour_materials.txt` rows per material and role are for a whole set at 100 % quality, slots take `ArmourTune::kSlotShare` (.15/.40/.30/.15); quality scales protection and durability, not weight. `Armour_Totals` sums worn pieces (`SurvivalState::worn` = id[4] + data[4]) and caps resist: the materials' sum at 0.75 (`kResistSoftCap`), affix and unique bonuses add past it to 0.95 (`kResistCap`), as does the `all_resist` perk (`Combat_ApplyArmourPerks`, #3687). `Combat_RefreshArmour` feeds resist, poise, load kg (armour + a held weapon whose class role is weapon/both) and load class (15/25 kg: stamina x1/1.25/1.6, no speed cost). Affixes add through `ArmourStatsOf` (flat_armour, res_*, res_all, lighter; `lighting.item-data`).

**Wear and removal.** Each landed hit wears every piece a point (`Armour_AddWear`); a worn-out piece keeps its weight and protects nothing. `Armour_TakeOff` refuses when the bag has no free cell. Save: one `armour_worn` line with tokens "-" or "class@record". Replicated to joined players (#3345): the server sends `MsgArmourWorn` (its worn set), `NetClient` applies it in `OnMessage` (src/space/netclient.cpp, `case NetMsg::ArmourWorn`; a real client overwrites `LocalSession().survival.worn`), and equip or take-off go to the server through `NetClient_SendArmourOp`. Tests: `Armour.*`, `Combat.Armour*`, `Composed.ArmourAssemblyFromPartItems`, scenario `combat/armour-damage`.
