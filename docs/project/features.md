# Feature registry

State: **Shipped** on by default on staging; **Flagged** built, off by default; **Building** partly merged, work open;
**Designed** design exists, little or no code; **Idea** issue only; **Planned** issue and rulings recorded, no code yet. Checked 2026-12-08 against staging (#3139 merge),
env-flag defaults in src/ and merged PRs, then reconciled with the knowledge store's area state cards the same day
(where the code had moved past a card, the code wins). Priority is in roadmap.md (from the knowledge store).
The Design column points at docs/project/design/ (added 2026-12-08, phase 2); each design file lists its own sources.

| Feature | Area | State | Flag | Design | Issues open | Waiting on Dewey |
|---|---|---|---|---|---|---|
| Voxel planet, GPU terrain (Plan 6) | terrain | Shipped | - | design/terrain-generation.md | #148 deferred | - |
| Erosion terrain and formations (Plans 7, 9) | terrain | Shipped | RAYLIBGAME_EROSION=0 off | design/terrain-generation.md | - | - (Plan 9 decisions are in #586's body) |
| Surface model (#2516) | terrain | Building | - | design/surface-model.md | #2526 5c, #2527, #2528, #2530-#2532 (#2525 and #2526 5b on staging, on by default) | R2/R3 go; #2529; lakes and water (#2526): a design spike was ruled 2026-12-09 (#3331), no sim code until it is reviewed |
| Overhangs and arches (#999) | terrain | Designed | - | design/overhangs.md | #1231-#1237 | - (amendment recorded 2026-12-08) |
| Caves and underground (#1465, #2070) | terrain | Building | caves on | design/underground.md | #2070 step 4+, #1467, #1468, #1471 | - (#1468 answered 2026-12-08) |
| Biome variants (#1964) | terrain | Shipped | - | design/biome-variants.md | #1964 and #1980-#1987, #1989, #1990 still open | - |
| Water (3D cell sim, Plans 4, 7, 10) | water | Shipped | - | design/water.md | #968 (P1), #1504 (P1), #2205, #3071, #2040, #2762, #333 (MP fluid) | - (GPU water surface #3449, phases #3450-#3455, on staging behind RAYLIBGAME_WATER_HF=1, fluid.cpp TilesOn; damping and sub-unit carry on by default, ruled 2026-12-09/10 (#3437, #2762): FLUID_DAMP=0 / FLUID_CARRY=0 turn them off) |
| Body frames (Plan 11, #667) | water | Flagged | RAYLIBGAME_FRAMES=0 off | design/body-frames.md | #2114 (F8a, approved 11-27, waits on a playtest build), #2113 (F8b), #1412 (F4), #1703 | - |
| Rendering and lighting | lighting | Shipped | translucent on | design/lighting.md | #1576, #1924 (TAA and render scale built on staging: src/engine/taa.cpp, render scale #3383, menus.cpp; AA menu row #3430 pending), #3041-#3043 | - |
| Ladder T0-T7 and research (#1271, #1030) | progression | Shipped | RAYLIBGAME_LADDER=0 off | design/progression-ladder.md | #1694 steps 2+ | - |
| Machines, multiblocks, belts, conduits, power | progression | Building | - | design/machines-and-logistics.md | #2559, #3063-#3065, #997, #3001, #3004, #3005 | #3016 side shafts (ruled 2026-12-04 in decisions.md; check #3016) |
| Quests | progression | Shipped | - | design/progression-ladder.md | - | - |
| Combat steps 1-4, 7 (#1215-#1222) | lighting | Shipped | COMBAT1..7=0 off | design/combat-and-gear.md | #1222, #3015 | - (#3015 approved 2026-12-08: delete after the develop playtest) |
| Armour over the suit, composed (#1220) | lighting | Building | - | design/combat-and-gear.md | #1220; #3330 merged 2026-12-09 (composed armour) | - (joined players get no worn armour yet: protocol bump; numbers GUESS) |
| Floating damage numbers (#3388) | lighting, ui-ux | Building | Settings > Gameplay "Damage numbers" (on) | design/combat-and-gear.md | #3388 (in PR), #3391 (typed numbers on a joined client), #3356 (crit flag) | - (sizes, fade and colours GUESS) |
| Gear rarity and affixes (#3329) | lighting | Building | - | design/gear-rarity.md | #3329, #3330 (armour, rework to composed), #3352 (loot rolls: ruin caches and creature kills, in PR), #3353 (salvage + bench affix, in PR), #3354 (reforge at the anvil: reroll and raise Uncommon to Mythic, protocol 102, built; affix transfer onto a plain same-tier-or-higher copy of the same kind, source consumed, values re-rolled in the new tier, protocol 103, built; socketing, protocol 104, built (netproto.h 102-104, all #3354; costs confirmed 2026-12-10: transfer 2/3/4/6/8 shards, socketing 2/2/3/4/6/8, caps 1/1/1/2/3/3); Ancient waits for Ancient essence), #3356 (crits as affix stats + knife base crit, in PR; a joined client's crit number: #3391), #3355 (elite creatures: PR A data, seeded roll, save, drops bump, real creature tier and XP; modifier effects PR B; the tell, the net bits and spawn chances on PR C, in PR; all numbers GUESS) | - (ruled 2026-12-09; numbers GUESS; loot_rarity.txt weights, chances and pools GUESS) |
| Skills overhaul (#167) | lighting, progression | Building (7 skills shipped; framework slice 1 built: RuneScape curve, six tiers, keystone loadouts, Excavation merge; slice 2A built (#3358): six melee and defence skills, tier 1-3 trees, XP events, combat level; ranged slice built (#3359): Bows, Firearms and Thrown, tier 1-3 trees, hit and kill XP; joined players' melee and ranged XP and perks on the host (#3433); cheap stat nodes with a hook (#3433 PR 2): back-hit, crit chance and damage, projectile speed, shot recovery, medium-armour stamina regen; three synergy perks built (#3362); keystones, abilities and capstones Designed) | - | design/skills.md | #167 | - (ruled 2026-12-09; numbers GUESS) |
| Endgame: trials, bosses, bounties, raids | lighting | Designed | - | design/endgame.md | #3329, #3095, #171 | - (ruled 2026-12-09) |
| Creatures (Plan 12) | lighting | Shipped | CREATURES=0 off | design/creatures.md | - | - |
| Learned creature minds (#3089) | research | Building | - | design/creature-minds.md | #3092-#3095 (#3091 S1a merged: PRs #3226 #3273, closed 2026-12-10; motor machine on staging, creatures.h MotorState) | - |
| Difficulty table over the mind features (#3294) | lighting | Building | `--gym-mind-difficulty` (gym check) | design/creature-minds.md | #3294 (in PR) | - (all table values GUESS) |
| Dungeons (#719) | terrain | Shipped | DUNGEONS=0 off | #719; design/underground.md | - | - |
| Magic crafting and essence (#1001) | progression | Shipped | on by default (#3792, 2026-12-11); RAYLIBGAME_MAGIC=0 turns off | design/magic-crafting.md | #1402, #2394-#2399, #2409 | - (pass 2 answered 2026-12-01, recorded) |
| Spell grammar (#2578) | ui-ux | Building | magic flag | design/spells.md | #2916 merged 2026-12-11, #2917, #2919, #2920, #2922, #2782 (#2918, #2921, #2923 on staging) | - (#2920 approved 2026-12-08) |
| Magic visuals (#2769) | lighting | Building | magic flag | design/magic-visuals.md | #2771, #2772, #2774, #2776 | - |
| Multiplayer (#303) | ui-ux | Shipped | - | design/multiplayer.md; docs/multiplayer.md (as-built note) | #333, #336, #2824, #3010, spell phase 8 | - |
| Rockets, stations, Luna | space | Building | - | design/space.md | #1275, #1276, #1278, #1279 | - (hatch cost and gate: Progression balances, 2026-12-08) |
| Star body, planets T10+ (Plan 13) | space | Building | RAYLIBGAME_STAR=1 on (stage 1) | design/space.md | #1273 (In review), steps 7-11 (wait on frames) | star size and distance GUESS |
| Audio v2, Steam Audio (#1003) | ui-ux | Flagged | RAYLIBGAME_AUDIO_V2=1 on | design/audio.md | #1238-#1246 | - |
| Voice chat, talk to NPCs (#3134-#3136) | research | Idea | - | design/voice-and-npc-dialogue.md (not designed) | #3134, #3135, #3140 | - |
| Art pipeline and models | art | Shipped | - | design/art.md; docs/art | #1996, #2454, #2456, #2559, #2685 | - (#2456 trial approved 2026-12-08) |
| AI playtester (#3086; tooling, likely the base of humanoid brains) | tools-and-ci | Building | - | design/ai-playtester.md | #3097-#3101 remaining | - |
| In-engine model runtime (#3104) | research | Designed | - | design/model-runtime.md | #3115 (probe, In progress), #3114-#3129, #3140 | - (2026-12-08 probe results in #3115: the net plus a 20 ms duty pause costs about +0.6 ms p50 / +2.5 ms p99 over the scripted baseline) |
| LLM trader dialogue (#3104) | research | Flagged | RAYLIBGAME_TRADER_LLM=1 on; scripted fallback when off or the engine fails | design/model-runtime.md | #3212 (dialogue screen + stand-in trader), #3327 (trader adapter training), #3126 (playtest on a synthetic model), #3211 | No non-test caller of Trader_TalkBegin yet (src/space/trader.cpp; UI lane paused); weights and the trader .rba adapter do not ship, so the engine backend cannot run in a stock checkout; the buy side waits for the additive wants line (Trader_BuildCtxJson emits sell-only, src/engine/llm/aivalidate_trade.cpp); engine and fallback in src/space/llm.cpp |
| Other local-model ideas (#3074-#3087) | research | Idea | - | design/creature-minds.md, design/model-runtime.md | #3074, #3075, #3087 are P1 studies (2026-12-07) | which of the rest to keep |
| Engine editor (#2455) | tools-and-ci | Designed | - | design/editor.md; docs/notes/editor-design.md | #2455 | - |
| Interface, map and accessibility (#810, #1017) | ui-ux | Shipped | - | design/accessibility-and-ui.md | #1017, #1725, #1692 | - |
| Saves v14 (#1693) | core | Building | - | design/saves-and-engine.md | #1693, #1881 | - |
| Civilization and history generation (#3146) | research | Planned | - | - (rulings in docs/notes/decisions.md, "Civilization, history and humanoid minds", 2026-12-08; no design file yet) | #3146 (tracking; steps #3147, #3151, #3154, #3161-#3180), the two eras of #1465 | - (seeded deterministic history sim at worldgen, no model there; prose lazy; nothing built on staging) |
| Colony management (#3181) | gameplay | Planned | - | - (rulings in docs/notes/decisions.md, "Colony management", 2026-12-08; no design file yet) | #3181, #3188-#3193, #3198, #3199; settlements #171 | - (no town-hall block; RimWorld-style needs; a town gives goods and production, services (healers, smiths, scholars), defence and knowledge that a factory cannot, and its economy carries the currency sinks (#3079; #171 quest rewards)) |
