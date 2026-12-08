# Feature registry

State: **Shipped** on by default on staging; **Flagged** built, off by default; **Building** partly merged, work open;
**Designed** design exists, little or no code; **Idea** issue only. Checked 2026-12-08 against staging (#3139 merge),
env-flag defaults in src/ and merged PRs, then reconciled with the knowledge store's area state cards the same day
(where the code had moved past a card, the code wins). Priority is in roadmap.md (from the knowledge store).

| Feature | Area | State | Flag | Design | Issues open | Waiting on Dewey |
|---|---|---|---|---|---|---|
| Voxel planet, GPU terrain (Plan 6) | terrain | Shipped | - | Plan 6 page | #148 deferred | - |
| Erosion terrain and formations (Plans 7, 9) | terrain | Shipped | RAYLIBGAME_EROSION=0 off | Plan 7, Plan 9 pages | - | Plan 9 decisions 1-5 unrecorded |
| Surface model (#2516) | terrain | Building | - | decisions 2026-11-29; still-water note | #2526 5c, #2527, #2528, #2530-#2532 (#2525 and #2526 5b on staging, on by default) | R2/R3 go; #2529 |
| Overhangs and arches (#999) | terrain | Designed | - | Overhangs study page; #999 body | #1231-#1237 | placed-overhang amendment to record |
| Caves and underground (#1465, #2070) | terrain | Building | caves on | Underground Overhaul page | #2070 step 4+, #1467, #1468, #1471 | #1468 surface ruins |
| Biome variants (#1964) | terrain | Shipped | - | Biome variants page | - | - |
| Water (3D cell sim, Plans 4, 7, 10) | water | Shipped | - | Plans 4, 7, 10 Water | #968 (P1), #1504 (P1), #2205, #3071, #2040, #2762, #333 (MP fluid) | leak band until #2762 |
| Body frames (Plan 11, #667) | water | Flagged | RAYLIBGAME_FRAMES=1 on | Plan 11 page | #2114 (F8a, approved 11-27, waits on a playtest build), #2113 (F8b), #1412 (F4), #1703 | - |
| Rendering and lighting | lighting | Shipped | translucent on | many issues | #1576, #1924, #3041-#3043 | - |
| Ladder T0-T7 and research (#1271, #1030) | progression | Shipped | RAYLIBGAME_LADDER=0 off | Factory and Progression page | #1694 steps 2+ | - |
| Machines, multiblocks, belts, conduits, power | progression | Building | - | issues #1429, #1735, #1620, #1696 | #2559, #3063-#3065, #997, #3001, #3004, #3005 | #3016 side shafts |
| Quests | progression | Shipped | - | Plan 2 page | - | - |
| Combat steps 1-4, 7 (#1215-#1222) | lighting | Shipped | COMBAT1..7=0 off | Combat page | #1222, #3015 | #3015 delete old paths |
| Creatures (Plan 12) | lighting | Shipped | CREATURES=0 off | Plan 12 page; #1650, #1740 | - | - |
| Learned creature minds (#3089) | research | Designed | - | creature mind stack plan (notes) | #3091-#3095 | - |
| Dungeons (#719) | terrain | Shipped | DUNGEONS=0 off | #719 | - | - |
| Magic crafting and essence (#1001) | progression | Flagged | RAYLIBGAME_MAGIC=1 on | Magic page; docs/plans/magic-pass-2.md | #1402, #2394-#2399, #2409 | pass 2 Q1-Q9 to record |
| Spell grammar (#2578) | ui-ux | Building | magic flag | decisions 2026-11-30 | #2916 ready, #2917, #2919, #2920, #2922, #2782 (#2918, #2921, #2923 on staging) | #2920 OK |
| Magic visuals (#2769) | lighting | Building | magic flag | Translucency page | #2771, #2772, #2774, #2776 | - |
| Multiplayer (#303) | ui-ux | Shipped | - | docs/multiplayer.md (stale) | #333, #336, #2824, #3010, spell phase 8 | - |
| Rockets, stations, Luna | space | Building | - | Plan 13 page | #1275, #1276, #1278, #1279 | hatch cost and gate |
| Star body, planets T10+ (Plan 13) | space | Building | RAYLIBGAME_STAR=1 on (stage 1) | Plan 13 page | #1273 (In review), steps 7-11 (wait on frames) | star size and distance GUESS |
| Audio v2, Steam Audio (#1003) | ui-ux | Flagged | RAYLIBGAME_AUDIO_V2=1 on | Audio page | #1238-#1246 | - |
| Voice chat, talk to NPCs (#3134-#3136) | research | Idea | - | research notes only (#3136); not designed | #3134, #3135, #3140 | - |
| Art pipeline and models | art | Shipped | - | Art Pass page; docs/art | #1996, #2454, #2456, #2559, #2685 | style pick, #2456 trial |
| AI playtester (#3086; tooling, likely the base of humanoid brains) | tools-and-ci | Building | - | AI playtester plan (notes); decisions 2026-12-08 | #3097-#3101 remaining | - |
| In-engine model runtime (#3104) | research | Designed | - | runtime plan (notes) | #3115 (probe, In progress), #3114-#3129, #3140 | - |
| Other local-model ideas (#3074-#3087) | research | Idea | - | issues | #3074, #3075, #3087 are P1 studies (2026-12-07) | which of the rest to keep |
| Engine editor (#2455) | tools-and-ci | Designed | - | docs/notes/editor-design.md | #2455 | - |
| Saves v14 (#1693) | core | Building | - | #1693 | #1693, #1881 | - |
