# Vision

Confirmed by Dewey 2026-12-08 ("those work as the main pillars for now"). Sources: decisions.md rulings (dates given),
the plan pages, README. Where two sources disagreed the newest ruling was used and the conflict is listed in sources.md.

## What the game is
A sandbox survival and automation game on a whole, round, diggable voxel planet (a 60 km home planet, a moon and an
asteroid ring), built on a from-scratch raylib engine. No story campaign. A GregTech-style ladder takes the player from
bare hands to orbit, and space is where the large-scale game begins. Working title **Ringbound**, everywhere (2026-11-24,
confirmed 2026-12-08).

## Pillars
1. **Progression ladder.** Tiers 0-7 on Terra (T0 Primitive, T1 Copper and bronze, T2 Iron and rotation, T3 Steam and
   steel, T4 LV, T5 MV, T6 HV, T7 Rocketry), research gating from T3 (#1271, #1030; 2026-11-19..21). Tiers 8-15 follow
   Plan 13, one destination per tier (8 Orbit and Luna, 9 Belt, 10 Tempest ... 15 fold drive). Every machine has tiered
   variants; components GregTech-style with a fair cost and no grind (#1427, #1614). Multiblocks formed by hand (#1429).
   Power ladder with fission (#1696). About 7 h to the first EBF (#1694).
2. **One cohesive terrain.** A 0.25 m voxel lattice; an erosion bake (Plan 7, option B #1964); one surface model with
   baked rivers, falls set by rock, ponds and lakes as one rule (#2516, 2026-11-29); overhangs from a noise field, rare and
   geology-driven (#999, 2026-11-19, amended 11-29); the underground overhaul below it, bands 25-250 / 250-500 / 500 m to
   the mantle (#1465).
3. **Water as a system.** A 3D cell sim at 0.25 m; sea, rivers and large lakes infinite, small ponds finite; buckets,
   pipes and pumps; server-authoritative in multiplayer (#333).
4. **Weighty combat and composed gear.** Stamina, block, parry (tap parries, hold blocks), dodge, poise; all tools and
   weapons built from parts with quality, sockets and wear (#1446, #1449); anvil forging minigame (#1613); armour caps
   about 95% (#166).
5. **Creatures with learned minds.** Surface fauna plus cave species and factions (Plan 12); a learned behaviour backbone
   over a hand-made motor layer, behaviour trees as fallback (#3089, 2026-12-07); budget 200 active / 30 engaged (#1650).
6. **Magic split in two.** Crafting, machines and essence belong to progression; spells, rituals and adventure to UI/UX
   (2026-11-23). A Noita-style spell grammar, phases 2-10 including multiplayer parity (#2578). Drawn glyphs are out.
7. **Multiplayer at full parity.** Authoritative server, listen server first, 8-32 players, shared world and progression,
   per-player inventory, teams, claims and PvP (#303). Every feature reaches parity.
8. **Space for real.** Body-relative frames (Plan 11, #667), rockets from parts, stations, docking, the star as a body,
   six planets and about ten moons (Plan 13, #1262).
9. **An in-game model stack on our own runtime.** One small shared base model with adapters (#3103), a bespoke in-engine
   runtime (#3104), text sanitised (#3105); proximity voice chat and talking to NPCs by voice are in scope (#3134,
   #3135, 2026-12-08); everything the game uses ships in the install (2026-12-08).
10. **Look and feel.** Stylized, higher resolution than Minecraft but unrealistic, some PBR; the current low-poly look
    stays with better animation and textures (#2450); Steam Audio, sparse music.

## Tooling, not a pillar
The AI playtesters (#3086) are mainly tooling; they will likely become the backbone of humanoid brain logic (2026-12-08).

## Engine floor
OpenGL 4.3 required (#185); doubles for positions; fixed 60 Hz sim steps.

## Out of scope (as ruled)
Story campaign; skills gating tech; drawn-glyph magic; peer-to-peer lockstep; nutrition and spoilage.
