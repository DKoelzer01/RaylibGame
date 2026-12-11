# Vision

Confirmed by Dewey 2026-12-08 ("those work as the main pillars for now"); routes, two new pillars, length and the win
condition ruled 2026-12-10/11 (decisions.md, "Game scope: routes, pillars and length" and the 2026-12-11 entries after
it). Sources: decisions.md rulings (dates given), the plan pages, README. Where two sources disagreed the newest ruling
was used and the conflict is listed in sources.md.

## What the game is
A sandbox survival and automation game on a whole, round, diggable voxel planet (a 60 km home planet, a moon and an
asteroid ring), built on a from-scratch raylib engine. No story campaign; light framing around the ending (2026-12-11).
A ladder of tiers takes the player from bare hands to orbit and on to the stars, and space is where the large-scale game
begins. Working title **Ringbound**, everywhere (2026-11-24, confirmed 2026-12-08).
The world has a society before the player arrives (2026-12-11): NPC towns and their economy exist from world start. The
player starts on the frontier about a day's travel from the nearest town, works there until they build their own, and
shapes their own place in it (#3818 (NPC town v0 at world start)). The native civilisation stays gone.

## Routes, not a spine (2026-12-10/11)
- Every tier gate has several routes; no style is the required spine. Four tracks from T1: tech, magic,
  explore+combat, civ building. T0 is a shared tech tutorial.
- A tier opens when the team completes N **milestones** of that tier from any tracks (2 a gate in T1-T3, 3 in T4-T6,
  4 from T7); each track offers at least N, so one track alone suffices. The tier then opens for every track, but each
  track's own content still needs its own steps (#3663 (tier gates open on N milestones)).
- **Mirror rule:** no style's core progression requires another style's machines.
- Rollout: a tier switches to the milestone count only when all four tracks are designed and playable for it.

## Length (2026-12-10; pacing 2026-12-11)
300-500 h to complete, in five phases of a few tiers. Main path 300 h (2026-12-11, #3664, all GUESS for tuning):
I Hearth and steam (T0-T3) 30 h, II Power (T4-T6) 40 h, III Leaving (T7-T9: rockets, Luna, the Belt) 60 h, IV Worlds
(T10-T14: two planet waves plus Terra) 135 h, V the Vigil (T15) 35 h; then an untiered epilogue (the fold drive, the
first jump, the infinite postgame). Supersedes the 2026-12-10 split (III 80, IV 90, V 60 h). The first EBF lands at
about 45-50 h. A team sharing progress divides the hours; targets do not scale. "No grind" means the hours come from
building, mastering and exploring, never from one hand action repeated beyond a stated count once an alternative exists.
- **Planets are pools:** each wave is a pool; finishing at least X of it (X = 2) opens the next set. Every planet is a
  full challenge of about 30 h (GUESS); finishing more takes longer and gives more benefit.
- **Carry-over:** each planet's export shortens later planets by about 10-20% (GUESS).
- **Length setting at world creation:** short, normal and long presets scale research and milestone costs (about 0.6x,
  1x, 1.5x, GUESS), so the same content fits about 180-450 h.

## Win condition (2026-12-11, #3662 (define what finishes the game))
Resolve the crisis of the Vigil relic. A player wakes it by reaching and touching it (T14); any one of four answers
resolves it: fold it away (tech), seal it (magic), destroy it (combat), negotiate (civ). By default it cannot be lost:
unresolved, it escalates to a ceiling and holds; a world-creation setting adds a fail state. Resolving it opens the
first interstellar jump. Details are phase V design.
Later 2026-12-11 (decisions.md "The Vigil, phase V"): the Vigil is a ring world with a precursor AI, holding an
imprisoned devourer. The relic is on the ring world and is touched at T15; every route reaches it through one precursor
gate repaired with relics from both planet waves. Four equal answers: seal by tech (a fold field), seal by magic (the
great glyph circle across the ley grid), reason with it (civ, through the precursor AI), or kill it. Each answer is a
chain of T15 milestones; in a team the first chain completed wins; each answer leads to a different postgame inside the
untiered epilogue. With the fail-state setting on, the game keeps a restore point from just before the crisis.

## Pillars
1. **Progression ladder.** Tiers 0-7 on Terra (T0 Primitive, T1 Copper and bronze, T2 Iron and rotation, T3 Steam and
   steel, T4 LV, T5 MV, T6 HV, T7 Rocketry), research gating each tier's recipes and machines (#1271, #1030;
   2026-11-19..21; since 2026-12-11 core research is one tech milestone, not the gate). Tiers 8-15 follow Plan 13, one
   destination per tier (8 Orbit and Luna, 9 Belt, 10 Tempest ... 15 fold drive). *(Ruling 2026-12-11: T8 Luna and
   the ring, T9 the Belt, T10-T12 the first planet wave and T13-T14 the late wave, each opened by planets done, T15 the
   Vigil, then the untiered jump epilogue; voltages stay on Terra research, one per tier.)* Every machine has tiered variants;
   components GregTech-style with a fair cost and no grind (#1427, #1614). Multiblocks formed by hand (#1429). Power
   ladder with fission (#1696). About 45-50 h to the first EBF (2026-12-10; was 7 h, #1694).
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
6. **Magic, a full route.** The power of place (ley lines, weather, geology); on by default (2026-12-11). Its own
   machines need no electricity and no tech parts; magi-tech machines are optional extras once both systems progress.
   Crafting, machines and essence belong to progression; spells, rituals and adventure to UI/UX (2026-11-23). A
   Noita-style spell grammar, phases 2-10 including multiplayer parity (#2578). Drawn glyphs are back for rituals, runes
   and wards (2026-12-11, #3793 (drawn glyphs for rituals and runes)). Late magic (2026-12-11, #3808 (late magic)): one
   shared ley grid of anchors, mastery by practice and trials, waystones and gates, magic tiers by materials and grid
   size.
7. **Multiplayer at full parity.** Authoritative server, listen server first, 8-32 players, shared world and progression,
   per-player inventory, teams, claims and PvP (#303). Every feature reaches parity.
8. **Space for real.** Body-relative frames (Plan 11, #667), rockets from parts, stations, docking, the star as a body,
   six planets and about ten moons (Plan 13, #1262). Since 2026-12-11 each body is a themed challenge that breaks core
   rules, with a local-only signature machine, a full ecology and an export that changes Terra; the player chooses the
   order, two bodies required per wave (space.md).
9. **An in-game model stack on our own runtime.** One small shared base model with adapters (#3103), a bespoke in-engine
   runtime (#3104), text sanitised (#3105); proximity voice chat and talking to NPCs by voice are in scope (#3134,
   #3135, 2026-12-08); everything the game uses ships in the install (2026-12-08).
10. **Look and feel.** Stylized, higher resolution than Minecraft but unrealistic, some PBR; the current low-poly look
    stays with better animation and textures (#2450); Steam Audio, sparse music.
11. **Exploration** (2026-12-10). Depth, ruins, outposts, hunts, quests and bounties, trials and bosses; with combat it
    is one route through every tier.
12. **Civ building** (2026-12-10). Settlers found in the world or sent by events live in the base and work machines;
    rooms and needs decide whether they stay (#3181 (colony management), #3774 (civ route phase I)). A civ has its own
    progression, mostly autonomous and guided by the player, and advances only through a triggered act, never offscreen
    or while the player is away; its tier advance is a ceremony (2026-12-11). This replaces "colonists never advance a
    tier". Civ arc T4-T13 (2026-12-11): a civ's tier is capped at the team's but a pushed civ keeps pace with a player;
    the player guides it with work orders; NPC towns and factions on Terra; from T9 each civ tier needs an off-world
    colony reached by the civ's own rockets or gates (decisions.md "Civ arc T4-T13"). NPC towns, their economy, quest
   boards and caravans exist from world start (decisions.md "Cross-route rules, the world, quests").

## Tooling, not a pillar
The AI playtesters (#3086) are mainly tooling; they will likely become the backbone of humanoid brain logic (2026-12-08).

## Engine floor
OpenGL 4.3 required (#185); doubles for positions; fixed 60 Hz sim steps.

## Out of scope (as ruled)
Story campaign (light framing at the ending is in, 2026-12-11); skills gating tech; peer-to-peer lockstep; nutrition.
Drawn-glyph magic left this list on 2026-12-11, and so did spoilage: #3802 (light food spoilage), simple food spoilage that
settlers' food stock needs too, countered by the stasis and tidy-and-keep wards.
