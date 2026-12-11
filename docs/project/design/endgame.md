# Endgame (trials, bosses, bounties, raids)

State: Designed (2026-12-09). Area: lighting (creatures, combat), terrain (POIs, lairs), ui-ux (leaderboards,
bounty board, multiplayer); route through the coordinator.
Tracking: #3329 (gear rarity, endgame comments), #167 (challenge tiers and scaling), #3095 (adaptive bosses), #171
(quest boards and bounties), #1465 (underground).

Sources (2026-12-09): the user's rulings recorded on #3329 and in docs/notes/decisions.md "Gear, skills and endgame
(user, 2026-12-09)"; draft Z:\claude-media\notes\gear\2026-12-09-endgame-draft.md.

## What it is
What keeps a long game hard and rewarding after the factory ladder: trials with endless challenge tiers, bosses on
every body, bounties, raids on your base, leaderboards and the unique/set chase, all feeding the rarity and affix loot
(design/gear-rarity.md) and the skills grind (design/skills.md).

**Ruling 2026-12-11 (decisions.md, "Win condition: the Vigil crisis" and "Tier gates: milestones from any track"):**
- The game now has an ending: a player wakes the Vigil relic (T14) and the team resolves its crisis by one of four
  answers (fold, seal, destroy, negotiate). The combat answer ("destroy it") and the crisis escalation (storms, guardian
  raids on bases, ley surges, up to a ceiling) belong to this area's phase V design with #3662 (define what finishes the
  game). By default the crisis cannot be lost; a world setting adds a fail state.
- Trials and bosses are milestones on the explore+combat route: a rank-1 trial at T5 and the first lair boss at T6,
  one milestone each, not the spine. Depth, outposts, hunts and quests/bounties are the route's main drivers.

**Ruling later 2026-12-11 (decisions.md, "Phases III-IV: milestones, numbering and voltages" and "Explore route: natural
gates and relics"; #3664 (design phases III-IV), #3804 (explore route natural gates and relics)):**
- From T7 to T13, each tier has one trial-rank milestone and one boss milestone; depth, outposts, hunts, bounties and
  the natural-gate relic hunt carry the rest. No Vigil preparation at T13.
- The explore+combat route travels off-world through natural gates, not rockets (see "Gates and relics" below).

## Gates and relics (user, 2026-12-11, #3804)
- **Two kinds:** ancient ruin gates (left by whoever built the Vigil's prison) in deep caves, ruins and remote biomes,
  leading to the main bodies; natural rifts (ley-storm eyes, crystal arches) for shortcuts and side destinations.
- **Repair:** relic pieces plus rebuilding the gate's frame from local materials (a small construction puzzle).
- **Relic sources (all four):** biome loot tables (rare drops from biome chests, creatures, digging), ruin caches and
  POIs (guaranteed once each), bosses and trials (the key piece), bounties and quests.
- **Other relic uses:** lore text, study (aspects for the magic route), gear sockets for small bonuses.
- **Use:** each gate pairs with one destination gate; a jump costs a charge (crystals or relic dust, GUESS). Anyone on
  the team can use a repaired gate, whatever their route. A repaired gate stays repaired; the charge is the only upkeep.
- **Terra first:** short-hop rifts link distant Terra biomes at T4-T6 and teach the repair loop; off-world gates from T8.
- Next: a build plan (gate structure generation, relic items and loot rows, repair UI, pairing and charge, save and net).

## Design
- **Places scale:** POI tier fixed at worldgen; depth, body (planet < moon < ring) and elites raise it.
- **Trials:** instanced sites (rifts, sealed ruins) opened with a crafted trial key; the endless challenge tier applies
  only inside; each tier ends with a guardian, and beating it unlocks the next for the players who fought it. Growth
  per tier: enemy health and damage x1.15 (compounding: tier 10 ~4x, tier 20 ~16x), +1 elite affix every 5 tiers,
  rarity odds and XP +10% (linear). GUESS: a 10-20 minute run, keys at T5+ from Smithing or Engineering costing shards.
- **Bosses:** lairs on each body (3 planet bosses by biome group, a Luna boss, the Ring Warden; deep bosses with #1465);
  the first kill in the lair, repeat fights with a summon key crafted from the boss's drops. A guaranteed Mythic, an
  Ancient chance, boss materials (keys, Ancient essence, uniques and set pieces later). Fights use #3095 (varied phase
  order, no farming a fixed pattern).
- **POIs reset:** looted POIs refill their loot and respawn their creatures after N in-game days (GUESS 7, only while no
  player is within 200 m); the reset rerolls the loot, the tier stays.
- **Bounties:** a board (with #171) posts named elites: shards, XP, a rarity bump; scaled by the player's combat level
  and the region's tier.
- **Leaderboards:** the highest trial tier beaten per world or server, overall and per build (slotted keystones, main
  weapon family), with time.
- **Uniques and sets:** boss and trial-guardian drops, after the core affix system.
- **Base defence:** raids scale with the base's value (factory tier, stored items, machines) and the challenge tier
  reached. GUESS: a warning 1 in-game hour ahead, waves from the nearest hostile region, a frequency setting (off, rare,
  normal, often), never while every player is offline.
- **Multiplayer:** loot and scaling per player (design/skills.md).

## Build order (after the rarity/affix core and the skills framework)
1. POI reset. 2. Bounties (with #171). 3. Trials and keys. 4. Bosses and lairs (with #3095). 5. Base raids.
6. Leaderboards. 7. Uniques and sets.

## Open questions
- Trial length, layout and key cost; POI reset period; raid frequency and scaling (all GUESS).
