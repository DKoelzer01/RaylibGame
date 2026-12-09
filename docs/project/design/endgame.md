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
