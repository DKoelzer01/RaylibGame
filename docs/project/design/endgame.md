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

## The Vigil, phase V (user, later 2026-12-11, #3662; decisions.md "The Vigil, phase V" and "Phase V milestones, T15")
Supersedes the first ruling above where they differ: the relic is touched at T15 (not T14), "destroy" is now "kill it",
and the civ answer is "reason with it".
- **The place:** the Vigil is a Halo-like ring world housing a sentient precursor AI, and "The Vigil" is the imprisoned
  ancient devourer held there. The relic is on the ring world; touching it at T15 wakes the crisis.
- **One way in:** a precursor gate, repaired with relics gathered across both planet waves (#3804, #3822 (precursor
  ruins world)); every route goes through it.
- **Four equal answers:** seal by tech (a fold field, the fold drive's first use), seal by magic (the great glyph circle
  across the ley grid, #3808 (late magic)), reason with it (win the AI's trust; it lets you speak with the devourer and
  a deal ends the crisis), kill it (fully rewarded, not a fallback). This area owns the kill answer and escalation.
- **Escalation (all answers):** corrupts the ley grid (void and rot surges), spawns horrors (its creatures and corrupted
  wildlife attack bases and towns), world disasters (quakes, storms, eclipses on every settled body), gates and
  launches fail more as it rises. It rises to a ceiling and holds.
- **Milestones:** each answer is a chain of 4-5 T15 milestones (GUESS). Stages: arrive through the gate and explore the
  ring world, meet the AI, wake the devourer at the relic, then the chosen chain under escalation. In multiplayer team
  members may work different chains; the first completed wins, the others give partial rewards and lore.
- **Postgames differ:** fold seal, the fold drive first; circle seal, the ley grid reaches the stars; reason, the AI
  becomes an ally and guide; kill, the ring world's power is yours but the AI is lost. All open the untiered epilogue
  (the fold drive, the first jump, the infinite postgame).
- **Fail state (world setting on):** escalation held at its ceiling for a set time (GUESS 10 h of play) lets the
  devourer escape and consume settled bodies one by one until resolved or the world ends. The game makes a save/restore
  point just before the crisis starts and tells the player.
- **Length:** phase V is about 30-40 h.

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
- **Rift repair as first built** (#3859; all GUESS, to tune in playtests): a rift end stands fallen (the posts' two
  lowest cells, which cannot be broken); the players place the other nine pieces (7 quartz blocks, 2 amethyst blocks),
  the keystone last. Once every cell is right, each end takes relic_shard 1 and relic_dust 2, and the end repaired
  first also takes ancient_relic 1; a jump takes one relic_dust or one quartz. The falling keystone, the lit arch and
  the capture are not built yet (#3859 stays open).
- **Playtest:** right after repairing a rift, can the player find enough for the first jump? relic_dust is spent on
  the repair too. ancient_relic drops from the dungeon table at 0.29, one per 3-4 dungeons (Planner, revertible; GUESS).

## Design
- **Places scale:** POI tier fixed at worldgen; depth, body (planet < moon < ring) and elites raise it.
- **Trials:** instanced sites (rifts, sealed ruins) opened with a crafted trial key; the endless challenge tier applies
  only inside; each tier ends with a guardian, and beating it unlocks the next for the players who fought it. Growth
  per tier: enemy health and damage x1.15 (compounding: tier 10 ~4x, tier 20 ~16x), +1 elite affix every 5 tiers,
  rarity odds and XP +10% (linear). GUESS: a 10-20 minute run, keys at T5+ from Smithing or Engineering costing shards.
- **Bosses:** lairs on each body (3 planet bosses by biome group, a Luna boss, the Ring Warden; deep bosses with #1465;
  since 2026-12-11 every extra body has a full ecology plus its lair boss, #3365 (boss lairs on every body));
  the first kill in the lair, repeat fights with a summon key crafted from the boss's drops. A guaranteed Mythic, an
  Ancient chance, boss materials (keys, Ancient essence, uniques and set pieces later). Fights use #3095 (varied phase
  order, no farming a fixed pattern).
- **POIs reset:** looted POIs refill their loot and respawn their creatures after N in-game days (GUESS 7, only while no
  player is within 200 m); the reset rerolls the loot, the tier stays.
- **Bounties:** a board (with #171) posts named elites: shards, XP, a rarity bump; scaled by the player's combat level
  and the region's tier. Ruling 2026-12-11 (#171): boards are in NPC towns from world start (later the player's town);
  quests are systemic templates (fetch, craft order, clear a ruin, escort, explore a POI) paid in the towns' economy
  plus route rewards; hunts and clears count for explore+combat milestones.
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
