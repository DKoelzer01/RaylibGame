# Creatures (Plan 12)

State: Shipped (features.md, 2026-12-08). Area: lighting (Lighting and Graphics owns creatures). Flag:
RAYLIBGAME_CREATURES=0 runs the old hostile-animal code (RAYLIBGAME_AI_TIERS=0 runs every creature mind
every update (the #3689 scheduler off), RAYLIBGAME_AI_THREADS=0 the parallel probes off).
Tracking: #991 (Plan 12), #1223 (creature framework), #1224 (Tunnel Lurker), #1225 (Cave Scavenger), #1226 (Mineral
Ooze), #1227 (Lost Miner), #1228 (Ruin Sentinel), #1650 (creature sim architecture), #1740 (creature lifecycle), #3015
(delete the old paths). Learned creature minds (#3089) are a separate feature: see design/creature-minds.md.

Sources (condensed here on 2026-12-08; the originals stay where they are):
- Plan 12: Cave Creatures (#991), sections 1-7: https://claude.ai/artifact/BAuGD4A613nu9LZyuDvjPG
- #1650 (creature sim architecture) and #1740 (creature lifecycle): issue bodies and design comments with answers
- #1223-#1228 titles and states (gh api, 2026-12-08)
- docs/notes/decisions.md, "Rulings 2026-11-22" (leash, #1227), "Rulings 2026-11-23" (creature sim, lifecycle, light
  grid, shadows, fission), the 2026-11-27 ruin and biome rulings, "Knowledge-card review rulings" (2026-12-04)
- docs/kb/lighting (creatures-brain, creature-spawning, switch-combat-steps) and resources/data, for build status
- Combat rules creatures use are in design/combat-and-gear.md

## What it is
Hostile cave and dungeon creatures built on one data-driven creature system that generalises the Plan 5 animals.
Species are rows of data (senses, behaviour, attacks, resistances, factions, spawn rules, loot); a pure behaviour-state
brain decides, and a hand-made motor layer moves and attacks through the shared combat path. The first wave is one of
each general type without magic; magic-themed types come later, toward about a dozen. Creatures spawn only near a
player who is underground in the dark, and the simulation is tiered and threaded to fit a fixed CPU budget.

## Design

### Roster (source: Plan 12 section 2)
First wave (no magic):
| Type | Creature | Role | Where | What makes it different |
|---|---|---|---|---|
| Beast | Tunnel Lurker | melee, ambush | karst caves, chambers | blind, hunts by sound (sprint, dig, combat; not sneaking); clings to ceilings and drops; six legs, fast bursts; hide and chitin |
| Humanoid | Cave Scavenger | melee + thrown | cave mouths, camps, ruins, gorges | groups of 2-3 with torches, one throws spears or rocks; retreats hurt; steals a dropped item; avatar rig |
| Slime | Mineral Ooze | contact | wet karst, sumps | slow; corrodes tool durability on touch; slash and pierce split it, blunt or fire stops the split; takes the colour of the ore it ate and drops it |
| Undead | Lost Miner | armoured melee | deep tunnels, dungeons, mine shafts | slow, tough; plank shield blocks frontal hits (go round or use blunt); wakes when a light comes near; may drop a dungeon map fragment |
| Construct | Ruin Sentinel | ranged | dungeons, ruins, lava tubes | stationary or slow turret, darts then bolts with a visible charge-up; weak to blunt, immune to bleed and poison; drops machine parts and circuits |

Second wave (after magic): Glimmer Wisp (fae trickster: lures, snuffs torches, steals light; glow essence) and Ember
Fiend (demonic: fire bolts, burning ground, heat-immune, weak to cold and water; brimstone). Later variants toward ~12:
Scavenger Slinger, Cave Bat swarm (flees light), Acid Spitter (damages armour), Bone Caller (raises Lost Miners, after
magic), Guardian Colossus (dungeon boss with phases and a unique drop).

Resistance profiles (Combat design 5): Lurker weak to slash and heat; Scavenger like a player in hide; Ooze weak to blunt
and heat; Lost Miner weak to blunt, resists pierce and frontal slash; Sentinel weak to blunt and energy, resists pierce,
slash, heat; Ember Fiend heat-immune, weak to cold and water.

### The creature framework (source: Plan 12 section 3; kb creatures-brain)
- Data: animals.txt (body, model, health, drops), creatures.txt (one row per creature: `id | faction | key=value`:
  senses, behaviour, attack, resistances, spawn rules, loot), factions.txt (`faction | hostile: ... | fears: ... |
  friendly: ...`). New creatures are mostly data.
- Brain: pure `Brain_Step(BrainState, CreatureSpec, BrainInput, dt)` with no world access; moods Idle, Wander, Alert
  (investigate a sound or light), Chase, Attack (telegraphed wind-up, hit window, recovery), Retreat, Flee, Sleep.
  Spec defaults: sight 25 m, hearing 15 m, aggro 12 m, chase 30 m, angry 20 s, damage 8, reach 1 m, wind-up 0.5 s,
  cooldown 1.2 s, cap 2 per 64 m chunk, respawn 600 s. Aggro kinds Passive, Defensive, Territorial, Predator;
  habitats Surface, Night, Cave, Mouth, Dungeon; light preference None, Avoids, Drawn.
- Senses: sight scaled by light level; hearing from noise events (walk 0.4, sprint 1.0, dig 1.2, hit 2.0, kept 1.5 s).
- Factions from the start: species fight each other (scavengers hunt lurkers, oozes eat corpses); kills between
  creatures leave loot and remains. Combat's faction list: wildlife, predators, scavengers, undead, constructs, oozes,
  fae, demonic, players, with stances hostile, wary, ignore, prey, allied; targets by a threat score.
- Damage to creatures by type and resistance through the one damage path; weak spots later. Creature projectiles are
  ballistic and blockable, shared with the player's.
- Cave-aware movement (floors, walls and ceilings for some species, no sticking in narrow passages); light and darkness
  as mechanics (light-shy creatures flee lit areas, light-drawn ones come); loot tables per species; procedural models
  with a humanoid rig shared with the avatar; a sound and visual telegraph for every attack; creature events (Idle,
  Alert, Telegraph, Hurt, Death) for audio and UI.
- Multiplayer: the server runs AI, spawns and damage, as for animals.

### Spawning and lifecycle (source: #1740; kb creature-spawning)
- Cave creatures spawn only when a player is underground, 24-64 m from them, out of their line of sight, in the dark:
  the light grid near zero (at most 16 of 255 one metre over the floor) and no fire within 12 m. A placed torch stops
  spawns near it.
- Beyond ~96 m from every player, or when its chunk unloads, a creature is removed and counted back into its home cave;
  caves refill slowly (one per respawn time) up to their cap. Nests spawn from chamber sites; destroying a nest stops
  the respawn there.
- Only tamed, named, guardian and boss creatures persist when far and in saves; nests count as guardians.
- Cave species are leashed underground: they give up the chase at the cave mouth. Only the Lost Miner may wander out
  near cave mouths at night and returns underground by day. The surface keeps the dusk stalkers.
- Ruins have an exclusion zone where only the ruin's own creatures spawn (2026-11-27, #1468); set encounters later for
  the biggest sites only.
- Peaceful difficulty has no hostile creatures. Base raids come later as their own event.
- Animal herds (ruling 2026-12-11, #3692 (ecology soak and no-spawn-in-perception scenario)): a herd never spawns
  within 80 m (GUESS) of any player, nor in view closer than that; the 300 m spawn ring stays. Today herds spawn in
  128 m tiles within 300 m, the player's own tile included (animals.cpp), so #3692's slice 2 changes the spawn rule
  and its scenario asserts 80 m.

### Simulation architecture and budget (source: #1650)
- Budget: 200 active creatures within the 300 m sim range, 30 engaged, 2 ms mean and 4 ms p99 of CPU a frame on the
  user's PC; the same on a host for 4 players far apart; far creatures sent at 2 Hz.
- AI tiers, re-graded every 0.5 s: engaged (in combat or within ~15 m: decide every update, full motor, flow field or
  A*), near (15-60 m: 5 Hz, cheap steering), far (60-300 m: 1 Hz, motor 2-4 Hz, cached ground, straight lines),
  dormant (out of range, position kept).
- Decision vs motor split: the brain outputs an intent (goal, speed, stance, attack request) at the tier's rate; the
  motor runs every frame for engaged and near creatures. The motor layer (paths, telegraphs, parry windows, hit boxes)
  stays hand-made.
- Threads: a read-only snapshot with a spatial hash (4 m cells); decide and probe in parallel slices with the main
  thread taking work too (never slower than serial); apply movement, damage, kills and spawns serially in a stable net
  id order, so the server stays deterministic. Per-creature RNG streams.
- Crowds: one Dijkstra flow field per target shared by chasers; squads plan once (surround, flank, pin, retreat).
  Cached ground height and walkability per 1 m cell, invalidated by terrain edits.
- Rendering: instanced drawing, simpler meshes past ~40 m, impostors past ~120 m (measure first). Creatures cast
  shadows (2026-11-22).
- Decision layer (2026-12-07, #3089): a learned behaviour backbone replaces behaviour trees and utility AI as the
  decision layer, with behaviour trees as the fallback; passive animals stay scripted. Details in creature-minds.md.

### Hazards that touch creatures
Fission radiation: creatures path around strong fields and take damage in them; no mutations for now (2026-11-23).

## Decisions
- 2026-11-19 (Plan 12 section 7): peaceful has no hostile creatures; caves and dungeons only, except scavengers near
  cave mouths, the surface keeps dusk stalkers; low natural respawn plus destroyable nests in larger caves; infighting
  from the start through a faction table (changed from the recommendation "later"); stylised readable models with
  bright telegraphs, tension from darkness and sound; base raids later as their own event; working names fine. The
  combat design (#1002) comes before the framework.
- 2026-11-22 (#1227): cave species leashed underground; only the Lost Miner wanders out near mouths at night.
- 2026-11-23 (#1650): all 5 accepted (200 active / 30 engaged; 2 ms mean / 4 ms p99; same host budget for 4 players,
  far at 2 Hz; far creatures may move less accurately; slices 2-3 before new AI and combat patterns, slice 5).
- 2026-11-23 (#1740): spawn 24-64 m from an underground player, out of sight, in the dark; removal past ~96 m or on
  chunk unload with a slow refill; only tamed, named, guardian and boss creatures persist; light-shy flee, light-drawn
  come. (This replaced the proposed 48 m radius and 64 m / 30 s despawn.)
- 2026-11-22 (#1576): creatures and players cast shadows (changed from the recommendation).
- 2026-11-27: creature models are reused across biome variants; ruins get an own-creatures exclusion zone (#1468).
- 2026-12-04 (#2986): the RAYLIBGAME_CREATURES=0 path is deleted once combat is playtest-confirmed in develop (#3015).
- 2026-12-07 (#3089): learned backbone replaces behaviour trees as the decision layer; trees stay as fallback; the
  2 ms / 4 ms budget still holds. This supersedes #1650's "behaviour trees / utility AI" decision layer.
- 2026-12-11 (#3692): no herd spawns within 80 m (GUESS) of any player or in view closer than that; 300 m ring stays.

## Build status and steps
Plan 12 steps:
1. Creature framework (#1223): closed, in staging; needs playtest.
2. Tunnel Lurker (#1224): open, fixed in open PR, playtest confirmed.
3. Cave Scavenger (#1225): closed, playtest confirmed.
4. Mineral Ooze (#1226): closed; needs playtest.
5. Lost Miner (#1227): open, fixed in open PR, playtest confirmed.
6. Ruin Sentinel (#1228): closed, playtest confirmed.
7. Second wave (Glimmer Wisp, Ember Fiend): not in creatures.txt; not started.
8. Later variants and the first boss: not started. creatures.txt also has a `shade` (undead) row and the thornback
   and dusk stalker, which no Plan 12 step names.
#1650 slices: 1 (#1649, probe cache, 4.8 to 2.0 ms mean for 64 creatures) done; 2 (AI tiers; its distance tiers were replaced by the #3689 budget scheduler below) and
3 (parallel probes, RAYLIBGAME_AI_THREADS) in the code; 4 (cached walkability, MP interest scenario), 5 (flow fields,
squads), 6 (instanced rendering): unknown. Playtest 2026-11-23 (build 037326ab) failed on FPS in cave-heavy areas.
#3689 (2026-12-11): how often a creature's mind decides is a hard per-frame time budget, not distance tiers.
src/space/creatures.h (namespace MindSched, Mind_Plan) picks the minds of the frame: the engaged ones (chasing or
attacking something, winding up, hit since its last update, or not decided yet) first, then the rest, round-robin from
a cursor, at most 200 active and 30 engaged minds inside 2 ms of AI time (GUESS numbers; the ruling behind them is
decisions.md 2026-11-23), priced at the ms one mind cost last update (src/space/animals.cpp, gMindMeanMs). The cursor
carries past the last mind run, so the ones the budget cut go first next frame. With few creatures every mind still
decides every frame, as before #1650, and hit and damage results do not change. Overload shows as reaction delay - a
mind decides less often - never as a longer frame. Bench: perf/creatures-60 (tests/scenarios/perf_creatures60.cpp),
whose limits are in tools/ci/perf_budgets.txt (animal update mean 0.021 ms, frame mean 3.7 ms, p95 4.4 ms), is where
the budget is watched.
#1740: open, fixed in open PR, playtest confirmed. Tamed, named and boss creatures do not exist in code yet (kb).

## Open questions
- Monster tier scaling numbers (x1.5 health, x1.25 damage per depth step) and the AI director are design guesses
  (Combat design 8) with no ruling.
- #1650 asked for a server-side measurement with 3-4 players far apart; it needs an interest-centre scenario that did
  not exist (slice 4). No result found.

## Not reached
- The creature mind stack plan on the share (Z:\claude-media\notes\research\2026-12-07-creature-mind-stack-plan.md)
  and the research reports cited in #1650: not read from here. Learned minds are covered in design/creature-minds.md.
