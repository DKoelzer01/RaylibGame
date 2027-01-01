---
id: lighting.elite-creatures
title: "Elite creatures (#3355): data, roll, effects, tell, net, drops"
kind: subsystem
area: lighting
topics: [creatures, elites, loot, multiplayer, saves]
sources: [src/space/elites.cpp:Elite_Roll, src/space/animals.cpp:RollElite, src/space/elitefx.cpp, src/space/eliteshield.cpp, "#3355", "#3486", "#3510"]
paths: [src/space/elites.cpp, src/space/elitefx.cpp, src/space/eliteshield.cpp, src/space/creaturetier.cpp, src/space/animals.cpp, src/engine/gearloot.cpp, resources/data/elites.txt, resources/data/creature_tiers.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
**Data.** An elite is an `Animal` with `uint8_t elite` (0 plain, 1..8 = row order of `resources/data/elites.txt`: frenzied, armoured, venomous, vampiric, shielded, splitting, volatile, tracker). NEVER reorder rows: the id is saved and sent. Look mods up by key (`Elites_Mod(id)->key`), not number. `creature_tiers.txt` gives the tier per species (`Creature_Tier` falls back to `Skills_CreatureTier` health bands). All numbers GUESS.

**Roll.** `Elite_Roll(worldSeed, netId, EliteSite)` keys FNV-1a-64 "<seed>|elite|<netId>" into `GearSplitMix`, NOT `Animal::rng` (a load reseeds it). Called by `RollElite` in `Animals_Spawn` (Surface) and `SpawnAt` (Cave, or PoiT1/PoiT3 by depth >= 15 / >= 40 m). `elite_chance` rows: surface 2 %, cave 3, poi_t1 6, poi_t3 15, trial 25 (no caller), Hard x1.5, cap 40. Only `creatures.txt` species with aggro != Passive, not nests, and no `elite=0` (ruin_sentinel, shade) can roll (`Creature_CanBeElite`).

**Save.** `animal_elite <id>` after `animal_home`, only when elite != 0; ids above `Elites_Count()` load as 0, older builds skip the line. Saved because the load reseeds rng. Ordinary cave creatures are skipped when `CaveLifecycleOn` (they re-roll from their new netId). Test `AnimalElite.SaveRoundTrip`.

**Effects** (server side; `elitefx.*`, `eliteshield.*`, hooks in animals.cpp): `Elite_Spec` gives `Animals_Update` a `CreatureSpec` view (Frenzied cooldown/wind-up, Tracker senses); `Elite_SpeedMul`; `Elite_TakenMul` and `EliteShield_Absorb` at the end of `TypedAmount`; Venomous = Poison at the strike (`extra_poison_s` is not wired); Vampiric heals via `Elite_Leech` from the dealt value; Splitting pieces are copies made in `Kill` (elite 0, generation 1, noDrops, dmgScale 0.6); Volatile queues a `Blast` in `Kill`, resolved by `ResolveBlasts` at the top of `Animals_Update`. A Volatile blast is damage only (heat plus burn) to creatures and players in the radius; it never edits terrain (cave-gas blasts are specified the same way, src/space/cavegas.h), so a terrain-changing explosion would be new code. TRAP: `gAnimalTargets` lists joined players only; the local player is `playerLocal`.

**Tell and net.** `DrawEliteAura` (two pulsing wire cubes), 35 % shade tint for code models, `ArtTint` on the first 4 materials for .glb, name tag built in `Animals_Draw3D` into `gEliteTags`. Net: `AnimalNet.flags` bit 8 = elite, bits 16/32/64 = id-1 (`Elite_NetBits` / `Elite_FromNetBits`), no protocol bump.

**Drops and XP.** `LootOdds::elite`: chance x2.5, Rare+ weights x2.0, floor Uncommon (keys `elite_chance_mult`, `elite_rare_mult`), loot x1.5; `Kill` uses `Creature_LootTier`. An elite kill also drops a `guardian_key` at the `elite_drop` chance in `elites.txt` (25 %, GUESS; opens a ruin cache, #3669); a split elite's pieces drop none. XP: `Skills_CombatXpScale(Creature_Tier, WeaponTier, elite)` (x3 elite) via `SkillPlay_MeleeXp`.

**Tests.** `EliteFx.*`, `EliteShield.*`, `AnimalElite.*`; scenarios `elites/strike` (headless), `elites/tell`, `elites/tell-cave` (render). TRAP: `Animals_Spawn` can roll an elite by itself; a test that needs a plain animal calls `Animals_TestMakeElite(i, 0)`.
