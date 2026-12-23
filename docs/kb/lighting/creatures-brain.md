---
id: lighting.creatures-brain
title: "Creatures: data rows, the pure brain, and animals.cpp"
kind: subsystem
area: lighting
topics: [creatures, ai, data, factions]
sources: [src/space/creatures.h:Brain_Step, src/space/creatures.h:CreatureSpec, src/space/creatures.h:Creatures_On, src/space/animals.h:Animals_Update, resources/data/creatures.txt, resources/data/animals.txt, resources/data/factions.txt, "#1223", "#1650"]
paths: [src/space/creatures.cpp, src/space/creatures.h, src/space/animals.cpp, src/space/animals.h, resources/data/creatures.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
A creature is an animal species with a behaviour row. Three layers:

**Data (resources/data).**
- `animals.txt`: species body, model, health, drops.
- `creatures.txt`: one row per creature, `id | faction | key=value ...`: senses, behaviour, attack, resistances, spawn rules, loot.
- `factions.txt`: `faction | hostile: a, b | fears: c | friendly: d`.

**Pure logic (src/space/creatures.h).** Parsing, `FactionTable`, senses and `Brain_Step(BrainState&, const CreatureSpec&, const BrainInput&, float dt)` returning a `BrainOut`. No world access: it is unit-tested directly. Moods: Idle, Wander, Alert, Chase, Attack, Retreat, Flee, Sleep, Warn, Withdraw (the last two: the cave menace director, #3690, menace.h; host only, `RAYLIBGAME_MENACE=0` off).

`CreatureSpec` defaults: sight 25 m, darkSight 0.35, hearing 15 m, aggroRange 12 m, chaseRange 30 m, angryTime 20 s, damage 8, reach 1 m, windUp 0.5 s, cooldown 1.2 s, knockback 6, capPerChunk 2 (64 m chunks), respawn 600 s. Enums: `Aggro {Passive, Defensive, Territorial, Predator}`, `Habitat {Surface, Night, Cave, Mouth, Dungeon}`, `LightPref {None, Avoids, Drawn}`.

Row features include ceiling drop, groups, thrower, thief, ranged dart, split, corrode, front shield, wake by light, rare, region bits, essence drops (only with magic on).

**World side (src/space/animals.cpp).** Herds come from the world seed in 256 m tiles and are simulated within 300 m. `Animals_Update(world, dt, worldDt, inputEnabled)` gathers each creature's `BrainInput`, runs the brain, moves it, and drives attacks through the melee and projectile modules. `Animals_Spawn(world, body, species, bodyLocal, count, young, spread = 18)` adds some. `Animals_Hit` / `Animals_HitEvent(index, DamageEvent, dealtOut)` damage one.

**Noise.** `Noise_Emit` feeds hearing: walk 0.4, sprint 1.0, dig 1.2, hit 2.0, kept 1.5 s.

**Hooks.** `gCreatureEvent` with `CreatureEvent {Idle, Alert, Telegraph, Hurt, Death}` (audio and UI listen).

**Drawing.** `Animals_SubmitArt` (art model) else `Animals_Draw3D` (code shapes); out-of-view creatures are skipped.

**Switch.** `RAYLIBGAME_CREATURES=0` (`Creatures_On()`): the old hostile-animal code; `creatures/arena-thornback-old` runs the same checks on that path (`lighting.switch-combat-steps`).

**Tests.** `Creatures_TestAdd("<row>", &err)` adds a row in a scenario; many `Animals_Test*` hooks pin or provoke animals. See `lighting.test-map-combat-creatures`; the `Creatures.*` unit tests in `lighting.test-map-unit-tests-combat`.

**Budget ruling:** 200 active within 300 m, 30 engaged, 2 ms mean (`lighting.decision-gameplay-rulings`).

**Do not:** put world queries in `Brain_Step` (add a `BrainInput` field instead); change a default in `CreatureSpec` without checking the rows that rely on it. The header comment of animals.h still calls animals "placeholder coloured boxes": stale.

**Pathfinder from other files.** The A* search (`PathBegin`, `PathStep`) is in animals.cpp's anonymous namespace, so an `extern` declaration compiles and fails to link: use the `Animals_Path*` wrappers (animals.h). There is one search at a time, shared by all callers (lighting.gotcha-one-path-search).

**Mind level (#3280).** `creatures.txt` `mind=beast|instinct|cunning1|cunning2|intelligent`: `Creatures_ParseLine` sets `CreatureSpec::mind` from the key, else cunning2 when cunning>0 on ANY difficulty (`cunning@normal=` counts), else beast; a hand-built `CreatureSpec{}` defaults to cunning2; `mind@<difficulty>=` is rejected. `Move_Weights` clamps effective cunning to `Mind_CunningCap` (0,0,0.6,1,1); `Brain_Moves` passes `Mind_Senses` and `Mind_Memory` (beast: zeroed `FightMemory`). Own-hit efficacy: `FightMemory::efficacy`, `Move_NoteHit`, consideration under `mt_efflow` 0.3. Difficulty features: `lighting.mind-difficulty`. Gotchas: a `Move_Weights` test with `lastSwing=-1e9` at now=100 gets the calm bonus x1.3 on light/heavy: set `lastSwing=now`. The gym needs `--gym` as argv[1], else the full build starts and a sandbox run times out silently; a fixed-seed `--gym-trace` md5 is a cheap picks-identical check.

**Squad roles and attack tokens (#3252).** `CreatureSpec` keys: squad (default 0), squadtokens, squadflankcircle, squadflankattack, squadbackmargin. Pure helpers in creatures.cpp: `Squad_Assign` (thrower flag, then Front/Flanker by ascending id among the alive), `Squad_ThrowerAct` (Retreat under throwmin + squadbackmargin), `Squad_Busy` (motor wind-up through cooldown), `Squad_TokenFree`. Roles and `attackDenied` reach `Brain_Step` only through `BrainInput`; animals.cpp builds them from group mates in the AI grid, the gym (spar.cpp) from its beasts; the thrower and its throw start are handled outside `Brain_Step`. Gym switches `--gym-squad 0|1`, `--gym-squad-tokens N`. Gotcha: a unit test that reads the real cave_scavenger row sees squad=1 now; force squad off in a copy.
