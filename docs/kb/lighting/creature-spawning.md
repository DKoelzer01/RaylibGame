---
id: lighting.creature-spawning
title: Cave creature spawning and release
kind: subsystem
area: lighting
topics: [creatures, spawning, caves, light]
sources: [src/space/animals.cpp:Animals_Save, src/space/animals.h:Animals_CaveSiteDark, src/space/creatures.h:SpawnTune, src/space/creatures.h:Spawn_Fits, src/space/creatures.h:Spawn_Due, src/space/animals.h, "docs/notes/decisions.md Rulings 2026-11-23 Creature lifecycle", "#1740"]
paths: [src/space/creatures.cpp, src/space/creatures.h, src/space/animals.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
Cave creatures exist only near a player who is underground (#1740, user ruling 2026-11-23).

**Rules (`SpawnTune` in creatures.h).**
- Sites are judged per 64 m chunk (`kChunk`); a row's `cap` limits creatures per chunk (default 2).
- A site must be 24-64 m from the player (`kMinFromPlayer`, `kMaxFromPlayer`), out of sight, and dark. Dark means both: no fire within 12 m (`kDarkFromLight`) and a light-grid level of at most 16 of 255 one metre over the floor (`kDarkLevel`).
- Beyond 96 m (`kReleaseRange`), or when its chunk unloads, a creature is removed and counted back into its home cave.
- A cave refills slowly: the row's `respawn` (default 600 s) and `kReturnEvery` 20 s (GUESS).
- Nests: a row with `nests=1` spawns from chamber sites (`kNestChamber` 5).
- Kept when far and in saves: only nests (`creature_nest`, the guardians). Tamed, named and boss creatures are in the ruling but do not exist in code yet (comment in `Animals_Save`). Ordinary cave creatures and shades are not written to a save: the rules spawn them again.

**Functions.** `SpawnSite_Light`, `Spawn_Fits`, `Spawn_Due` are pure and testable. `Animals_CaveSiteDark(body, floor, up)` is the world-side darkness test.

**Row keys seen in tests:** `aggro=passive habitat=cave depth=6-500 dark=0.1 cap=2 respawn=30 nests=1`.

**Tests.** `creatures/cave-spawn`, `creatures/cave-spawn-region` (find a chamber within 3 km with `nearestCaveMouth`, add a test row, wait for spawns); `light/torch-room` checks that a lit room is not a spawn site and a tunnel's dark far end is.

**Past failure (incidents.md, 2026-11-23):** a new step of `creatures/cave-spawn` merged without ever being run (no runner run on the branch). A PR whose evidence is a scenario gets the `runner-evidence` label and a runner run before `ready`.

**Do not:** spawn in view of the player or in lit cells; a placed torch must stop spawns near it (that is the player's tool against them).
