---
id: lighting.creature-natural-spawns
title: Natural herd spawning and player.spawnOn
kind: subsystem
area: lighting
topics: [creatures, spawning, animals, player]
sources: [src/space/animals.cpp:SpawnHerds, src/space/animals.cpp:Animals_Reset, src/engine/player.h:spawnOn, src/engine/player.cpp, "#481", "#482"]
paths: [src/space/animals.cpp, src/engine/player.cpp, src/engine/player.h]
confidence: code-verified
supersedes: []
verified: 2026-12-12 d5cae55e
status: draft
---

Natural herd spawning (src/space/animals.cpp) is a different path from cave spawning
(see lighting.creature-spawning):

- The check is gated on `naturalSpawns` (src/space/animals.cpp:naturalSpawns, default true;
  src/space/animals.cpp:Animals_SetNaturalSpawns toggles it, tests turn it off to measure their own animals) and runs at
  most every 1.0 s of sim time (lastSpawnCheck in src/space/animals.cpp:update). It runs for a grounded player on a
  planet (not in flyMode) or whenever gInterestCentres (src/engine/world.h) is non-empty, i.e. other players on a server
  each draw herds around their own interest centre.
- src/space/animals.cpp:SpawnHerds scans a 128 m grid of tiles within 300 m of the player's up direction; about one tile
  in three holds a herd, the rest are skipped when Rand01 is above 0.35. Species come from the tile biome and latitude
  (src/space/animals.cpp:Species, biomes or latMin..latMax); herd size is herdMin..herdMax individuals.
  src/space/animals.cpp:HerdSpawnClearOfPlayers keeps every herd member 80 m (3D) clear of every player on the body
  (the herd centre must be 80 m plus the 18 m spread away, then SpawnHerds drops any member still nearer, as on a slope;
  #3692, kHerdSpawnMinPlayerDistM, double math); hostile herds are skipped within 500 m of the world start (src/space/animals.cpp:StartDir),
  and a tile is never used over sea or above the tree line at elevation 900 m. `Animals_Spawn` itself only scatters (default spread 18, each animal 4-18 m from the point given)
  and does not enforce the distance; a scenario checks animals with `Animals_DistanceToPlayer`.
- Night hunters (dusk_stalker) appear 85-95 m from a player after dark, never within 80 m of any player
  (src/space/animals.cpp:NightHunterSpotOk, #3692); their hunt range (creatures.txt range=, 100 m) must exceed the ring.
  All three are GUESS.
- src/space/animals.cpp:Animals_Reset clears animals and spawnedTiles (the per-body set of tiles already decided), so the
  next check can spawn on those tiles again.

src/engine/player.h:spawnOn - `void spawnOn(Scene& world, Planetoid& body, Vector3 dir = { 0, 1, 0 })`: `dir` is
world-frame and is converted with src/engine/worldtypes.h:Planetoid::dirToLocal, because the density field is in the
body's own turning axes. src/engine/player.cpp:spawnOn marches inward from the field's maxRadius in 2 m steps until the
density drops below ISO_LEVEL, then refines the crossing with an 8-step bisection; the feet go at hi*scale + 0.2 m, and
src/engine/world.cpp:RaycastTerrain is the fallback when the march finds nothing. It sets flyMode = false and
nearest = &body, then anchorTo(body), so the loading screen holds the player in the new body's frame. A flat body
forces dir {0, 1, 0}.
