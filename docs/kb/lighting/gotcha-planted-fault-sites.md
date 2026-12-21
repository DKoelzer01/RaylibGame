---
id: lighting.gotcha-planted-fault-sites
title: Planted-fault (#3715) sites: cold entries Combat_DamageFor, Deposits_Drill, Animals_Spawn
kind: gotcha
area: lighting
topics: [creatures, combat, testing, fault-injection]
sources: [src/space/combat.cpp:Combat_DamageFor, src/engine/deposits.cpp:Deposits_Drill, src/space/animals.cpp:Animals_Spawn, "#3715"]
paths: [src/space/animals.cpp, src/engine/deposits.cpp, src/space/combat.cpp, tests/scenarios/creatures_miner_turn.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 2bb2ac99 kbcards-lighting-4
status: draft
---
- #3715-style planted faults (one cheap getenv branch per call, never hot): cold entries Combat_DamageFor (once per hit), Deposits_Drill (per drill lookup), Animals_Spawn (per spawn call; surface, rolls EliteSource::Surface).
- Cave-spawn placement is NOT in Animals_Spawn: animals.cpp's "(#1223) Cave creatures: spawning" section runs from Animals_Update every SpawnTune::kPass (2 s) via SpawnCaveCreatures while Creatures_On() and threats are on; a fault branch there runs in per-tick Animals_Update (hot).
- Drill reaches via Deposits_Drill (asserted in factory.cpp unit tests): borehole_rig 32 m, lv_borehole_rig 64 m, miner 128 m.
- creatures_miner_turn.cpp spawns lost_miner via Animals_Spawn, guards "a lost miner" on Animals_Count() growth: a fault there fails that scenario.
