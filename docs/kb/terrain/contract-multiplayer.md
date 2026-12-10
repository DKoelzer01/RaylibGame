---
id: terrain.contract-multiplayer
title: Terrain and multiplayer: one world on every machine
kind: contract
area: terrain
areas: [terrain, multiplayer]
topics: [contract, multiplayer, determinism, cache]
sources: [src/engine/world.cpp:WorldFingerprint, src/engine/world.cpp:JoinedErosionCachePath, src/space/main.cpp, src/space/netclient.cpp, src/engine/erosion.h:PlanetErosion, src/engine/voxel.cpp:PlanetField::rivers, "#998", "#1905", "#2261", "#2523", "#1055"]
paths: [src/engine/world.cpp, src/space/main.cpp, src/space/netclient.cpp, src/engine/erosion.cpp, src/engine/voxel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Terrain
status: reviewed
---
Terrain is not sent over the network; each machine generates it. Only edits travel. So:

**Terrain promises**
- `WorldFingerprint(world)`: FNV-1a over the seed and, per generated body, its id, kind, radius and the CPU density
  sampled at fixed directions and heights (no edits). Host and client must compute the same value; float bits are
  hashed as they are (#1905).
- The bake is identical or shared: the host's Welcome carries `bakeHash` and `bakeBytes`. The client looks in
  `saves/mp_cache` for a bake keyed by the world (seed, settings text, bodies: `JoinedErosionCachePath`, #2261;
  `PlanetErosion::PeekHash` reads a file's hash). If it has none with that hash it downloads the host's file (41 to
  43 MB in the files measured 2026-11-28; #998; `RAYLIBGAME_NO_BAKE_FETCH` forces a local bake, which took a client
  284 s in #2261). The download goes to a temp file
  and is adopted only when its hash matches.
- The river network: each machine prints `rivers: network <how>, content <hash>` on stdout;
  `tools/test_join.sh` compares host and clients (#2523).
- Cave cells draw the same numbers before and after a bake arrives (`terrain.invariant-cave-rng-order`, #1055).

**Multiplayer promises**: it sends the seed, the world settings and the body list before the client generates
anything, and replays edits in order.

**If broken**: a client that walks through ground the host holds solid, or the join refused on the fingerprint.

Rules for a terrain change: no platform libm on generation paths (`terrain.invariant-bake-deterministic`); nothing
in generation may read local state (settings, env, time, thread count). Env switches that change generation must be
set the same on host and client; they are not negotiated. Test: `test_join` on the runner (known failure lines for
the join and its bake download on a loaded runner: #2720). Water's side: `water.contract-multiplayer`.
