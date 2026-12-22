---
id: space.gotcha-station-dangling-nearest
title: A removed station left player.nearest pointing at freed memory
kind: gotcha
area: space
topics: [station, player, reset, crash]
sources: [src/space/station.cpp:Station_Reset, src/engine/ring.cpp, "#1709", "#2000"]
paths: [src/space/station.cpp, src/engine/ring.cpp, src/space/rocket.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 46de9de1 coordinator-15 kbs2
status: reviewed
---
**Symptom:** stations were destroyed on a reset or load while the player still pointed at one (dangling
`player.nearest`; the clear in `Station_Reset` is tagged #1709).

**Cause:** `player.nearest` is a raw `Planetoid*`. Space creates and destroys bodies at run time: station bodies
(`Station_Reset`), the vehicle body (`Land` erases it from `world.objects`), promoted ring rocks (demotion).

**Fix:** `Station_Reset` clears `player.nearest` if it was the station being removed; ring demotion clears it for its rock.

**Rule:** any code that removes a `Planetoid` from `world.objects` must first clear every raw pointer to it
(`player.nearest`, orbit parents, cached focus bodies). Keep a `netId` and call `Planetoid::findNet` when a reference
must outlive a frame. A related case: the loading-screen hold after `spawnOn` used the old `player.nearest` (#2000,
space/luna-walk).
