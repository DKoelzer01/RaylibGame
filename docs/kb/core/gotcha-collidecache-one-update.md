---
id: core.gotcha-collidecache-one-update
title: The player collide cache lives for one update only
kind: gotcha
area: core
topics: [player, physics]
sources: ["src/engine/player.cpp:Player::update", "src/engine/player.h:CollideCache"]
paths: [src/engine/player.cpp, src/engine/player.h]
confidence: code-verified
verified: 2026-12-12 879ace52 kb-core-cards-redo
status: draft
---
`CollideCache` (src/engine/player.h:234) is 8 sample spheres (`Vector3 centre[8]`, `float dist[8]`, `bool valid[8]`) plus a
`const void* body` and the edits pointer; the player owns it as `collideCache` (player.h:236).

The cache lives for one update only. At the top of `Player::update` (player.cpp:87-93), if `RAYLIBGAME_COLLIDE_CACHE_LOG` is
set, `refreshCollideCache()` runs; otherwise every `valid[si]` is set false. Why (#768, player.cpp:89-90): carried across
updates the physics depended on history - a client replaying from a corrected state skipped differently from the server, and
predictions drifted.

Within one update, `collideBody` (player.cpp:728) skips a sample whose entry is valid and cannot have reached terrain yet:
`dist - moved > radius + 0.05f` (`kClearMargin`, player.cpp:731,739); else it measures `TerrainSurfaceDistance` and stores
`centre`/`dist`/`valid` (player.cpp:742). `refreshCollideCache` (player.cpp:1200) invalidates only the spheres an edit record
could touch (margin radius + 0.05f, player.cpp:1210-1216), and clears all when records were lost or the edits pointer changed
(player.cpp:1220-1221).

`RAYLIBGAME_COLLIDE_CACHE=0` disables the cache: `useCache` is read once (player.cpp:846) and `collideBody` gets `nullptr`
(player.cpp:849). `poisonCollideCache` (player.cpp:1193) marks all 8 spheres valid at `dist` 1000.0f at the feet so every
sphere is skipped; it is called from src/space/main.cpp:13914. Tests read the cache via `Player::cacheForTest()` (player.h:248).

Corollary: on the default path `Player::update` clears every `valid[]` each frame (player.cpp:93), so `poisonCollideCache` is wiped by the next update's clear. A bench that poisons and then measures across updates sees the poison only when `RAYLIBGAME_COLLIDE_CACHE_LOG` is set: then `refreshCollideCache` runs instead and keeps the poison except for the spheres an edit record could touch (and all of it when the edit cursor is on another body or the log lost records).
