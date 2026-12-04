---
id: ui-ux.switch-net-test-env
title: Env switches used by net tests (RAYLIBGAME_NET_*, HOST_*, JOIN_*, MP_*)
kind: switch
area: ui-ux
topics: [multiplayer, testing, env]
sources: [src/space/hostserver.cpp, src/space/main.cpp, src/engine/net.cpp, src/space/netinterest.cpp, src/space/mpbots.cpp]
paths: [src/space/hostserver.cpp, src/space/main.cpp, src/engine/net.cpp, src/space/netinterest.cpp, src/space/mpbots.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b5be3c6c ui-ux-verify
status: draft
---
All read with plain `getenv` (not `EnvFlag`); all unset by default.
- `RAYLIBGAME_NET_INTEREST=0`, `RAYLIBGAME_NET_DELTA=0` (hostserver.cpp): turn interest management or delta snapshots off; both on by default.
- `RAYLIBGAME_NET_BUDGET_KBPS=<n>` (netinterest.cpp): the per-session send budget, at least 1.
- `RAYLIBGAME_NET_SEED=<n>` (net.cpp): seed of the fake network conditions.
- `RAYLIBGAME_NET_LAG=<ms>` (default 50 in that test), `RAYLIBGAME_NET_LOSS=<percent>` (main.cpp, a net test phase).
- Host test aids (hostserver.cpp, main.cpp): `RAYLIBGAME_HOST_TEAM="alice,bob"` (those players share a team), `RAYLIBGAME_HOST_DIFFICULTY=0..2`, `RAYLIBGAME_HOST_HUNGER=<food>`, `RAYLIBGAME_HOST_NIGHT`, `RAYLIBGAME_HOST_HERD="<species> <n>"`, `RAYLIBGAME_HOST_HERD_THREATS`, `RAYLIBGAME_JOIN_CREATURE=1`.
- Client test aids: `RAYLIBGAME_JOIN_CHAT="line|line"` (main.cpp: chat lines sent after the join sync).
- Bots: `RAYLIBGAME_MP_CSV=<path>`, `RAYLIBGAME_MP_CSV_BOT=<n>` (mpbots.cpp: a per-state trace of a bot).

A typo silently runs the default path: copy the name from the `getenv` call. In a scenario set them through `s.env`.
