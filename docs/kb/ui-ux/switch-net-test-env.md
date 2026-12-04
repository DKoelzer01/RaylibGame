---
id: ui-ux.switch-net-test-env
title: Env switches used by net tests (RAYLIBGAME_NET_*, HOST_*, JOIN_*, MP_*)
kind: switch
area: ui-ux
topics: [multiplayer, testing, env]
sources: [src/engine/net.h, tests/scenarios/net_late_join_lag.cpp, src/space/hostserver.cpp, src/space/main.cpp, src/engine/net.cpp, src/space/netinterest.cpp, src/space/mpbots.cpp]
paths: [src/space/hostserver.cpp, src/space/main.cpp, src/engine/net.cpp, src/space/netinterest.cpp, src/space/mpbots.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
All read with plain `getenv` (not `EnvFlag`); all unset by default.
- `RAYLIBGAME_NET_INTEREST=0`, `RAYLIBGAME_NET_DELTA=0` (hostserver.cpp): turn interest management or delta snapshots off; both on by default.
- `RAYLIBGAME_NET_BUDGET_KBPS=<n>` (netinterest.cpp): the per-session send budget, at least 1.
- **Fake network conditions, read by `Net_Init` (net.cpp):** `RAYLIBGAME_NET_LAG_MS`, `RAYLIBGAME_NET_JITTER_MS`, `RAYLIBGAME_NET_LOSS` (percent), `RAYLIBGAME_NET_REORDER` (percent), `RAYLIBGAME_NET_SEED`. These are what scenarios and scripts use (`net/late-join-lag`: 80 / 20 / 3, seed 347; `net/creative-fly-lag`: 100 / 15 / 2, seed 1922; `tools/test_join.sh`, `soak_server.sh`, `regression.sh`).
- **Trap:** `RAYLIBGAME_NET_LAG=<ms>` without `_MS` (default 50) is a different switch, read only by the old `--test-net` phase in main.cpp together with `RAYLIBGAME_NET_LOSS`. In a scenario `NET_LAG` does nothing.
- `RAYLIBGAME_NET_ANIMALS_ROLE`, `_QUESTS_ROLE`, `_MACHINES_ROLE`, `_PLANTS_ROLE`, `_CLAIMS_ROLE` (main.cpp): the role of a process in the two-process `--test-net-*` tests.
- Host test aids (hostserver.cpp, main.cpp): `RAYLIBGAME_HOST_TEAM="alice,bob"` (those players share a team), `RAYLIBGAME_HOST_DIFFICULTY=0..2`, `RAYLIBGAME_HOST_HUNGER=<food>`, `RAYLIBGAME_HOST_NIGHT`, `RAYLIBGAME_HOST_HERD="<species> <n>"`, `RAYLIBGAME_HOST_HERD_THREATS`, `RAYLIBGAME_JOIN_CREATURE=1`.
- Client test aids: `RAYLIBGAME_JOIN_CHAT="line|line"` (main.cpp: chat lines sent after the join sync).
- Bots: `RAYLIBGAME_MP_CSV=<path>`, `RAYLIBGAME_MP_CSV_BOT=<n>` (mpbots.cpp: a per-state trace of a bot).

A typo silently runs the default path: copy the name from the `getenv` call. In a scenario set them through `s.env`.
