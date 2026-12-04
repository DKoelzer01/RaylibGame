---
id: ui-ux.switch-server-command-line
title: Command-line switches for hosting, joining and net tests
kind: switch
area: ui-ux
topics: [multiplayer, server, cli]
sources: [src/space/main.cpp, src/space/hostserver.h, "docs/notes/architecture.md#Multiplayer", "#311", "#321", "#341"]
paths: [src/space/main.cpp, src/space/hostserver.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
Parsed in `src/space/main.cpp` (exact strings):
- `--host <save>`: run as a server on that save. With it: `--port N` (default `kDefaultHostPort` 27015), `--seed N` (the world seed, not host-only), `--autosave-minutes N` (default 30, 0 off), `--host-password <pw>`, `--max-players N`, `--pvp` (#2820: spells hurt players of other teams), `--death-drops keep|grave` (any other word = by difficulty, #804), `--host-edits N` (tests: a world with N edits to join), `--host-draw`, `--headless` (simulate, draw nothing), `--time-scale X`.
- `--join <addr[:port]>` with `--name <name>`, `--join-password <pw>`, `--suit <hex>`.
- Tests: `--test-netproto`, `--test-net-guard`, `--test-net-interest`, `--port-free N` (all exit early, no window); `--test-net`, `--test-host`, `--test-shower`, `--test-join`, `--bots N`, `--soak <number>` (unit not checked), `--test-net-animals|quests|machines|plants|claims` (two-process tests; each reads its role from `RAYLIBGAME_NET_<NAME>_ROLE`), `--test-mp-menu`.

Also `--server [server.cfg]` (`ui-ux.net-server-admin-console`), `--test-server-admin`, `--test-claims`. Every string here was found at its compare in `main.cpp` (area review, b86e3ffe).

All default to absent. New tests are scenarios (`net/<name>`), not new flags (CLAUDE.md). main.cpp's argv loop is a braceless `for (...) if (...)`: adding an `if` before it steals its body.
