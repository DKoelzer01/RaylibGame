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
verified: 2026-12-04 b5be3c6c ui-ux-verify
status: draft
---
Parsed in `src/space/main.cpp` (exact strings):
- `--host <save>`: run as a server on that save. With it: `--port N` (default `kDefaultHostPort` 27015), `--seed N`, `--autosave-minutes N` (default 30, 0 off), `--host-password <pw>`, `--max-players N`, `--pvp`, `--death-drops keep|grave|...`, `--host-edits`, `--host-draw`, `--headless` (simulate, draw nothing), `--time-scale X`.
- `--join <addr[:port]>` with `--name <name>`, `--join-password <pw>`, `--suit <hex>`.
- Tests: `--test-netproto`, `--test-net-guard`, `--test-net-interest`, `--port-free N` (all exit early, no window); `--test-net`, `--test-host`, `--test-shower`, `--test-join`, `--bots N`, `--soak`, `--test-net-animals|quests|machines|plants|claims`, `--test-mp-menu`.

Also `--server [server.cfg]` (`ui-ux.net-server-admin-console`), `--test-server-admin`, `--test-claims`. Only these and `--host`, `--port-free`, `--test-netproto`, `--test-net-guard` were re-checked; the rest is unverified.

All default to absent. New tests are scenarios (`net/<name>`), not new flags (CLAUDE.md). main.cpp's argv loop is a braceless `for (...) if (...)`: adding an `if` before it steals its body.
