---
id: ui-ux.contract-saves
title: Contract - what this area writes into saves and settings
kind: contract
area: ui-ux
areas: [ui-ux, terrain, progression, water]
topics: [saves, multiplayer, magic, settings, contract]
sources: ["docs/notes/architecture.md#Saves", src/space/focusbooks.h, src/space/magicsight.h, src/engine/netid.h, src/space/menus.h, tools/ci/protocol_reservations.txt, "#1693", "CLAUDE.md Git and PRs"]
paths: [src/space/focusbooks.cpp, src/space/magicsight.cpp, src/engine/saveversion.h, src/space/menus.cpp, tools/ci/protocol_reservations.txt]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
**The save side promises (#1693):** one version number `kSaveVersion` (`src/engine/saveversion.h`), reserved like protocol numbers with `save <n> | ...` lines in `tools/ci/protocol_reservations.txt`; scenarios `saves/roundtrip`, `saves/golden-write`, `saves/golden-load`, `saves/migrate` guard it. Save-breaking changes are allowed but must be noted in the PR; only RGN5 terrain edits load.

**What UI/UX writes:**
- World file: the focus book block (`focus_books <next id>` / `fb <id> <slot> <program>` / `focus_books_end`, `ui-ux.focus-books`); `netid_next N` (`ui-ux.net-protocol`); claim lines (`Claims_Save` / `Claims_LoadLine`; format not read) and the team store's `team_<section> <id>` ... `team_<section>_end` blocks beside each team record (`ui-ux.net-claims-teamstore`). Server side, beside the save: `admin.txt` and `audit.log` (`ui-ux.net-server-admin-console`).
- Player record: `magic_sight <sight> <shown> <tier> <rock>`, `magic_pool <pool> <max>`, `magic_studied <type> <n>` lines (`MagicSight_SaveText`), read back by `MagicSight_LoadLine`. The server keeps a record per joined player (scenario `saves/server-player`, #2157).
- `settings.txt`: `GameSettings` fields and `bind <action> <code>` lines; it is per install, never part of a world, and never stores passwords.
- Item records: an inscribed focus holds `b=<book id base 36>`; a record is at most 511 characters in a save slot and 255 on the wire.

**Rules:** a multiplayer client never autosaves or migrates (`ui-ux.invariant-client-never-saves`). Saved program texts depend on token codes (`ui-ux.invariant-token-codes-stable`). A loader must bound what it reads from a file (`kFocusBookMax = 100000`; a bad block clears the table instead of crashing).

Other areas' save contracts: `water.contract-saves`.
