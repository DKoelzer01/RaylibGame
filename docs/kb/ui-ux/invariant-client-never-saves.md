---
id: ui-ux.invariant-client-never-saves
title: A joined client never autosaves or migrates a save
kind: invariant
area: ui-ux
topics: [multiplayer, saves]
sources: ["docs/notes/architecture.md#Saves", src/space/menus.h:Menu_IsWorldSave, src/space/menus.cpp, "#1693", "#1110"]
paths: [src/space/main.cpp, src/space/menus.cpp, src/engine/saveversion.h]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
When `gNetRole == Client` the game does not autosave and does not run save migration: the host's save is the only save of that world (architecture.md, saves section; the autosave in main.cpp is gated on the role). What a client keeps on disk is a cache of the server's world with a `.synced` file beside it.

`Menu_IsWorldSave(path)` is false for such a cache (and for the bench's save), so the Load and Host lists never offer it; unit test `Menus.AJoinedGamesCacheIsNotAWorldToHost` (#1110: hosting a client's cache started a fresh world and player).

**If broken:** a client overwrites or "upgrades" a cache as if it were a world, a player hosts a half-synced copy, or two saves of one world diverge.

New per-world state therefore needs a save block written on Offline/Host and a message that sends it to joiners; it must not rely on the client's file. See `ui-ux.contract-saves`.
