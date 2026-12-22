---
id: core.gotcha-helpmanual-discovered-only-leaks
title: HelpManual's discovered-only flag is a file-static global that a local record read can leave set for later tests
kind: gotcha
area: core
topics: [tests, save-load, help-manual, global-state]
sources: [src/space/helpmanual.cpp, src/space/gamesave.cpp, "#3743", "#3559"]
paths: [src/space/helpmanual.cpp, src/space/gamesave.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-core-cards-3893zw
status: draft
---
discoveredOnly in src/space/helpmanual.cpp is a file-static bool in an anonymous namespace. HelpManual_Save writes the wiki_discovered line, and WritePlayerLines in src/space/gamesave.cpp calls it inside its `if (t.local)` block, so the line is part of the local player's record; ReadPlayerLine dispatches HelpManual_LoadLine under the same `if (t.local)`. The Help tab's "Discovered only" checkbox toggles the flag; with it set, Visible() hides undiscovered items and HelpManual_ItemText returns "Not discovered yet.". In src/ the flag is assigned in its declaration, by the checkbox and by HelpManual_LoadLine. No unit test references it, so a test that reads record text containing wiki_discovered 1 can leave it set for later tests in the same process.
