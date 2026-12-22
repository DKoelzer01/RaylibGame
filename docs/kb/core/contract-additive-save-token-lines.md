---
id: core.contract-additive-save-token-lines
title: An additive one-line save token with numeric arguments needs no kSaveVersion bump
kind: contract
area: core
topics: [saves, protocol, migration]
sources: [src/space/gamesave.cpp, src/space/structures.cpp:Structures_Save, "#3859", "#1641", "#883", "#3278", "#1272"]
paths: [src/space/gamesave.cpp, tools/ci/protocol_reservations.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-15 4ecf5285 kb-core-triage-3893e
status: draft
---
The world save's extras section (src/space/gamesave.cpp) is read as a flat list of whitespace-separated tokens until `end_extras`: each handler (the NetId, GameRng, Teams, QuestBook, Farm, Animals, Structures, Trapping, Combat, Blueprint, Claims, Events, Rocket and Station load-line functions, plus the inline difficulty, xp_rate and ladder lines) consumes only its own arguments, and an unrecognized token falls through the whole chain: the loop reads the next token, so the arguments of an unknown line are skipped one by one as unknown tokens too. A new one-line token whose arguments are numbers is therefore skipped by this reader (the state it would set is not loaded) and needs no kSaveVersion bump. Static check 6 requires a reservation line for the current kSaveVersion and kNetProtocol, and for kErosionBakeVersion only when it changes against base (core.versioned-numbers); an extras token changes none of them, so no tools/ci/protocol_reservations.txt entry is added. Caveat: a new line whose arguments include free-form strings (a site or body name) can be misread by an old reader as a token - keep arguments numeric or guarantee they never equal a handler token. Save-breaking changes still follow core.recipe-bump-save-version.

To add per-system state: add the module's `X_Save(f)` call to the `saveExtrasHook` lambda in `GameSave_Register`; in
`loadExtrasHook`, call `X_Reset()` before the token loop (so a save without the line starts fresh) and add
`if (X_LoadLine(tok, f)) continue;` inside it.
