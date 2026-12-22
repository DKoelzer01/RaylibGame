---
id: core.gotcha-savetest-remote-record
title: "SaveTest round-trips a remote-style record: unknown lines are kept, not consumed"
kind: gotcha
area: core
topics: [saves, tests]
sources: ["src/space/gamesave.cpp:PlayerRecord_Write", "space.invariant-record-kept-lines", "#828"]
paths: [src/space/gamesave.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 222c0466 kb-batch-6
status: draft
---
The SaveTest fixture (src/space/gamesave.cpp) writes player records with `PlayerRecord_Write`, which emits the record as a server writes it - a remote-style record. On a remote read, unknown lines are kept as text (space.invariant-record-kept-lines), so a round-trip through SaveTest exercises the remote path: a line the reader does not know stays in the record instead of being consumed. So a new record line must be taught to the reader (parsed into its field) before a SaveTest case can see it round-trip; until then it only survives as kept text in `meta.kept`. The trailing skills/magic/potions pointers of `PlayerRecord_Write` default to nullptr (src/space/gamesave.h).

**Local-only lines** (those under `if (t.local)` in `WritePlayerLines` and `ReadPlayerLine`: hotbar, pins, shape-picker favourites and `hotbarshape`) are not reached by that round-trip. Test them by calling `ReadPlayerLine(tok, f, t)` and `WritePlayerLines` with the fixture's `LocalTarget()`, as `SaveTest.HotbarShapeLineIsReadAndConsumed` does.

**A line that carries a part name** must read the rest of the line: names hold spaces (`"beam 1 m"`), so a `%s` read gets only `beam`. Copy `LoadHotbarShapeLine` (src/space/shapepicker.cpp): read the number, `fgets` the remainder, trim it, check the name, and consume the whole line even when malformed.
