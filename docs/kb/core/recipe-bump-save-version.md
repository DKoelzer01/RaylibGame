---
id: core.recipe-bump-save-version
title: Recipe: change the save format (bump kSaveVersion with a migration step)
kind: recipe
area: core
topics: [saves, migration, checklist]
sources: ["docs/notes/architecture.md Saves and migrations (#1693)", src/engine/savemigrate.cpp:kWorldStepTable, src/engine/savemigrate.h:SaveMigration, src/engine/saveversion.h:kSaveVersion, tools/ci/protocol_reservations.txt, tests/scenarios/saves_golden.cpp, "#1693", "#1881"]
paths: [src/engine/savemigrate.cpp, src/engine/saveversion.h, tools/ci/protocol_reservations.txt, tests/scenarios/saves_golden.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
Use this when a change alters what the world file's text lines mean (a new line, a changed field order, a removed
section). A new part type or item alone does not need it.

With N = the current `kSaveVersion` (14 at b5be3c6c; read src/engine/saveversion.h):

1. **Reserve:** add `save <N+1> | staging | #issue | what` to `tools/ci/protocol_reservations.txt`; check no open PR
   reserved N+1 (`core.versioned-numbers`).
2. **Change the writer and the reader** to the new format. The reader knows only the new format: no `if (version < ...)`
   branches in readers.
3. **Add the step** in src/engine/savemigrate.cpp: a function `bool StepNtoN1(std::vector<std::string>& lines,
   MigrateContext& ctx)` that rewrites format-N lines into format N+1 (`lines[0]` is the version line; `Save_Migrate`
   updates it), and an entry `{ N, "what it does", StepNtoN1 }` at the end of `kWorldStepTable`. Model:
   `Step13to14`. Remove data that no longer means anything with `ctx.drop("what")`. Return false only when the save
   cannot be brought on.
4. **Bump** `kSaveVersion` to N+1 and extend its comment (`// N+1 (#issue): what`). Leave `kOldestSaveVersion` alone
   unless the user decides to drop old saves.
5. **Golden save:** with the new build run
   `$GAME --seed 42 --scenario saves/golden-write --scenario-out <dir>` and commit
   `<dir>/saves/golden-write/golden-v<N+1>/` as `tests/saves/v<N+1>/`. Keep every older `tests/saves/v*/` directory:
   they are the proof old saves still open. (`.gitattributes` marks `tests/saves/**` as `-text`: no line-ending
   conversion.)
6. **Run** `saves/golden-load` (loads every `tests/saves/v*/` through the chain and checks each `facts.txt`) and
   `saves/roundtrip` (save, load, save again: byte-equal).
7. **PR body:** say "save format N -> N+1", what migrates and what is dropped.

Player record changes use `kPlayerRecordVersion` and `PlayerRecord_Migrate` the same way. A binary region file change
adds its step beside the world file's and keeps its own magic (architecture.md).

Needs the game to run: steps 5-6 go to the sandbox or the runner (`core.test-map-where-tests-run`), not a local run
without the machine slot.
