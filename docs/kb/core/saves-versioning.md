---
id: core.saves-versioning
title: Saves: one version number, a migration chain, readers that know only the current format
kind: subsystem
area: core
topics: [saves, migration, versions]
sources: [src/engine/saveversion.h, src/engine/savemigrate.h, src/engine/savemigrate.cpp:kWorldStepTable, src/engine/world.h, src/engine/plots.h:PartPalette_Line, "docs/notes/architecture.md Saves and migrations (#1693)", "#1693", "#1881", "CLAUDE.md Git and PRs"]
paths: [src/engine/saveversion.h, src/engine/savemigrate.h, src/engine/savemigrate.cpp, src/space/gamesave.cpp, src/engine/world.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
**Numbers** (src/engine/saveversion.h, at b5be3c6c)
- `kSaveVersion = 14`: the world file's first line is `RAYLIBGAME_SAVE 14`. Every section in the save (extras, plots,
  machines, fluid, rings) is in that one format.
- `kOldestSaveVersion = 13`: older world files are refused with a message ("This save is from an older build (version
  N); saves from version 13 on load."), as is one from a newer build ("... this build reads up to 14"):
  `Save_VersionSupported`. Both refuse before anything is touched.
- `kPlayerRecordVersion = 1`: the player record (`<save>.players/<id>.player`, first line `RAYLIBGAME_PLAYER 1`) has its
  own chain (`PlayerRecord_Migrate`, no steps yet).

**Migration** (src/engine/savemigrate.h/.cpp)
- A step is `SaveMigration { int from; const char* what; bool (*step)(std::vector<std::string>& lines, MigrateContext&) }`:
  it rewrites the world file's **text lines** from format `from` to `from + 1`.
- The table is `kWorldStepTable` in savemigrate.cpp. It has one step: `{ 13, "part types by name (a part_palette line)",
  Step13to14 }`.
- `Save_Migrate(fromVersion, lines, ctx, error)` runs the steps up to `kSaveVersion`. Data a step makes meaningless is
  removed with `ctx.drop("what")`: logged, and shown in one toast after the load.
- The file on disk is not changed by a load; the upgraded save is written by the next normal save. Before migrating, a
  backup goes to `<save>.backups/pre-v<from>-<date-time>/` (architecture.md).
- The readers parse only the current format. Section tags (`plots5`, `planetoid`, `extras`...) are checks, not
  versions. `Save_LoadingVersion()` is the format being parsed.
- A multiplayer client never migrates and never autosaves (architecture.md).

**What is by name, what is by number**
- Part types: since 14 the world file has a `part_palette` line of names after the camera line; part lines still hold
  a number, which indexes that palette (`PartPalette_Map`), not the enum (`core.part-type-order`).
- Items: string ids (`InvSlot::id`); a removed item is mapped by `RetiredItem(id)` (inventory.h).
- Fluid kinds: by number (`water.contract-saves`). Bodies: by creation order (`core.netid-not-pointers`).
- Binary terrain region files have their own magic: only RGN5 loads, RGN1-4 are skipped with a warning (CLAUDE.md).

**Rules**
- Save-breaking changes are allowed; say so in the PR (CLAUDE.md). The clean way is a migration step
  (`core.recipe-bump-save-version`).
- A save or protocol change is on CLAUDE.md's list of things that may be hand-edited instead of sent to code_worker.
- Never write a pointer, a runtime id or render-space position into a save.

**Tests:** `core.test-map-saves`.

Stale text: docs/notes/architecture.md still shows `RAYLIBGAME_SAVE 13` and "reads up to 13", and names the table
`kWorldSteps` (in code that is a pointer to `kWorldStepTable`). The code is at 14.
