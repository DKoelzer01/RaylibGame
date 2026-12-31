---
id: core.test-map-saves
title: Tests that guard saves and migration
kind: test-map
area: core
topics: [saves, tests, scenarios, golden]
sources: [tests/scenarios/saves_golden.cpp, tests/scenarios/saves_roundtrip.cpp, tests/scenarios/saves_migrate.cpp, tests/scenarios/saves_frame_jump.cpp, tests/scenarios/saves_server_player.cpp, tests/saves/v13/facts.txt, tests/saves/v14/facts.txt, "src/space/gamesave.cpp:TEST(SaveVersions, OnlyTheSupportedRangeOpens)", "src/engine/plots.cpp:TEST(PartPalette, NamesRoundTripAndOldOrdersMap)", src/engine/savemigrate.cpp, "#1693", "#1881", "#1272", "#2074", "#2157", "src/engine/world.cpp:SaveWorld", "src/engine/composed.cpp:Composed_ConvertInventory", "#3539", "#3551"]
paths: [tests/scenarios/saves_golden.cpp, tests/scenarios/saves_roundtrip.cpp, tests/scenarios/saves_migrate.cpp, tests/saves]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
Scenarios (tests/scenarios/):

- **`saves/roundtrip`** (#1881, sandbox): a small known world (a plot with a chest of known items and a campfire with
  coal, a carved pit, the player at a spot) is saved, loaded and saved again; the two save directories (world file,
  player records, region files) must be **byte-equal**. A difference prints the file and first differing line or byte.
  Lines that may differ (the wall-clock save stamp) are listed in `kMoves` with a reason. A new saved field that is
  written but not read back fails here.
- **`saves/golden-write`** (#1693; tags saves, local): builds the same kind of world at seed 42 and writes
  `golden-v<kSaveVersion>/` plus `facts.txt` into the run folder. A tool for making a golden, not a gate.
- **`saves/golden-load`**: loads every `tests/saves/v*/` (v13 and v14 exist) through the migration chain, on a copy,
  and checks `facts.txt` against the loaded world.
- **`saves/migrate`** (#1272; tags factory, saves; sandbox): the tier-ladder migration of game state (old tier 2 with a
  boiler -> tier 3, a removed forge hammer becomes a chest holding it, a toast); a second run changes nothing. This is
  the ladder's state migration, not `Save_Migrate`.
- **`saves/frame-jump`** (#2074; tags saves, frames; planet; `RAYLIBGAME_FRAMES=1`): a save at the top of a jump
  restores frame position and velocity to 1e-6 and the jump goes on.
- **`saves/server-player`** (#2157; tags saves, net; sandbox; `--host`): a dedicated server's load puts its own player
  at the world's start, not at body-local zero.

Unit tests (game_tests): `SaveVersions.OnlyTheSupportedRangeOpens` and the `SaveTest` fixture
(`PlayerRecordRoundTrip`, `PlayerRecordKeepsItemData`, `PlayerRecordSkillsRoundTrip`, `TeamLinesRoundTrip`,
`Format13PutsThePlayerInItsRecord`) in src/space/gamesave.cpp; `PartPalette.NamesRoundTripAndOldOrdersMap` in
src/engine/plots.cpp; `SaveReadLines.StripsCarriageReturnsOnEveryLineIncludingTheLast` in src/engine/savemigrate.cpp.

Where they run: sandbox-world ones are in the hosted null-GL shards unless excluded; planet ones on the runner
(`core.test-map-where-tests-run`).

**Traps.**
- The world file's `time` line follows the world clock, which advances every frame. A byte-compare takes the second save in the load's own frame (as `saves/roundtrip` does) or lists the line in `kMoves` (#3539).
- A damaged record can carry any count: the `slot` line only checks `c > 0`. Code that turns a saved count into an amount or a loop bound must cap it (as `Composed_ConvertInventory` and `Inventory::addAmount` do). `SaveTest.FuzzedPlayerRecordsNeverBreakTheRead` is where such counts show up (#3551).
