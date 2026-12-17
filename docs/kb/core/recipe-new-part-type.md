---
id: core.recipe-new-part-type
title: Recipe: add a new part type
kind: recipe
area: core
areas: [core, progression, ui-ux]
topics: [parts, protocol, saves, checklist]
sources: [src/engine/plots.h:PartType, src/engine/plots.cpp:kPartSaveNames, src/engine/plots.cpp, src/engine/netproto.h:kNetProtocol, tools/ci/protocol_reservations.txt, tools/ci/static_checks.sh, src/space/shrine.cpp, resources/data/items.txt, "CLAUDE.md kNetProtocol"]
paths: [src/engine/plots.h, src/engine/plots.cpp, src/engine/netproto.h, tools/ci/protocol_reservations.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-12 879ace52 kb-new-cards-core-build
status: draft
---
A worked example to copy: `PartType::Shrine` (#2402). `code_refs("Shrine", path_glob="src/**")` lists every place it
touched: plots.h (1), plots.cpp (6), shrine.cpp.

1. **Enum:** add the value in `enum class PartType` (src/engine/plots.h) on a new line just before `Count`, with a
   comment `// (#issue) what it is` (`core.part-type-order`).
2. **Save name:** add its name string at the same position in `kPartSaveNames` (src/engine/plots.cpp). A
   `static_assert` fails the build if the table and the enum differ in length ("a part type without a save name"). The
   string is the enum spelling ("Shrine").
3. **The per-type switches in plots.cpp:** the Shrine has a case in five more places: two that return its lower-case
   name / item id ("shrine"), its colour, its surface pattern, and its size in cells. Find them by the Shrine's cases
   and add one each; do not guess the function names, read them.
4. **Predicates:** add it to `IsMachine`, `IsRotationPart` and so on where it belongs
   (`core.gotcha-part-range-predicates`).
5. **Protocol:** a new part type changes what `NetPart::type` can carry. Reserve the next number in
   `tools/ci/protocol_reservations.txt` (`<number> | staging | #issue | what`), set `kNetProtocol` to it in
   src/engine/netproto.h and note it in the history comment on that line. Check open PRs for the same
   number first (`core.versioned-numbers`). This is a protocol change: by CLAUDE.md it may be hand-edited instead of
   going through code_worker; say so in the PR body.
6. **Item and recipe:** a placeable part has an item (kind `block`) in `resources/data/items.txt` and a recipe; the
   Shrine has a unit test for exactly that (`Shrine.TheShrineIsAShippedPartWithAnItemAndARecipe`).
7. **Save version:** not needed for a new type alone (a save carries its own `part_palette` of names, keyed by save name).
8. **Tests:** a scenario that places the part (`BuildTool_Place`, as `determinism/state-hash` does) and checks its
   behaviour.

Also check:
- The host's place request (the `NetPart` handler in src/space/hostserver.cpp) refuses `type >= Count` and a list of
  types players may not place (`Meteorite`, `PressurePlate`, `GasVent`, `Lever`, `RuinCache`): a world-only part is
  added to that list.
- Ignore the enum comments that say "saved by index" or "saves ... go by order" (at `LvLab`, `Lever`): stale since saves carry a name palette
  version 14. The append rule still holds for the network and the range predicates.
- The unit test PartFurniture.AppendedWithNamesCostsAndOneCell (src/engine/plots.cpp, in the unit-test block) pins the type appended last before Count (an EXPECT_EQ of the last type against Count - 1) plus its save name, item and recipe, so every appended part type breaks this test until the pin moves to the new last type. The kPartSaveNames static_assert (src/engine/plots.cpp, "a part type without a save name") fails the build first when the new type has no save name (step 2 already covers that assert; the last-type pin is the new fact).
- `Plot::cells` (the occupied-cell map) is a runtime cache rebuilt from part footprints on load (`PartCells` via `Plot::Footprint`, src/engine/plots.cpp); parts are saved by name (`kPartSaveNames`, read back with `PartFromSaveName`). A `CellShape` change therefore needs no save-version bump: old saves re-derive the cells.

Not covered here (area cards own them): machine definitions in machines.txt, models, the build wheel, factory logic.
