---
id: progression.test-map-conduit-unit
title: "Conduit unit tests: suite Conduit in conduit.cpp"
kind: test-map
area: progression
topics: [conduit, tests]
sources: [src/engine/conduit.cpp, src/engine/beltsim.cpp, "#1695"]
paths: [src/engine/conduit.cpp, src/engine/beltsim.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 kb-sim-lighting-cards-3893g
status: draft
---
The conduit unit tests are in the `RAYLIBGAME_UNIT_TESTS` block at the end of `src/engine/conduit.cpp`, suite `Conduit`:
`TheGameFileParses`, `BadMaterialLinesError`, `ValidRun`, `Slots`, `LengthAndCost`, and more after them. Select them with
`$TESTS --gtest_brief=1 --gtest_filter=Conduit.*`: the right check for a conduit-kind change (the planned Tube kind,
#1695 step 1; see `progression.gotcha-conduitkind-equality-dispatch`). The belt-sim unit suite BeltSim lives the same way, in
the unit-test block of src/engine/beltsim.cpp; under tests/ there are no Conduit or BeltSim unit tests (the belt coverage
there is scenarios, e.g. tests/scenarios/factory_belts.cpp). Full list: `code_grep '^TEST\(Conduit,'`.

**Data pins.** `Conduit.TheGameFileParses` reads resources/data/conduits.txt and asserts exact values (copper volts, iron
flow, max temperature and item, tube speed): change the data and the expectation together. `BeltMaterialParses` only
checks that the basic belt's speed is above 0.
