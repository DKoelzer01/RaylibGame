---
id: space.recipe-buildsite-unit-test
title: "Unit-testing BuildSite without a game world"
kind: recipe
area: space
topics: [structures, unit, testing]
sources: ["src/space/structures.cpp:BuildSite", "tests/unit/unit_helpers.h:UnitTest::FieldOnlyScene"]
paths: [src/space/structures.cpp, tests/unit/unit_helpers.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-factcheck
status: draft
---
1. Write the test in the unit-test block of structures.cpp.
2. Build a bare `Planetoid` with a `PlanetField` as `body.field` (`body.plots` is created when null).
3. Call `Ensure()` (loads the sets `site.set` indexes) and `Structures_Reset()`.
4. Call `BuildSite(&UnitTest::FieldOnlyScene(), body, *pf, tile, site, true)`.

The Scene is used only to spawn a set's guards, so FieldOnlyScene is safe only for sets without guards. `force = true`
skips `SpotOk` and the nearby-build check but still refuses sea and rivers/lakes (-1); on success it returns the number of
parts placed.
