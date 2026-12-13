---
id: progression.test-map-conduit-unit
title: Conduit unit tests: suite Conduit in conduit.cpp
kind: test-map
area: progression
topics: [conduit, tests]
sources: [src/engine/conduit.cpp, "#1695"]
paths: [src/engine/conduit.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 ddcb6fa9 kb-review-6
status: draft
---
The conduit unit tests are in the `RAYLIBGAME_UNIT_TESTS` block at the end of `src/engine/conduit.cpp`, suite `Conduit`:
`TheGameFileParses`, `BadMaterialLinesError`, `ValidRun`, `Slots`, `LengthAndCost`, and more after them. Select them with
`$TESTS --gtest_brief=1 --gtest_filter=Conduit.*`: the right check for a conduit-kind change (the planned Tube kind,
#1695 step 1; see `progression.gotcha-conduitkind-equality-dispatch`). Belt simulation is tested elsewhere (belt sim tests
and Factory scenarios), not here. Full list: `code_grep '^TEST\(Conduit,'`.
