---
id: water.gotcha-brick-no-size-budget
title: "struct Brick's size is pinned by a unit test, not by static_assert or alignas"
kind: gotcha
area: water
topics: [fluids, brick, memory]
sources: [src/engine/fluid.cpp:Brick]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 9d9b1628 kbb2-g4
status: draft
---
Symptom: a per-brick field is added to `struct Brick` (fluid.cpp), it compiles, and the unit test
`FluidCensus.BrickCarriesNoCensusPrevFill` fails if `sizeof(Brick)` changed (it expects 34832; skipped unless 64-bit).
Cause: `Brick` holds one `std::array<uint8_t, B3>` each for fill/flags/target, shut, check, drawn/drawnFlags and
disp, bit-per-cell arrays (lvlSeen, lvlLeaf, soil), heap vectors (faces, carry, press and others) and scalars. No
`static_assert` on its size and no `alignas`.
What to do: if the growth is meant, update `kBrickBytesBeforeCensusPrev` (fluid.cpp) and the reason in its comment.
Count the arrays from the struct before quoting a number (an earlier proposal undercounted).
