---
id: water.gotcha-brick-no-size-budget
title: "struct Brick has no size budget: no static_assert, no alignas, no byte budget"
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
Symptom: a per-brick field is added to `struct Brick` (fluid.cpp) and nothing complains about size.
Cause: `Brick` holds one `std::array<uint8_t, B3>` each for fill/flags/target, shut, check, drawn/drawnFlags and
disp, bit-per-cell arrays (lvlSeen, lvlLeaf, soil), heap vectors (faces, carry, press and others) and scalars. No
`static_assert` on its size, no `alignas`, no cache-line or byte budget for it in fluid.cpp.
What to do: per-brick additions face no checked budget; if a size matters, add the `static_assert` yourself. Count
the arrays from the struct before quoting a number (an earlier proposal undercounted).
