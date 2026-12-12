---
id: progression.gotcha-contraption-registry
title: The contraption registry: Assemble pushes a copy after computing assembled, Disassemble erases the first match and clears its argument
kind: gotcha
area: progression
topics: [contraption, tests, registry]
sources: [src/space/contraption.cpp:gContraptions, src/space/contraption.cpp:Contraption_Assemble, src/space/contraption.cpp:Contraption_Disassemble, "#3839", "#507", "#510"]
paths: [src/space/contraption.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 879ace52 p2-122
status: draft
---
**Trap:** bodies live in the file-static vector `gContraptions` in `src/space/contraption.cpp` (#3839); file-local helpers go in an anonymous namespace (precedent: `Conducts()`), and `Contraption*` tests in the same TU call them directly. `Contraption_Assemble` sets `out.assembled` from `!out.parts.empty()` and then `push_back`s a copy of `out`: per-body state must be filled before the push or the stored copy misses it. `Contraption_Disassemble` erases the first `gContraptions` entry matching plotId+anchor and clears the argument, returning whether it found one: a second call returns false (the "already gone" test). Never pass an element of `Contraption_All()` (a const view) to it: copy to a local first, because the erase clears the argument.
