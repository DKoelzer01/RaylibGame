---
id: progression.gotcha-contraption-registry
title: The contraption registry gContraptions lives in src/engine/contraption.cpp, not src/space
kind: gotcha
area: progression
topics: [contraption, assembly, registry]
sources: [src/engine/contraption.cpp:Contraption_Assemble, src/engine/contraption.cpp:Contraption_Disassemble, src/engine/contraption.cpp:Contraption_All, "#3839"]
paths: [src/engine/contraption.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 2514bd7c delegate-p2-3893
status: draft
---
**Symptom.** A lookup or spec points for the contraption registry (gContraptions) into src/space and finds nothing.

**Cause.** The registry is a file-scope static in src/engine/contraption.cpp: `static std::vector<Contraption>
gContraptions` — the registered bodies, in assembly order (#3839). `Contraption_Assemble` fills `out.parts` with
`ConnectedParts` and pushes the body when `assembled`; `Contraption_Disassemble(Plot&, Contraption&)` erases the first
entry whose plotId and anchor match, clears its parts and returns whether it found one; `Contraption_All()` hands out
the const vector; `Contraption_Update`, `Contraption_Save` and `Contraption_LoadLine` are stubs. The unit tests that
read the registry are in the same file (its RAYLIBGAME_UNIT_TESTS block), so no other translation unit can see it.

**What to do.** Cite src/engine/contraption.cpp and its symbols, never src/space. A change that needs the registry
from another file must add an accessor there first.
