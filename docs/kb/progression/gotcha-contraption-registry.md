---
id: progression.gotcha-contraption-registry
title: The contraption registry gContraptions lives in src/engine/contraption.cpp, not src/space
kind: gotcha
area: progression
topics: [contraption, assembly, registry]
sources: [src/engine/contraption.cpp:Contraption_Assemble, src/engine/contraption.cpp:Contraption_Disassemble, src/engine/contraption.cpp:Contraption_All, "#3839", "src/engine/contraption.cpp:Contraption_Update", "#3564"]
paths: [src/engine/contraption.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 71040693 p3564-edit-cards-966-970
status: draft
---
**Symptom.** A lookup or spec points for the contraption registry (gContraptions) into src/space and finds nothing.

**Cause.** The registry is a file-scope static in src/engine/contraption.cpp: `static std::vector<Contraption>
gContraptions` — the registered bodies, in assembly order (#3839). `Contraption_Assemble` fills `out.parts` with
`ConnectedParts`, sets `out.assembled = !out.parts.empty()` and only then `push_back`s a copy into `gContraptions` — so any per-body state (e.g. a piston's axis or power) must be filled in before that push for the registered copy to carry it. File-local helpers live in the anonymous namespace at the top of the file (precedent: `Conducts()`), which the same-file unit tests can call directly. `Contraption_Disassemble(Plot&, Contraption&)` erases the first
entry whose plotId and anchor match, clears its parts and returns whether it found one; `Contraption_All()` hands out
the const vector; `Contraption_Update`, `Contraption_Save` and `Contraption_LoadLine` have real C1d bodies: Update steps each body's pistons (extends at kPistonSpeedM while powered, retracts at twice that, clamped to [0, kPistonMaxM]) and disassembles a body whose anchor cell no longer holds a part; Save writes one `contraption` line per body; LoadLine parses one back and registers it assembled and unpowered (false for any other or malformed line). The save-file wiring comes with C1e (the Contraption_Save comment). Nothing in the game calls `Contraption_Update`: its only callers are the unit tests in the same RAYLIBGAME_UNIT_TESTS block (src/space has no `Contraption_` reference at all), so contraptions never step in a running game and the function is not a frame-cost candidate (#3564). The unit tests that
read the registry are in the same file (its RAYLIBGAME_UNIT_TESTS block), so no other translation unit can see it.

**What to do.** Cite src/engine/contraption.cpp and its symbols, never src/space. A change that needs the registry
from another file must add an accessor there first.
