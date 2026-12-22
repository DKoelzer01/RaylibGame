---
id: progression.gotcha-contraption-registry
title: The contraption registry gContraptions lives in src/engine/contraption.cpp, not src/space
kind: gotcha
area: progression
topics: [contraption, assembly, registry]
sources: [src/engine/contraption.cpp:Contraption_Assemble, src/engine/contraption.cpp:Contraption_Disassemble, src/engine/contraption.cpp:Contraption_All, "#3839", "src/engine/contraption.cpp:Contraption_Update", "#3564", "src/space/main.cpp:Contraption_UpdateWorld", "#4128"]
paths: [src/engine/contraption.cpp, src/space/main.cpp, src/space/buildtool.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-14 a21b7d48 kb-progression-contract-cards-3893j
status: draft
---
**Symptom.** A lookup or spec points for the contraption registry (gContraptions) into src/space and finds nothing.

**Cause.** The registry is a file-scope static in src/engine/contraption.cpp: `static std::vector<Contraption>
gContraptions` — the registered bodies, in assembly order (#3839). `Contraption_Assemble` fills `out.parts` with
`ConnectedParts`, sets `out.assembled = !out.parts.empty()` and only then `push_back`s a copy into `gContraptions` — so any per-body state (e.g. a piston's axis or power) must be filled in before that push for the registered copy to carry it. File-local helpers live in the anonymous namespace at the top of the file (precedent: `Conducts()`), which the same-file unit tests can call directly. `Contraption_Disassemble(Plot&, Contraption&)` erases the first
entry whose netId, plotId and anchor match, clears its parts and returns whether it found one; `Contraption_All()` hands out
the const vector; `Contraption_Update`, `Contraption_Save` and `Contraption_LoadLine` have real C1d bodies: Update steps each body's pistons (extends at kPistonSpeedM while powered, retracts at twice that, clamped to [0, kPistonMaxM]) and disassembles a body whose anchor cell no longer holds a part; Save writes one `contraption` line per body; LoadLine parses one back and registers it assembled and unpowered (false for any other or malformed line). The save-file wiring landed with C1e: plots.cpp calls `Contraption_CountFor`, `Contraption_SaveFor` and `Contraption_LoadLine`. The game does step them: main.cpp's fixed-step sim loop calls `Contraption_UpdateWorld(world, simDt)` every step (MAIN_BUDGET "contraption", gated on `!loading`, after the fluids block; #4128), and `Contraption_UpdateWorld` steps `Contraption_Update` for every plot of every loaded planetoid. `Contraption_Update`'s only callers are `Contraption_UpdateWorld` and the same-file unit tests. Game code populates the registry: `MachineInteract`'s piston gesture (src/space/buildtool.cpp, #3839 C1) scans `Contraption_All()` by netId, plotId and anchor, then calls `Contraption_Assemble` or `Contraption_Disassemble` locally, with no net message. See progression.gotcha-contraption-plotid-keys for the key. The unit tests that
read the registry are in the same file (its RAYLIBGAME_UNIT_TESTS block), so no other translation unit can see it.

**Where the step belongs (#3839 C1).** The caller is main.cpp's fixed-step sim loop, next to the Farm/Fluid/Weather/factory systems: that block runs on every role (offline, host, client) - `Farm_Update`, `Fluid::Update` and `Weather_Update` step ungated there and `Net_IsAuthority()` gates only `inventory.spoil`. It must NOT run on the factory's 20 Hz sim thread: that thread is deterministic integer math and never touches Plot (`Factory::Sync` copies plot layouts into the LayoutMsg queue on the main thread; `RotationSources_Update` is main-thread per rotationsources.h). `Contraption_Update` reads Plot directly and takes a double dt. C1 bodies never leave the grid (the `Contraption_Disassemble` comment), so the rocket plot-body path is not the caller. Stepping needs no NetMsg and no kNetProtocol bump; when bodies move or extension must be shared, add a host-authoritative message then (ui-ux.invariant-protocol-bump-reservation).

**What to do.** Cite src/engine/contraption.cpp and its symbols, never src/space. A change that needs the registry
from another file must add an accessor there first.
