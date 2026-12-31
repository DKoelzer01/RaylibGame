---
id: progression.gotcha-contraption-registry
title: The contraption registry gContraptions lives in src/engine/contraption.cpp, not src/space
kind: gotcha
area: progression
topics: [contraption, assembly, registry]
sources: [src/engine/contraption.cpp:Contraption_Assemble, src/engine/contraption.cpp:Contraption_Disassemble, src/engine/contraption.cpp:Contraption_All, "#3839", "src/engine/contraption.cpp:Contraption_UpdateWorld", "#3564", "src/space/main.cpp:Contraption_UpdateWorld", "#4128"]
paths: [src/engine/contraption.cpp, src/space/main.cpp, src/space/buildtool.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 37dbf6d2b kb-progression1-factcheck
status: draft
---
**Symptom.** A lookup or spec points for the contraption registry (gContraptions) into src/space and finds nothing.

**Cause.** The registry is a file-scope static in src/engine/contraption.cpp: `static std::vector<Contraption>
gContraptions`, the registered drives (#3839), kept in key order (netId, plotId, anchor). `Insert` replaces an entry with the same key, so assembling then loading the same drive leaves one entry.

`Contraption_Assemble` returns an already registered drive as it is. Otherwise it checks the load with `Contraption_BodyParts`, fills `out.plotId`, `netId`, `anchor`, `axis` and `dir`, and then calls `Insert(out)`: the registry holds a copy, so anything a new drive must carry has to be set before that call. `parts` stays empty at rest; `TryLift` fills it and `TryLand` clears it.

Other files reach the registry through contraption.h: `Contraption_Find`, `Contraption_All` (the const vector), `Contraption_Disassemble` (drops the record only when the drive is idle and retracted), `Contraption_ReleasePlot`, `Contraption_Reset` (a new world or load; tests in any file can call it), `Contraption_CountFor`, `Contraption_SaveFor` and `Contraption_LoadLine` (plots.cpp; a loaded record keeps its saved state and progress). The game registers drives from `MachineInteract`'s piston gesture (src/space/buildtool.cpp), and, for a joined player, the host does (`OnDriveAction` in hostserver.cpp, MachineAction 20). File-local helpers such as `Conducts()` live in anonymous namespaces in contraption.cpp. See progression.gotcha-contraption-plotid-keys for the key.

**Where the step is (#3839).** main.cpp's fixed-step sim loop calls `Contraption_UpdateWorld(world)` once a tick (MAIN_BUDGET "contraption", gated on `!loading`, after the fluids block; #4128), and `Contraption_Pose(world)` earlier in the step, after `Station_Update`. A powered drive lifts its load into a moving body and lands it again. The host (or the offline game) alone does that (slice c): a joined client's registry is filled from `NetMsg::Contraption` (`Contraption_ApplyNet`), and its step only moves the body at the host's rate and eases into the host's progress. It reads and writes Plot, so it stays on the main thread, not the factory's sim thread.

**What to do.** Cite src/engine/contraption.cpp and its symbols, never src/space. From another file, use the accessors in contraption.h.
