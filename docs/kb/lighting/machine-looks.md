---
id: lighting.machine-looks
title: Machine looks: idle, working, blocked, unpowered
kind: subsystem
area: lighting
topics: [machines, factory, art, emissive]
sources: [src/space/machinemodels.h:MachineLook_Of, src/space/machinemodels.h:MachineLook_Emissive, src/space/machinemodels.h:Machines_SubmitArt, resources/data/models.txt, "#2773", "#2882"]
paths: [src/space/machinemodels.cpp, src/space/machinemodels.h, resources/data/models.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-13 8d1bcd14 Lighting and Graphics
status: reviewed
---
Machines show their factory state through the art pipeline (#2773, src/space/machinemodels.*).

**States.** `MachineLook {Idle, Working, Blocked, Unpowered}` from `MachineLook_Of(working, stalled, unpowered)`.

**Glow.** `MachineLook_Emissive(look, t)` scales every emissive material: working 1, idle 0.3, blocked pulses 0.3..1 at 1.5 Hz, unpowered 0 (GUESS values, #2479). The model material named `mana_glow` shows the machine's mana kind (through `ArtTint::glowMaterial` / `glowRgb`).

**Animation.** The model plays the clip named like the look (`MachineLook_Name`: "idle", "working", "blocked", "unpowered"), or the one a `models.txt` line `clip <look> <name>` gives (parsed in src/engine/artregistry.cpp). A change of look crossfades over 0.3 s (`kMachineLookBlendS`).

**Drawing.** `Machines_SubmitArt` (from `onSubmitModels`) for machines with a model; `Machines_Draw3D` (from `onDraw3D`) draws boxes and cylinders for the rest, within 32 m.

**Multiplayer.** All four looks reach a joined client (#3914): the host sends `MsgMachineStates` at 2 Hz and only on change (src/space/hostserver.cpp, `StatesOut` and `ListOut`) with the working, stalled and unpowered part lists, and the client stores them with `Factory::SetRemoteWorking` and `SetRemoteStalled` (src/space/netclient.cpp, `case NetMsg::MachineStates`), which the look code reads like the host's own (the protocol side belongs to UI/UX).

**Tests.** Unit `MachineLook.FromTheFactoryStatusAndItsGlow`. Scenario `visual/machine-states` (crank, gearbox, shaft and millstone: the millstone shows the working look posed by its clip; a working panel glows brighter than an unpowered one). Its tags (`visual`, `factory`, `machines`) put it on the runner too (`factory`), where it fails because `.glb` files arrive as Git LFS pointers (#2882; listed as a known failure). Judge it on the PC.

**For a spec:** a new machine state needs an enum value at the end, a name in `MachineLook_Name` (the default clip name), a case in `MachineLook_Emissive`, and a decision whether clients need it (a protocol change: `lighting.contract-multiplayer`).

**Do not:** read factory internals from the draw code beyond the three booleans; the factory (Progression) owns what "blocked" means (`lighting.contract-progression`).
