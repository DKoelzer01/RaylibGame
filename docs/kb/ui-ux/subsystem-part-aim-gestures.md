---
id: ui-ux.subsystem-part-aim-gestures
title: "How a placed part is aimed and gestured: MachineInteract's aim filter and per-type gesture precedents"
kind: subsystem
area: ui-ux
topics: [buildtool, machines, input]
sources: ["src/space/buildtool.cpp:MachineInteract", "src/space/buildtool.cpp:Machine_Update", "src/engine/plots.h:IsMachine", "src/engine/plots.h:IsRotationPart", "src/space/machineact.h", "src/engine/netproto.h:kNetMachineActionMax", "tests/scenarios/build_multiblock_tank_parts.cpp", "#3839", "#1641", "#2072", "#1429"]
paths: [src/space/buildtool.cpp, src/engine/plots.h, src/space/machineact.h, src/space/main.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-factcheck
status: draft
---

**The aim filter decides what can be gestured at.** main.cpp's per-frame block (simState == 1, MAIN_BUDGET "machines") calls `Machine_Update` (src/space/buildtool.cpp), which calls `MachineInteract` (anonymous namespace). `MachineInteract` resets `machineAim` (struct MachineAim: body, plot, part, type, cell), raycasts through the nearest planetoid's plots (skipped in flyMode) and fills `machineAim` only for types in its filter list: `IsMachine`, `IsRotationPart`, `HandPump`, `Cable`, `Bed`, a locked gate (`GateLocked`), `Lever`, `IsHatchType`, `MbController`, `RuinCache`, `IsContraptionDrive` (the Piston, #3839). `Machine_RaycastDetails` adds protruding details (chimneys, #285). The cell raycast skips any other type, so a new interactable part must be added to the filter list. `IsMachine` and `IsRotationPart` are enum-range tests (core.gotcha-part-range-predicates). Farmland is a separate aim (`farmAim`, `Farm_Aims`): Insert plants, Extract harvests.

**Per-type gesture precedents** (outside build mode unless noted): MbController - E toggles the ghost, I crafts missing parts, wrench+RMB forms (`gFormRequest`, wired in main.cpp to `NetClient_RequestForm` when joined, else `FormLocally`) (#1429). Locked gate / Lever / Hatch-Airlock - RMB-or-E; when joined, `MachineAct_Remote()` routes `gMachineRequest` with kMachineActUnlockVault / kMachineActPullLever / kMachineActToggleHatch, the host applies and sends the part edits (#1641, #1275, #1684). RuinCache - hold E (`kCacheHoldSeconds`), release or look-away restarts, joined sends kMachineActOpenCache (#2072). Piston - RMB-or-E registers or releases a contraption drive (registering is refused unless `gNetRole` is Offline). Anvil - RMB places/takes the item; with the hammer, a forge session takes RMB strokes (`ForgePlay_Update`), else hold RMB runs `BuildTool_StrikeAnvil` (#1613, #1271). HandCrank / HandPump - hold RMB (`Factory::Crank` / `Waterworks_HandPump`). Campfire - E (`MachineAct_SetFire`). Bed - RMB spawn (`gBedUseRequest`, joined). Machines - RMB opens `GameUI_OpenContainer`, Insert sends everything it takes (joined, `gMachineRequest` action 2; a chest skips tools and hotbar items; on a lab Insert is the milestone hand-in first; joined, it is only that), E cycles team alts (`MachineAct_SetAlt`). Cable and `IsRotationPart && !IsMachine` (except HandCrank) are looked at only.

**Host authority.** Most machine gestures cross the wire through `gMachineRequest` (MsgMachineAction, src/space/machineact.h). A new action code must fit `kNetMachineActionMax` (src/engine/netproto.h): machineact.h's static_assert says "widen kNetMachineActionMax (netproto.h) for the new machine action".

**Scenarios drive gestures with synthetic input**: tests/scenarios/build_multiblock_tank_parts.cpp points the camera at the part (`MachineInteract` aims with `player.aimRay`, the eye and view, and only on foot), `Hotbar_Bind`s the wrench, then presses `Act::Secondary` once through a synthetic PlayerInput into `Machine_Update` (ui-ux.scenario-synthetic-input).

**HUD panels follow the same aim.** `Machine_DrawHUD` (buildtool.cpp) reads the file-static `machineAim` (and `farmAim`) directly, so a machine panel draws only while the aim is on its part. A scenario that cannot point the camera pins it with `BuildTool_TestAim(body, plot, part, type)` / `BuildTool_TestAimClear()` (buildtool.h, #1796; scenario `tests/scenarios/ui_aim_machine_hud.cpp`).

Interactions with things that are not plot parts (rift ends, #3859) must be handled in `MachineInteract` before its
`if (machineAim.part < 0 || !in.enabled) return;`; the rift block just above that line is the precedent.
