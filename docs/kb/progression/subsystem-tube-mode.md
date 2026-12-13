---
id: progression.subsystem-tube-mode
title: Tube mode (#1695): hotbar tube item, tube runs in Plot::belts
kind: subsystem
area: progression
topics: [tubes, belts, conduits, build-tool, tests]
sources: ["src/space/belttool.h", "src/space/belttool.cpp", "src/space/hotbar.cpp", "src/engine/conduit.cpp", "resources/data/conduits.txt", "#1695", "#3812", "#2054"]
paths: [src/space/belttool.cpp, src/space/hotbar.cpp, src/engine/plots.cpp, src/engine/conduit.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 59939ba6 delegate-p2-3893
status: draft
---
**Arming.** No PartType is a tube: the hotbar's tube item (src/space/hotbar.cpp) sets `buildTool.active`, `part = Conveyor`, `buildTool.variant = kTubeVariant` (belttool.h: `kTubeVariant = 1`, `kTubeWidth = 2`, `kTubeMaterial = "tube"`; conduits.txt marks the tube line's units and speed GUESS, #3812). `TubeMode()` is `buildTool.variant == kTubeVariant`.

**The beltMode trap.** `beltMode` (belttool.cpp, file-local, default true; false = the old cell conveyor) gates `BeltTool_On()`, the drag begin and `BeltTool_Update`; buildtool.cpp yields the click only while it is on (#2054); Ctrl/Alt+wheel toggles it. The hotbar's tube item does NOT touch `beltMode`: after the wheel turned belt mode off, the tube item leaves `TubeMode()` true but the tool off - nothing aims or places, and the build tool places a conveyor cell; only the wheel returns.

**Placement.** `BeltTool_Place` (belttool.cpp): `TubeMode()` -> kind Tube, size kTubeWidth, material kTubeMaterial; else Belt, kBeltWidth, kBeltMaterial. Tube runs go through `Plot::addRun`; belts through `Plot::addBelt`, which forces kind Belt (src/engine/plots.cpp).

**Tube runs live in `Plot::belts`.** `addRun` accepts Belt and Tube into the same vector; every pass must filter by kind: `BuildBelts` (src/engine/factory.cpp) filters `kind == Belt` - tube runs never enter the belt snapshot - and `Conduit_CheckPlace`'s floor exemption (src/engine/conduit.cpp) is belt-only: a tube centred at y=0 is blocked on the ground.

**Testing.** `Conduit_Materials()` auto-loads conduits.txt in unit tests, whose fields are `EmptyField` (BeltTool_Ground is false there). Precedents: `BeltTool.TubeModePlacesTubeRunsAndBeltModeStillPlacesBelts`, `PlotBelts.TubeRunPlaceJoinSaveLoad`, `Conduit.SaveLoadTubeRunRoundTrip`, `NetClientBelt.ATubeMaterialEditMakesATubeRunOnTheClientsPlot`.
