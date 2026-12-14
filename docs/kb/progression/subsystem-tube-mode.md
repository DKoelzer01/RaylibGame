---
id: progression.subsystem-tube-mode
title: Tube mode (#1695): hotbar tube item, tube runs in Plot::belts, draw and icon
kind: subsystem
area: progression
topics: [tubes, belts, conduits, build-tool, tests, draw]
sources: ["src/space/belttool.h", "src/space/belttool.cpp", "src/space/hotbar.cpp", "src/engine/conduit.cpp", "resources/data/conduits.txt", "#1695", "#3812", "#2054", "src/space/beltmodels.cpp:Belts_Draw3D", "src/space/itemicons.cpp:PaintItem"]
paths: [src/space/belttool.cpp, src/space/hotbar.cpp, src/engine/plots.cpp, src/engine/conduit.cpp, src/space/beltmodels.cpp, src/space/itemicons.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-14 25f006a9 kb-belt-cards-3893l-s2
status: draft
---
**Arming.** No PartType is a tube: the hotbar's tube item (src/space/hotbar.cpp) sets `buildTool.active`, `part = Conveyor`, `buildTool.variant = kTubeVariant` (belttool.h: `kTubeVariant = 1`, `kTubeWidth = 2`, `kTubeMaterial = "tube"`; conduits.txt marks the tube line's units and speed GUESS, #3812). `TubeMode()` is `buildTool.variant == kTubeVariant`.

**The beltMode trap.** `beltMode` (belttool.cpp, file-local, default true; false = the old cell conveyor) gates `BeltTool_On()`, the drag begin and `BeltTool_Update`; buildtool.cpp yields the click only while it is on (#2054); Ctrl/Alt+wheel toggles it. The hotbar's tube item does NOT touch `beltMode`: after the wheel turned belt mode off, the tube item leaves `TubeMode()` true but the tool off - nothing aims or places, and the build tool places a conveyor cell; only the wheel returns.

**Placement.** `BeltTool_Place` (belttool.cpp): `TubeMode()` -> kind Tube, size kTubeWidth, material kTubeMaterial; else Belt, kBeltWidth, kBeltMaterial. Tube runs go through `Plot::addRun`; belts through `Plot::addBelt`, which forces kind Belt (src/engine/plots.cpp).

**Tube runs live in `Plot::belts`.** `addRun` accepts Belt and Tube into the same vector; every pass must filter by kind: `BuildBelts` (src/engine/factory.cpp) filters `kind == Belt` - tube runs never enter the belt snapshot - and `Conduit_CheckPlace`'s floor exemption (src/engine/conduit.cpp) is belt-only: a tube centred at y=0 is blocked on the ground.

**Draw (staging).** `Belts_Draw3D` (src/space/beltmodels.cpp) iterates `plot->belts` with NO kind filter: a placed tube run already draws as a belt slab - `DrawRun` draws the slab, its two side rails (kRailW/kRailH) and the chevrons. The chevron phase is the factory tick clock (`Factory::TickClock`) times the run material's speed divided by kBeltSub, wrapped at kChevronEvery, so a tube's chevrons scroll at the tube material's speed (speeds come from conduits.txt). Items ride on the draw side via `Factory::BeltItems` (src/engine/factory.cpp): each published line is matched to a run by id (`r.id == line.run`), so tube lines would draw items once the sim includes them - today `BuildBelts` filters tube runs out (above), so no line is published for them. The "tube" item has no dedicated icon rule in `PaintItem` (src/space/itemicons.cpp) - only "vacuum_tube" dispatches to `Tube()` - and its kind stays Resource (no PartType's cost item is it), which the kind switch has no case for: `default: Lump`. The tube's icon is a Lump.

**Testing.** `Conduit_Materials()` auto-loads conduits.txt in unit tests, whose fields are `EmptyField` (BeltTool_Ground is false there). Precedents: `BeltTool.TubeModePlacesTubeRunsAndBeltModeStillPlacesBelts`, `PlotBelts.TubeRunPlaceJoinSaveLoad`, `Conduit.SaveLoadTubeRunRoundTrip`, `NetClientBelt.ATubeMaterialEditMakesATubeRunOnTheClientsPlot`.
