---
id: progression.subsystem-tube-mode
title: Tube mode (#1695): hotbar tube item, tube runs in Plot::belts, draw and icon
kind: subsystem
area: progression
topics: [tubes, belts, conduits, build-tool, tests, draw]
sources: ["src/space/belttool.h", "src/space/belttool.cpp", "src/space/hotbar.cpp", "src/engine/conduit.cpp", "resources/data/conduits.txt", "#1695", "#3812", "#2054", "src/space/beltmodels.cpp:Belts_Draw3D", "src/space/itemicons.cpp:PaintItem", "src/engine/factory.cpp:BuildBelts"]
paths: [src/space/belttool.cpp, src/space/hotbar.cpp, src/engine/plots.cpp, src/engine/conduit.cpp, src/space/beltmodels.cpp, src/space/itemicons.cpp, src/engine/factory.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-14 3bf9ec21 kb-tube-mode-card-fix3-3893
status: draft
---
**Arming.** No PartType is a tube: the hotbar's tube item (src/space/hotbar.cpp) sets `buildTool.active`, `part = Conveyor`, `buildTool.variant = kTubeVariant` (belttool.h: `kTubeVariant = 1`, `kTubeWidth = 2`, `kTubeMaterial = "tube"`; conduits.txt marks the tube line's units and speed GUESS, #3812). `TubeMode()` is `buildTool.variant == kTubeVariant`.

**beltMode and TubeMode.** `beltMode` (belttool.cpp, file-local, default true; false = the old cell conveyor) is toggled by Ctrl/Alt+wheel on the conveyor item. `BeltTool_On()` is `buildTool.active && (beltMode || TubeMode()) && buildTool.part == Conveyor`; buildtool.cpp yields the click only while it is on (#2054), and `BeltTool_Update` (drag, aim, place) runs only while it is on. `TubeMode()` arms the tool by itself (#1695): the hotbar's tube item does not touch `beltMode`, and with belt mode off the tube item still aims and places tube runs; with belt mode off and no tube variant, the conveyor item places one cell conveyor.

**Placement.** `BeltTool_Place` (belttool.cpp): `TubeMode()` -> kind Tube, size kTubeWidth, material kTubeMaterial; else Belt, kBeltWidth, kBeltMaterial. Tube runs go through `Plot::addRun`; belts through `Plot::addBelt`, which forces kind Belt (src/engine/plots.cpp).

**Tube runs live in `Plot::belts` and in the belt snapshot.** `addRun` accepts Belt and Tube into the same vector. `BuildBelts` (src/engine/factory.cpp) admits both kinds (`kind == ConduitKind::Belt || kind == ConduitKind::Tube`, at least two points): a tube run becomes a belt line in `ps.belts`, is simulated like a belt, and `PublishBelts` copies `ps.beltRuns` - tube runs included - into the snapshot's `s.runs`, so tubes are networked. `Conduit_CheckPlace` (src/engine/conduit.cpp) rules per kind on the ground: a belt must lie on something - a belt slot at its lowest cell's floor layer (`s.y == cell.y*8`) is blocked when the cell under it is not solid, unless a port end there holds it up; a tube is exempt at the slot where it grazes the solid cell's floor (`tube && s.y == cell.y*8+7`, #1695), so a tube placed on the ground is not blocked. ConduitKind is never switched on: equality dispatch (progression.gotcha-conduitkind-equality-dispatch). The snapshot-vs-edit wire asymmetry is progression.gotcha-belt-snapshot-wire-asymmetric (PR #4301).

**Draw (staging).** `Belts_Draw3D` (src/space/beltmodels.cpp) iterates `plot->belts` with NO kind filter: a placed tube run already draws as a belt slab - `DrawRun` draws the slab, its two side rails (kRailW/kRailH) and the chevrons. The chevron phase is the factory tick clock (`Factory::TickClock`) times the run material's speed divided by kBeltSub, wrapped at kChevronEvery, so a tube's chevrons scroll at the tube material's speed (speeds come from conduits.txt). Items ride on the draw side via `Factory::BeltItems` (src/engine/factory.cpp): each published line is matched to a run by id (`r.id == line.run`), and `BuildBelts` publishes lines for tube runs too (above), so items draw on tube lines as well. The "tube" item has no dedicated icon rule in `PaintItem` (src/space/itemicons.cpp) - only "vacuum_tube" dispatches to `Tube()` - and its kind stays Resource (no PartType's cost item is it), which the kind switch has no case for: `default: Lump`. The tube's icon is a Lump.

**Testing.** `Conduit_Materials()` auto-loads conduits.txt in unit tests, whose fields are `EmptyField` (BeltTool_Ground is false there). Precedents: `BeltTool.TubeModePlacesTubeRunsAndBeltModeStillPlacesBelts`, `PlotBelts.TubeRunPlaceJoinSaveLoad`, `Conduit.SaveLoadTubeRunRoundTrip`, `NetClientBelt.ATubeMaterialEditMakesATubeRunOnTheClientsPlot`.
