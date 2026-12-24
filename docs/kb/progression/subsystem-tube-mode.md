---
id: progression.subsystem-tube-mode
title: "Tube mode (#1695): hotbar tube item, tube runs in Plot::belts, draw and icon"
kind: subsystem
area: progression
topics: [tubes, belts, conduits, build-tool, tests, draw]
sources: ["src/space/belttool.h", "src/space/belttool.cpp", "src/space/hotbar.cpp", "src/engine/conduit.cpp", "resources/data/conduits.txt", "#1695", "#3812", "#2054", "src/space/beltmodels.cpp:Belts_Draw3D", "src/space/itemicons.cpp:PaintItem", "src/engine/factory.cpp:BuildBelts", "src/engine/factory.cpp:BuildTubes"]
paths: [src/space/belttool.cpp, src/space/hotbar.cpp, src/engine/plots.cpp, src/engine/conduit.cpp, src/space/beltmodels.cpp, src/space/itemicons.cpp, src/engine/factory.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dbbcdab6 kb-progression3-g1
status: draft
---
**Arming.** No PartType is a tube: the hotbar's tube item (src/space/hotbar.cpp) sets `buildTool.active`, `part = Conveyor`, `buildTool.variant = kTubeVariant` (belttool.h: `kTubeVariant = 1`, `kTubeWidth = 2`, `kTubeMaterial = "tube"`; conduits.txt marks the tube line's units and speed GUESS, #3812). `TubeMode()` is `buildTool.variant == kTubeVariant`.

**beltMode and TubeMode.** `beltMode` (belttool.cpp, file-local, default true; false = the old cell conveyor) is toggled by Ctrl/Alt+wheel on the conveyor item. `BeltTool_On()` is `buildTool.active && (beltMode || TubeMode()) && buildTool.part == Conveyor`; buildtool.cpp yields the click only while it is on (#2054), and `BeltTool_Update` aims, drags and places only while it is on (its Ctrl/Alt+wheel toggle runs before that check). `TubeMode()` arms the tool by itself (#1695): the hotbar's tube item does not touch `beltMode`, and with belt mode off the tube item still aims and places tube runs; with belt mode off and no tube variant, the conveyor item places one cell conveyor.

**Placement.** `BeltTool_Place` (belttool.cpp): `TubeMode()` -> kind Tube, size kTubeWidth; else Belt, kBeltWidth; a run with an empty material gets kTubeMaterial or kBeltMaterial. Tube runs go through `Plot::addRun`; belts through `Plot::addBelt`, which forces kind Belt (src/engine/plots.cpp). A tube costs 1 tube item a cell of length, rounded up per run, like a belt (`Conduit_Cost`; `BeltTool_Cost` is used for the charge and the refund, on host and client).

**Tube runs live in `Plot::belts` but not in the belt sim.** `addRun` accepts Belt and Tube into the same vector. `BuildBelts` (src/engine/factory.cpp) admits Belt runs only; `BuildTubes`/`StepTubes` run tube runs on `tubesim` (nearest destination chosen at the source, round-robin ties, filters from the run save line's trailing `filter` field; a tube's end on an item port feeds it, else it feeds every tube passing through that point). Tube items save as `t` lines. `PublishBelts` copies only belt lines into the snapshot, so joined clients do not see tube items until the tube protocol step. `Conduit_CheckPlace` (src/engine/conduit.cpp) rules per kind on the ground: a belt must lie on something - a belt slot at its lowest cell's floor layer (`s.y == cell.y*8`) is blocked when the cell under it is not solid, unless a port end there holds it up; a tube is exempt at the slot where it grazes the solid cell's floor (`tube && s.y == cell.y*8+7`, #1695), so a tube placed on the ground is not blocked. ConduitKind is never switched on: equality dispatch (progression.gotcha-conduitkind-equality-dispatch). The snapshot-vs-edit wire asymmetry is progression.gotcha-belt-snapshot-wire-asymmetric (PR #4301).

**Draw (staging).** `Belts_Draw3D` (src/space/beltmodels.cpp) iterates `plot->belts` and branches on kind: a Tube run is drawn by `DrawTubeRun` (a box round each segment, no side rails or chevrons); other runs by `DrawRun` (slab, side rails, chevrons). Items ride on the draw side via `Factory::BeltItems` (src/engine/factory.cpp): each published line is matched to a run by id (`r.id == line.run`), and the drawing view (not the MP snapshot) carries the tube lines after the belt lines, so items draw on tube lines as well. The "tube" item has its own icon: `PaintItem` (src/space/itemicons.cpp) sends it to `ItemTube` ("vacuum_tube" goes to `Tube()`).

**Testing.** `Conduit_Materials()` auto-loads conduits.txt in unit tests; the BeltTool placement tests use an `EmptyField` planetoid (BeltTool_Ground is false there). Precedents: `BeltTool.TubeModePlacesTubeRunsAndBeltModeStillPlacesBelts`, `PlotBelts.TubeRunPlaceJoinSaveLoad`, `Conduit.SaveLoadTubeRunRoundTrip`, `NetClientBelt.ATubeMaterialEditMakesATubeRunOnTheClientsPlot`.
