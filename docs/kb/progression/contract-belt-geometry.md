---
id: progression.contract-belt-geometry
title: Belt geometry is constrained in one place, Conduit_ValidRun, and both write paths gate on it
kind: contract
area: progression
topics: [belts, conduits, plots]
sources: [src/engine/conduit.cpp:Conduit_ValidRun, src/engine/plots.cpp:Plot::addRun, src/engine/conduit.cpp:Conduit_CheckPlace, src/engine/conduit.cpp:Conduit_BeltEndAtPort, src/space/belttool.cpp:BeltTool_Plan, "#1695", "#3587"]
paths: [src/engine/conduit.cpp, src/engine/plots.cpp, src/space/belttool.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 42c3d624 kb-review-3893
status: draft
---
**Contract.** Belt geometry is constrained in one place: `Conduit_ValidRun` (src/engine/conduit.cpp). A `ConduitKind::Belt` run must have `size == kBeltWidth`, every point on a cell floor (y a multiple of 8) and on even x and z; segments may turn between axes, with no zero-length or diagonal segment and no reversal onto the previous one, so a run may climb a vertical lift column (#3997, TEST(Conduit, BeltLift)). `Conduit_CheckPlace` re-checks a run at placement and also needs a solid cell under the run's lowest cell (a floating lift is refused; the rest of the column needs no ground). TEST(Conduit, BeltValidAndSlots) pins the rules. Before any geometry rule, `Conduit_ValidRun` rejects, for every conduit kind, a point beyond `kMaxRunCoord` and a run longer than `kMaxRunLength` (both in conduit.cpp), so a corrupt save cannot make `Conduit_Slots` allocate without bound; `Conduit_LoadRuns` applies the coordinate cap while parsing (TEST(Conduit, ValidRunCaps), LoadRunCaps).

**Wall cells pass through (#3997).** Conduit_CheckPlace asks the belt tool's solid-cell callback (BeltTool_Check, src/space/belttool.cpp) two different things with one rule: the cell holding a run slot, and the cell under the run's lowest floor layer (the support check). The rule splits by depth: below the run's lowest cell layer every part is solid (a part's top holds the belt - a belt on a player-built cube floor still needs it), at or above it only machine parts (MachineType) are solid, so a belt or tube run may cross wall and structure cells; terrain still blocks through the ground callback. Making wall cells simply non-solid regresses every belt on a part floor: the support query then reads the floor part as air. TEST(BeltTool, WallCellsPassThroughForBeltRuns).

**Belt ends dock on machine ports** (`Conduit_BeltEndAtPort`, src/engine/conduit.cpp): a side face only (`port.face < 4`), the end's segment axis equal to the face's normal axis (E/W faces are odd and take runs along x, N/S even along z; written `axis == (port.face % 2 == 1 ? 0 : 2)`), the end on the port cell's floor (`end.y == cell.y * 8`), within one slot of the port slot along the run's axis, in the port's cell along that axis, and 2..6 slots across the face. A vertical end (axis 1) therefore never docks on a side face (#3997: the old face parity `(port.face % 2 == 1) == (axis == 0)` reduced to "face even" for a vertical end and its z was never checked; only the v = 4 face-centre ports blocked docking, since the end must sit on the cell floor and the y difference is at most one slot -- a `@u,v` port with v <= 1 would have taken a vertical end from any z). A lift column delivers into a machine only where a horizontal run continues from its top and ends on the port. TEST(Conduit, BeltPorts) pins the vertical-end case.

**Both write paths gate on it.** `Plot::addRun` (src/engine/plots.cpp) accepts Belt and Tube, forces `kBeltWidth` for Belt, and returns 0 when `Conduit_ValidRun` fails. The plots7 save "run/belts" load path (plots.cpp) re-runs the check per run and silently drops a run that fails: a hand-edited or corrupt save cannot inject an invalid belt, it just loses the run. Any line `Conduit_LoadRuns` refuses (malformed, out of range or over the length cap) drops only that run, which the next save will not write.

**Tubes are not belts** (#1695): tubes are the higher-tier belt replacement (`ConduitKind::Tube`, `kTubeWidth`), and the T5 storage network gets its own fiber cable -- it is never built on tubes. The Belt-only rules above (size, floor layer, even x and z) do not apply to tube runs.
