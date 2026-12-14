---
id: progression.contract-belt-geometry
title: Belt geometry is constrained in one place, Conduit_ValidRun, and both write paths gate on it
kind: contract
area: progression
topics: [belts, conduits, plots]
sources: [src/engine/conduit.cpp:Conduit_ValidRun, src/engine/plots.cpp:Plot::addRun, src/engine/conduit.cpp:Conduit_CheckPlace, src/engine/conduit.cpp:Conduit_BeltEndAtPort, src/space/belttool.cpp:BeltTool_Plan, "#1695"]
paths: [src/engine/conduit.cpp, src/engine/plots.cpp, src/space/belttool.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 kb-sim-lighting-cards-3893g
status: draft
---
**Contract.** Belt geometry is constrained in one place: `Conduit_ValidRun` (src/engine/conduit.cpp). A `ConduitKind::Belt` run must have `size == kBeltWidth`, every point on a cell floor (y a multiple of 8) and on even x and z; segments may turn between axes, with no zero-length or diagonal segment and no reversal onto the previous one, so a run may climb a vertical lift column (#3997, TEST(Conduit, BeltLift)). `Conduit_CheckPlace` re-checks a run at placement and also needs a solid cell under the run's lowest cell (a floating lift is refused; the rest of the column needs no ground). TEST(Conduit, BeltValidAndSlots) pins the rules.

**Wall cells pass through (#3997).** Conduit_CheckPlace asks the belt tool's solid-cell callback (BeltTool_Check, src/space/belttool.cpp) two different things with one rule: the cell holding a run slot, and the cell under the run's lowest floor layer (the support check). The rule splits by depth: below the run's lowest cell layer every part is solid (a part's top holds the belt - a belt on a player-built cube floor still needs it), at or above it only machine parts (MachineType) are solid, so a belt or tube run may cross wall and structure cells; terrain still blocks through the ground callback. Making wall cells simply non-solid regresses every belt on a part floor: the support query then reads the floor part as air. TEST(BeltTool, WallCellsPassThroughForBeltRuns).

**Belt ends dock on machine ports** (`Conduit_BeltEndAtPort`, src/engine/conduit.cpp): a side face only (`port.face < 4`), face parity `(port.face % 2 == 1) == (axis == 0)` (E/W faces take runs along x, N/S along z), the end on the port cell's floor (`end.y == cell.y * 8`), within one slot of the port slot along the run's axis, in the port's cell along that axis, and 2..6 slots across the face. A vertical end does not dock on a face-centre port: the port slot sits above the floor a belt end must occupy (the y difference must be at most one slot), so a lift column delivers into a machine only where a horizontal run continues from its top and ends on the port. Parity alone does not exclude a vertical end: it reduces to 'even face', so N and S pass, and the across constraint then bounds x (cross is axis == 0 ? 2 : 0), leaving z unchecked. A vertical end docks only on a port whose v is 0 or 1 (Conduit_PortSlot places a side-face slot at partCell.y * 8 + v; the end sits on the cell floor within one slot). Every shipped port is face-centre (ConduitPortDef defaults u and v to 4; Conduit_MachinePorts and Conduit_DefaultPorts set only face and kind; no machine in machines.txt declares a @u,v port), so today no vertical end docks - but machines.txt supports @u,v in Conduit_ParsePorts, and a machine declaring a low-v port on N or S would silently accept a vertical belt end from any z. Lift routes snap only their start end (#4161): BeltTool_Plan walks the start to the machine face it crosses and re-routes from there, while the raised end stays where the drag left it (a pure column does not snap), so a vertical end still never docks.

**Both write paths gate on it.** `Plot::addRun` (src/engine/plots.cpp) accepts Belt and Tube, forces `kBeltWidth` for Belt, and returns 0 when `Conduit_ValidRun` fails. The plots7 save "run/belts" load path (plots.cpp) re-runs the check per run and silently drops a run that fails: a hand-edited or corrupt save cannot inject an invalid belt, it just loses the run. `AddBeltBlock` (conduit.cpp) is the in-game builder path.

**Tubes are not belts** (#1695): tubes are the higher-tier belt replacement (`ConduitKind::Tube`, `kTubeWidth`), and the T5 storage network gets its own fiber cable -- it is never built on tubes. Nothing in this contract applies to tube runs beyond the shared `ConduitKind` plumbing.
