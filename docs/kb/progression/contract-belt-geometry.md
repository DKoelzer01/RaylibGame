---
id: progression.contract-belt-geometry
title: Belt geometry is constrained in one place, Conduit_ValidRun, and both write paths gate on it
kind: contract
area: progression
topics: [belts, conduits, plots]
sources: [src/engine/conduit.cpp:Conduit_ValidRun, src/engine/plots.cpp:Plot::addRun, src/engine/conduit.cpp:Conduit_CheckPlace, src/engine/conduit.cpp:Conduit_BeltEndAtPort, "#1695"]
paths: [src/engine/conduit.cpp, src/engine/plots.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 75a02bd6 p2-3893-batch2
status: draft
---
**Contract.** Belt geometry is constrained in one place: `Conduit_ValidRun` (src/engine/conduit.cpp:156-178). A `ConduitKind::Belt` run must have `size == kBeltWidth`, every point on a cell floor (y a multiple of 8) and on even x and z; segments may turn between axes, with no zero-length or diagonal segment and no reversal onto the previous one, so a run may climb a vertical lift column (#3997, TEST(Conduit, BeltLift)). `Conduit_CheckPlace` also needs a solid cell under the run's lowest cell: a floating lift is refused. `Conduit_CheckPlace` (conduit.cpp:298) re-checks a run at placement, and TEST(Conduit, BeltValidAndSlots) (conduit.cpp:899) pins the rules.

**Belt ends dock on machine ports** (`Conduit_BeltEndAtPort`, src/engine/conduit.cpp): a side face only (`port.face < 4`), face parity `(port.face % 2 == 1) == (axis == 0)` (E/W faces take runs along x, N/S along z), the end on the port cell's floor (`end.y == cell.y * 8`), within one slot of the port slot along the run's axis, in the port's cell along that axis, and 2..6 slots across the face. A vertical end never docks: side port slots sit at the face centre (`v = 4`, four above the floor a belt end must occupy) against a one-slot tolerance, so a lift column delivers only where a horizontal run continues from its top and ends on a port.

**Both write paths gate on it.** `Plot::addRun` (src/engine/plots.cpp:1867) accepts Belt and Tube, forces `kBeltWidth` for Belt, and returns 0 when `Conduit_ValidRun` fails (:1870). The plots7 save "run/belts" load path (plots.cpp:2014-2024) re-runs the check per run (:2023) and silently drops a run that fails: a hand-edited or corrupt save cannot inject an invalid belt, it just loses the run. `AddBeltBlock` (conduit.cpp:68) is the in-game builder path.

**Tubes are not belts** (#1695): tubes are the higher-tier belt replacement (`ConduitKind::Tube`, `kTubeWidth`), and the T5 storage network gets its own fiber cable -- it is never built on tubes. Nothing in this contract applies to tube runs beyond the shared `ConduitKind` plumbing.
