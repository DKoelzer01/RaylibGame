---
id: progression.gotcha-beltend-none
title: "A belt run that docks nowhere stays BeltEnd::None: the front item never leaves and the run packs and sleeps"
kind: gotcha
area: progression
topics: [belts, beltsim, conduit, factory]
sources: [src/engine/factory.cpp:BuildBelts, src/engine/beltsim.cpp:Belt_Step, src/engine/beltsim.h:BeltEnd, "#1735"]
paths: [src/engine/factory.cpp, src/engine/beltsim.cpp, src/engine/beltsim.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 37dbf6d2 kb-factcheck-progression1-3893
status: draft
---
**Symptom.** A belt run carrying items never delivers: the front item sits at the end, the items behind stay a gap apart, and the run stops moving.

**Cause.** `BuildBelts` (src/engine/factory.cpp, #1735) rebuilds a plot's belt lines from its layout and resets every line to `BeltEnd::None`, then checks the ends in a fixed order: the run's last point on a machine's item port -> `BeltEnd::Sink` (`line.sink`; the machine also gets the line in `ps.beltsInto`); else the last point on another belt run's centreline (`Belt_PosOf`) -> `BeltEnd::Belt` (`outLine`, `outPos`); else the end stays `None` - the run docks nowhere. `Belt_Step` (src/engine/beltsim.cpp) lets the front item leave only through Sink (the sink takes it) or Belt (a valid `outLine` with room in `Belt_TryInsert`). With `None` the front is never popped, `MoveItems` cannot move it (its gap is 0), the line sleeps and `L.packed` counts the packed run behind the stuck front.

**No wake rescues it.** `Belt_TryInsert`/`Belt_Wake` clear `asleep` and `Belt_Step`'s re-wake loop only wakes `BeltEnd::Belt` lines whose outLine changed: a `None` run re-packs and sleeps again. The front item waits until the layout changes (`BuildBelts` re-checks every end on each LayoutMsg) or the run is edited. A Factory unit test pins the miss case: a run one slot short of a machine's port docks nowhere ("one slot short of the macerator: no end").

**What to do.** For a belt that carries items but delivers nothing, check where its last point lands: a machine item port or another belt's centreline. `BeltEnd` (src/engine/beltsim.h) is None, Sink, Belt. A run that ends vertically (the top of a lift column) does not dock on a machine port (progression.contract-belt-geometry: side faces only, and the end segment must run along the face's normal axis), so it ends `None` unless its end point happens to lie on another belt's centreline; to deliver into a machine the column must continue horizontally to the port.
