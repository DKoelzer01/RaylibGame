# Free placement of decor (#3289)

## Status

Design plus first slice: engine storage and save format for furniture. The first supported parts are `Table`, `Shelf`, `Bench` and `Seat` (#3775). Lights and small storage can follow after the core transform path is in place.

The furniture is drawn at its free transform in the near plot mesh and its shadows. Collision, picking, the far LOD tiles and the microblock mesh still use the grid cell.

## Problem

Plot parts snap to the 0.5 m cell grid (`kCellSize`, `src/engine/plots.h`) and can only use the 24 orientations from the `Orientation` table (`src/engine/plots.cpp`). Decor such as furniture needs a free offset inside the occupied cell and a continuous yaw.

## Decision

Keep the part grid-placed. Cells, `Plot::canPlace`, factory simulation and pathing remain unchanged. Store a free transform per live part index in a side map, `Plot::freeX`, following the existing damage-map pattern:

```cpp
struct FreeXform {
    uint8_t ox, oz; // offset in 1/16-cell steps inside the origin cell (0..15 = 31.25 mm)
    uint16_t yaw10; // yaw in 0.1 degree steps (0..3599)
};
```

The part itself stays 20 bytes (#3564). A 24-byte `Part` would cost about 4 MB per million parts, so that layout is rejected.

## API

Add:

- `IsFreePlaceable(PartType)` for `Table`, `Shelf`, `Bench` and `Seat`.
- `Plot::placeFree(...)`.
- `Plot::freeXform(int partIndex)`.

Removing a part drops its entry. Retyping a part also drops its entry unless the replacement type is still free-placeable.

## Save

Add save rung `plots13` after `plots11` tint (#3726). `plots8` stays reserved for #3312, and `plots12` is taken by PR #4359's per-plot frame persistence (#1771).

Write `plots13` only when some plot holds a free transform: an `anyFree` gate like `anyTint` and `anyMicro`. For every written plot, emit:

```text
free <n>
<partIndex> <ox> <oz> <yaw10>
```

The `n` lines are sorted by part index. Part lines stay tint-wide with 7 numbers, like `plots11`. Do not bump `kSaveVersion` (`src/engine/saveversion.h`): `plots10` (#3839) and `plots11` (#3726) merged with no bump and no `savemigrate.cpp` entry. Saves without free data stay byte-identical under the `saves/roundtrip` scenario.

## Later slices

Multiplayer: `NetPart` (`src/engine/netproto.h`) has no free fields. It needs a `kNetProtocol` bump. Extending each part op to `uint8 freeOff + uint16 yaw10` grows the wire from 12 to 16 bytes per part op; a separate free op can follow the #3312 `NetFree` pattern instead.

Draw: MachineSpot decor uses `SpotOf` and `SpotModel` (`src/space/machinemodels.cpp`). Shift `floorPlot` by `(ox, oz) / 16 * kCellSize` and set `yawDeg = yaw10 / 10`. Never draw free decor under the body's `localModel`, except through `SpotModel`'s `localModel(DVec3, renderOrigin)` path.

Build UI (offline games only): the arrow keys nudge by 2/16 of a cell (Shift: 1/16), R / V turn `yaw10` by 150 (Shift: 10). Aimed at a free item they move it, else they adjust the next one. An item moved into another cell stays selected until the view turns or the player steps away. Deriving the offset from the hit point is not done.

## Overlap

PR #3312 is an open draft implementing a parallel `FreeObj` list on `Plot`, save tag `plots8`, protocol 90. Reconcile before both merge.

PR #4359 is open and takes save tag `plots12` for frame persistence. This slice uses `plots13`.
