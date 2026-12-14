# A sparse tree of flow vectors, and the road to a velocity solver (#747, #674)

**NOT ADOPTED (user, 2026-12-13).** The user ruled out a layered pools/columns/cells model: "We had this previously and it did not work well. We could revisit it if needed, but I imagine it will have many of the same issues as before." (decisions.md, "Water: CPU fluid speed direction after the system review"). This note is a layered tree of levels, so it is not a plan. Its coarse levels, the 4x4x4 cube tile level (section 1), the shallow-water height layer (stage B) and the 3D velocity solver (stage C) are all NOT ADOPTED. The review's advice against the cube tiles and the 3D solver is a recommendation, not a ruling. Speed work stays on the voxel sim (`water-steady-field.md` section 0 is the ruled direction). Kept as a record of the rejected option only.

Design note, 2026-12-13. A proposal: nothing here is built. It follows `water-steady-field.md` (the brick state ladder)
and the CPU census (`RAYLIBGAME_FLUID_CENSUS`, #747), which gates every stage below.

## 1. Level layout and node contents

Today's stack: a Site holds a hash of 16^3-cell Bricks (4096 cells); inside the CPU kernels the dry-cell skip steps 64-cell
groups (16x4x1) only near water (RAYLIBGAME_FLUID_GROUPS, #747, already on staging; `DryCellSkipIsBitIdentical` pins it).
The tree grows the same hash up and down:

| Level | Extent | Covers | Contents |
| --- | --- | --- | --- |
| coarse C2 | 4x4x4 bricks | a river reach, a lake | class, mean flow vector, in/out totals per face, volume (integer fill units) |
| coarse C1 | 2x2x2 bricks | a pond, a channel | the same, plus a surface-cell list |
| brick (today) | 16x16x16 cells | one slot | full cells, faces, carry, steady, flat-sleep state |
| tile (new, optional) | 4x4x4 cells | the active core of a brick | only if the census active-cells histogram says so |

A node's class is one of: dry, solid, steady, active. Dry and solid nodes store nothing but the class; a coarse node
exists only above a subtree with water. Flow is stored as vectors at every level, so a coarse node answers a reader with
the same units (m^3/s) as a brick does.

## 2. Refine, coarsen, and the cost per level

- **Refine metric**: a node refines when its mean |v| over the last tick exceeds a threshold and it holds water. One
  threshold for every node keeps the tree balanced.
- **Coarsen with hysteresis**: a node coarsens when mean |v| stays under 80 % of the refine threshold for a set number of
  sim steps (a step count, never wall time, for lockstep).
- **Never coarsen** nodes holding springs, sinks, `Take`/`Pour` targets or an edit made this window.
- **Cost per level**: one hash lookup per face per active node; the total across levels is linear in the active node
  count, and a coarse node replaces up to 8 (C1) or 64 (C2) bricks' substeps with one summary update.

## 3. Coarse-fine interfaces: mass stays exact in integer fill units

- **Refine**: the parent's fill units are split among children, the remainder carried to the last child in a fixed order.
- **Coarsen**: children's units are summed into the parent; the integer sum is exact.
- **Face flux across a level change**: computed in integer fill units, clamped to what the donor holds; no fraction is
  ever stored, so nothing drifts at a boundary.
- **Springs, sinks, `Take`/`Pour` and edits stay cell-level**: they pin their node refined (section 2).

Total fill units change only by the ledger's tracked additions and removals, never by a level boundary.

## 4. Readers: what changes, what stays dense

- `FlowAt`, wheel torque, the flow readout and the CPU flux readout (#3650) read a vector around a point: a coarse node
  answers from its mean vector scaled by the wetted face area.
- The water shader draws per-column current (colFlow, #677): it stays on refined bricks; a coarse node must keep a
  per-column flow with its surface list or a stream draws as still water. Most at risk.
- Intakes, sinks and floating objects need cell-level surface and fill: they pin refinement.
- Lockstep `Fluid::StateHash` hashes node class and summary fields; promotion is by step count only.

## 5. The staged path to a velocity solver

### Stage A - tree and steady summary, today's solver
Per-face totals and the mean vector on steady bricks (steady-field note steps 1-2), then coarse nodes over steady and flat
bricks. No new solver; the gain is bricks that leave the tick.

### Stage B - a shallow-water velocity layer for open water (extends #3650)
- Height-map for large calm bodies. This is a new build, not an enabling flag: `waterhf.cpp` on staging is the height-
  surface render store (RAYLIBGAME_WATER_HF draws it), and `RAYLIBGAME_FLUID_HF` (the sim hybrid in decisions.md, #3650)
  is only a plan. It is a natural consequence of coarse levels only in part: coarse nodes give the summary, but a column
  height-field with its own integer shallow-water step is separate work. **Gate: the census deep-calm share >= ~25 %.**
- Below that share the layer does not pay for its promote/demote machinery.

### Stage C - 3D projection only where turbulence is wanted
A pressure/velocity solve confined to refined bricks near falls, pipes and obstacles. Only if stage A and B leave visible
artefacts in play scenes.

## 6. Risks

- **Thin films and splashes**: coarse nodes must not swallow films; the film threshold pins refinement.
- **Pipes and pumps**: they act on cells; a node holding one is pinned.
- **Site joins at planet scale**: levels must align across a site seam, or stop at it.
- **Saves**: node state is derived, so rebuild on load rather than persist it.
- **Goldens**: the fluid scenarios and the StateHash trace change with every promotion rule.
- **Wire protocol**: lockstep sends inputs, not state, but a hash change needs a kNetProtocol reservation.

## 7. Cost model, and what the census follow-up must decide

`Fluid::Update` and the awake-list build scan every brick in `s->bricks` each tick: a flat O(total bricks) cost that grows
with the world, whether or not a brick is awake or even wet. A tree adds a second reason to avoid it. The census
follow-up should say whether a **maintained awake set** (insert on wake, remove on sleep, deterministic order for
lockstep) is needed: envelope `cpu-fluid-awake-list-trim-747` measures the scan itself, and the census `bricks processed`
vs total gives the ratio.

- **Dense brick cost**: per-pass busy ms from the census (busy vs wall shows parallel efficiency and serial share).
- **Coarse node cost**: one summary update plus face lookups; expected well under one brick's.
- **Tree overhead per brick**: a node record and a hash entry per level, about 1/7 extra at 2x2x2.
- **Break-even**: a coarse level pays when the dry/solid/steady/no-flow classes plus deep-calm exceed roughly half the
  processed bricks; read it from the census class shares, not from this note.
