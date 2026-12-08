# Water

State: Shipped (features.md, 2026-12-08). Area: water.

Flag: - (always on). Tracking: #630 (water system review and overhaul), #968 (CPU and GPU diverge on a released reach,
P1), #1504 (wide river dig never settles, P1). features.md lists a leak band until #2762 (column flow sub-unit carry).

Sources (condensed here on 2026-12-08; the originals stay where they are):

- Plan 4, Flowing water (Claude Doc): https://claude.ai/artifact/27xL5j1zkirSe8pDZgPz59
- Plan 10, Water overhaul (web page, draft for approval 2026-11-16): https://claude.ai/artifact/C3DCqMnRnuc2Nni1BeeZjA
- Plan 10 status (Claude Doc, 2026-11-17): https://claude.ai/artifact/YPZ6HmAa7nfYM9AtRVfJfr
- docs/notes/decisions.md: "Water (Plan 4, user answers)", "Generic fluids (user, 2026-11-12)", rulings of
  2026-11-27 (Fluids) and 2026-12-04 (#2986).
- Issues #968, #1504, #2762; states of #333, #360, #630, #639-#644, #2040, #2205, #3071.
- Knowledge cards (area water): water.state, water.overview, water.state-owner-answers, water.decision-water-model,
  water.decision-fluid-rulings, water.decision-bucket-only, water.deadend-drainable-lakes, water.decision-dry-channels.
- Not read from here: share notes under notes\water and the still-water note under notes\terrain.

## What it is

Water anywhere on a planet is one field (#360): generated water (sea, rivers, lakes, ponds) computed on demand from the
planet, overridden by simulated water where something has disturbed it. The simulation is a sparse 3D cell model in
the spirit of Terraria: each cell holds a fill, water falls then spreads, and a pressure pass levels connected water
through U-bends and flooded caves. Players can dig channels, dam and divert rivers, carry water in a bucket, irrigate
farmland and move water with pumps and pipes. Other liquids (crude oil, lava) use the same model as fluid kinds.

## Design

Generated water:

- The sea, rivers, lakes and ponds come from the planet (bake, river network, basins) and are never stored. Lakes are
  bake-native: a filled basin deeper than the lake depth, level at the basin's highest filled height, no bank.
- Plan 10 W1 asks for one 2D water surface map (height and kind per column, built lazily per tile, cached) read by the
  mesher, the sim, bed materials and queries, so no layer re-derives a level. Plan 10 W2a grades rivers on the final
  ground: bed only falls downstream, main stem sets the level at a confluence, rounded trapezoid channel, heads at least
  ~1.5 m wide and 0.4 m deep.
- Plan 10 W2b adds a humidity map in the bake (moisture carried from the sea by winds, rain shadows), a Water cycle
  world setting, and river discharge from rain over the drainage area (most rivers 10-20 m wide, big confluences 30-50 m).
- Plan 10 W3: falls keep the #540 rule (only where the worn ground drops), with a rock lip, a plunge pool sized by drop
  and flow, and a graded bed below (no V channel).

Simulation:

- A disturbance (terrain edit, bucket, pump, spring) opens a site: a tangent-frame grid holding bricks of 16^3 cells,
  allocated only where fluid goes. Bricks sleep when settled. Positions passed to the sim are body-local.
- Cells are 0.25 m by default (64x the cells of the original 1 m grid). Fill per cell; the step is a kernel with a GPU
  twin and a CPU twin that must compute the same cells (the CPU kernel is what a headless server runs).
- Flow: Plan 10 W4 moved from diffusion to per-face flow with momentum (staggered grid, friction from the kind's
  viscosity, outflow scaled so volume is conserved). Column-pair flow (one flow per pair of water columns, upwind
  momentum) is now the default, with the old face flow behind a switch. A pressure pass (option A) levels connected
  vessels.
- Released river reaches: a dig or dam near a river releases its reach into the sim, fed upstream at its discharge and
  drained downstream. A dam can dry the reach below it and the change travels downstream.
- Drawing: immutable snapshots; one chunk water mesher draws all water (marching on the fill, shore clip). The water
  shader takes fluid kind, current, foam and a debug view. W5 asks for smooth surfaces, motion between steps, flow maps
  and white water.

Gameplay:

- Buckets carry fluid (a bucket item with a state; no loose fluid items). Farmland within 4 m of standing water is
  irrigated. Pumps with pipes and outlets move water. Swimming works in sim and generated water.
- Fluid kinds come from resources/data/fluids.txt (water, crude oil, essence reserved, lava), with colour, opacity,
  glow, viscosity, minimum spread and bucket item. Kinds never mix in a cell. Sources (springs, oil seeps) fill to a head,
  then rest or overflow.
- Saves record fill plus 256 x kind per cell and the cell size; sites saved at another cell size are dropped on load.

## Decisions

- Infinite and finite water (user, Plan 4, 2026-11-11): sea, rivers and large lakes (over ~1 km^2) are infinite; rivers
  can be diverted; small lakes and ponds are finite once disturbed; the sea can flood a channel dug inland below sea
  level; multi-level (cave) water must work; buckets and pipes and pumps both.
- Later reading (2026-12-04, #2986): every lake is an infinite source and only ponds drain. Small finite lakes were
  tried and switched off (a 2-cell lake held ~486,000 m^3 and never settled). The knowledge card notes the user has not
  confirmed this reading; a spec that needs a drainable lake asks first.
- Plan 8 (2026-11-14): ponds up to ~60 m drain, bigger lakes infinite; all water being voxel-based matters more than
  motion polish.
- Simulation model (2026-11-11): a sparse 3D cell simulation, not a column height field. Plan 10 confirms: the fluid
  stays 3D voxels.
- Cell size (user, 2026-11-17, #714): 0.25 m by default, RAYLIBGAME_FLUID_CELL=1 for the old 1 m grid.
- Generic fluids (user, 2026-11-12): one fluid model, kinds from fluids.txt, kind in cell flag bits 5-7, kinds never
  mix, natural sources (oil seeps in warm biomes, water springs in wet hill biomes).
- Plan 10 order (user, 2026-11-16): first what makes the sim hard to validate (invisible water, walls of water), then
  the sim, then the rest. Wetter worlds get bigger rivers and a few more streams; Water cycle pushes biomes wetter.
- Fluids (2026-11-27): fluids scale by the body's g (#1942); drying keeps 1 mm per 20 s under 5 cm and pools never dry
  (#1944); pressure is option A (#1898). Column-pair flow on by default (user, 2026-11-28, #2291).
- Bucket only, and lava meeting water becomes Obsidian replacing the lava cell (user, 2026-11-29 on #1469). Basalt is
  a placeholder until an Obsidian terrain material exists.
- Grass under water turns to dirt (#1774, 2026-11-24). Rivers have no dry reaches; a dry bed is a bug (#1438), except
  below a dam that holds the flow.
- Multiplayer (2026-12-04): fluids are server-authoritative on the CPU kernel; clients draw streamed bricks (#333).

## Build status and steps

Plan 4 steps F1-F6 (connected fills, the sim, moving surface, settling and saving, buckets and irrigation, pipes and
pumps) were built by 2026-11-12 (PR #28). Plan 10:

| Step | What | Issue | State (2026-12-08) |
|---|---|---|---|
| W0 | Baseline, instruments, new tests | #638 | Closed |
| W1 | One water surface map | #639 | Open |
| W2a | Graded rivers on the final ground | #640, #648 | #648 closed, #640 open |
| W2b | River sizes, Water cycle, humidity | #637 | Valley widths in (per #1504) (guess) |
| W3 | Waterfalls | #641 | Open |
| W4 | Voxel fluid physics | #642, #647, #653 | #647, #653 closed; #642 open |
| W5 | Fluid visuals | #643 | Open |
| W6 | Live rivers near the player | #644 | Open |

Open problems (water.state, 2026-12-04, and issue states read 2026-12-08):

- #968 (P1): CPU and GPU paths diverge on a released river reach (dam pool fills in 14 s on GPU, 93 s on CPU in
  lockstep). Parity is informational, not a gate.
- #1504 (P1): a dig into a valley-wide river floods and never settles; the fluid step costs ~7x. No agreed plan
  (candidates: refill cap on dug cells, awake-brick budget per site, smaller release radius).
- #2762: column flow has no sub-unit carry, so thin sheets (under ~2-3.5 cm) freeze or run too fast and bricks never
  sleep. A hypothesis from a code review with a stated confirm step; fix is a fractional carry per column pair on CPU and
  GPU together. This is the leak band in features.md.
- #2205 (dam bench fails on staging), #3071 (a dam's pool loses ~75% of its volume on the headless CPU kernel), #2040
  (water on Luna spreads further than on Terra), #2631 (fluid/flow sleep check fails on the runner).
- Lava (#1469): bucket, spread and crust in; heat damage and generated lava bodies not. Multiplayer fluid (#333) not
  started.

## Open questions

- Whether small lakes should drain (the Plan 4 ruling) or stay infinite (the 2026-12-04 reading). Not confirmed by the
  user.
- #1504 needs a design comment before a spec.
- Plan 10 W4 fallback (coarser 1 m bricks far from the player) was to be decided with the user before building; no
  ruling found.
- Plan 10 status asked about the real flow look and the spring look (Manning n 0.03 vs 0.1); no ruling found.

## Not reached

- Share notes notes\water and the still-water note under notes\terrain.
- Plan 4 and Plan 10 pictures and captures; the fluid review (build/fluid-review.md) beyond what #2762 quotes.
