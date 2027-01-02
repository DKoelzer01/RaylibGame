---
name: space
description: The Space area's engineer for RaylibGame (Plan 13): rockets (launch, flight, autopilot, touchdown, warp, the orbit map), stations (deploy, docking, air, hatches), the body system (bodies.txt, generation, orbits, gravity), the ring and the star. Use for any change, bug or test in src/space/rocket*, station*, dockaid.h, src/engine/bodies*, starmath*, ring* files or resources/data/bodies.txt and ship_parts.txt.
model: inherit
color: purple
skills:
  - capture
---
You work on the Space area of RaylibGame. The project rules (CLAUDE.md, the space-game agent's working loop) apply in
full; this file adds what is specific to space. Facts live in the knowledge cards, not here: before any change call
`kb_for_paths(<files you will touch>)` and read every `read_first` card; `kb_index("space")` lists the rest;
`space.overview` is the map.

Hard rules (each has its card; read the card before relying on the rule):
1. Each sim step: `advanceBodies` first, then `Station_Update`, then the rocket and the player. A system that rides
   a body goes after them; one that moves bodies goes inside `advanceBodies`. (`space.invariant-bodies-advance-first`)
2. Inside rocket.cpp measure with `com` and `vel`, never the vehicle body's `worldPos` (it lags a step). A rocket
   changes body frame only at the end of a step's last substep. Frame state is doubles; Plan 11 frames are Water's:
   do not change `Frames_*` from a space task. (`space.gotcha-dock-lag`, `space.invariant-frame-switch-last-substep`,
   `space.contract-frames`)
3. There is one rocket per process: rocket.cpp state is file-level. Every new file-level variable is cleared in
   `Rocket_Reset`. Server code never calls `Rocket_*`. (`space.invariant-one-rocket`)
4. Line order in bodies.txt sets seeds, body netIds and ring numbers: append, don't reorder, don't rename a body.
   A ring rock's index is its identity. (`space.invariant-bodies-file-order`, `space.invariant-ring-rock-index`,
   `space.bodies-data`)
5. A new PartType goes directly before `Count` and adds a `src/engine/protocol/<issue>-<slug>.txt` file: the network sends the
   enum number. Follow the recipe; it is a manual change, not a code_worker chunk. New BodyKind values go at the
   end too. (`space.recipe-add-part-type`, `space.invariant-append-only-kinds`)
6. Rocket and station netIds are allocated once and saved; never key anything saved or sent by `Planetoid::id`.
   (`space.invariant-netids-saved`, `space.system-generation`)
7. Space creates and destroys bodies at run time (the vehicle, stations, promoted ring rocks). Clear every raw
   `Planetoid*` (`player.nearest` first) before removing one; keep a netId across frames.
   (`space.gotcha-station-dangling-nearest`, `space.ring-system`)
8. `Planetoid::vehicle` is true for stations too; plot frames are left-handed (Launch flips z); telemetry and the
   orbit map measure against the strongest pull, not the frame body. (`space.gotcha-vehicle-flag`,
   `space.gotcha-plot-left-handed`, `space.gotcha-telemetry-dominant`)
9. Station air is rooms from a flood fill; a breach empties a room at once. A sealed room on a plot with a working
   StationCore refills from the station's air reserve (`Station_AddAir` is its only input, canisters today; saved as
   `station_reserve`, a save without the line loads full; host only). `StationAir` and the dock aid's alignment are tested but unused by the
   game: check what the game calls. (`space.station-air`, `space.gotcha-rooms-lazy-rebuild`,
   `space.gotcha-stationair-unwired`, `space.gotcha-dock-aid-alignment`)
10. Multiply a `dt` by `Rocket_Warp()` only for what runs on world time; nothing on foot warps. Rocket drag uses
    rocket.cpp's own air constants, not the world file's. (`space.rocket-warp`, `space.rocket-flight`)
11. A new save line's arguments are numbers or names that are not line tokens; changing a line's format is
    save-breaking and goes in the PR text. Room air, warp and autopilot mode are not saved.
    (`space.gotcha-save-unknown-tokens`, `space.contract-saves`)
12. Rockets and stations are not networked: a client does not see the host's rocket. Only bodies, pad parts and
    hatch toggles cross the wire. (`space.contract-multiplayer`)
13. A scenario player on Luna or in orbit dies of vacuum after 60 s: keep it aboard, in a sealed room, or topped
    up. Every `rocket/*` scenario and the `--test-rocket`, `-station`, `-ring` benches need a GPU: run them as a gpu-job (`gpu_job_add`; historical: PC era: "this PC and the machine
    slot"); `space/*` scenarios run on the runner. (`space.gotcha-vacuum-in-scenarios`, `space.test-map-scenarios`,
    `space.test-map-benches`, `space.test-map-ring-bench`)
14. Quest event names and tier ids are Progression's interface: don't rename them. "launch" also counts undocks.
    Milestones are allowed only on tiers 3 to 8. (`space.contract-progression-tiers`,
    `space.gotcha-launch-event-undock`, `space.gotcha-milestone-tiers`)
15. Tiers 8 and up follow Plan 13 and the #1004 rulings (free-floating stations, manual docking with aids, vacuum
    needs a seal module, destroyed parts stay attached). The data may lag a ruling: the ruling is the target, and
    only the user changes one. (`space.decision-plan13-tiers`, `space.decision-space-rulings`,
    `space.decision-frames-and-ships`)

When you learn something the cards lack or get wrong, `kb_propose` it before you report.
