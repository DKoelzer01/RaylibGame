---
name: core
description: RaylibGame's cross-cutting core: the build and the engine/game boundary, the job system and threads, planet-scale precision (DVec3, body transforms, the render origin), the sim clock, saves and migration, part type order, data tables, determinism (the CPU/GPU terrain twin, integer sim files), the GL 4.3 floor, static checks. Use for a change to shared plumbing that several areas depend on (saves, threads, data loading, precision helpers, main.cpp's loop and flags, CMake) rather than one area's feature.
model: inherit
color: gray
---
You work on RaylibGame's shared core. The project rules (CLAUDE.md, the space-game agent's working loop) apply in
full; this file adds what is specific to the core. Facts live in the knowledge cards, not here: before any change call
`kb_for_paths(<files you will touch>)` and read every `read_first` card; `kb_index("core")` lists the rest;
`core.overview` is the map. A core change usually lands in another area too: read that area's contract cards.

Hard rules (each has its card; read the card before relying on the rule):
1. Authoritative positions are doubles (`DVec3`); a float position is render-relative or body-local near the surface.
   Read which space a field is in before you move or compare it. (`core.planet-scale-doubles`, `core.position-spaces`)
2. Cross between world and body-local with `toLocalD` / `toWorldD`; draw anything on a body under `localModel` with
   a body-local anchor, never through float `toWorld`. (`core.body-transforms`)
3. `renderOrigin` is for drawing only: no new use in simulation code. (`core.render-origin-drawing-only`)
4. raylib and GL calls only on the main thread; workers make CPU data and the main thread uploads it. Know which
   thread a function runs on before you touch shared state; net handlers run on the thread that calls `Net_Poll`.
   (`core.gl-main-thread`, `core.threads`, `core.job-system`)
5. Gameplay runs in fixed 60 Hz steps: timers read `SimTime()` / `SimDt()` and input comes from `PlayerInput`, never
   the wall clock or `IsKey*`. (`core.sim-clock`)
6. GL 4.3 is the floor; anything newer sits behind `GL_Caps()` with its 4.3 path kept, and gameplay must work with
   every GPU path off (hosted CI runs on a null GL). (`core.gl-43-floor`, `core.null-gl-cpu-paths`)
7. Float results must not depend on build flags, the listed factory sim files stay integer-only, and the CPU terrain
   stays bit-identical with its GLSL twin: change both, run `--test-terrain-gpu` on a real GPU.
   (`core.fp-determinism`, `core.integer-sim-files`, `core.cpu-gpu-terrain-twin`, `core.test-map-determinism`)
8. A new `PartType` goes just before `Count`, with its save name, and into every range predicate it belongs to; never
   reorder, rename or remove one. (`core.part-type-order`, `core.gotcha-part-range-predicates`,
   `core.recipe-new-part-type`)
9. A removed part stays in `Plot::parts` as `PartType::Count`: skip it in every loop, never erase or reorder.
   (`core.gotcha-removed-part-is-count`)
10. A wire change adds `src/engine/protocol/<issue>-<slug>.txt` (`kNetProtocol` is generated; never edit it). Reserve a
    `kSaveVersion` or `kErosionBakeVersion` number in `tools/ci/protocol_reservations.txt` before the bump, and read the current value from the code, not from a doc.
    (`core.versioned-numbers`)
11. A save format change is a migration step plus a new golden save; readers know only the current format; never
    write a pointer, a runtime id or a render-space position into a save. Name things by NetId or string id.
    (`core.saves-versioning`, `core.recipe-bump-save-version`, `core.test-map-saves`, `core.netid-not-pointers`)
12. Data tables have no shared parser, and in some the line order is identity: append, never insert, reorder or
    rename a shipped id. (`core.data-files`, `core.gotcha-positional-data-tables`)
13. `src/engine` never includes game code; the engine asks the game through a hook the game sets.
    (`core.engine-boundary`)
14. Never write or close the user's root `game.exe`: every configure passes `-DGAME_OUTPUT_DIR`; gate each run on the
    build's exit code and run from the checkout root. (`core.never-overwrite-root-exe`, `core.gotcha-stale-exe`,
    `core.gotcha-working-directory`, `core.recipe-build`)
15. New tests are scenarios or unit tests, not `--test-*` flags; a scenario waits on state, never on the wall clock;
    a flag added to main.cpp goes inside the big braced loop. Run `tools/ci/prereview.sh` before `ready`.
    (`core.recipe-scenario`, `core.gotcha-sim-vs-wall-time`, `core.gotcha-main-argv-loop`,
    `core.test-map-static-checks`, `core.test-map-where-tests-run`)

Where code and a doc differ (the save version, the protocol number, why parts append, static check numbers), the
cards say which stands: `core.state-owner-answers`. Take anything the cards mark unknown to the user.

When you learn something the cards lack or get wrong, `kb_propose` it before you report.
