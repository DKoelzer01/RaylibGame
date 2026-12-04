---
id: terrain.test-map-where-they-run
title: Where terrain tests run and what selects them
kind: test-map
area: terrain
topics: [testing, ci, runner]
sources: [tools/ci/scenario_map.txt, tools/ci/nightly_scenarios.txt, tools/ci/nogl_exclude.txt, .github/workflows/selfhosted.yml, tools/ci/gpu_changes.sh, "#2434", "#2294"]
paths: [tools/ci/scenario_map.txt, tools/ci/nightly_scenarios.txt, tools/ci/nogl_exclude.txt, .github/workflows/selfhosted.yml]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b5be3c6c terrain-verify
status: draft
---
- **Hosted CI** (every PR): builds and unit tests on Windows and Linux (the platform goldens), static checks (bake
  version reservation), null-GL scenario shards. `tools/ci/nogl_exclude.txt` skips eight scenarios there, two of them terrain's:
  `world/spawn-by-water` and `worldgen/metrics-8` (too slow for a hosted shard).
- **deweyserver runner** (`selfhosted.yml`): `--test-terrain-gpu`; scenarios by tag, part 2 =
  `craft, skills, world, caves, combat, creatures, audio, net`; a warm-up step runs `world/stones-per-biome` first so the bake is cached (#2294), and after it a cold bake fails a
  scenario unless tagged `bakes` (`RAYLIBGAME_BAKE_MUST_HIT=1`, #2434). `worldgen/metrics-1` runs on every full-tier
  run; the 8-seed set (`tag:worldgen`) only on the weekly schedule or on request.
- **This PC**: `perf/*`, `visual/*`, captures, anything judged by eye.

`tools/ci/scenario_map.txt` (the affected tier) maps changed files to scenarios. The terrain line covers
`voxel*`, `terrain*`, `cubemarch*`, `erosion*`, `rivers`, `canyons`, `strata`, `cave(s)`, `oreveins`,
`SimplexNoise`, `worldgen*`, `worldprofile`, `planetfield*`, `bodies`, `farsphere` -> `tag:world, tag:caves,
tag:fluid, worldgen/metrics-1`. The terrain and chunk compute shaders, `voxel_lighting` / `farsphere` shaders and the
biomes, worldgen, strata and bodies data map to `tag:world, tag:caves, worldgen/metrics-1`. **Not** on that line:
`world.cpp` (-> `tag:frames, tag:world`), `cavekinds`, `biomevariants`, `underground*`, ore tables (default
`tag:world`). For those, name the scenarios yourself.

`tools/ci/nightly_scenarios.txt` holds the slow ones (full tier only): `caves/islands`, `cavern-view`,
`chamber-view`, `connector-view`, `walk-to-mantle`, `geode-view`, `crystal-view`, `world/locate`,
`world/surface-views`, `world/swamp-views`. A scenario named outright still runs.

`tools/ci/known_failures.txt` has no terrain-owned line today; the join and bake-download lines (#2720), a Water line
(`--test-flow-sea`, #1512) and the idle-world deadline line (#2119, naming `caves/sinkhole` and `world/ponds`) touch
terrain.
