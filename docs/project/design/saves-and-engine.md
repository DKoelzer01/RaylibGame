# Saves and engine designs

State: Saves v14 Building (features.md, 2026-12-08); the other three are not rows in features.md (perf budgets
shipped as report-only; shape mode and the static model pipeline open). Area: core (saves), tools-and-ci (perf
budgets), ui-ux (shape mode), art and lighting (static models). Flag: - (perf budgets: `PERF_BUDGETS_ENFORCE`,
default 0). Tracking: #1693 (versioned saves), #1881 (save-version reservations, roundtrip, name palette),
#1690 (perf budgets in CI), #1722 (shape-mode digging), #1719 (static .glb pipeline).

Sources (condensed here on 2026-12-08; the originals stay where they are):
- #1693 (versioned saves) issue body and design comment of 2026-11-23 with the user's answers
- #1881 (save-version reservations, roundtrip, name palette) issue body and comments
- #1690 (perf budgets in CI) issue body and design comment of 2026-11-23 with the user's answer
- #1722 (shape-mode digging) issue body and comment (cell-mask terrain edit)
- #1719 (static model pipeline) issue body
- docs/notes/decisions.md, rulings of 2026-11-23 (shape mode, perf budgets, versioned saves, static models) and
  "Perf review rulings (user, 2026-11-29, #2412)"
- knowledge cards core.saves-versioning and tools-and-ci.switch-perf-budgets-enforce; staging code (770d59b8):
  src/engine/saveversion.h, savemigrate.cpp, tools/ci/perf_budgets.txt, tools/ci/protocol_reservations.txt

## Versioned saves (#1693, #1881)

### What it is
One save version for the whole save and a chain of migration steps, so old saves keep loading as components,
conduits (#1620) and multiblocks (#1429) change the format, instead of keeping old reader branches alive.

### Design
- One version: the world file's first line `RAYLIBGAME_SAVE <kSaveVersion>`. Every record (player files, plots,
  machines, structures, fluid, rings) is read knowing that number; section tags stay as checks only.
- Migration steps `N -> N+1` over the save's text lines, run in a chain at load (region files have their own binary
  steps). Readers know only the current format. A save-breaking PR adds one step and bumps the number.
- Back up before migrating (`<save>.backups/pre-v<from>-<date-time>/`); the migrated save is written at the next normal
  save, never in place on load.
- An unknown newer version is refused ("made by a newer build"); saves older than `kOldestSaveVersion` are refused too.
  Both refuse before anything is touched.
- Data a step makes meaningless is dropped with a log line and one toast after the load.
- A multiplayer client never migrates and never autosaves; the host's save is the only one.
- Golden saves in git (`tests/saves/v13/`, a few hundred KB) loaded through the chain in a test that checks key facts
  (player position, a placed machine, a chest's items, a terrain edit, a dungeon's state). Also: edited delta bricks
  must still touch the surface after a generator or bake version bump (#1881 comment, 2026-11-27).
- A CI warning (not a failure) when a PR changes a `Save`/`Load` function without touching the version or a step.
- Save versions are reserved as `save` lines in `tools/ci/protocol_reservations.txt`, enforced by the static check
  like `kNetProtocol` (#1881).
- `saves/roundtrip` scenario: save, load, save must be byte-equal; then step both worlds and compare checksums.
- Name palette (#1881): since version 14 the world file has a `part_palette` line of part names after the camera line;
  part lines index that palette, not the enum. Migration 13 -> 14 inserts the frozen v13 order. With it the rule "new
  part types append at the end" is relaxed for saves.

On staging: `kSaveVersion = 14`, `kOldestSaveVersion = 13`, one step `{13, part_palette, Step13to14}`; reservations
`save 13` (#1693) and `save 14` (#1881); scenarios saves/roundtrip, saves/migrate, saves/golden-write,
saves/golden-load, saves/frame-jump, saves/server-player. The player record has its own chain
(`RAYLIBGAME_PLAYER 1`, no steps yet).

### Decisions
- 2026-11-23 (user, #1693 Q1-Q4, all as recommended): keep loading from version 13 on only (2-12 dropped); migrate
  silently with the backup; drop meaningless data with a log line and a toast; a client never migrates.
- 2026-11-26 (user): yes to a name palette in the world save (#1881).
- 2026-11-29 (user): do #1853 (grave waypoint names) and #1844 (quest book visited bodies) together with #1881.

### Build status
Slice 1 merged 2026-11-23; version 14 with the palette is on staging. #1693 is open with the label "fixed in open PR";
#1881 is open; #1853 and #1844 are open. Whether the CI warning for unversioned `Save`/`Load` changes exists: unknown.
docs/notes/architecture.md still says version 13 (stale, per core.saves-versioning).

## Performance budgets in CI (#1690)

### What it is
Fixed reference scenes with frame-time limits checked on the self-hosted runner, so a slowdown shows as a number
against a budget, beside the existing relative check (mean 15% over the last 20 runs, or a new hitch over 30 ms).

### Design
- Four `tag:budget` scenes, each with a fixed camera path and seed: `perf/planet-view`, `perf/creatures-60`,
  `perf/water-shore`, `perf/factory-base` (about 300 machines with belts and conduits).
- Metrics: frame mean and p95 in ms, plus each scene's own cost (creature update, fluid step or water pass, factory
  tick, GPU pass times).
- Budgets as data in `tools/ci/perf_budgets.txt`: lines of `scene metric limit_ms`, runner only (RTX 2080 SUPER under
  `gpu_lock.sh exclusive`). Limits: the median x1.25 for means and x1.35 for p95; water-shore p95 uses x1.6 (guess).
  A limit of 0 is not judged. A PR may raise a limit in the same diff with a reason.
- Noise: run under the exclusive GPU lock; drop 5 s of warm-up; 3 runs, the median judged; a scene fails only if a
  rerun is still over; a lock timeout reports "not judged"; GPU clocks and temperature go in the report.
- Verdict (`tools/ci/perf_budgets.sh`): at or under ok; up to 20% over "flag"; more "over". With
  `PERF_BUDGETS_ENFORCE=1` "over" fails; with the default 0 it prints "would block".
- Output: one table in the step summary (scene, metric, value, limit, margin) and a history line for
  `scenario_history`.

### Decisions
- 2026-11-23 (user): after a report-only week, a miss up to about 10-20% only flags; more blocks the merge.
- 2026-11-29 (user, #2412): replaced in effect: the user's PC is the perf authority; runner budgets stay report-only
  and the runner gates exact work counters, not ms. Turning enforcement on is the user's decision. The PC's own check is
  `tools/perf_check.sh` against `tools/ci/perf_baseline_pc.txt`.

### Build status
Merged to develop 2026-11-29 (9dc165e9); #1690 closed. The workflow sets `PERF_BUDGETS_ENFORCE=0` (report-only).

## Shape-mode digging (#1722)

### What it is
A digging mode that cuts grid-aligned square columns (1x1, 2x2, larger with better tools) so shafts go straight down
and clearings come out flat, beside freehand mining.

### Design
- Alignment: to a nearby plot's grid, else to a fixed body-local grid every body has (deterministic, the same for all
  players). Digging never creates a plot.
- Controls: Alt+Scroll cycles Free -> 1x1 -> 2x2 (-> larger sizes unlocked by tools) -> Free; the HUD shows the mode and
  the ghost shows the square. First-person free look moves to the middle mouse button; lock-on (MMB today, #1216)
  becomes unbound by default and stays rebindable.
- Behaviour: a square column (tile = the plot cell size), flat floor at the aimed grid height, vertical walls; yields as
  freehand mining by material; rounded to whole terrain cells so no floating specks (#693).
- Cost: 1x1 and 2x2 cost the same as a sphere stroke; larger sizes touch more chunks, bounded by the stroke rate limit;
  add a perf budget scene if larger sizes land.
- Implementation path (comment 2026-11-24): a cell-mask terrain edit (`TerrainEdit` with `mask`, `maskOrigin`, grid
  axes, `cellSize` 0.5 m, `maskDims`, `maskBits`); a 1x1 or 2x2 column is a mask of 1 or 4 cells. The fold cuts set
  cells and uses the distance to the nearest set cell in a 1 m shell. The stroke carries its mask over the network (a
  protocol number to reserve). Saves unchanged (edits are deltas). A box edit can do one square column meanwhile.
- Tests: dig a 1x1 shaft 10 m down and clear a 2x2 area flat on a slope; check vertical walls, flat floor, yield, no
  specks.

### Decisions
- 2026-11-23 (user, decisions.md): alignment, Alt+Scroll, free look on MMB and lock-on unbound, as above.

### Build status
#1722 open. code_grep on staging finds no shape-mode code and no `maskBits` edit: not started, as far as can be told.

## Static model pipeline (#1719)
Covered in design/art.md (another writer). In short: .glb assets (CC0 placeholders) in `assets/models/<pack>/`, drawn by
an instanced, lit, culled static-model renderer and placed by name in structures and dungeons. Plan accepted by the user
on 2026-11-23; Lighting and Graphics keeps the renderer side (2026-11-29, #2450). #1719 is open.

## Open questions
- #1690: when to turn `PERF_BUDGETS_ENFORCE` on is the user's call (card tools-and-ci.switch-perf-budgets-enforce).
- #1722: the protocol number for masked strokes is to be reserved when the mask edit lands; tool sizes above 2x2 and
  which tools unlock them are not specified.

## Not reached
- The research report r-16f214f8 (saves digest) on the share: not read; its three top ideas are as quoted in #1693.
