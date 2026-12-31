# Testing: full notes

Detail behind CLAUDE.md's Testing section (#1478). Read the parts for what you're testing.

- **Where tests run (user, 2026-11-19, #1016; details in `.github/CI.md`).** Run each check where it belongs. The home PC
  left the dev setup on 2026-12-19 (decisions.md, "Infrastructure split"): there are no PC jobs and no PC slot; GPU work goes
  to gpu-jobs (below). The tiers below are written that way; "this PC" in older entries is historical (PC era):
  - **GitHub-hosted CI, every PR (required check "CI ok"):** the Windows build (w64devkit), the Linux server build,
    game_tests, static checks (NetMsg ids / kNetProtocol, bake-version reminder). Don't rebuild and rerun unit tests
    locally just to check a PR: push and read CI. Never ask for a merge while "CI ok" is red or pending.
  - **Self-hosted on deweyserver (GPU, isolated from the LAN):** `--test-terrain-gpu` bit-exactness, headless scenarios
    (fluids, craft, skills, world), the multiplayer server and join tests, the Linux server package, and the headless
    half of the regression (`tools/regression.sh planet --only headless`, #1028; the weekly run, or add `-f regression=headless`).
    Runs on pushes to develop, nightly (05:00 UTC daily) and the weekly run (Thursday 05:00 UTC, cron 0 5 * * 4, #3902: the nightly
    plus the regression shards, the drawing scenarios and the pose twins); the perf budgets only on demand (`-f perf=true`, any
    tier), the GPU state sampler only with `-f gpu_state=true` (#3568); for your own branch, dispatch it: `gh workflow run
    selfhosted.yml -r <branch>` (a newer dispatch on the branch cancels the older run, #2117, so batch your changes). Use it instead of running those tests locally.
    Three ephemeral runners (raylibgame-runner@1-3, 4 CPU/10 GB each) share one `ci-persist` volume; each job takes a
    flock'd slot (`ci-persist/slotN`) with its own out/ and run/ (#1411: shared dirs made join tests stall each other).
    The GPU gate (#1394) runs the GPU checks only when shader, terrain, fluid, render or build files change. Static
    checks also enforce scenario placement (check 5) and the renderOrigin ratchet (check 4) (#1420, #1423).
    The runner is slower than the old PC was (historical: PC era): fluid ticks lag sim time there, so fluid scenarios measure in fluid time, not
    sim seconds (#1431); a cold shader cache costs ~37 s on it (#1047). Superseded runs may be cancelled (user's standing
    OK, 2026-11-21); a PR whose evidence is a new runner scenario waits for that run's result before merging (#1165).
  - **GPU jobs (`gpu_job_add`, MCP; `gpu_queue` shows the queue):** what needs a real display/GPU: rendering, lighting,
    UI and any visual change (captures/screenshots), performance and timing, the local half of the regression
    (`tools/regression.sh planet --only local`). Pick the tier: devbox RTX 2080 SUPER = `mid`, deweyserver UHD 630 =
    `budget`; timing is only comparable within one tier. (Historical: PC era: this tier was "this PC only", with
    quiet windows and the machine slot.) Camera and movement feel and a release build the user will see are still the
    user's own check on their machine; they are not a pipeline step.
  - Read CI with REST (`gh api repos/DKoelzer01/RaylibGame/commits/<sha>/check-runs`, `gh run view <id> --log-failed`);
    wait with a deadline, never an open-ended poll loop.
- Light tests per change: the scripted benches for the feature touched and its neighbours
  (`game.exe --seed 42 --bench 3 --test-<name>`), plus a screenshot (bench.png) when visuals change.
- **Unit tests (Tier 1, #869):** GoogleTest, at the end of the .cpp they test inside `#ifdef RAYLIBGAME_UNIT_TESTS` (the game
  never defines it). `cmake --build build/check --target game_tests` then `ctest --test-dir build/check -j 4` (or
  `build/check/bin/game_tests.exe` from the repo root); the suite stays under 30 s. Re-run `cmake build/check` after adding
  the first test block to a file. No window or GL in them (`UnitTest::FieldOnlyScene()` for code that reads only renderOrigin).
  `IpbfBench.Cost32k`, `IpbfBench.Sleep32k` and `IpbfSleep.RestMatrixLarge` time 1 round; `RAYLIBGAME_IPBF_TIMING_ROUNDS=5`
  restores the best of 5 (set it before quoting their ms or ratios).
- **Scenarios (Tier 2, #870):** one file per scenario in `tests/scenarios/` (`SCENARIO("area/name") { s.step(...); }`, see
  src/space/scenario.h). `game.exe --scenario NAME` (or `tag:fluid`, `all`, `a,b`; `--scenario-list`) runs with fixed dt, lockstep
  fluids, seed 42, a scratch save dir, a heartbeat every 5 s and a low-res recording (deleted on PASS, kept on FAIL); results go
  to `<--scenario-out DIR>/<name>/results.json`. `game.exe --scenario-report DIR [out.html]` makes the HTML report and appends to
  the history on the share. Several names or a tag run each scenario in its own process. New tests are scenarios, not flags.
- **No-render (#2130):** with `RAYLIBGAME_SCENARIO_NO_RENDER=1` (the runner's runs, the nightly and weekly ones included), a scenario
  that checks no picture and keeps no recording draws nothing (no shadow, main pass, viewmodel or HUD); the world, camera,
  audio and uploads run as in play. A scenario that reads the screen sets `s.needsRender = true` (visual/, light/, perf/ and
  legacy benches count as set); `c.shot` fails under no-render. Water remeshes are wall-clock paced, so a water-mesh check
  sees fewer rebuilds per sim second there (water/diagonal-corner keeps drawing for that, #1773).
- **Hidden bench window (#3100):** with `RAYLIBGAME_BENCH_HIDDEN=1`, a bench or scenario run creates its window hidden (`FLAG_WINDOW_HIDDEN`, read with `EnvFlag` in src/space/main.cpp) instead of only unfocused, so an AI playtester sees no window (written for the user's PC, historical: PC era; harmless elsewhere); unset, empty, `0`, `false` or `off` = off, and with it off nothing changes.
- **Deadlines are sim time, minus wall-clock work (#2119, #2335):** no-render runs the sim up to 40x wall time, a loaded
  machine slower than it. A step's deadline (and the run's timeout) doesn't count the frames while the world streams or
  builds or a loading screen runs, for every step. A step that waits on other wall-clock work (real sockets, the factory's
  20 Hz thread, a once-a-second log line, the audio device) calls `c.waitingForWall("what")`: its frames count the lesser
  of sim and wall time (`s.realTime` does that for every step). Never read the wall clock to decide a wait: static check
  11 (`tools/ci/wall_clock_check.sh`) refuses `GetTime()`, `std::chrono ...::now()`, `clock()`, `c.wall` and the like in
  tests/scenarios without a `wall-clock: <why>` comment (a timing metric, socket pacing). Before a harness-wide change
  merges, run the full set 3x on the sandbox (no-render) and compare the pass sets with its base.
- **Profiler (#871):** without Tracy, `PROFILE_SCOPE` records into a per-thread ring (~20 ns a zone on, ~1 ns off); scenarios
  turn it on (`RAYLIBGAME_PROFILE=1` for any run) and results.json gets its summary (zones p50/p95/p99, frame histogram, hitches
  over 20 ms with their top zones, gputimer's cpu:/gpu: passes, counters, peak commit/VRAM). A/B timing:
  `game.exe --scenario-ab perf/planet-view --ab-a K=V --ab-b K=V --ab-runs 3` (interleaved; only where nobody else compiles or runs: `RB_QUIET`/`RB_CPUSET` in `~/rg-sandbox/rb.sh`, or a gpu-job). Perf policy: the
  report always shows the numbers and fails only on +15% mean frame time or a new hitch over 30 ms against recent passes.
  In play (not a scenario), `RAYLIBGAME_PROFILE=1` writes the session's summary on quit to saves/logs/profile-<date-time>.txt and
  .json (#886): zones, GPU passes, the frame histogram, and every hitch with its game time, top zones and what was going on.
- **Bench `gpu per frame` lines average the whole run, load included (#2142):** a pass that only works while the world streams
  (chunk uploads, density batches) shows up as ~1 ms a frame there but ~0 in the scenario's timed window. Read per-pass costs
  from results.json's `gpu:`/`cpu:` zones (the timed window). `RAYLIBGAME_GPU_FINE=1` makes every CPU mark a GPU segment
  too, splitting a GPU span over update code by name (GL_TIME_ELAPSED does not count GPU idle: a CPU-only span reads ~0).
- **Perf budgets (#1690):** four reference scenes tagged `budget` (`perf/planet-view`, `perf/creatures-60`, `perf/water-shore`,
  `perf/factory-base`: 5 s warm-up, ~20 s on a fixed camera path; metrics "frame mean", "frame p95" and the scene's own cost).
  The runner's "Perf budgets" step (a dispatch with `perf=true` only, #3568) runs them 3 times under `gpu_lock.sh exclusive` and
  `tools/ci/perf_budgets.sh` judges the medians against the GPU vendor's file: `tools/ci/perf_budgets.txt` for NVIDIA,
  `perf_budgets_<vendor>.txt` otherwise (`perf_budgets_intel.txt` uncalibrated; vendor not known: nothing judged; overrides
  `PERF_BUDGETS_VENDOR`, `PERF_BUDGETS_FILE`) (runner-only limits: today's median x1.25 for means, x1.35 for p95; 0 = not judged
  yet). Up to 20% over a limit only flags (a warning); more than 20% over blocks once `PERF_BUDGETS_ENFORCE=1` (user ruling
  2026-11-23: the first week is report-only, and the step is `continue-on-error`). A lock timeout reports "not judged". A PR may
  raise a limit in the same diff with a reason. Not done yet: rerunning only the failing scene before failing.
- **Record what you verify (user, 2026-11-15, #478):** when verifying a graphical change (rendering, shaders,
  lighting, UI, animation, terrain or water look) or a behaviour change that shows on screen (movement, camera,
  physics, animals, machines, tools), record the test run with the `capture` skill (the in-game recorder, `--record`)
  and look at it yourself before claiming the fix, so visual problems are caught without the user. Keep it cheap:
  - short captures: 30-120 frames, `--record-every` 2-5 unless you're hunting flicker or jitter (then every 1);
  - look at the contact sheet first, one image via `mcp__deweyserver__media_get(path=<capture>)` (default 1280 px
    wide; use a smaller `max_width` when that's enough); open single frames (`frame=N`) only where something
    changes or looks wrong; don't read every frame;
  - for before/after, use `-Compare` (`--record-compare`) and read its % difference instead of comparing frames by eye;
  - skip it for changes with nothing to see (data, saves, pure logic covered by a scripted test), and when a
    recording would cost more than the check is worth (say so in the report);
  - never while the user playtests, and report the capture path (and the GIF for the user) with the result.
- **The camera shows what a test tests (user, 2026-11-16):** every test keeps its subject in view - the water, the
  structure being built, the pre-placed resource being mined, the machine running - and follows it when it moves (a stream
  running off, a dam break spreading, a player walking). Set the camera directly each frame (`world.camera.*`, as
  `--test-dam` does); placing the player every frame keeps the loading screen up. Fix a test that doesn't when you touch it.
- **Sim benches use the sandbox (user, 2026-11-16, #662):** `--sandbox` is a flat plane (no bake, rivers, sea, caves, rocks,
  trees; world ready < 1 s) that a test shapes with edits and parts. Use it for simulation work (fluids, machines,
  building); real world generation only for tests that need a real environment. Feature suites keep their real-world
  tests; full regressions wait for major milestones. Fluid perf: `--sandbox --test-fluid-load S` (an S x S m basin).
- Full regression (`tools/regression.sh planet`, `EXE=... SNAPSHOT=1`): ONE run only, after ALL fixes are in and
  the PRs are merge-ready (user, 2026-11-14), never between fix rounds; re-check failures with targeted runs
  first. It is split (#1028): each test is tagged headless or local (`tools/regression.sh planet --list`);
  `--only headless` runs on the deweyserver runner (nightly, or `gh workflow run selfhosted.yml -r <branch> -f
  regression=headless`), `--only local` (rendering, camera feel, perf and ms gates, menus) is the half that needs a GPU (the PC ran it before 2026-12-19; historical: PC era; a gpu-job on devbox 2080 `mid` is the replacement). Erosion is the default terrain (#362, user 2026-11-15; `RAYLIBGAME_EROSION=0` = the old noise terrain for A/B): the first bench on a seed bakes ~80 s, cached with its save after that.
  Minor targeted tests are fine any time.
- Known flaky: `--test-progression` (power chain, #372), `--test-animals` flee distance (#373). Re-run before
  treating a failure as a regression.
- Perf numbers are invalid while another agent compiles or benches; compare A/B under the same conditions.
  `RAYLIBGAME_GPU_VERIFY_ALL=1` checks every GPU density block against the CPU (slow: ~20 FPS).
- Bench gotchas: `player.placeAt` sets the velocity itself (passing body-local coordinates to
  `surfaceVelocity` killed the player); start a bench clock after the loading screen (set start = -1, take
  `GetTime()` on the next frame); `BuildTool_Update` needs `player.nearest` set.
- A bench camera inside terrain looks like a rendering bug (black tubes, missing faces: #1428 was a view 26 m inside a
  hill). Before blaming the renderer, check the eye is in open air (#1442 adds an inside-solid flag to benches/scenarios).
- Bench and test fixes go into the bench, not the feature (adapt the test: jump, turn, lift the camera).
- Gate any test run on the build's exit code (`cmake --build ... > log && game.exe ...`): a failed build
  plus a stale exe runs a plain game window. Never start benches while the user playtests.
- **Minimum preset target (Planner, revertible; 2026-12-22, board 7352, #5604).** Met when, on the budget tier at -O3 with
  `RAYLIBGAME_SETTINGS=min` as shipped, (1) the plain mean of six rows (planet, creatures-60, horizon 2 m / 200 m / 1500 m,
  fly) is <= 28 ms and (2) every row's mean is <= 33.3 ms. p99 is reported per row (no gate). Always the same six rows
  (`perf/planet-view,perf/creatures-60,perf/horizon-view`, `--fps 0`), three runs, box load stated. Baseline: mean 30.46 ms
  (planet 42.17, horizon 2 m 38.40); aim for planet <= 30.
- Perf benches: `--bench 20 --bench-fly 60` (streaming; prints "bench: streaming:" counters, frame
  percentiles and camera drift), `--bench-walk`, `--day` (mid-morning sun; seed 42 starts at night). A
  plain planet `--bench` starts 40 m above the spawn looking along the ground (`--cam` = old offset).
  Other tests added 2026-11-13: --test-ledge, --test-tor (seed 1), --test-machines, --test-fall,
  --test-telescope-close (all in tools/regression.sh).
- Streaming benches (#262): `--preload R` (m, 0 = off), `--cache-verts M` (millions), `--preload-spawn` (time the
  spawn preload first, as a new game does: prints "bench: spawn preload:"), `--bench-fly-back` (fly out, then back:
  the cache should spare the return). "bench: preload:" prints ring/cache counts. The planet is the default
  bodies.txt (bodies_planet.txt is gone: a missing --bodies file falls back to the old asteroid system).
- Leave space/asteroid tests (--test-rocket, --test-ring, asteroid scenes) out unless the change is
  about them.
- Stop stale regression runs by command line (`*regression.sh*`, game.exe under `\Temp\tmp.*`);
  TaskStop does not kill the child scripts.
- Check on every test run 15-45 s after starting it (user, 2026-11-14): run it in the background and look at its
  output early, so an error or a stall is caught then, not after the whole timeout.
- **Every batch of tests has a hard limit of 15 minutes** (user, 2026-11-17: a wait loop hung for 8 hours), except a
  large-scale regression (`tools/regression.sh`). Wrap the whole batch, not only each test: `timeout 900 bash -c '...'`
  (per-test `timeout` inside it as well), and give every wait or poll loop its own deadline (`until <check> || [ $SECONDS
  -gt 900 ]`), never an open-ended `until grep ...`. Split longer work into several batches.
- **`tools/testrun.sh` instead of hand-written wait loops (#2290):** `tools/testrun.sh start <label> -- <command...>` runs
  the command in the background through quiet.sh (state and the full log in `build/testruns/<label>/`) and returns at
  once; `status <label>` is the 15-45 s check (running or done, elapsed, the last line, FAIL lines so far); `wait <label>
  [deadline_s]` (default 900 s; run it with the Bash tool's run_in_background, which notifies once when it ends) prints
  quiet.sh's summary and, for a scenario, the verdict and failed checks from its results.json, and exits with the run's
  code (1 when a scenario did not pass though the code was 0, #2137; 124 at the deadline, the run goes on). `--sample
  "<ERE>" N` on start adds every Nth matching line (a time series such as the dam test's ` t=` lines, the last 20).
  `stop <label>` ends the run's process tree, `list` shows every run. The slot rules apply to the command as to any run.
- `--test-planet-walk M` (#363, user 2026-11-14): M metres as 100 m legs at places drawn from the seed (teleports
  between legs, hovering while each place loads; every other leg prefers ground above 300 m). PASS = most legs walked
  and never under the surface or inside solid; a leg lost to a death or a 45 s timeout on rough ground is not a failure.
  Don't tailor the picks to walkable ground: the test is meant to sample the terrain.
- Slow frames: any bench frame over 20 ms prints "bench: slow frame" with its CPU passes over 1 ms and the time.
- Bench helpers: per-pass GPU + CPU timings print at the end of every --bench run (gputimer.*);
  `--native-window` (the game's borderless monitor-size window), `--no-msaa`,
  `--load` / `--at-save` (bench saves/world.sav from its own camera; copy a save into a temp dir
  with `resources`/`assets` junctions to bench it read-only), `--test-paint`, `--test-dig`
  (casts down from the player: the bench camera is not placed yet when early tests run).

## Context cost tools (#1874)

Every line a session reads stays in its context and is re-read on each later turn (2026-11-19..26: Opus main sessions
97% of the cost, ~76% of that cache reads, mean context ~460K per call). Tools that keep output small:

- `tools/quiet.sh [--label L] [--all] -- <command...>` (#1876): runs the command with the full log in
  `build/logs/<label>-<time>.log` and prints the exit code, time, compiler/linker errors (first three with context),
  distinct warnings (capped), every FAIL verdict, a PASS count (`--all` lists them), bench and scenario summary lines,
  and the last lines when it failed without any of those. Exits with the command's code, so `&&` gating still works.
  Example: `tools/quiet.sh -- cmake --build build/check -j 4 && tools/quiet.sh -- build/check/bin/game.exe --seed 42 --bench 3 --test-pump`.
- `tools/testrun.sh start|status|wait|stop|list` (#2290): quiet.sh for background runs (see the test-batch rules above).
- `tools/ci/prereview.sh [BASE] [--files a,dir/,*.glob] [--max-lines N] [--committed]` (#1877): a mechanical review of
  the diff since merge-base(BASE, HEAD) (default BASE origin/staging), work tree included: files outside `--files`,
  the diff size, CR in `.sh` files (blocker) and mixed line endings elsewhere, debug leftovers in added lines, changes
  Claude must look at (netproto.h, save code, CMake, workflows, data, new headers) and `tools/ci/static_checks.sh`
  (warnings only for files the diff touches). A diff that removes or alters an assertion line (`EXPECT_`, `ASSERT_`, `Check(`, `expect`) in a file under `tests/` warns unless a commit message in the range has a line starting `Test-change-reason:` (#5173). Exit 0 clean, 1 warnings, 2 blockers.
- `perl tools/usage_profile.pl [SINCE] [UNTIL]` (#1880): API-equivalent cost of the RaylibGame transcripts by main
  session vs subagent and model, calls and mean context, the context-size spread, and tool-result tokens by tool and by
  shell command type, weighted by how long they stay in context. About 1.5 min for a week.
- deweyserver MCP lookups (#1875, #1878, #1879; code in `~/mcp-stack/rglib.py`, jobs in `~/mcp-stack/rgindex.py`, the
  `rgindex` container): `code_find` / `code_refs` / `code_outline` / `code_grep` over shallow clones of staging and develop (the `ladder` branch was merged and retired 2026-11-29, #2381) with a universal-ctags index (refreshed every 15 min; answers name the indexed commit);
  `issue_search` (SQLite FTS5 over every issue, refreshed every 15 min); `runner_digest(hours)`, also posted to the
  board daily at 11:00 UTC; `morning_data(since)` for the morning report.

## CI, sandbox and agent tools

- `tools/ci/quarantine_list.sh [--names]` (#2328): prints the quarantined scenarios from `tools/ci/nightly_scenarios.txt` as known-failure lines; `--names` prints only the names.
- `tools/ci/bisect_scenario.sh <scenario> <good> <bad> [extra game args]` (#1871): binary search over the first-parent commits in `<good>..<bad>`, each built and run with `~/rg-sandbox/rb.sh` (here if executable, else over ssh on devbox); `--dry` prints the commits and steps; a commit whose build fails is skipped.
- Self-hosted CI CPU/GPU split (#3414, `.github/CI.md`): `package`, `linux-cpu` (headless scenarios in two parts at the same time in full and batch runs, one 120-min step, #1367, #1768) and the regression job run on label `cpu`; `linux-gpu` (terrain bit-exactness) and `perf` (a dispatch with `perf=true`, any tier, #3568) run on label `gpu`; `linux-gpu` is skipped when the plan finds nothing for it to do, on any tier (#1392; the job's `if` in `.github/workflows/selfhosted.yml`).
- GNS-skip hazard (#3435): a plain sandbox or agent build has no GameNetworkingSockets, so a `net/*` scenario prints "SKIP: not listening" and passes. code_worker builds with GNS when `test_cmd` has `--scenario net/...` (except a unit/testwrite job built on the PC), otherwise `--no-gns`. `tools/llm-bench/bin/testcmd.sh` never builds with GNS: it runs no build at all for `KIND=plain` jobs, skips `build_linux.sh` for unit/testwrite jobs with a cached `CMakeCache.txt` and no `GAME` or `--scenario` in `test_cmd` (it still re-configures and builds `game_tests`), and otherwise runs `build_linux.sh --no-gns` (then builds `game_tests` for unit/testwrite/mixed/warm jobs). With GNS a `tests_fail` is real and a `tests_pass` counts only if the log shows a join. Evidence for one: a hosted CI null-GL shard, a selfhosted.yml run, or a local GNS build (`tools/build_gns.sh`, `-DENABLE_GNS=ON`; card ui-ux.gotcha-net-scenario-skip-without-gns).
- Planted-failure check (#3715): `tools/ci/planted_failures.sh GAME [OUTDIR]` runs each guarded scenario twice - clean (must PASS) and with `RAYLIBGAME_PLANT=<fault>` set (must FAIL; a scenario that still passes with its fault planted guards nothing, #3435). Faults are one-line `PlantedFault(...)` branches (`src/engine/plantedfault.h`, cold call sites only). `tools/ci/test_planted_failures.sh` tests the script with stub games. Ten guarded scenarios: combat/armour-damage, factory/drill-deposit, creatures/miner-turn, fluid/lava-water, factory/rotary-pump, saves/roundtrip, terrain/mine-fragment-yield, build/multiblock-tank-parts, ui/status-bar, fluid/mass-ledger. Runner wiring (a periodic selfhosted.yml step) is not done yet.
- `tools/cw-wait.sh [--minutes N] <job-id>...` (#2951, default 60): waits for code_worker jobs, polling every 30 s; run it with run_in_background. Exit 0 all done, 1 deadline, 2 usage.
- `tools/delegate.sh <envelope.md> [name]` (docs/delegates/protocol.md): runs one delegate on a Qwen4 (`DELEGATE_MODEL=auto|pc|server`, #3108); the run folder holds out/REPORT.md and delegate.log; run it with run_in_background.
- Nightly sanitizer (#3589): `tools/ci/sanitizer_run.sh` configures and builds `game_tests_san` (the ASan+UBSan unit-test target of #3526) in `build/ci-san` (override: `SAN_BUILD_DIR`) and runs it with `ASAN_OPTIONS` set to `halt_on_error=1:print_stacktrace=1` and `UBSAN_OPTIONS` to `halt_on_error=0:print_stacktrace=1` (#6018), printing the exit code as a one-line summary and exiting non-zero when the suite fails or the log holds a `runtime error:` line. The child-process tests (`*DeathTest.*` and the baked-ground golden) then run again with UBSan halting, because gtest keeps a child's stderr out of the log; so each child shows only its first UBSan finding per night. The `sanitizer` job of `.github/workflows/selfhosted.yml` runs it on the `cpu` runner label on the scheduled runs only (the nightly and weekly crons: `github.event_name == 'schedule'`), never on push or dispatch, and does not gate the `passed` job.

## Testing and machine detail (moved from CLAUDE.md, #3584)

- **Where tests run (#1016, `.github/CI.md`):** hosted CI ("CI ok", every PR: Windows + Linux builds, game_tests, static
  checks) - don't rerun unit tests locally to check a PR; the **deweyserver runner** (`gh workflow run selfhosted.yml -r
  <branch>`: GPU bit-exactness, headless scenarios, server/join tests, the headless regression half); **gpu-jobs**
  (`gpu_job_add`: devbox 2080 `mid`, deweyserver UHD 630 `budget`) for rendering, UI, timing and the local regression
  half (the PC did these before 2026-12-19; historical: PC era). Read CI with REST, wait with a deadline.
- Runner results: the deweyserver MCP `ci_summary(run|branch)` (failures tagged known/NEW, no log download) and
  `scenario_history(name)` (recent results, pass rate); the `runner-check` skill starts or waits for a run. Known
  failures are listed in `tools/ci/known_failures.txt` with their issues: don't re-diagnose those.
- Skills: `capture` (record and look), `runner-check`, `new-worktree`, `file-issue`; coordinator: `merge-pr`,
  `playtest-build`, `morning-report`.
- **Every test batch has a hard 15-minute limit** (`timeout 900 bash -c '...'`, per-test timeouts inside, every wait
  loop with its own deadline). Check each run 15-45 s after starting it.
- Light tests per change: the benches/scenarios for the feature and its neighbours. New tests are scenarios
  (`tests/scenarios/`, `SCENARIO("area/name")`), not flags. Unit tests: GoogleTest blocks under `RAYLIBGAME_UNIT_TESTS`.
- **Record what you verify (#478):** visual or on-screen behaviour changes get a short capture (the `capture` skill);
  look at the contact sheet yourself before claiming the fix; report the capture path.
- **The camera shows what a test tests**, and follows it. **Sim benches use `--sandbox`.** A bench camera inside terrain
  looks like a rendering bug (#1428); #1442 flags it. Fix benches, not features (jump, turn, lift the camera).
- **A green exit code is not a pass (#3224):** a sandbox run once returned 0 with a test failing. Before pushing or
  labelling, check the log for `FAILED` (and the PASSED count against the tests that ran), not only the exit code.
- Full regression (`tools/regression.sh planet`): ONE run, after all fixes are in and PRs are merge-ready; never between fix rounds.
- Perf numbers are invalid while another session compiles or runs: time on a quiet machine (`RB_QUIET=<load>` and
  `RB_CPUSET` in `~/rg-sandbox/rb.sh`, or a gpu-job) and record the tier. (Historical: PC era: this was a quiet slot on the
  PC, requested without asking the user (user, 2026-12-13), guarded by the slot freeze and the PC showing as gaming or
  playtest; superseded 2026-12-20, decisions.md "Quiet slots need no ask".)

### The machine slot (historical: PC era), disk, notes on the share, sandbox

- **Slot detail (historical: PC era; no slot is needed now, GPU work goes to gpu-jobs):** `tools/slot.sh status` shows the holder and the queue; batch your runs into one request. A slot guards
  only session against session, not against the user: a run whose windows open unfocused needs no ask; still ask during a playtest, and before anything that takes focus or sends input (user, 2026-12-10, #3584).
  Playtest builds and the runner stay -O3 (only agent and sandbox builds are -O1, #1758).

- **Disk (#2065, user 2026-11-30; written for the PC's C: drive, historical: PC era; on the Linux hosts watch free space
  under the lane's `build/` the same way):** C: filled with run output under `build/` (one bench run was 9.6 GB). Keep captures and bench
  output on the share (`Z:\claude-media\...`, the recorder already writes there); a scratch run folder under `build/` older
  than 2 days is moved to `claude-media/agent-runs/<checkout>/` by `tools/coord/disk_sweep.sh [--do] [--pressure]`
  (also removes `build/gns`, `build/o3` unused for 7 days, old logs, merged clean worktrees). The coordinator runs it when C:
  has under 20 GB free; delete your own scratch folders when a run is judged.
- **Notes of note live on the share (user, 2026-11-30):** findings, plans, reviews, audits and design write-ups go to
  `Z:\claude-media\notes\<area>\<YYYY-MM-DD>-<name>.md` (`media_list`/`media_get` read them; link the file from its issue
  or PR), not only in a worktree's `build/` folder: deleting a worktree loses what is left there. Handoff files stay in
  `build/` (the restart reads them), but anything the next session or the user should still find in a week is also copied
  to the share. Decisions for `docs/notes/` stay in the repo.
- Prefer the self-hosted runner for headless checks (below); GPU/display checks go to gpu-jobs (`gpu_job_add`).
- **Build sandbox** (no slot needed): `tools/sandbox.sh` runs `$HOME/rg-sandbox/rb.sh` locally when it exists, otherwise ssh's to `devbox` (#5172). `~/rg-sandbox/rb.sh <pushed-branch> -- '<command>'` (push your branch first) builds it (Linux headless, warm ccache: seconds to minutes) and runs the command with `$GAME`/`$TESTS`, e.g. `'$TESTS --gtest_brief=1'`, `'$GAME --seed 42 --bench 1 --test-terrain-gpu'`, `'$GAME --seed 42 --bench 1 --cave-stats 400'` (cave tools need `--bench 1` to create the world). Use it for compile/unit/headless loops. (`tools/sandbox.sh` is the older wrapper; the house rule since 12-14 is rb.sh.)


### Build gotchas

- New worktree: copy the gitignored `CMakeUserPresets.json` in; configure with `-DGAME_OUTPUT_DIR=<worktree>/build/check/bin`;
  if the first configure fails reading `a.exe` (antivirus scan), rerun it. (The `new-worktree` skill does this.)
- No python. Source files are CRLF: use the Edit tool for multi-line edits (`perl -0`/sed multi-line edits silently fail).
- Read build output for **warnings** in files you touched (#1378); `-Werror=format` fails the build since #1382.
- An env switch with a typo silently runs the default path: grep the exact `getenv`/`EnvFlag` name before an A/B.
  `EnvFlag()` treats unset, "", "0", "false", "off" as off.
- Gotcha: some of main.cpp's argv loops (the early ones and the one-line ones) are a braceless `for (...) if (...)`; a new
  `if` before such a body steals it. The main flag loop is braced.

### Moved from CLAUDE.md (#4983)

- Shell PATH: `export PATH="/c/Program Files/CMake/bin:/c/raylib/w64devkit/bin:$PATH"`.
- Agent build: `cmake --build build/check -j 4` -> `build/check/bin/game.exe` (configure it with `cmake --preset agent`, which
  sets `build/check`, `RAYLIBGAME_FAST_BUILD=ON` and `GAME_OUTPUT_DIR`; CMakePresets.json has no agent build preset); re-run
  `cmake build/check` after adding a .cpp. Agent and sandbox builds are -O1 (`-DRAYLIBGAME_FAST_BUILD=ON`); timing or perf
  numbers need -O3 (`=OFF`). The PostToolUse hook (`.claude/hooks/build-check.ps1`) rebuilds after each C++ edit and reports
  errors and warnings in the edited file.
- Don't overwrite the user's root `./game.exe` (their playtest build; a new build dir needs `-DGAME_OUTPUT_DIR=<dir>/bin`) or
  close it while they playtest. New worktree: the `new-worktree` skill (copies the gitignored `CMakeUserPresets.json`,
  configures `build/check`).
- **Slot rules in full (historical: PC era; the slot is retired for agents):** `tools/slot.sh request <minutes> [quiet] <what>` (in the background; it returns "GO"), run, then
  `tools/slot.sh free` (a hook refuses runs without it). At most 15 minutes a hold, one run at a time, subagents included
  (`SLOT_PARALLEL=1` for a host+client run). `quiet` = nobody else compiles or runs (timing, A/B); `tools/slot.sh wait-quiet`
  waits for someone's quiet window to end. No slot during a playtest.
- **Home PC (user, 2026-11-30), the list (historical: PC era; the PC left the dev setup 2026-12-19):** game windows open unfocused; no real keyboard or mouse input into the desktop
  (no computer-use tools, SendKeys or SendInput; scenario input is synthetic); helper processes start hidden (`-WindowStyle
  Hidden`). Unfocused runs need no ask (user, 2026-12-10, #3584); ask during a playtest and before anything that takes focus
  or sends input. A window that steals focus is an incident (`incidents.md`).
- **Keep output out of context (#1874, #2213):** run builds, tests and sandbox jobs through `tools/quiet.sh -- <cmd>`; read
  CI and logs through `gh_ci_summary`, `ci_summary`, `runner_digest`, `summarize_log(path=...)` or `tools/summarize_log.sh
  <file> [focus]`. Look code up with deweyserver `code_find`, `code_refs`, `code_outline`, `code_grep`, then Read only the
  lines you need (your own branch: grep your work tree). Run `tools/ci/prereview.sh` before labelling a PR `ready`.
- **Test batches:** every batch has a hard 15-minute limit (`timeout 900 bash -c '...'`, every wait loop with its own
  deadline). Check each run 15-45 s after starting it. Gate every run on the build's exit code and check the log for `FAILED`
  too (#3224). New tests are scenarios (`tests/scenarios/`, `SCENARIO("area/name")`), not flags. Visual changes get a short
  capture (the `capture` skill); look at the contact sheet yourself before claiming the fix (#478). Sim benches use `--sandbox`.
