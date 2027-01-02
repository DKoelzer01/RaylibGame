# CI (#1016)

Three places run checks, each for what it can do safely.

| Where | Workflow | Triggers | What |
| --- | --- | --- | --- |
| GitHub-hosted runners | `workflows/pr-checks.yml` | every PR into `staging` / `develop` / `main` (forks too), pushes to `staging` / `develop`, nightly 04:17 UTC (static + Windows only), manual | static checks, Windows build (w64devkit; skipped on PRs into `staging`) + `game_tests`, Linux headless build + `game_tests` + a dedicated-server smoke test |
| Self-hosted runner on deweyserver (labels `raylibgame-linux`, `gpu`, `cpu`; the PC runner is retired, 2026-12-19) | `workflows/selfhosted.yml` | pushes to `develop`, nightly 05:00 UTC (the only schedule of this workflow, #2315), manual (tiers: see "Tiers", #1871). **Never** `pull_request` / `pull_request_target` | Linux server build, `game_tests` and the server package (their own job, `cpu`), the GPU bit-exact check (`--test-terrain-gpu` on EGL; `gpu`), headless scenarios (fluid, craft, skills, world), `tools/test_server.sh` + `tools/test_join.sh` (`cpu`), the server tarball as an artifact; nightly (and on dispatch with `regression=headless`) the headless half of the regression, `tools/regression.sh planet --only headless` (`cpu`) |
| Self-hosted runner, `cpu` | `workflows/llm-golden.yml` | nightly 11:30 UTC except Thursdays (the weekly regression needs the cpu runners then), manual | the llama.cpp golden tests on the real Qwen3-0.6B Q8_0 weights (`tools/ci/llm_golden.sh`: pinned revision and SHA-256, cached on the runner; red on missing or wrong weights and on a skip, #3119) |
| gpu-jobs on devbox (RTX 2080 SUPER, mid tier) and deweyserver (Intel UHD 630, budget tier) | none (the `gpu_job_add` queue) | by hand | rendering, visual baselines and captures, perf timing. Replaces the retired home PC (2026-12-19); the local half of the regression (`tools/regression.sh planet --only local`) has no scheduled run there yet |

Why the split: the repo is public, so hosted runners are free and safe for code from anyone (read-only token, no
secrets, throwaway VMs). The self-hosted runner sits on the home server, so it only runs code that is already on a
protected branch (or that the owner starts by hand). Rendering and timing need a real GPU and a quiet
machine, which the hosted runners don't give; the gpu-jobs above do (historical, PC era: only the home PC had them).

## PR checks (hosted)

- **Static checks** (seconds, `tools/ci/static_checks.sh`): NetMsg ids unique and 1..255; a PR that adds, removes or
  renumbers a NetMsg or changes the network protocol says so in the job summary; a NetMsg change without an added
  `src/engine/protocol/<issue>-<slug>.txt` is an error (#5619; a removed protocol file is a warning), as are a badly
  named protocol file, a `kNetProtocol` literal and a protocol number line in the reservation file;
  erosion bake code changed without a `kErosionBakeVersion` bump is a warning; a new `gh project` command in `tools/` is
  an error; so are a `kSaveVersion` (`save <n>` lines, #1881) or a changed `kErosionBakeVersion` (`erosion <n>` lines,
  #2009) not reserved in `tools/ci/protocol_reservations.txt` (or marked "(unused)"). Check 22 runs the generated
  protocol's own tests. Check 7 (`tools/ci/reservation_clash.sh`, #2009) fails a number this branch reserves when `origin/staging`,
  `origin/ladder` or an open PR into them reserves it for another issue. Check 18 (#3893) checks the front matter of the `docs/kb` cards a PR adds or changes against its base: an error; existing cards are not scanned. It also decides whether the builds run: a PR touching only Markdown, `docs/`, root images or `.claude/`
  skips them. Every push builds: the run of a docs-only push may have replaced queued runs for code merges.
- **Windows build + unit tests (w64devkit)**: w64devkit 2.0.0 (GCC 14.2, the shipping toolchain, SHA-256 pinned),
  MinGW Makefiles, `-DENABLE_GNS=ON`, targets `game` and `game_tests`, then a `log.txt` crash-entry check; the job
  uploads `game_tests.exe` (artifact `game-tests-exe-windows`, 3 days) and runs no unit tests itself. Job limit 100 min.
  On pushes to `staging` and manual runs also `tools/ci/zip_smoke.sh` (#5746): the exe in the playtest zip's layout
  with Mesa's software OpenGL, a new sandbox world, save and exit. If Mesa or Steam Audio cannot be downloaded, the
  step ends green with `zip_smoke: SKIPPED (download)` and the exe was not started from the zip
  layout (no world, save or clean exit).
- **Windows unit tests 1/5 .. 5/5** (#5961, #6660): after a successful build job, five jobs on their own VMs run its
  `game_tests.exe` from the repo root (`tools/ci/windows_unit_tests.sh`: parts 1 to 4 name their suites, part 5 is
  every other test, and each job first checks that the five listed counts add up to the whole list). Job limit
  30 min, unit test step 25 min; a failed part does not cancel the others. Per-test times are in the artifacts
  `game-tests-xml-windows-1` / `-2` / `-3` / `-4` / `-5` (3 days). Part 4 also runs the known failing tests (report only).
- **Linux build (headless server, GNS)**: Ubuntu 24.04, `RAYLIBGAME_HEADLESS=ON` (the server's raylib
  backend), `-DENABLE_GNS=ON`, `game` + `game_tests`, then `tools/test_server.sh` on the null GL, and stages the game
  for the scenario shards. The job limit is 60 min: at 45 a run was cancelled (#5734); another passed at 44 min 27 s (#5729).
- **Linux unit tests 1/4 .. 4/4** (#5961): after a successful build job, four jobs on their own VMs run its
  `game_tests` from the repo root (`tools/ci/windows_unit_tests.sh`: parts 1, 2 and 3 name their suites, part 4 is
  every other test, and each job first checks that the four listed counts add up to the whole list). Job limit
  30 min, unit test step 25 min; a failed part does not cancel the others. Per-test times are in the artifacts
  `game-tests-xml-linux-1` / `-2` / `-3` / `-4` (3 days). Part 4 also runs the known failing tests (report only).
- **Null-GL scenarios 1/8 .. 8/8** (#1960): the sandbox-world scenarios that pass without a GPU
  (`tools/ci/nogl_scenarios.sh`: world `sandbox`, minus the perf/visual/light/fx/local tags and
  `tools/ci/nogl_exclude.txt`), in 8 parallel shards with the Linux job's game (the `nogl-bin` artifact, kept 3 days; a
  shard that cannot download it fails with "artifact expired: re-run all jobs"). A scenario
  that fails here every time but passes on the GPU runner (`scenario_history`) needs the GPU path: add it to the
  exclude list. (#2123) A tracked flake goes in `tools/ci/known_failures.txt` with its note ending
  "(nogl only)" (#2469: one list; the format and 7-day expiry are static check 8's, and the runner ignores those lines): a
  shard fails only on a failure that no such line matches, and its summary
  marks each one "known (#N)" or NEW.
- **Windows is off pull requests into `staging`**: such a PR run skips the Windows build and unit test jobs; PRs
  into `develop` / `main` keep them. It runs on every push to `staging` / `develop` (a running push run finishes: only a newer PR run cancels an
  older one) and nightly at 04:17 UTC on `staging` (check name `CI ok (nightly)`, not a full green). A PR that touches
  platform code gets a manual Windows run before `ready`: `gh workflow run pr-checks.yml -r <branch>`. A red push or nightly run shows
  as a failed run in Actions and on the commit; it blocks no PR.
- **CI ok**: passes when every job above, the null-GL shards included (#2123), passed or was skipped where a skip is expected (docs-only PR; Windows on a PR into `staging`; Linux and the shards on the nightly). **Make this the required check** (branch protection on
  `staging` and `develop`: "Require status checks to pass", check name `CI ok`). It is reported on every PR,
  also when the builds are skipped, so docs-only PRs are not left waiting.
  A by-hand run reports `CI ok (manual)` (#5559): a PR without a `pull_request` run can no longer get `CI ok` by hand, so resolve its conflicts first. A red one still holds the merge bot (`ready` PRs only) and `merge-ready.sh`, not GitHub's own auto-merge.

Caches (actions/cache, 10 GB per repo, least recently used goes first): ccache per branch (a PR falls back to its base
branch's: the Linux one is saved by `workflows/ccache-warm.yml` on a push to `staging` / `develop` that changes compiled
files, the Windows one by the push run of `pr-checks.yml`), the toolchain downloads, the raylib / googletest sources
(`tools/ci/fetch_deps.sh`, keyed on the tags in CMakeLists.txt) and the GameNetworkingSockets install (keyed on
`tools/build_gns.sh`). A cold run builds GNS (protobuf) once per OS; later runs only compile what changed.
`concurrency` cancels a PR's older run when it is pushed again. Push runs are not cancelled once running; a newer push
replaces only a run still waiting in the queue (GitHub keeps one pending run per group).

Timings (PR #1024, 2026-11-20): cold (nothing cached) Windows ~11.5 min (GNS 3.3 min + build 7.4 min), Linux ~5.5 min
(GNS 1.5 min + build 2.8 min); warm (all cached, nothing to recompile) Windows 35 s, Linux 51 s. A PR touching a few
files recompiles only those plus the links.

## Self-hosted (deweyserver)

Off until the repository variable is set: Settings > Secrets and variables > Actions > Variables > New repository
variable `SELF_HOSTED_ENABLED` = `true`. While it is unset, the job is skipped at once (never queued for a missing
runner). `NIGHTLY_BRANCH` (optional) picks the branch the nightly run builds, default `staging`; a schedule only
fires from the default branch's copy of the workflow (`staging` since 2026-11-29, #2329), so the cron here is the nightly.

The runners (ephemeral runners in Docker on deweyserver, all with the labels below; a job takes whichever is
free; historical, 2026-11: three, with NVIDIA GPUs) need: the packages of `tools/linux/Dockerfile.build` (build-essential, cmake, git,
curl, libssl-dev, libegl1) plus ccache, the NVIDIA container runtime with `NVIDIA_VISIBLE_DEVICES=all` and
`NVIDIA_DRIVER_CAPABILITIES=graphics,compute,utility` (the GPU step fails loudly on the null GL), and the labels
`raylibgame-linux`, `gpu` and `cpu` (historical: the retired PC runner carried `raylibgame-linux` and `cpu`; the NVIDIA runtime lines above describe the former NVIDIA runners, the `gpu` label moved to the UHD 630 iGPU runner on 2026-12-19). Builds, the erosion bake cache and ccache persist in `<runner work>/RaylibGame/ci-persist`.
**Slots (#1410):** jobs run at once on several runners, which may share that volume, so each job claims a slot,
`ci-persist/slotN` with its own `out/` (the build and binary) and `run/` (saves, the bake, test scratch), held by a
`flock` for the whole job (`tools/ci/selfhosted_env.sh`); ccache is shared. A job's log starts with its runner, the
volume's device and inode, and its slot. (Before, concurrent jobs shared one `out/` and `run/` and overwrote each
other's binary and saves mid-run: the failures of 2026-11-21 from ~15:30 UTC, #1407, #1406.)
After the tests, the CPU and GPU jobs' summaries list every `-> FAIL` line of their logs marked **known (#N)** from
`tools/ci/known_failures.txt` or **NEW** (`tools/ci/mark_failures.sh`, #1479; the runner-check skill's matching).
**These jobs are red only on NEW (#2120):** the scenario steps report (`continue-on-error`, shown amber) and that
step decides: it fails when a failed scenario (the runner's `=== NAME FAIL` line, so crashes count) has no known line
matching its result, or a scenario step broke (non-zero exit with no failed scenario listed, or ended by its own
timeout). The build, GPU check, server and join steps still fail the job themselves. A green job with amber steps
means known failures only; read them in the summary.
**The merge train** (#2297, user 2026-11-28; the bot's source is `tools/mergebot/`, tests in `test_mergebot.py`; `TRAIN=1`
turns it on): a PR into a train base (`TRAIN_BASES`, default staging) merges on hosted "CI ok" alone, `runner-evidence` is
advice only. The bot dispatches one `tier=batch` run on the base's new tip whenever none is queued or running, so a batch
is every merge since the previous one started. Green moves the baseline. Red with a NEW failure: the bot names the PRs
merged since the last green batch; with one PR, or one PR touching `src/` or `resources/`, that is the culprit and with
`TRAIN_REVERT=1` the bot opens its revert (GitHub's revertPullRequest) labelled `ready`; several code PRs are only listed
as suspects (bisecting runs: a later phase). For PRs on other bases the runner gate below still holds, and its evidence
counts from an ancestor head when only merges of the base came after it.
**Quarantine (#2328):** a scenario under 90% pass over its recent runs goes into the quarantine section of
`tools/ci/nightly_scenarios.txt` (`name  # [<owner>, until <date>] #<issue> <why>`, expiry at most 14 days ahead, static
check 10). The batch and affected tiers and the hosted null-GL shards skip it; the full tier still runs it, and
`quarantine_list.sh` (read by `known_list.sh`) makes its failure "known", so a flake no longer reddens a PR's runner
run. The owner fixes it and drops the line; an expired line is a warning. Don't add to `known_failures.txt` for a flake.
**The merge bot's runner gate** (`runner-evidence` PRs, deweyserver `mergebot`) passes a red run when every failure is
known: in the run's own `known_failures.txt` or the base branch's current one. **Known-flaky** (user, 2026-11-27): in a
PR that touches nothing under `src/` or `resources/`, a NEW *scenario* failure also passes when that scenario passed at
least 60% of its newest 20 runner results on staging (at least 5 results; `m84-integration` counts as staging). Such a
PR can't have made a scenario fail, and each staging flake otherwise cost it another ~2 h runner round. Bench, join and
server lines never qualify, nor a new scenario without 5 results; the bot's log names the flakes it let through. File
the flake (an issue and a known line) all the same.
The runner has no LAN access: the server package reaches the Pterodactyl server through the host-side script
`tools/ci/deweyserver-update-server.sh` (see `docs/ci-deweyserver.md`).

Three jobs, each after the one before (#1028), each on any free runner: `package` (build, `game_tests`, the server
tarball as an artifact) on label `cpu`, `linux-cpu` (the headless scenarios in two parts at the same time in full and batch runs in one 120-min step (#1367, #1768: fluid, frames and factory; the rest), `test_server.sh` / `test_join.sh`,
whose host and client logs go into the `selfhosted-test-results` artifact) on label `cpu`, and `regression` (below; weekly on Thursday or on
request) on label `cpu`. The `linux-gpu` job (terrain bit-exact check; GPU fluid is not run, #3987) and the `perf` job (a dispatch with `perf=true` only, #3568) run on label `gpu`.
**GPU steps only when needed (#1392):** on a push, `tools/ci/gpu_changes.sh` diffs the push against its base;
the GPU bit-exact check (`--test-terrain-gpu`) runs only when a shader, the terrain
generation (voxel, noise, erosion, rivers, strata, the GPU terrain, meshing, world-gen data), fluid, render-target or
build file changed (the affected tier gates the same way on the PR's diff from its merge base). Which scenarios and
whether the server and join tests run depends on the tier (see "Tiers"); a schedule or a manual run on staging runs
everything, as does a push whose base isn't in the checkout's last 50 commits. The step summary says which and why. The
host-side fetch script takes the newest push run whose `package` job succeeded, so a failing test elsewhere in the run
no longer holds a server build back. Each later job rebuilds incrementally first (a no-op unless another branch's run
used the build folder in between). The `linux-gpu` job is skipped when the plan says there are no GPU changes (#1392).

## Tiers (#1871)

The runner ran everything on every merge (~23 runner-hours a day). Now a `plan` job (`tools/ci/ci_plan.sh`) picks a
tier first; its summary line says which and why.

| Tier | When | What runs |
|---|---|---|
| **affected** | a dispatch on a PR's branch (`runner-evidence`; `tier=auto`) | build, unit tests, the GPU check if its paths changed (`gpu_changes.sh`, diffed from the merge base), and only the scenarios `tools/ci/scenario_map.txt` maps its changed files to (a slow one only when a line names it, #2121); the server and join tests only when mapped (`SERVER`) |
| **batch** | a dispatch on `staging`/`develop`/`main` | the headless scenarios except `tools/ci/nightly_scenarios.txt` (#2121: those over ~100 s and the twins), the server and join tests (the fluid parity step is dropped, #3987; #2353: the world generation metrics run in the full tier only) |
| **full** | the nightly, a push to `develop`, a dispatch with `tier=full` (before staging -> develop and develop -> main) | the batch plus the slow scenarios and twins (`nightly_scenarios.txt`), the pose twins, the world generation metrics (`tag:worldgen`) and the headless regression (weekly on Thursday, or `regression=headless`) |

**On demand only (#3568, owner 2026-12-19):** the perf budgets (the `perf` job) run only on a dispatch with `perf=true`,
at any tier; no schedule or push runs them. They stay report-only. The GPU state sampler (`nvidia-smi` every 5 s,
`gpu-samples.csv`, the "GPU over the job" summary, #1447) runs only on a dispatch with `gpu_state=true`, in every job;
the perf job turns it on for itself. `tools/ci/perf_budgets.sh` picks its limits by GPU vendor: `perf_budgets.txt`
for NVIDIA, `perf_budgets_<vendor>.txt` otherwise (`perf_budgets_intel.txt`: uncalibrated, no entries yet). The
vendor comes from the GL renderer each `results.json` records, then the game's `GPU:` / `HEADLESS: EGL` log lines,
then `PERF_BUDGETS_VENDOR` from the runner's environment; `PERF_BUDGETS_FILE` overrides the file. A vendor not known,
or a file with no entries, judges nothing (the measured numbers are listed); the NVIDIA limits are never assumed.

- **The map** (`tools/ci/scenario_map.txt`): `<regex on a changed path> | <targets>`; targets are scenario names,
  `tag:X`, `ALL` or `SERVER`. Every matching line adds its targets. A changed scenario file adds its own scenarios
  (not local-only ones). A `src/` or `resources/` file no line matches adds `DEFAULT` (`tag:world`); docs and tools
  alone run no scenario. A mapped name the branch doesn't have is dropped (the map serves staging and ladder). Map
  wider when unsure: a miss surfaces only in the next batch. Dry run: `HEAD_SHA=<commit> EVENT=workflow_dispatch
  REF=refs/heads/x bash tools/ci/ci_plan.sh --dry`.
- **The batched run's range:** its summary names the commits it covers since the last batch. When it is red,
  `tools/ci/bisect_scenario.sh <scenario> <last green> <red>` bisects the first-parent commits (the PR merges) in the
  build sandbox (`~/rg-sandbox/rb.sh`: here if executable, else over ssh on devbox), about log2(N) sandbox runs, nothing on the PC (`--dry` lists the commits).
- **The cron fires from `staging`** (the default branch since 2026-11-29, #2329; see "The nightly trigger" below), so
  the timed batch runs by itself (user, 2026-11-26: no outside trigger). A by-hand batch: `gh workflow run selfhosted.yml -r staging`
  (`-f tier=scheduled` skips it when staging's tip already has a passing run).
- `vars.INTEGRATION_BRANCH` names the integration branch (default `staging`).
- **The plan job runs on `ubuntu-latest` (#2144)**, so a run that plans a skip or no scenarios never waits for a GPU
  runner. **A timed batch skips a commit that already has a passing run (#2219, user 2026-11-28):** the `passed` job
  posts the commit status `self-hosted/passed` after a batch or full run passes (known failures allowed: 0 NEW in the
  GPU job's marks; the regression passed or didn't run). A failed, cancelled or unfinished run posts nothing, so the
  next batch tests that commit again. **The nightly always runs**, so a release candidate is tested on a quiet day too.
  When the statuses can't be read, the batch doesn't skip.
- **Superseded runs are cancelled (#2117, user 2026-11-28).** `concurrency` groups runs by the branch they build and
  by class: `full` (the nightly, a push to `develop`, `tier=full`), `timed` (the 4-h batch, `tier=scheduled`) and `run`
  (everything else, e.g. a PR's evidence). In `full` and `run` the newer run cancels the older one, queued or running:
  dispatching a PR branch again for a new head drops the old head's run, and the merge bot reads the new head's run.
  Two dispatches on one branch in the same class also cancel each other, so don't start a second run on a branch
  whose run you still need (e.g. an `extra_scenarios` run beside a PR's evidence run). `timed` runs never cancel:
  a duplicate queues and its plan step skips a commit that already has a passing run. The 4-h cron leaves out 04:30, beside the
  05:00 nightly. Hosted PR checks cancel a running run only per PR.

## The regression, split (#1028)

`tools/regression.sh` tags every test: **H** (headless) checks game state the Linux headless/EGL build computes the same
way (simulation, fluids, building, saves, inventory and crafting, multiplayer, terrain logic); **L** (local) needs the
Windows client on a machine with a display (historical, PC era: the home PC): rendering and judged screenshots (`--crack-check`, torch and lamp luminance), camera and
movement feel (`--test-stand`, `--test-flyfollow`, `--test-ledge`, `--test-tor`, `--test-viewmodel`), the perf benches,
verdicts that gate on milliseconds (`--test-persist`, `--test-factory`, `--test-animals`, `--test-flow` and
`--test-flow-sea`'s step-time gate, `--test-telescope-close`) and the menus. `tools/regression.sh planet --list` prints
the table; a comment on each L line says why. Tests still timed on the wall clock (phases and timeouts on `GetTime()`)
are H with a "wall clock" note: a much slower machine could change them. Four tests gave other verdicts on the runner
than on the PC because the runner is slower, and are L until they have sim-time versions: `--test-suffocate` and
`--test-smallbody` (wall-clock deadlines), `--test-structures` (a screenshot tour waiting for streaming) and
`--test-leak` (the flag-mode fluid job runs at the machine's speed; scenarios use `RAYLIBGAME_FLUID_LOCKSTEP=1`).

- `tools/regression.sh planet --only headless`: the runner's half (the `regression` job of `selfhosted.yml`, after the
  checks; 71 tests, historical timings: ~85 min on the PC, ~2.5 h on the runner, which ran at about half the PC's frame rate). The job
  runs it with the multiplayer set as 8 jobs (`--shard 1/8` .. `8/8`, spread by `tools/regression_costs.txt`; step
  cap 130 min, job cap 150 min), four at a time in the weekly run and one at a time on a dispatch; never on pushes.
  Each shard runs multiplayer first. A shard that its time limit cuts is red and its summary names the tests that did
  not run to the end.
- `tools/regression.sh planet --only local`: the local half (30 tests; historical: ~30 min instead of ~2 h on the PC, which is retired).
- No `--only`: every test, as before the split.

The job runs in the persistent run folder (`RUNDIR`, so the seed-42 erosion bake is cached), writes a table of every test
(verdict, seconds) to the job summary (`tools/ci/regression_summary.sh`) and uploads `regression.log` as the artifact
`regression-headless-log-<shard>`. **Known failures** are listed in `tools/regression_known.txt` (the test's arguments and its
issue): the summary shows new failures first, then the known ones with their issue, and names a listed test that passed
(fixed? take its line out). The job fails only on new failures. The local half can use the same summary:
`tools/regression.sh planet --only local | tee r.log; tools/ci/regression_summary.sh r.log tools/regression_known.txt`.
Start it by hand on a branch:
`gh workflow run selfhosted.yml -r <branch> -f regression=headless` (`-f ref=<branch>` builds another branch with this
branch's workflow; `-f regression_sets="multiplayer planet"` is the default, in that order).

**The nightly trigger.** A `schedule` fires only from the default branch's copy of the workflow. The default branch is
`staging` (since 2026-11-29, #2329), so the `cron` in this file fires once a night; `main` has a copy too, which stays
silent (keep exactly one nightly run). On Thursdays (UTC) the nightly's plan job skips the run, the sanitizer
included: the weekly run (`0 5 * * 4`) starts at the same time and covers it. The sanitizer runs as one build job uploading `game_tests_san` once, then eight run-only parts (0-7, fail-fast off, max-parallel 2, 60 minutes each), one of two cost-split halves per night chosen by the plan job's date (UTC); the inner 55-minute timeout prints NO VERDICT with the unrun count, and the child-process re-run only on part 0 of half 0 (so it runs on half-0 nights only, every second night). The scenario jobs gate on the `package` job's build-step outcome, not its result, so a red or cut-off unit step no longer skips them — only a failed build does — and `passed` still requires `package` success, so the run stays red. If the schedule ever stops, the nightly can be started from outside:
a dispatch (`gh workflow run selfhosted.yml -r staging -f regression=headless`, or the REST call
`POST /repos/DKoelzer01/RaylibGame/actions/workflows/selfhosted.yml/dispatches` with
`{"ref":"staging","inputs":{"regression":"headless"}}`) needs a token with "Actions: write" on this repository.

## Rules for workflow changes

- Pin every action by full commit SHA with the version in a comment; `permissions` stay minimal (`contents: read`).
- Never add `pull_request` or `pull_request_target` to a workflow that runs on the self-hosted runner.
- Lint with [actionlint](https://github.com/rhysd/actionlint) (`.github/actionlint.yaml` lists the runner labels and
  variables). `.github/` is in CODEOWNERS: workflow changes need the owner's review.
