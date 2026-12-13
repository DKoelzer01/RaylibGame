---
id: tools-and-ci.runner-slots-and-locks
title: Runner job slots, the GPU lock, compile slots, the load wait and the LFS cache
kind: subsystem
area: tools-and-ci
topics: [ci, runner, locks, deweyserver]
sources: [tools/ci/lfs_models.sh, "#2882", tools/ci/selfhosted_env.sh, tools/ci/gpu_lock.sh, tools/ci/compile_slot.sh, tools/ci/wait_load.sh, .github/workflows/selfhosted.yml, "#1410", "#1447", "#2706", "#2720", "#4058"]
paths: [tools/ci/lfs_models.sh, tools/ci/selfhosted_env.sh, tools/ci/gpu_lock.sh, tools/ci/compile_slot.sh, tools/ci/wait_load.sh]
confidence: code-verified
supersedes: [tools-and-ci.gotcha-runner-load-timeouts, tools-and-ci.gotcha-lfs-pointers-on-runner]
verified: 2026-12-04 b86e3ffe Tools and CI
status: reviewed
---
Two runner containers share one machine (deweyserver) and one `ci-persist` folder; the scripts treat the GPU as one
shared device. Four scripts keep jobs apart.

**Job slot (`tools/ci/selfhosted_env.sh`, #1410).** Each job claims the first free `ci-persist/slotN` (N = 1..6) by
holding `slotN.lock` with a background `flock` for the job's life. It exports `OUT=slotN/out` (build and binary),
`RUN=slotN/run` (saves, the erosion bake, scenario output), `CI_SLOT`, `BUILD_JOBS`, `RAYLIBGAME_JOB_THREADS`,
`CCACHE_DIR` (shared), `CCACHE_MAXSIZE=4G`, `RAYLIBGAME_VERSION`. `BUILD_JOBS` is the container's CPU quota from
`/sys/fs/cgroup/cpu.max`, not `nproc`; the game's worker count is one less. The run folder outlives the job.

**GPU lock (`tools/ci/gpu_lock.sh shared|exclusive [WAIT_S] -- cmd`, #1447).** Every GPU step takes the lock shared;
a timing step (perf budgets, extra scenarios) takes it exclusive and runs alone. A waiting exclusive step closes a
gate file so new shared steps queue behind it. If the lock is not free after `WAIT_S` (default 3600 s) the command
runs **without** it and the step summary says "NOT taken".

**Compile slot (`tools/ci/compile_slot.sh -- cmd`, #2706).** A machine-wide semaphore: the folder `/compile-slots`
(the host's `/home/claude/compile-slots`) holds `slotN.lock` files, one per compile allowed at once (2 files, per the
extraction pass; unverified). The runners, the build sandbox and code_worker share it. After `COMPILE_SLOT_WAIT` (default
2700 s) it builds anyway. With no folder (the PC, hosted CI) the command runs at once.

**Load wait (`tools/ci/wait_load.sh MAX_CORES [WAIT_S] -- cmd`, #2720).** Waits until fewer than `MAX_CORES` cores
are busy (from `/proc/stat` over 5 s), then runs the command; after `WAIT_S` (default 600 s) it runs anyway. The
workflow uses `8 480` before `tools/test_join.sh` and, as `8 480 -- true`, before the launch loop of the headless scenario
shard step (#4058: the nightly runs timed out on an oversubscribed runner).

All three waits end by running the command anyway: a timeout shows as odd timings or failures, not as a refused step.

**LFS models (`tools/ci/lfs_models.sh`, #2882).** Every `.glb` is a Git LFS pointer in the repository (static check
12), and the runner's checkout does not pull LFS objects: the game once read pointer text as a model. The GPU and
regression jobs now run `lfs_models.sh` first (`git lfs pull` through the shared cache `ci-persist/lfs`). It never
fails the job and prints "lfs_models: N pointer files, M objects downloaded (K were cached), L still pointers": L
above 0 explains a failing model scenario. Hosted CI does not run it.

**Gotcha: load reads as failure.** `tools/test_join.sh` failing with "could not join" or a bake download line, a
scenario past its deadline "waiting for an idle world", a run queued for hours: usually load on deweyserver, not the
change (#2720, #2706 and #2119 have known lines). Look at `scenario_history(name)` and `runner_digest`, compare with
a sandbox run, and do not raise a deadline to make a loaded run pass. A run-wide cascade is one load event, not many
failures: on an oversubscribed runner a single run can end with dozens of unrelated scenarios still RUNNING or TIMEOUT
("step ... still running after the scenario's ... of wall time", "sim only N s: the run stopped advancing"); before
triaging, check `ci_summary(run=<id>)` for whether the failures cluster in one run, and never write a known_failures
line for a cascade verdict. Since the shard step now waits for load (#4058), a fresh run-wide cascade means the gate
did not help: ask Infrastructure, do not line the scenarios.

**The live machine (Deweyserver Infrastructure, read on the host 2026-12-04; not in the repository, so it can change
without a commit):** two runners, the systemd units `raylibgame-runner@1` and `raylibgame-runner@2` (ephemeral
containers) behind `runner-net-firewall`; the GPUs are an RTX 3070 Ti (8 GB) and an RTX 5060 Ti (16 GB). No RTX 2080
SUPER is installed. **Stale repository text:** `gpu_lock.sh` and `tools/ci/perf_budgets.txt` name an RTX 2080 SUPER;
`.github/CI.md`, `gpu_lock.sh` and one workflow comment say three runners ("both runners" in `selfhosted_env.sh` and
another workflow comment is right). Which of the two GPUs a job's context lands on is not stated anywhere: the GPU
job's "GPU context" step log prints the device (`HEADLESS: EGL ...`). The limits in `perf_budgets.txt` were set on
another GPU, one more reason they only report (`tools-and-ci.switch-perf-budgets-enforce`). For anything else about
the host, ask Infrastructure; do not guess.

Do not: write outside `$RUN` or `$OUT` in a workflow step; assume `$RUN` is empty at job start.
