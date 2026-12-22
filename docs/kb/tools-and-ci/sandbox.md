---
id: tools-and-ci.sandbox
title: tools/sandbox.sh - build and run a commit in the build sandbox
kind: recipe
area: tools-and-ci
topics: [sandbox, devbox, build, tests]
sources: [tools/sandbox.sh, tools/ci/compile_slot.sh, src/engine/gpucompute.cpp, CLAUDE.md#The machine slot, "#2127", "#2345", "#1769", "#1758", "#5172", "kb proposal 2130"]
paths: [tools/sandbox.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-22 8750aac5 kb-cards-1222 (coordinator-22)
status: reviewed
---
Use the sandbox for compile, unit-test and headless loops: it needs no machine slot and nothing runs on the PC.

**Steps**
1. Commit. The sandbox builds your last **commit**; uncommitted changes are not sent. A detached HEAD is refused.
2. Run `tools/sandbox.sh '<command>'` through `tools/quiet.sh --`. Inside the command `$GAME` is the game binary and
   `$TESTS` the unit-test binary. Quote the command with single quotes so the variables expand in the sandbox.
3. Read the summary line and the exit code; the full log is under `build/logs/`.

**Examples**
- `tools/sandbox.sh` alone: build only (compile errors and a warning count)
- `tools/sandbox.sh '$TESTS --gtest_brief=1'`
- `tools/sandbox.sh '$GAME --scenario tag:caves --scenario-no-record'`
- `tools/sandbox.sh '$GAME --seed 42 --bench 1 --cave-stats 400'` (cave tools need `--bench 1` to create the world)

**What it does:** pushes HEAD to a scratch ref `refs/sandbox/<branch>-<8 hex of the commit>` (not your branch: push
that yourself, #2127), then runs `$HOME/rg-sandbox/rb.sh` directly when that file
exists and is executable, else over ssh on host `devbox` (#5172). `rb.sh` builds that ref (Linux, headless,
`-O1` fast build, warm ccache, under a compile slot) and runs the command; the scratch ref is deleted on exit.
`tools/ci/bisect_scenario.sh` still reaches the sandbox with `ssh deweyserver`.

**Limits**
- Linux headless: no window, no captures, no camera feel. A scenario runs as on the runner's PR tiers.
- No GameNetworkingSockets unless `SANDBOX_GNS=1` (#2345); join tests need it.
- `-O1`: timing and perf numbers from the sandbox are not evidence.
- One sandbox job at a time. The script's header says about 5 to 15 minutes with a warm cache; CLAUDE.md says
  "seconds to minutes". Plan for minutes.
- It sets `RAYLIBGAME_SHADER_CACHE=/cache/shaders` (#1769), read by `src/engine/gpucompute.cpp`.

**Sandbox, runner or PC?** Compile and unit tests: sandbox (or just push: hosted CI runs them). One headless
scenario while iterating: sandbox. Evidence for a PR: a runner run (`tools-and-ci.recipe-runner-evidence`). Anything
seen on screen, or timed: the PC with the slot.

Do not: run the game on the PC because the sandbox queue is slow; put secrets or `gh` calls in the command; rely on
a sandbox pass for a GPU bit-exact claim (which GPU and driver the sandbox uses is Infrastructure's:
`infrastructure.overview`).
