---
id: core.recipe-sandbox
title: "Recipe: build and test on devbox with tools/sandbox.sh"
kind: recipe
area: core
areas: [core, tools-and-ci]
topics: [build, tests, sandbox, devbox]
sources: [tools/sandbox.sh, "CLAUDE.md Build sandbox on deweyserver", "#2127", "#1908", "#1769"]
paths: [tools/sandbox.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
`tools/sandbox.sh` builds a commit in the devbox sandbox (Linux headless, its own ccache, -O1, no GNS unless asked) and
runs one command there: `~/rg-sandbox/rb.sh` directly when that file is executable, else over ssh on `devbox` (#5172).
It needs no machine slot and is safe while the user playtests.

1. **Commit first.** It pushes `HEAD` (not uncommitted work-tree changes) to a scratch ref
   `refs/sandbox/<branch>-<sha8>`, deleted when the job ends. It does **not** push your branch: push that yourself. A
   detached HEAD is refused.
2. **Run** (single-quote the command so `$GAME` and `$TESTS` expand on the server):
   - `tools/sandbox.sh` : build only (compile errors and a warning count).
   - `tools/sandbox.sh '$TESTS --gtest_brief=1'` : unit tests.
   - `tools/sandbox.sh '$GAME --scenario area/name --scenario-no-record'` : a scenario; `tag:caves` for a tag.
   - `tools/sandbox.sh '$GAME --seed 42 --bench 1 --test-terrain-gpu'` : CPU = GPU terrain.
   - `tools/sandbox.sh '$GAME --seed 42 --bench 1 --cave-stats 400'` : cave counts and the density hash (cave tools
     need `--bench 1` to create the world, CLAUDE.md).
   - `SANDBOX_GNS=1 tools/sandbox.sh '...'` : with GameNetworkingSockets, so net scenarios run.
3. **Wrap it:** `tools/quiet.sh -- tools/sandbox.sh '...'` keeps the output short and the exit code intact.
4. **Time:** one sandbox job at a time; about 5-15 min with a warm cache (the script's header).

Limits:
- Linux headless only: no visual checks, captures or screenshots (those need this PC and a slot).
- It is an -O1 build on a shared server: no timing numbers.
- The exe is the Linux one: Windows-only behaviour (the window, `MessageBoxA`, MinGW quirks) is not covered; hosted CI's
  Windows leg builds and unit-tests it.
