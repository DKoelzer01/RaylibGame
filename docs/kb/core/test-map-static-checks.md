---
id: core.test-map-static-checks
title: The static checks every PR runs, and which fail the job
kind: test-map
area: core
areas: [core, tools-and-ci]
topics: [ci, static-checks, protocol, saves]
sources: [tools/ci/static_checks.sh, tools/ci/prereview.sh, .github/CI.md, "docs/notes/testing.md Context cost tools", "#1016", "#1877", "#2468"]
paths: [tools/ci/static_checks.sh, tools/ci/prereview.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
`tools/ci/static_checks.sh [BASE]` runs in hosted CI, no build. The script's numbers (8 is used
twice; 13 is missing from its header; .github/CI.md and `reservation_clash.sh`'s own messages call the clash check "7"):

| # | checks | result |
|---|---|---|
| 1 | `NetMsg` ids unique, fit uint8; a change without an added protocol file (`src/engine/protocol/`) | error |
| 2 | bake code change, no version bump | warning |
| 3 | new `gh project` command in tools/ | error |
| 4 | `renderOrigin` uses rose in a file (`core.render-origin-drawing-only`) | warning |
| 5 | each scenario in one runner step or local-only | error |
| 6 | no hand-written protocol number; `kSaveVersion`, a changed `kErosionBakeVersion` reserved (`core.versioned-numbers`) | error |
| 7 | no float or libm in integer sim files (`core.integer-sim-files`) | error |
| 8 | reserved save or bake number clashes with staging or an open PR | error |
| 8 | `known_failures.txt` notes start `[<owner>, until <date>]` | error |
| 9 | each `SCENARIO` has an owner (`tools/ci/scenario_owners.txt`) | error if new or renamed |
| 10 | quarantine lines carry owner, date and issue | error |
| 11 | no unexplained wall-clock read in scenarios (`core.gotcha-sim-vs-wall-time`) | error on an added line |
| 12 | art assets: LFS pointers, budgets, licences | error |
| 13 | self-tests of `tools/ci/mark_failures.sh` (#2468) | error |
| 14 | src/engine includes no game code (`core.engine-boundary`) | error |
| 16 | self-tests of `tools/ci/save_summary.sh` (`save_summary.tests.sh`, #4058) | error |

Every "error" row makes the job exit 1 (checks 9-16 too: the header's exit-code line is out of date). Checks 9 and 11
only warn about lines older than BASE; a dated line past its date (8, 10) is a warning.

Before review or the `ready` label run `tools/ci/prereview.sh [BASE]`: scope, diff size, CR in `.sh` files (a blocker),
mixed line endings, debug leftovers, protocol, save, CMake, workflow and data touches, then these checks. Exit 0
clean, 1 warnings, 2 blockers.
