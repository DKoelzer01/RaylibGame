---
id: core.state
title: State of the core invariants on 2026-12-04 (staging b5be3c6c)
kind: state
area: core
topics: [state, saves, frames, determinism, tests]
sources: ["#1693", "#1881", "#1015", "#2457", "#1412", "#2113", "#667", "#311", "#2130", "#2119", "#2335", src/engine/gamesave.h, tools/ci/static_checks.sh]
paths: [docs/notes/architecture.md, CLAUDE.md]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
Dated snapshot; check an issue with `issue_search` before relying on a line here.

**Saves.** `kSaveVersion` is 14 with one migration step (13 -> 14, the part name palette); fixtures in `tests/saves/v13`
and `v14`. #1693 (versioned saves with migration; labelled "fixed in open PR") and #1881 (save-version reservations,
roundtrip, name palette) are open. architecture.md's "Saves and migrations" section still says 13 (`core.saves-versioning`).

**Part order.** Saves no longer depend on `PartType` order (the palette); `NetPart` ids and the range predicates still
do, so CLAUDE.md's "append at the end" stays the rule (`core.part-type-order`).

**Frames (Plan 11).** #667 (Plan 11 body frames) is open and frames are on by default since F8a (#2114);
`RAYLIBGAME_FRAMES=0` turns them off.
#1412 (F4 cameras, render-only origin) and #2113 (F8b delete the pre-frames paths) are open: until then two code paths
exist, and `renderOrigin` uses outside drawing are counted by a warning-only ratchet (static check 4).

**Determinism.** `-ffp-contract=off` and the integer sim files are enforced; #1015 (determinism hashes and replay
tests) is open, so there is no general replay test yet. #311 (split simulation from rendering) is open.

**Engine boundary.** Static check 14 is an error for new includes; #2457 (engine/game boundary CI check) is open.

**Tests.** About 370 `SCENARIO(` in 279 files; about 1,040 `TEST` lines in 150 files. Harness sim-time work #2119 and #2335
carry "fixed in open PR". #2130 (per-scenario feature profiles) is open. Legacy `--test-*` flags remain in main.cpp
(about 160 string literals); known flaky ones are listed in testing.md.

**Process.** code_worker is the strict rule for every code edit (2026-12-01), paused in local mode. The work branch is
`staging`; `ladder` was merged and deleted (2026-11-29).

**Stale text to distrust** (the code is right): CLAUDE.md's "staging = 43" (`kNetProtocol` is 88) and "saves ... depend
on [part order]"; the "saved by index" comments in the `PartType` enum; the exit-code line in static_checks.sh's header;
a CMakeLists.txt comment about "3.3-only GPUs"; "static check 7" in reservation_clash.sh's messages (it is check 8).
The owner's rulings on these: `core.state-owner-answers`.

Not checked for this card: runner pass rates.
