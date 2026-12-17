---
id: tools-and-ci.state-rivers-stored-two-modes
title: "#4042 world/rivers-stored: hang (RUNNING at timeout) and SIGSEGV crash are two modes, one load root cause"
kind: state
area: tools-and-ci
topics: [scenarios, rivers, runner, flakiness]
sources: ["#4042", "kb proposal #1652", "tests/scenarios/world_rivers_stored.cpp", "src/space/scenario.cpp", ".github/workflows/selfhosted.yml", "refs/rivers-stored-hang-inv-4042/REPORT.md", "run rivers-decomp-crash-inv-4042 out/REPORT.md"]
paths: [tests/scenarios/world_rivers_stored.cpp]
confidence: session-claim
supersedes: []
verified: 2026-12-17 32fa46e2 lw23-kb-card-1652
status: draft
---
#4042 covers two different failure modes of world/rivers-stored (tests/scenarios/world_rivers_stored.cpp) on a loaded runner, not one bug. A hang mode leaves the verdict "still RUNNING when the job ended": the game process was alive at the job's timeout (the hang investigation observed it at ~75 min). A crash mode FAILs the scenario in ~87 s with SIGSEGV in __libc_free, preceded by raylib's "Failed to re-allocate required decompression memory" warning. A SIGSEGV kills the process immediately and a verdict IS recorded, so the crash can never yield the hang's RUNNING verdict.

The hang mode is the refs triage's H1/H2: a heavy synchronous step body - one buildRivers plus a save and three loadRivers calls (a temp load, a wrong key, a damaged file) inside one non-preemptible frame callback, measured at roughly twice the fresh build's cost (unverified) - overrunning the job timeout, or its wait phase ("an idle world", returning false until WorldIdle()) never satisfied. The triage recorded runner load 20-55 during the affected runs.

The shared root cause is runner load plus this scenario being among the heaviest: a fixed seed rules out unconditional code paths (the harness passes the scenario's own seed; RAYLIBGAME_SCENARIO_SEED only overrides it, src/space/scenario.cpp). The verdict mix (RUNNING at timeout vs. PASS) and the current pass rate live in scenario_history's world/rivers-stored entry.

Fixing the crash will not stop the hangs; the two modes need their own fixes (investigation runs rivers-decomp-crash-inv-4042 and refs/rivers-stored-hang-inv-4042).
