---
id: tools-and-ci.gotcha-scenario-hangs-are-load-dependent
title: "Intermittent scenario hangs on the runner are load-dependent, not seed-dependent"
kind: gotcha
area: tools-and-ci
topics: [scenarios, timeouts, runner, ci, triage]
sources: [src/space/scenario.cpp, .github/workflows/selfhosted.yml, tools/ci/mark_failures.sh, "#4042", "kb proposal 1638"]
paths: [src/space/scenario.cpp, .github/workflows/selfhosted.yml, tools/ci/mark_failures.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-16 e3a757f9 lw23-kb-card-1638
status: draft
---
A scenario's seed is fixed per scenario unless RAYLIBGAME_SCENARIO_SEED is set (src/space/scenario.cpp:557-560): an intermittent hang is not seed-driven. Load runs 20-55; the load wait caps at 90 s, then launches anyway (.github/workflows/selfhosted.yml:103, :548-550).

Timeouts are sim seconds with a wall backstop of timeout x WallFactor, default 4.0 (src/space/scenario.cpp:45-48, :673); each scenario process is capped at timeout x WallFactor + 240 s (:403); step deadlines exclude world-work-held seconds (:641-655) but the wall backstop does not. The full-run step splits scenarios in two parallel parts under a 120-minute timeout (.github/workflows/selfhosted.yml:482-484, :514, :517), sequential within each part (src/space/scenario.cpp:388-428): a heavy scenario eats the part's budget, and a step killed mid-scenario leaves verdict RUNNING, marked 'still RUNNING when the job ended' (tools/ci/mark_failures.sh:38-44).

Triage: compare pass wall times with the timeout budget, and check sibling and other hung scenarios in the same run first (session record: #4042 hung 4 of 10 runs, passes 38-107 s).
