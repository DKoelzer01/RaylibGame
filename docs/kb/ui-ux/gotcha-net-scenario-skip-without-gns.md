---
id: ui-ux.gotcha-net-scenario-skip-without-gns
title: net scenarios pass with a SKIP check in a build without GameNetworkingSockets
kind: gotcha
area: ui-ux
topics: [scenarios, multiplayer, code_worker]
sources: ["tests/scenarios/net_skill_slot.cpp", "tests/scenarios/net_magic_state.cpp", "#3377", "code_worker job 20261217-201202150-f116"]
paths: [tests/scenarios/net_skill_slot.cpp, tests/scenarios/net_magic_state.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
A host+client scenario checks `Host_Listening()` and, in a build without GNS (ENABLE_GNS is off by default, as in a plain
sandbox or agent build), records one passing "SKIP: not listening" check and ends, so the run passes although nothing
joined (symptom in the log: "host: saved ... (0 player records)"). Assertions written for the net path are
verified only by a run in a GNS build: `tools/build_gns.sh` into the worktree's deps/gns/install, configure with
`-DENABLE_GNS=ON`, then `game.exe --seed 42 --scenario net/<name>` under a machine slot. Net scenarios run on the runner
only in selfhosted.yml tier=full (the affected tier does not run them even when named).
code_worker's container is not always a SKIP build: job 20261217-201202150-f116 joined a real session ("session 1",
"1 player records"), so there a net/* `tests_fail` is a real verdict: read the failing check before assuming a skip, and
a `tests_pass` counts only if the log shows a join. docs/notes/testing.md (#3435, 2026-12-11) still says code_worker has
no GNS.
Also: a scenario step lambda runs every frame until it returns true, so a helper that mutates the world
(`Host_TestStationBeside`, `plot->place`) in the step body repeats each frame: do it behind a "sent once" flag or in a step of
its own.
Also (#440): in a GNS build the same SKIP can hide a host failure - `Host_Listening()` (src/space/hostserver.cpp) returns the global `listening`, which stays false when Net_Init or Net_Host fails, so a broken GNS setup prints 'SKIP: not listening' and passes. In a GNS run, check the log for a real host bind line.
