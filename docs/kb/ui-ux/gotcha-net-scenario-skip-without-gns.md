---
id: ui-ux.gotcha-net-scenario-skip-without-gns
title: net scenarios pass with a SKIP check in a build without GameNetworkingSockets
kind: gotcha
area: ui-ux
topics: [scenarios, multiplayer, code_worker]
sources: ["tests/scenarios/net_skill_slot.cpp", "tests/scenarios/net_magic_state.cpp", "#3377"]
paths: [tests/scenarios/net_skill_slot.cpp, tests/scenarios/net_magic_state.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
A host+client scenario checks `Host_Listening()` and, in a build without GNS (the sandbox and the default agent build:
ENABLE_GNS off), records one passing "SKIP: not listening" check and ends. code_worker's test_cmd then reports tests_pass
although nothing joined (symptom in the log: "host: saved ... (0 player records)"). Assertions written for the net path are
verified only by a run in a GNS build: `tools/build_gns.sh` into the worktree's deps/gns/install, configure with
`-DENABLE_GNS=ON`, then `game.exe --seed 42 --scenario net/<name>` under a machine slot. Net scenarios run on the runner
only in selfhosted.yml tier=full (the affected tier does not run them even when named).
Also: a scenario step lambda runs every frame until it returns true, so a helper that mutates the world
(`Host_TestStationBeside`, `plot->place`) in the step body repeats each frame: do it behind a "sent once" flag or in a step of
its own.
Also (#440): in a GNS build the same SKIP can hide a host failure - `Host_Listening()` (src/space/hostserver.cpp) returns the global `listening`, which stays false when Net_Init or Net_Host fails, so a broken GNS setup prints 'SKIP: not listening' and passes. In a GNS run, check the log for a real host bind line.
