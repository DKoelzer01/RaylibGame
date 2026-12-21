---
id: ui-ux.gotcha-net-join-failure-port-triage
title: A host+client scenario's SKIP verdict can be a port clash, not a join bug
kind: gotcha
area: ui-ux
topics: [scenarios, multiplayer]
sources: ["tests/scenarios/net_trap_plate.cpp", "tests/scenarios/saves_server_player.cpp", "tests/scenarios/magic_spell_heal_other.cpp", "tests/scenarios/magic_spell_pvp.cpp", "src/space/hostserver.cpp", "src/engine/net.cpp"]
paths: [tests/scenarios/net_trap_plate.cpp, src/space/hostserver.cpp, src/engine/net.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-tools-cards-3893zp
status: draft
---
When a scenario's port is already in use the host cannot listen: Net_Host (src/engine/net.cpp) fails to create the listen socket, host setup in src/space/hostserver.cpp reports "could not listen on port" and the listening flag stays false, so Host_Listening() is false. Scenarios such as tests/scenarios/net_trap_plate.cpp check Host_Listening() in the join step and record one passing "SKIP: not listening" check instead of a join failure. So triage a join step that reports SKIP as a bind problem - a port clash or a build without GameNetworkingSockets - before debugging join logic. The check is not universal: magic_spell_heal_other.cpp, magic_spell_pvp.cpp and saves_server_player.cpp never call Host_Listening, and saves_server_player.cpp passes its port as a literal argument, not a kPort constant.
