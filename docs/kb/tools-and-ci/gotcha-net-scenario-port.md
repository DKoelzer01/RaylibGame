---
id: tools-and-ci.gotcha-net-scenario-port
title: "New net scenarios must pick an unused port: grep tests/scenarios for kPort first"
kind: gotcha
area: tools-and-ci
topics: [scenarios, netcode, testing]
sources: ["tests/scenarios", "#3701"]
paths: ["tests/scenarios", "tools"]
supersedes: []
confidence: code-verified
verified: 2026-12-15 81c9f940 kb-tools-cards-3893zza
status: draft
---
Net scenarios bind a fixed kPort constant in their .cpp (tests/scenarios/net_*.cpp and the magic_*_join scenarios); the runner and local joins connect to that port. A new net scenario must pick a port no other scenario binds: grep every .cpp under tests/scenarios for kPort, not only net_* - non-net scenarios hold net-style ports too, and a collision between two scenarios has existed, so neither a comment nor a "range is taken" note is reliable (net_rider_pose.cpp's comment lags the constants).

The tools scripts also take their port from the environment, and some defaults are equal to a scenario kPort: tools/test_net_plants.sh defaults to 27968, the kPort of net_frames_walk.cpp and net_parry_stagger.cpp; tools/test_animals_net.sh and tools/test_join_sync.sh default to 27961, the kPort of net_skill_slot.cpp, net_alchemy_phial.cpp and magic_spell_join.cpp; and tools/regression.sh runs test_net_plants.sh with PORT=27969, the kPort of net_rider_pose.cpp and net_torch_methane.cpp.
