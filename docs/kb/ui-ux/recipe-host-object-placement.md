---
id: ui-ux.recipe-host-object-placement
title: "Recipe: place host-side world objects where a net scenario's broadcast gates reach them"
kind: recipe
area: ui-ux
topics: ["multiplayer", "scenarios", "testing"]
sources: ["tests/scenarios/net_torch_methane.cpp", "src/space/hostserver.cpp:Host_PlayerLocal", "src/space/hostserver.cpp:kMachineRange", "src/engine/plots.h:plotFor", "CMakeLists.txt"]
paths: ["tests/scenarios/", "src/space/hostserver.cpp"]
confidence: code-verified
supersedes: []
verified: 2026-12-13 8d1bcd14 UI/UX
status: draft
---

In a `net/*` scenario the in-process game is the host and the extra `NetClient` objects share the process
(ui-ux.gotcha-inprocess-clients). To place world objects where the host's broadcasts reach the joined
remote:

1. Read the joined client's position with `Host_PlayerLocal` (src/space/hostserver.h) and check its answer
   carries the body's netId — pattern: tests/scenarios/net_torch_methane.cpp. The position it returns is
   already body-local: do not pass it through `toLocalD` again, or on a turning body the object lands far from
   the player and the host's range gates silently skip it (tests/scenarios/net_craft_chests.cpp:FeetOn).
2. Build on that body at the player's feet: a plot via `PlotSet::plotFor(feet, 0.0f, true)` — reach 0
   with create anchors a NEW plot at the feet (src/engine/plots.h) — then place the parts on it.
3. The host sends each player machine states and belt sync for the plots on their nearest body whose origin is within
   `kMachineRange` of them (src/space/hostserver.cpp), so a plot at the player's feet passes the gate.

**Assert client-side effects from NetClient fields** (the mirror: counters, last-message records), never
from the world — there is one world, the host's.

A scenario file under tests/scenarios/ is picked up by CMake's glob (CMakeLists.txt), so a new file needs
no build-file change; the name is the `SCENARIO("net/...")` string, by convention matching the file.
See ui-ux.gotcha-net-scenario-fresh-plot for making the run repeatable.
