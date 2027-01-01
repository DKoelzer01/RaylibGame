---
id: progression.gotcha-ev-bench-shared-net
title: "The ev bench puts fusion_reactor and mass_driver on one cable net: raising only the reactor's voltage overvolts the mass driver"
kind: gotcha
area: progression
topics: [bench, power, voltage]
sources: [src/engine/factory.cpp, src/space/progression_test.cpp, resources/data/machines.txt, "#3665"]
paths: [src/engine/factory.cpp, src/space/progression_test.cpp, resources/data/machines.txt, resources/data/machine_tiers.txt, resources/data/items.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 37dbf6d2b kb-progression1-factcheck
status: draft
---
A power net's voltage is the maximum of its Generator, Battery and Dynamo machines (`src/engine/factory.cpp`); a consumer
whose own volts are lower gets `MachineStatus::Overvoltage` ("overvoltage: refuses power") and does not run.

The `--test-progression` ev bench (`src/space/progression_test.cpp`, step "place the IV row (8192 V): fusion reactor and
mass driver") puts `fusion_reactor` and `mass_driver` on ONE net, fuels the reactor with helium-3 and ends by running the
mass driver. Both are 8192 V (IV) in `resources/data/machines.txt`. A change that leaves the mass driver's volts below the
fusion reactor's makes it overvolt on that net, and the bench's last step fails.

**What to do:** a voltage-tier move for either machine must keep the mass driver at or above the reactor's volts, or split the net in the bench. The bench step
label and the item description ("IV generator (8192 V)" in `items.txt`) go stale with it.
