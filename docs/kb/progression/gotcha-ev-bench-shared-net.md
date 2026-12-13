---
id: progression.gotcha-ev-bench-shared-net
title: The ev bench puts fusion_reactor and mass_driver on one cable net: moving one voltage overvoltages the other
kind: gotcha
area: progression
topics: [bench, power, voltage]
sources: [src/engine/factory.cpp, src/space/progression_test.cpp, resources/data/machines.txt, "#3665"]
paths: [src/engine/factory.cpp, src/space/progression_test.cpp, resources/data/machines.txt, resources/data/machine_tiers.txt, resources/data/items.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-12 ddcb6fa9 kb-review-6
status: draft
---
A power net's voltage is the maximum of its Generator, Battery and Dynamo machines (`src/engine/factory.cpp`); a consumer
whose own volts are lower gets `MachineStatus::Overvoltage` ("overvoltage: refuses power") and does not run.

The `--test-progression` ev bench (`src/space/progression_test.cpp`, step "place the EV row (2048 V): fusion reactor and
mass driver") puts `fusion_reactor` and `mass_driver` on ONE net, fuels the reactor with helium-3 and ends by running the
mass driver. Both are 2048 V (EV) in `resources/data/machines.txt`. Moving only the fusion reactor to IV (8192 V,
`machine_tiers.txt`) makes the shared net 8192 V, the mass driver overvolts and the bench's last step fails.

**What to do:** a voltage-tier move for either machine moves the other too, or splits the net in the bench. The bench step
label and the item description ("EV generator (2048 V)" in `items.txt`) go stale with it. See #3665.
