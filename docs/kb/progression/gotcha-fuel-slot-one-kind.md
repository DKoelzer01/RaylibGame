---
id: progression.gotcha-fuel-slot-one-kind
title: A fuel slot holds one kind; a refused insert comes back to the inventory a tick later
kind: gotcha
area: progression
topics: [factory, fuel, inventory, tests]
sources: [src/engine/factory.cpp:InsertInto, src/engine/factory.cpp:BurnFuel, src/engine/factory.cpp:Sync, src/engine/factory.h:Insert, src/space/progression_test.cpp:Give, resources/data/machines.txt, "#2869", "#5546"]
paths: [src/engine/factory.cpp, src/space/progression_test.cpp, resources/data/machines.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 ce0e85ca kb-batch-11
status: draft
---
**One kind.** `InsertInto` puts fuel in the fuel slot only when the slot is empty or already holds that item. A fuel that
is also a recipe input (logs in a campfire) goes to the inputs when the slot holds something else (unless sent to the fuel slot, Shift+click); a fuel that is not is
refused.

**Refused is not lost.** `Factory::Insert` returns nothing and is applied on the sim thread. What the machine refuses
comes back through `Factory::Sync` into the inventory (with `to` 0), so a test sees it only as a count that went back up,
and the step waiting on the machine runs out of fuel.

**Burn time** is the `fuel <item> <ticks>` line in `machines.txt`; an item with no line burns 200 ticks. Leftover fuel of
one kind (a log after a short recipe) blocks the next step's coal: feed the same kind or empty the slot first.

**One gap.** `Factory::InsertFuel` to a machine the sim does not know is not refunded (#5546).
