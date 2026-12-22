---
id: progression.gotcha-fuel-slot-one-kind
title: A fuel slot holds one kind; a refused Factory::Insert comes back later
kind: gotcha
area: progression
topics: [factory, fuel, tests]
sources: [src/engine/factory.cpp:InsertInto, src/engine/factory.cpp:BurnFuel, src/engine/factory.h:Insert, resources/data/machines.txt, "#2869"]
paths: [src/engine/factory.cpp, resources/data/machines.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 42c3d624 kb-review-set-B
status: draft
---
**Symptom.** A test or bench feeds coal to a machine and the machine later stops with NoFuel.

**Cause.** `InsertInto` keeps one kind of fuel in the fuel slot. A second kind that is not a recipe input of the machine is
refused. An item that is both fuel and input (a log in a campfire) skips a fuel slot holding something else and goes to
the inputs. `Factory::Insert` returns nothing and is processed on the sim thread; the refused count goes back through
`Factory::Sync` to the sender (the local inventory when `to` is 0), so nothing is lost but nothing reports it.

**What to do.** Feed the same fuel kind or empty the slot first; to detect a refusal, compare the inventory count after
a later `Sync`. Burn times are the `fuel <item> <ticks>` lines of `machines.txt` (no line: 200 ticks).
