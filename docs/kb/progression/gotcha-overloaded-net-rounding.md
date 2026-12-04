---
id: progression.gotcha-overloaded-net-rounding
title: An overloaded power net stalled machines (share rounded to 0)
kind: gotcha
area: progression
topics: [factory, power, integers]
sources: [src/engine/factory.cpp:TickPlot, "#1266"]
paths: [src/engine/factory.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 fa7f157d progression-verify
status: draft
---
**Symptom.** Machines on a power net with more demand than supply never progressed near the player, though the same
factory worked when far away. #1266 (machines on an overloaded power net never progress near the player).

**Cause.** Near plots step one tick at a time. Each machine's share of the EU, as an integer, was less than one tick's
worth of its recipe, so it rounded to 0 progress every tick. Far plots step 20 ticks at once, so the share was large
enough.

**Fix (in staging).** The remainder is carried per machine (`euCarry`); the machine progresses when the carry reaches
a tick's EU. Guard: `Factory.AnOverloadedPowerNetSlowsItsMachinesNearThePlayerAndDoesNotStallThem`.

**What to do.** Any integer rate smaller than 1 per tick needs a carry (see also `rotAcc`, `chanceCarry`, the item nets'
credit). Test new rates with step 1 and step 20: they must agree.
