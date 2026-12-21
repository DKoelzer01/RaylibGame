---
id: water.gotcha-flow-meter-steady-bricks
title: "fluid/flow-meter: both steady-brick checks failing together means zero steady bricks found"
kind: gotcha
area: water
topics: [tests, runner, gpu, scenarios, steady]
sources: [tests/scenarios/fluid_flow_meter.cpp, src/engine/fluid.cpp:kSettleSteps, "#674", "#1447", "#1131", "#1407", "#1835"]
paths: [tests/scenarios/fluid_flow_meter.cpp, src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 6a4c54df kb-fold-water-flowmeter-971-976
status: draft
---
fluid/flow-meter (tag `local`; the runner reaches it only named outright) has two #674 checks that fail as a pair. "a steady brick along the stream" asserts `Fluid::SteadyAt` found a steady brick in the 30-55 s fluid-time scan and the scenario poured 3 m^3 into it (`S.poured`); "the steady brick a pour lands in wakes" asserts the poured brick lost steady (`S.woke`). `S.poured` false makes `S.woke` true impossible, so "2 of 3 checks failed" on the runner means zero steady bricks existed along the stream in the scan window - not a wake failure. Both checks run only in `Fluid::GpuMode()`.

Mechanism (the `winFlow` condition below is historical: the GPU readback is gone with the GPU sim, #4907, and `winFlow` is now only reset and printed in fluid.cpp, never incremented): steady needs flowing - in the old GPU mode `winFlow` (ticks the readback flagged changed) had to reach half of `winTicks` in the `kSettleSteps` window, plus a net column current below `kSteadyNet` (fluid.cpp:277: at or above it the stream keeps running, so the brick is not steady). A slow runner (#1447: about 150 ms of wall time a tick, the readback fence suspected) may undercount `winFlow`: stream bricks then fail to qualify as flowing, settle instead, and the steady count stays 0. The fence cause is a suspicion, not a proven mechanism. Diagnose via the scenario's fluid-ticks-per-wall-second note before suspecting a sim change. The same pair failed in #1131, #1407, #1835. See `water.gotcha-fluid-time-on-runner`.
