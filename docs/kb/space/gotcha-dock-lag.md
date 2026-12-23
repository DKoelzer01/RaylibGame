---
id: space.gotcha-dock-lag
title: Docking used the vehicle body's position, which lags the rocket by a step
kind: gotcha
area: space
topics: [rocket, station, docking, substeps]
sources: [src/space/rocket.cpp:Rocket_Dock, src/space/rocket.h:Rocket_TestStationGap, src/space/rocket_test.cpp:StationTest_Update, "#1460", "docs/notes/incidents.md#Recurring patterns"]
paths: [src/space/rocket.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1b75574b kbs1-g2
status: reviewed
---
**Symptom (#1460, closed):** `--seed 42 --bench 3 --time-scale 8 --test-station` docked once, but docking again and
taking fuel back failed; the undocked rocket appeared tens of metres from where it should be.

**Cause:** the dock code placed the plot from the vehicle `Planetoid`'s `worldPos`. That is written at the end of the
previous step, while the simulated centre of mass `com` is current. At 8x time scale and orbital speed the gap was
59 m, more than `kDockRange` (40 m). (The 59 m is from the comment in `Rocket_Dock`; the issue text has no number.)

**Fix:** `Rocket_Dock` computes the plot origin from `com`. `Rocket_TestStationGap()` (distance from `com` to the
station's nearest part, m; -1 if none or not flying) lets the bench print the gap.

**Rule:** inside rocket.cpp use `com` and `vel` for anything measured during a step; the vehicle body is for drawing
and for other systems. Same family as `space.invariant-frame-switch-last-substep`.
