---
id: ui-ux.gotcha-scenario-clock-restarts-per-step
title: A scenario stamp from one step is on another clock in the next step
kind: gotcha
area: ui-ux
topics: [scenarios]
sources: ["src/space/scenario.cpp (c.T, c.t, c.clock)", "src/space/scenario.h:ScenarioCtx", "#3539", "#3534"]
paths: [src/space/scenario.cpp, src/space/scenario.h]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
`ScenarioCtx::t` and `::clock` restart at 0 when a step begins (`c.t = (SimTick - R.stepTick) / kSimHz`, `c.clock = c.t -
R.stepHeld`); only `c.T` runs over the whole scenario, and it does not leave out sim time held by world work. So
`S.t0 = c.clock` at the end of step N and `c.clock - S.t0` in step N+1 is this step's time minus the previous step's length:
a `c.lt(latency)` built that way cannot fail (found in net/magic-state, magic/tome-join, net/team-store, #3539) and a
`> N -> c.fail` guard built that way is looser than it reads (about 30 in the net_* and magic_*_join files).
Do: for "how long after the request sent on the last step's last frame", bound this step's `c.clock` directly. For a wait on
wall-time work (a background job, sockets): `c.waitingForWall(what)` and bound `c.clock`, never a raw `c.T` difference
(ui/map-live failed 5 of 7 runs that way, #3534).
