---
id: progression.gotcha-machineview-rotation
title: MsgMachineView carries no rotation fields: a client's look-at panel never draws the RPM/stress line (#1269)
kind: gotcha
area: progression
topics: [network, machines, ui, rotation]
sources: ["src/engine/factory.h:MachineView", "src/engine/netproto.h:MsgMachineView", "src/space/buildtool.cpp", "#332", "#1269"]
paths: [src/engine/factory.h, src/engine/netproto.h, src/space/buildtool.cpp, src/space/netclient.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 f4869ed6 delegate-p2-3893-b4
status: draft
---
**Symptom.** A joined client's look-at panel shows a machine's progress bar but never the rotation line (RPM, stress) the host draws for a steam machine.

**Cause.** The #332 watch wire (MsgMachineView, src/engine/netproto.h) carries body, plot, part, status, progress, duration and in/out slots only. `MachineView`'s rotation fields (src/engine/factory.h: `rpm`, `rotStatus`, `stressPercent`, `speedPercent`, and the `rotation` flag the host's `FillView` sets) never cross, so the client's copies keep their defaults, `rotation` stays false, and the panel's rotation line (src/space/buildtool.cpp, gated on `v.rotation`, #1269) never draws client-side. Progress does cross: the bar is drawn from `progress`/`duration`.

**What to do.** Do not spec rotation readouts on a client; extend MsgMachineView first, following the protocol rules (ui-ux.invariant-protocol-bump-reservation).

**Type trap.** `MachineView::rotStatus` is a `const char*` (src/engine/factory.h), filled by `FillView` (src/engine/factory.cpp) from `Rotation::StatusName(ps.rot.StatusOf(part))`; `StatusName` is a const char* switch (src/engine/rotation.cpp): "Running", "Slowed", "Too slow", "Idle", "Jammed", anything else "Stopped". A pointer into that table cannot cross the wire: extending MsgMachineView with rotation must send a `Rotation::Status` code and map it back with `StatusName` on the client, never the string.
