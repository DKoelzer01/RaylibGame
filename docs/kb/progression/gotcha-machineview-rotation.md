---
id: progression.gotcha-machineview-rotation
title: "MsgMachineView carries the rotation fields: rotStatus crosses as a code, not the string (#3949)"
kind: gotcha
area: progression
topics: [network, machines, ui, rotation]
sources: ["src/engine/factory.h:MachineView", "src/engine/netproto.cpp:NetWrite", "src/engine/netproto.cpp:NetRead", "src/engine/factory.cpp:FillView", "src/space/buildtool.cpp", "#1269", "#3949"]
paths: [src/engine/factory.h, src/engine/factory.cpp, src/engine/netproto.cpp, src/engine/rotation.cpp, src/space/buildtool.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 37dbf6d2b kbp1-g4
status: draft
---
**State.** The machine-view message (src/engine/netproto.cpp, `NetWrite` / `NetRead` of `MsgMachineView`) carries `rotation`, `rpm`, `rotStatus`, `speedPercent` and `stressPercent` since #3949, so the look-at panel's rotation line (src/space/buildtool.cpp, gated on `v.rotation`) has its data on a joined client. The host's `FillView` (src/engine/factory.cpp) sets them for `Power::Rotation` machines.

**Type trap.** `MachineView::rotStatus` is a `const char*` holding one of `Rotation::StatusName`'s strings. The wire sends a code (0 for "", else 1 + `Rotation::Status`) and the reader maps it back with `StatusName`. Writer and reader both stop at `Rotation::Status::Jammed`: a status added after it needs both bounds raised. `NetRead` also rejects a negative rpm, a speed outside 0-100 and a stress outside 0-9999.
