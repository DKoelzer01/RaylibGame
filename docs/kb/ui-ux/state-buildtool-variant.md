---
id: ui-ux.state-buildtool-variant
title: buildTool.variant is the machine item's variant step; conveyor leaves it 0, the tube item sets kTubeVariant
kind: state
area: ui-ux
topics: ["ui", "building", "belts"]
sources: ["src/space/buildtool.h:BuildToolState", "src/space/belttool.h:kTubeVariant", "src/space/belttool.cpp:TubeMode", "#1427", "#1695", "#313"]
paths: ["src/space/buildtool.h", "src/space/belttool.h", "src/space/belttool.cpp"]
confidence: code-verified
supersedes: []
verified: 2026-12-22 83a98d1e coordinator-22
status: draft
---

`BuildToolState::variant` (src/space/buildtool.h, #1427 L7a) is the machine item's variant step — its
`Part::material` — i.e. which variant of the selected machine the tool places. Conveyor leaves it 0.

The tube hotbar item sets it to `kTubeVariant` (src/space/belttool.h, #1695 — no PartType is a tube), and
`TubeMode()` (src/space/belttool.cpp) is exactly `buildTool.variant == kTubeVariant`. Laying a tube run
does not reset it (the `buildTool.variant = 0` lines in belttool.cpp are in its unit tests): `TubeMode()`
stays true until another item arms the tool and hotbar.cpp writes the variant again.

It is local tool state: `buildTool` is the local PlayerSession's (#313; src/space/buildtool.h). The belt
wire carries no variant (ui-ux.contract-netbelt-wire).
