---
id: core.gotcha-struct-operator-eq
title: No operator== on ConduitRun, RotationPartMsg or LayoutMsg::Drill: EXPECT_EQ or == on two does not compile
kind: gotcha
area: core
topics: [tests, equality, operators]
sources: ["src/engine/conduit.h:ConduitRun", "src/engine/rotationplot.h:RotationPartMsg", "src/engine/factory.cpp:Drill"]
paths: [src/engine/conduit.h, src/engine/rotationplot.h, src/engine/rotationparts.h, src/engine/factory.cpp, src/engine/voxel.h]
confidence: code-verified
supersedes: []
verified: 2026-12-13 kb-layout-core-3893i-s2
status: draft
---
**No operator== in src.** Vector3 (raylib), ConduitRun (src/engine/conduit.h), RotationPartMsg (src/engine/rotationplot.h) and LayoutMsg::Drill (src/engine/factory.cpp, anonymous namespace) have no operator== anywhere in src, so EXPECT_EQ or == on two of them does not compile.

**operator== exists.** Int3 (src/engine/voxel.h), Rotation::Cell (src/engine/rotationparts.h, an inline operator== next to struct Cell), NodeKey, MbInt3, CInt3, LightCell, TreeTileKey, FrameRef, BeltSyncStep, GraphNode, Wire, SpellGraph.

**What to do in tests.** Compare element by element (EXPECT_EQ per field, or on vectors of comparable elements) or a small component-wise helper lambda. Int3 itself is operator== only - see core.gotcha-int3-equality-only.
