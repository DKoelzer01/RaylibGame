---
id: core.gotcha-struct-operator-eq
title: ConduitRun, RotationPartMsg and LayoutMsg::Drill have no operator==: EXPECT_EQ or == on two does not compile
kind: gotcha
area: core
topics: [tests, equality, operators]
sources: ["src/engine/conduit.h:ConduitRun", "src/engine/rotationplot.h:RotationPartMsg", "src/engine/factory.cpp:Drill", "src/engine/voxel.h:Int3"]
paths: [src/engine/conduit.h, src/engine/rotationplot.h, src/engine/rotationparts.h, src/engine/factory.cpp, src/engine/voxel.h]
confidence: code-verified
supersedes: []
verified: 2026-12-13 b5066816 kb-corecards-3893i review
status: draft
---
**No operator==.** ConduitRun (src/engine/conduit.h), RotationPartMsg (src/engine/rotationplot.h) and LayoutMsg::Drill (nested in src/engine/factory.cpp) define none anywhere in src, so `EXPECT_EQ` or `==` on two of them does not compile. Vector3 is the exception to remember: raylib's raymath.h (C++ section) supplies a Vector3 operator== that compares each field with FloatEquals (a tolerance, not bit equality), so it compiles wherever raymath.h is included.

**Have operator==.** Int3, NodeKey (src/engine/voxel.h), MbInt3, CInt3 (conduit.h), LightCell, TreeTileKey, FrameRef, BeltSyncStep, GraphNode, GraphWire, SpellGraph, PlayerStateQ, and Cell in src/engine/rotationparts.h (a free inline operator==). Not a complete list: `code_grep operator==`.

**In tests,** compare field by field (EXPECT_EQ per member) or write a small helper. Int3 has operator== only, nothing else: see core.gotcha-int3-equality-only.
