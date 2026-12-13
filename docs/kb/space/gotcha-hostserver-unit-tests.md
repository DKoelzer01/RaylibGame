---
id: space.gotcha-hostserver-unit-tests
title: hostserver.cpp unit tests call the file's anonymous-namespace members directly: no header, no friend hook
kind: gotcha
area: space
topics: [host, testing, multiplayer]
sources: [src/space/hostserver.cpp, "#4021", "#3913"]
paths: [src/space/hostserver.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 6f48ccde p2-3893-cards-batch5-space
status: draft
---
**The layout.** Almost all of src/space/hostserver.cpp lives in one anonymous namespace: it opens after the includes, near the top, and its (indented) body closes with the column-0 `}` just before the public `Host_*` API functions. The `#ifdef RAYLIBGAME_UNIT_TESTS` block at the bottom of the same file shares that file scope, so its TESTs call the namespace's free functions and structs directly with no friend or access machinery - e.g. the HostServer suite's MachineStatesGoOutWhenTheAnvilsChange test calls the namespace's `StatesOut` helper (#3913).

**What to do.** A change adding a host-side helper plus a unit test places the helper in the anonymous namespace before its first use and puts the TEST in the same file's test block: no header change, no public hook. Names declared in an anonymous namespace stay visible for the whole translation unit, so the test block reaches them wherever the namespace closed.
