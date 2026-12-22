---
id: space.gotcha-hostserver-anon-namespace-tests
title: "Most of hostserver.cpp is one anonymous namespace: tests call its free functions directly"
kind: gotcha
area: space
topics: [tests, multiplayer, host]
sources: [src/space/hostserver.cpp:StatesOut, src/space/hostserver.cpp:SetAnimalTargets]
paths: [src/space/hostserver.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1b75574b kb-factcheck
status: draft
---
Almost all of src/space/hostserver.cpp lives in a single anonymous namespace (it opens right after the includes and closes before the public `Host_*` API). The `RAYLIBGAME_UNIT_TESTS` block at the end of the file shares that file scope, so a TEST calls the namespace's free functions and structs directly — no friend, no exported header. Example: the existing `TEST(HostServer, MachineStatesGoOutWhenTheAnvilsChange)` calls the free function `StatesOut` directly.

**For a host-side helper plus its test:** put the helper in that anonymous namespace before its first use, and the TEST in the same file's unit-test block. Do not add a header just to test a hostserver helper. The block also holds `TEST(HostDefence, RemoteParryPaysXp)`, which calls `SetAnimalTargets` to install `gAnimalDamageRemote` and then calls it (lighting.gotcha-animal-bite-wire).
