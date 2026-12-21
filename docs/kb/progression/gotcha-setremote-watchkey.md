---
id: progression.gotcha-setremote-watchkey
title: Factory::SetRemote clears the remote maps but not watchKey: re-watching the same machine never re-fires gFactoryRemoteWatch
kind: gotcha
area: progression
topics: [network, machines, factory, remote]
sources: ["src/engine/factory.cpp:Factory::View", "src/engine/factory.cpp:Factory::SetRemote", "#332"]
paths: [src/engine/factory.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 59939ba6 delegate-p2-3893
status: draft
---
**Symptom.** A client that left and re-entered remote mode sees an empty machine panel although it watched the same machine before.

**Cause.** `Factory::View` (src/engine/factory.cpp) fires `gFactoryRemoteWatch` only when the watched key CHANGES (`watchKey != key`, initial `{0, 0, -1}`); `Factory::SetRemote` clears the remote state (remoteViews, remoteWorking, the anvil, the stalled and unpowered lists) but NOT `watchKey`. Leaving remote mode and watching the same part again never re-fires the watch, so remoteViews stays empty and the panel shows nothing.

**What to do.** The watch re-fires only on a key change: cite src/engine/factory.cpp:Factory::View and Factory::SetRemote; a spec expecting a re-fire on re-entry is wrong.
