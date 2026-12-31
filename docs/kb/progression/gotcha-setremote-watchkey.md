---
id: progression.gotcha-setremote-watchkey
title: "Factory::SetRemote clears the remote maps but not watchKey: re-watching the same machine does not re-fire gFactoryRemoteWatch"
kind: gotcha
area: progression
topics: [network, machines, factory, remote]
sources: ["src/engine/factory.cpp:Factory::View", "src/engine/factory.cpp:Factory::SetRemote", "#332"]
paths: [src/engine/factory.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 37dbf6d2b kbp1-g4
status: draft
---
**Symptom.** A client that left and re-entered remote mode sees an empty machine panel although it watched the same machine before.

**Cause.** `Factory::View` (src/engine/factory.cpp) fires `gFactoryRemoteWatch` only when the watched key CHANGES (`watchKey != key`, initial `{0, 0, -1}`); `Factory::SetRemote` clears the remote state (remoteViews, remoteWorking, the anvil, the stalled and unpowered lists) but NOT `watchKey`. After leaving and re-entering remote mode, `View` on the last-viewed part does not fire the watch until another key has been viewed, so the host is not asked for it and the panel stays empty, except for views the host sends unasked (nearby chests).

**What to do.** The watch re-fires only on a key change: cite src/engine/factory.cpp:Factory::View and Factory::SetRemote; a spec expecting a re-fire on re-entry is wrong.
