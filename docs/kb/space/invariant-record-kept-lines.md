---
id: space.invariant-record-kept-lines
title: Unknown player-record lines are kept as text and written back
kind: invariant
area: space
topics: [saves, multiplayer, records]
sources: ["src/space/gamesave.cpp:WritePlayerLines", "src/space/gamesave.cpp:RecordTarget"]
paths: [src/space/gamesave.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 59939ba6 delegate-p2-3893
status: draft
---
**Invariant.** Unknown player-record lines are kept as text and written back: `RecordTarget::kept` (src/space/gamesave.cpp) accumulates every line `ReadPlayerLine` does not parse for a NON-local record; `WritePlayerLines` writes them back verbatim, so a new record line needs no `kPlayerRecordVersion` bump to survive a round trip through a server that does not know it. The local player keeps nothing (no `kept` text, `noKept`): unknown lines in its own record are dropped on read-write, so a new line that must survive locally needs `WritePlayerLines` extended (then a version bump). The extras loop drops unknown tokens word by word (space.gotcha-save-unknown-tokens).
