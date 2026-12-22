---
id: space.invariant-record-kept-lines
title: Unknown lines in a remote player's record are kept and written back
kind: invariant
area: space
topics: [saves, multiplayer, records]
sources: ["src/space/gamesave.cpp:WritePlayerLines", "src/space/gamesave.cpp:ReadRecordInto", "src/space/gamesave.cpp:RecordTarget"]
paths: [src/space/gamesave.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1b75574b kbs1-g1
status: draft
---
**Invariant.** Unknown lines in a remote (non-local) player's record are kept as text and written back:
`ReadRecordInto` (src/space/gamesave.cpp) appends each line `ReadPlayerLine` does not take to `RecordTarget::kept`, and
`WritePlayerLines` writes it back, so a server that does not know a new line keeps it through a round trip without a
`kPlayerRecordVersion` bump. Exception: a server takes every `magic_*` token for a remote player's magic state, so an
unknown one is not kept.

The local player keeps nothing (`noKept`): unknown lines in its own record are lost on read-write, so a new line that
must survive locally needs `ReadPlayerLine` and `WritePlayerLines` extended. The world save's extras loop is a
different reader and drops unknown tokens word by word (`space.gotcha-save-unknown-tokens`).
