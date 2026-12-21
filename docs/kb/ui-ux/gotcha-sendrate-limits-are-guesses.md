---
id: ui-ux.gotcha-sendrate-limits-are-guesses
title: The kSendRate*/kSendBufferBytes limits in net.cpp are our own GUESS constants, not GNS option names
kind: gotcha
area: ui-ux
topics: ["multiplayer", "netcode", "transport"]
sources: ["src/engine/net.cpp", "src/engine/net.h:NetSendLimits", "#3702"]
paths: ["src/engine/net.cpp", "src/engine/net.h"]
confidence: code-verified
supersedes: []
verified: 2026-12-13 8d1bcd14 UI/UX
status: draft
---

The `kSendBufferBytes`, `kSendRateMinBytesPerSec` and `kSendRateMaxBytesPerSec` constants (the
`netlimits` namespace, src/engine/net.cpp, #3702) are **our own deliberate guesses, not
GameNetworkingSockets option names** — each carries a GUESS comment (the rate ceiling sits above the
join-sync budget). `Net_SendLimits()` (src/engine/net.h) hands them out; the GNS arm applies the buffer
one. A unit test in net.cpp pins the values, so changing one is a deliberate edit with a test update.
Searching the GNS headers for these names finds nothing.
