---
id: ui-ux.gotcha-sendrate-limits-are-guesses
title: GNS send rates are left at their defaults (128 KiB/s to 1 MiB/s); only the send buffer is set
kind: gotcha
area: ui-ux
topics: ["multiplayer", "netcode", "transport"]
sources: ["src/engine/net.cpp", "src/engine/net.h:NetSendLimits", "#3702"]
paths: ["src/engine/net.cpp", "src/engine/net.h"]
confidence: code-verified
supersedes: []
verified: 2026-12-22 762c257a Multiplayer
status: draft
---


`net.cpp` sets one GNS send limit, `SendBufferSize` (`netlimits::kSendBufferBytes`, 8 MiB, handed out by
`Net_SendLimits()`). It sets no send rates (#3702 removed two constants that were never applied), so GNS 1.4.1's
defaults hold: `SendRateMin` 128 KiB/s, `SendRateMax` 1 MiB/s. `Net.SendRatesAreTheGnsDefaults` (GNS builds only)
reads them back.

The 1 MiB/s maximum equals the join sync's default budget (`SyncRate()` in src/space/hostserver.cpp, 1024 kB/s,
`RAYLIBGAME_SYNC_KBPS`). Raising that budget alone would hit the GNS maximum; `SendRateMax` would need raising too.
