---
id: ui-ux.gotcha-sendrate-limits-are-guesses
title: GNS send limits - default rates, 8 MiB send buffer, and why
kind: subsystem
area: ui-ux
topics: ["multiplayer", "netcode", "transport"]
sources: ["src/engine/net.cpp", "src/engine/net.h:NetSendLimits", "src/space/hostserver.cpp:SyncRate", "#776", "#1033", "#3702"]
paths: ["src/engine/net.cpp", "src/engine/net.h", "src/space/hostserver.cpp"]
confidence: code-verified
supersedes: []
verified: 2026-12-31 f4684b9e coordinator-16
status: draft
---

**Values (#3702, kept):**
- Send buffer: 8 MiB per connection (`netlimits::kSendBufferBytes` in src/engine/net.cpp, the one limit we set).
- Send rate: not set, so GNS 1.4.1's defaults hold: `SendRateMin` 128 KiB/s, `SendRateMax` 1 MiB/s.
  `Net.SendRatesAreTheGnsDefaults` (GNS builds only) reads them back.
- Join sync budget: 1024 kB/s (`SyncRate()` in src/space/hostserver.cpp, `RAYLIBGAME_SYNC_KBPS`).
- The sync also waits while more than 1 MiB is pending on a connection (`kSyncMaxPending`), well under the buffer.

**Why the buffer:** GNS's default 512 KB refused reliable sends outright once it filled, and they were lost (#776).
#1033's logs show refused 7-byte sends; the disconnect there came from a client frame of about 37 s without network
pumping, past GNS's 15 s timeout, so no send limit would have prevented it.

**Why no rate override:** loopback probe (2026-12-22, -O1, loaded machine; 4 MiB with 50 ms one-way lag) took 4.3 s at
0% loss, 4.4 s at 2%, 4.6 s at 5% and 5.0 s at 10% with the defaults; 64 KiB/s to 2 MiB/s took 4.0 s and 4.2 s at 0% and
5%. `--test-net-sync` (100 ms round trip, 2% loss, 2026-12-31, staging f4684b9e, -O1) sent 7.82 MB in 9.83 s (814 kB/s),
hashes right, 0 reliable sends refused.

**Trap:** the 1 MiB/s maximum equals the sync budget. Raising the budget alone would hit the GNS maximum; `SendRateMax`
would need raising too.

**Frame times are a separate matter:** that run reported a longest server frame of 18 ms, but the check samples only
frames where `WorldIdle()` holds (src/space/main.cpp, `benchNetSync`), and the run's stall log shows frames of 135 to
270 ms while the sync ran, mostly in the `host` budget zone. Do not read the 18 ms as the worst frame.
