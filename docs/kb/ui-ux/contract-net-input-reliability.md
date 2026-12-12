---
id: ui-ux.contract-net-input-reliability
title: Input reliability: 600-step history, kInputRedundancy=4 sends, host dedup, ackInput replay
kind: contract
area: ui-ux
topics: [multiplayer, netcode, input]
sources: ["src/space/netclient.cpp:NetClient_Step", "src/engine/netproto.h:kInputRedundancy", "src/space/hostserver.cpp"]
paths: [src/space/netclient.cpp, src/engine/netproto.h, src/space/hostserver.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 879ace52 kb-new-cards-ui-build
status: draft
---
The client keeps its last 600 input steps (`while (c.history.size() > 600) c.history.pop_front(); // 10 s unacknowledged`, src/space/netclient.cpp:741 in NetClient_Step; 600 steps at 60 Hz = 10 s). Each send repeats the newest `kInputRedundancy = 4` steps, unreliable (src/engine/netproto.h:197; the comment at :194-196: a lost packet is covered by the next one instead of stalling behind a resend).

The host dedups through `Peer::lastQueued`, "the newest input tick received" (src/space/hostserver.cpp:156): only steps newer than it are queued (gate `if (in.steps[0].tick > rm.lastQueued)` at hostserver.cpp:2883-2890; a jump over 3600 ticks is a guard violation, :2888). It echoes the last applied tick in every player state: `s.ackInput = r.lastApplied;` (hostserver.cpp:317); the field is `MsgPlayerState::ackInput`, "the last input tick the server applied (the owner replays the ones after it)" (netproto.h:206).

The client pops steps older than `c.own.ackInput` and on a correction replays the ones after it, each with the view it was sent with (netclient.cpp:701-718).
