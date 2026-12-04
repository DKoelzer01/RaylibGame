---
id: ui-ux.invariant-protocol-bump-reservation
title: kNetProtocol changes with every layout change, and the number is reserved first
kind: invariant
area: ui-ux
topics: [multiplayer, protocol, ci]
sources: [src/engine/netproto.h:kNetProtocol, tools/ci/protocol_reservations.txt, "CLAUDE.md kNetProtocol", "#1480", "#2227"]
paths: [src/engine/netproto.h, tools/ci/protocol_reservations.txt, tools/ci/static_checks.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
`kNetProtocol` (`src/engine/netproto.h`, 88 on staging b5be3c6c; the last reservation line is 88, the hatch and airlock part types) goes up by one whenever a message's layout or a replicated id space (a new part type) changes. Before the bump:
- add `<number> | <branch or base> | <issue> | <what>` to `tools/ci/protocol_reservations.txt`;
- take the next number free on `origin/staging` AND in every open PR (`gh pr list --search protocol_reservations`);
- note it in the history comment above `kNetProtocol`. `kSaveVersion` uses `save <n>` lines there.

Static check 6 fails an unlisted number; the reservation-clash check (`tools/ci/reservation_clash.sh`, #2009; printed as a second "check 8") fails a number reserved for another issue on staging or in an open PR. Never copy a number from CLAUDE.md (it still says "staging = 43").

**If broken:** two builds with different layouts but the same number connect and misread each other. (Different numbers: `Hello` refuses, `NetReject::Protocol`.)
