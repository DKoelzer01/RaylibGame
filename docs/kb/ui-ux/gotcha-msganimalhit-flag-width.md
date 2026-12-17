---
id: ui-ux.gotcha-msganimalhit-flag-width
title: MsgAnimalHit flags are 2 bits on the wire; values above 3 are rejected
kind: gotcha
area: ui-ux
topics: [netproto, animals, protocol]
sources: ["src/engine/netproto.cpp:MsgAnimalHit"]
paths: [src/engine/netproto.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 2689f298 kb-cards-ui-core-inv
status: draft
---
The NetRead overload for MsgAnimalHit (netproto.cpp) validates wire values: `m.action > 2 || m.flags > 3` rejects the message. The flags field is 2 bits wide: only 0-3 fit.

Why: the protocol is frozen (no protocol or save-format changes without an explicit envelope); a flag beyond 3 cannot be sent without a protocol bump and a matching reader change. Do not add a fourth MsgAnimalHit flag assuming it serialises: the reader drops the message.
