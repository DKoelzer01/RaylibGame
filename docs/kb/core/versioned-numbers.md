---
id: core.versioned-numbers
title: kNetProtocol, kSaveVersion, kErosionBakeVersion: reserve the number before you bump it
kind: invariant
area: core
areas: [core, ui-ux, terrain]
topics: [protocol, saves, erosion, reservations, static-checks]
sources: [tools/ci/protocol_reservations.txt, tools/ci/static_checks.sh, tools/ci/reservation_clash.sh, src/engine/netproto.h:kNetProtocol, src/engine/saveversion.h:kSaveVersion, src/engine/erosion.h:kErosionBakeVersion, "#1480", "#1881", "#2009", "docs/notes/incidents.md 2026-11-27, 2026-11-28"]
paths: [tools/ci/protocol_reservations.txt, tools/ci/static_checks.sh, src/engine/netproto.h, src/engine/saveversion.h, src/engine/erosion.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
The values live in the headers and move often - read the line first, never a card: `kNetProtocol` in src/engine/netproto.h, `kSaveVersion` in src/engine/saveversion.h, `kErosionBakeVersion` in src/engine/erosion.h. Nothing pins `kNetProtocol` to a literal: the handshake compares the constant (`h.protocol != kNetProtocol`, hostserver.cpp) and the old-protocol check uses `kNetProtocol - 1` (main.cpp), so a bump changes the constant only; the only enforcement is the reservation file plus `reservation_clash.sh`.

Each new value needs a line in `tools/ci/protocol_reservations.txt`, in the same PR, before the bump:
`<n> | <base> | #issue | what` for the protocol, `save <n> | ...`, `erosion <n> | ...`.

Static check 6, all **errors**: the current `kNetProtocol` or `kSaveVersion` has no line, or its line says
`(unused)`; `kErosionBakeVersion` changed against the base without a line. Check 8 (`reservation_clash.sh`): a number
reserved for another issue on origin/staging or in an open PR (any base) is an error for a line this branch adds
(its message says "static check 7"; the same number for the same issue is no clash; without a gh token open PRs are
skipped with a note). Warnings only: a NetMsg change without a protocol
bump, bake code changed without a bake-version bump.

Two PRs took one protocol number twice (incidents.md): check open PRs' reservation lines too.

If broken: two builds share a number but not a format; stale `<save>.erosion` bakes load.
