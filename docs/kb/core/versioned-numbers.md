---
id: core.versioned-numbers
title: "kNetProtocol, kSaveVersion, kErosionBakeVersion: a protocol file for a wire change, a reserved number for a save or bake change"
kind: invariant
area: core
areas: [core, ui-ux, terrain]
topics: [protocol, saves, erosion, reservations, static-checks]
sources: [src/engine/protocol, cmake/net_protocol.cmake, tools/ci/protocol_reservations.txt, tools/ci/static_checks.sh, tools/ci/reservation_clash.sh, src/engine/saveversion.h:kSaveVersion, src/engine/erosion.h:kErosionBakeVersion, "#1480", "#1881", "#2009", "#5619", "docs/notes/incidents.md 2026-11-27, 2026-11-28"]
paths: [src/engine/protocol, cmake/net_protocol.cmake, tools/ci/protocol_reservations.txt, tools/ci/static_checks.sh, src/engine/netproto.h, src/engine/saveversion.h, src/engine/erosion.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 6ae662333 Coordinator
status: reviewed
---
**Protocol (#5619):** never written by hand. A wire change (a message's layout, a replicated id space such as part
types) adds one file `src/engine/protocol/<issue>-<slug>.txt` whose text says what changed; a second change takes a
second file, not an edit. `cmake/net_protocol.cmake` generates `kNetProtocol` as `((164 + files) << 20) |` a 20-bit
hash of the sorted file names, shown as `166 (1a2b3)` (`tools/ci/net_protocol.sh` prints it for the tree or a ref).
Two branches that add different files do not conflict and get different values; a revert removes the file.

**Save and bake:** `kSaveVersion` (src/engine/saveversion.h) and `kErosionBakeVersion` (src/engine/erosion.h) are
numbers: read the line first, never a card. Each new value needs a line in `tools/ci/protocol_reservations.txt`, in the
same PR, before the bump: `save <n> | <base> | #issue | what` or `erosion <n> | ...`.

Static checks, all **errors**: (1) NetMsg ids changed with no added protocol file (a revert that only removes messages
and removes its file passes); (6) a badly named protocol file, a `kNetProtocol` literal in netproto.h, a protocol number
line in the reservation file, the current `kSaveVersion` with no line or an `(unused)` one, `kErosionBakeVersion`
changed against the base without a line; (8, `reservation_clash.sh`, its message says "static check 7") a save or bake
number this branch adds that is reserved for another issue on origin/staging or in an open PR (any base; the same number
for the same issue is no clash; without a gh token open PRs are skipped with a note). Warnings only: a protocol file
removed or renamed, bake code changed without a bake-version bump.

A layout change inside an existing message with no new file is not detected by any check.

If broken: two builds share a protocol or save version but not a format; stale `<save>.erosion` bakes load.
