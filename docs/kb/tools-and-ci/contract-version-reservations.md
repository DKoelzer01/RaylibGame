---
id: tools-and-ci.contract-version-reservations
title: "Protocol files for wire changes; reserving kSaveVersion and kErosionBakeVersion"
kind: contract
area: tools-and-ci
areas: [tools-and-ci, ui-ux, terrain]
topics: [protocol, saves, erosion-bake, reservations]
sources: [src/engine/protocol, cmake/net_protocol.cmake, tools/ci/net_protocol.sh, tools/ci/protocol_reservations.txt, tools/ci/static_checks.sh, tools/ci/reservation_clash.sh, src/engine/saveversion.h:kSaveVersion, src/engine/erosion.h:kErosionBakeVersion, "#1480", "#1881", "#2009", "#2226", "#5619"]
paths: [src/engine/protocol, cmake/net_protocol.cmake, tools/ci/net_protocol.sh, tools/ci/protocol_reservations.txt, tools/ci/reservation_clash.sh, src/engine/netproto.h, src/engine/saveversion.h, src/engine/erosion.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 6ae662333 Tools and CI
status: reviewed
---
Peers with different message layouts must refuse each other, a save must migrate from one known format, and an erosion
bake must not load in a build that bakes differently. Many branches change these at once.

**Protocol (#5619):** one file `src/engine/protocol/<issue>-<slug>.txt` per wire change (digits, then a-z, 0-9, `-`);
`kNetProtocol` is generated from the file names (`core.versioned-numbers`). No number is reserved and two protocol PRs
do not conflict on it.

**Save and bake:** `tools/ci/protocol_reservations.txt` is the ledger of `kSaveVersion` and `kErosionBakeVersion`.

**The owning area promises** (ui-ux for protocol and saves, terrain for the bake):
1. A wire change adds its protocol file in the same PR.
2. Before bumping a save or bake version, add a line for the next free number in the same PR:
   `save <n> | <branch> | #<issue> | <what>` or `erosion <n> | ...`; bump the constant to exactly that number; for
   `kSaveVersion` add the migration step.
3. A number given up is marked `(unused)`, never reused.

**Tools and CI promises**
- Static check 1 keeps NetMsg ids unique and fails a NetMsg change with no added protocol file.
- Static check 6 fails a badly named protocol file, a hand-written protocol number, or a save or bake constant not in
  the ledger.
- The clash check (`reservation_clash.sh`) fails a PR whose new ledger line takes a number that `origin/staging` or
  another open PR (any base, #2226) has reserved for something else.
- Check 2 warns when bake code changes without a bake bump.

When two PRs race for a save or bake number, the second to merge takes the next one and edits its line: merge staging
in, re-reserve, re-bump. New part types append at the end of the type list for the same reason (ids are positional).

A protocol or save change is on the list of work done by hand, not by code_worker (CLAUDE.md), and is noted in the
PR body.
