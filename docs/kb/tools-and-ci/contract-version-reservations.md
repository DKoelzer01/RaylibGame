---
id: tools-and-ci.contract-version-reservations
title: Reserving kNetProtocol, kSaveVersion and kErosionBakeVersion
kind: contract
area: tools-and-ci
areas: [tools-and-ci, ui-ux, terrain]
topics: [protocol, saves, erosion-bake, reservations]
sources: [tools/ci/protocol_reservations.txt, tools/ci/static_checks.sh, tools/ci/reservation_clash.sh, src/engine/netproto.h:kNetProtocol, src/engine/saveversion.h:kSaveVersion, src/engine/erosion.h:kErosionBakeVersion, "#1480", "#1881", "#2009", "#2226"]
paths: [tools/ci/protocol_reservations.txt, tools/ci/reservation_clash.sh, src/engine/netproto.h, src/engine/saveversion.h, src/engine/erosion.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 tools-and-ci-verify
status: draft
---
Three version constants are bumped by many branches at once. Two branches taking the same number is silent until
both merge: peers with different protocols accept each other, a save migrates wrongly, or one branch's erosion bake
loads in the other. `tools/ci/protocol_reservations.txt` is the ledger.

**Values on staging (2026-12-04):** `kNetProtocol` = 88 (`src/engine/netproto.h`), `kSaveVersion` = 14
(`src/engine/saveversion.h`), `kErosionBakeVersion` = 37 (`src/engine/erosion.h`). Look them up again before you
reserve; CLAUDE.md's "staging = 43" is history.

**The owning area promises** (ui-ux for protocol and saves, terrain for the bake):
1. Before bumping, add a line for the next free number in the same PR:
   `<n> | <branch> | #<issue> | <what>`, `save <n> | ...` or `erosion <n> | ...`.
2. Bump the constant to exactly that number; for `kNetProtocol` add the note to the history comment in
   `netproto.h`; for `kSaveVersion` add the migration step.
3. A number given up is marked `(unused)`, never reused.

**Tools and CI promises**
- Static check 6 fails a branch whose constant is not in the ledger.
- The clash check (`reservation_clash.sh`) fails a PR whose new line takes a number that `origin/staging`,
  `origin/ladder` or another open PR (any base, #2226) has reserved for something else.
- Check 1 keeps NetMsg ids unique and warns when messages change without a protocol bump; check 2 warns when bake
  code changes without a bake bump.

When two PRs race, the second to merge takes the next number and edits its line: merge staging in, re-reserve,
re-bump. New part types append at the end of the type list for the same reason (ids are positional).

A protocol or save change is on the list of work done by hand, not by code_worker (CLAUDE.md), and is noted in the
PR body.
