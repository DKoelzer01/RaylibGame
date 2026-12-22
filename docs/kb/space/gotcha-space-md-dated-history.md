---
id: space.gotcha-space-md-dated-history
title: "docs/project/design/space.md keeps superseded numbers in dated entries: amend with a note, do not rewrite the entry"
kind: gotcha
area: space
topics: [docs, decisions, space]
sources: [docs/project/design/space.md, docs/notes/decisions.md, "#3705"]
paths: [docs/project/design/space.md, docs/notes/decisions.md]
confidence: code-verified
supersedes: []
verified: 2026-12-22 46de9de1 coordinator-15 fact-check
status: draft
---
**Trap:** `docs/project/design/space.md` keeps superseded numbers in its dated entries. The 2026-11-21 (Plan 13 decisions) entry still reads "short transfers (20-60 game minutes)"; the correction is the separate 2026-12-11 (#3705) entry below it, which calls the older figure "the research guess, not this ruling". The #3705 entry in `docs/notes/decisions.md` says the same. (The undated "Solar system" line was rewritten in place.) Do not edit a dated entry to match a later ruling: add an amendment note (as the `*(Amended 2026-12-11: ...)*` note in the 2026-11-21 entry does, for the jump and the roster, not the transfer times) or a new entry and keep the original line.
