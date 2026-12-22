---
id: space.gotcha-space-md-dated-history
title: "docs/project/design/space.md keeps superseded numbers as dated records: amend with a note, never rewrite the entry"
kind: gotcha
area: space
topics: [docs, decisions, space]
sources: [docs/project/design/space.md, docs/notes/decisions.md, "#3705", "#585"]
paths: [docs/project/design/space.md, docs/notes/decisions.md]
confidence: code-verified
supersedes: []
verified: 2026-12-12 879ace52 p2-122
status: draft
---
**Trap:** `docs/project/design/space.md` keeps superseded numbers on purpose. The 2026-11-21 Plan 13 entry still reads "short transfers (20-60 game minutes)" as a dated record; the correction is the `*(Amended 2026-12-11: ...)*` note below it, and the #3705 entry marks the older figure as "the research guess, not this ruling." `docs/notes/decisions.md` quotes the same guess inside the ruling it corrects. Editing a dated entry to match a later amendment falsifies the decision record: add an amendment note or a correction entry instead, and keep the original line.
