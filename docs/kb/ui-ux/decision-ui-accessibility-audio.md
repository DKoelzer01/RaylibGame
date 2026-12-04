---
id: ui-ux.decision-ui-accessibility-audio
title: Rulings on UI, accessibility and audio scope
kind: decision
area: ui-ux
topics: [ui, accessibility, audio, decisions]
sources: ["decisions.md Accessibility (#1017)", "decisions.md Slideshow (#1071)", "decisions.md Shape-mode digging (#1722)", "decisions.md Map zoom (#1725)", "decisions.md Sessions (PR #1699)", "docs/notes/plans.md Audio #1003"]
paths: [docs/notes/decisions.md, docs/notes/plans.md]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 b5be3c6c ui-ux-verify
status: draft
---
Accessibility order (decisions.md, #1017): colour-vision setting and cues (#1432), then #1433 (world colours for colour vision), then controllers, which wait for Steam Input (#1434).
Input and map (decisions.md, #1722, #1725): Alt+Scroll cycles dig shapes, first-person free look is on MMB, lock-on is unbound by default; the map zooms to a rotatable globe, team maps are shared, the Map item is still required; the slideshow uses hand-placed shots (#1071).
Scope (decisions.md PR #1699; plans.md): audio belongs to UI/UX, magic is split by feature with Progression, voice chat is out of scope; sound subtitles default to "important".
