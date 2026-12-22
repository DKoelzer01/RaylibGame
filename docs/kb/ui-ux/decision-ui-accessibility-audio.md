---
id: ui-ux.decision-ui-accessibility-audio
title: Rulings on UI, accessibility and audio scope
kind: decision
area: ui-ux
topics: [ui, accessibility, audio, decisions]
sources: ["decisions.md Accessibility (#1017)", "decisions.md Slideshow (#1071)", "decisions.md Shape-mode digging (#1722)", "decisions.md Map zoom (#1725)", "decisions.md Sessions (PR #1699)", "docs/notes/plans.md Audio #1003", "docs/notes/decisions.md #3134"]
paths: [docs/notes/decisions.md, docs/notes/plans.md]
confidence: doc-derived
supersedes: []
verified: 2026-12-22 c397ab50 coordinator-22
status: draft
---
Accessibility order (decisions.md 2026-11-19 to 21, #1017): colour-vision setting and cues (#1432), then #1433 (decisions.md: "simulated colour blindness check"; the issue's title is "World colours for colour vision"), then controllers, which wait for Steam Input (#1434).
Input and map (decisions.md, #1722, #1725): Alt+Scroll cycles dig shapes, first-person free look is on MMB, lock-on is unbound by default; the map zooms to a rotatable globe, team maps are shared, the Map item is still required; the slideshow uses hand-placed shots (#1071).
Scope (decisions.md PR #1699; plans.md): audio belongs to UI/UX, magic is split by feature with Progression, voice chat was out of scope (plans.md, Audio #1003), reversed 2026-12-08: proximity voice chat between players is in scope (#3134), as is talking to NPCs by voice (#3135) (decisions.md); sound subtitles default to "important" (not in decisions.md: `resources/data/subtitles.txt` records it as a user decision of 2026-11-19); underground structures (#1468) and hazards (#1472) belong to UI/UX (decisions.md 2026-11-27).
Controls and tests (decisions.md 2026-11-14, 2026-11-19 to 24): LMB breaks, parts need a 0.45 s hold; ladders: Space climbs, Space+S pushes off (#1731); bench and scenario runs flag frames with the camera or player inside solid (#1442).
