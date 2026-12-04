---
id: ui-ux.decision-multiplayer
title: Rulings on multiplayer - team-scoped progression, matching builds, safe builds, trust rules
kind: decision
area: ui-ux
topics: [multiplayer, decisions]
sources: ["decisions.md Research picks 2026-11-26", "decisions.md Playtests", "decisions.md #1886", "decisions.md #1922", "#303", "#998"]
paths: [docs/notes/decisions.md]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 b5be3c6c ui-ux-verify
status: draft
---
Progression state (research, blueprints, map) is team-scoped and sent to late joiners; blueprints are team plus personal; a team switch keeps the explored map (decisions.md 2026-11-26, #1886).
Client and server builds must match; other players' builds are safe by default (a server setting); the creative-fly trust rule stands (#1922); thin belts use a deterministic client sim plus checksums (decisions.md, multiplayer and playtest sections).
Targets marked GUESS: a multiplayer rejoin loads in <= 15 s; bake shipping to joiners (#998) stays P1.
