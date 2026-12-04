---
id: ui-ux.decision-multiplayer
title: Rulings on multiplayer - team-scoped progression, matching builds, safe builds, trust rules
kind: decision
area: ui-ux
topics: [multiplayer, decisions]
sources: ["decisions.md Rulings 2026-11-24 to 2026-11-26 (Research picks)", "decisions.md Rulings recorded 2026-11-27 (Progression and multiplayer)", "decisions.md Rulings recorded 2026-11-28 (#2309) Playtests", "decisions.md Rulings 2026-11-23 (Thin belts #1620, #1735)", "decisions.md Perf review rulings (user, 2026-11-29, #2412)", "#303", "#998"]
paths: [docs/notes/decisions.md]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
Progression state (research, blueprints, map) is team-scoped and sent to late joiners, and world saves get a name palette (decisions.md 2026-11-26, Research picks); blueprints are team plus personal, a team switch keeps the explored map (#1886) and the creative-fly trust rule stands (#1922) (decisions.md 2026-11-27).
The client's and the server's game builds must match and bake shipping to joiners (#998) stays P1 (decisions.md 2026-11-28, Playtests); thin belts use a deterministic client sim plus checksums (2026-11-23, #1620, #1735); what players have built is safe from other players by default, a server setting (2026-11-23, said in the reactor ruling #1696).
Target marked GUESS: a multiplayer rejoin loads in <= 15 s (decisions.md 2026-11-29, #2412).
