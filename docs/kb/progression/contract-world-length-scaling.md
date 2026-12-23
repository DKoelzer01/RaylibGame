---
id: progression.contract-world-length-scaling
title: The world length preset scales research cost, deliveries and XP at use, not in the data
kind: contract
area: progression
areas: [progression]
topics: [research, milestones, skills, saves]
sources: [src/space/skills.h:WorldLengthFactor, src/space/research.cpp:NeedUnits, src/space/researchgate.cpp:ResearchGate_HandIn, src/space/skills.cpp:Skills_AddXp, src/space/gamesave.cpp, "#4284"]
paths: [src/space/research.cpp, src/space/researchgate.cpp, src/space/researchtab.cpp, src/space/skills.cpp, src/space/skills.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 42c3d624 kb-review-3893
status: draft
---
`ResearchNode::units` and a deliver line's `count` hold the unscaled table values. `WorldLengthFactor()` is applied
where they are used:
- research cost: `NeedUnits` in research.cpp (lab units, boosts, notes' cap); the research tab scales its own display.
- milestone delivery: `ResearchGate_HandIn`; `ResearchGate_LineLabel` scales its own text.
- XP: `Skills_AddXp`, the one place event XP is added (`rate` is the caller's XP rate, `worldXpRate` in play).

A new reader of `units` or a deliver `count` must apply the factor itself. Not scaled today: a note's size
(`ResearchNote_Units`) and a ruin cache's research boost (src/engine/caches.cpp), both taken from the raw `units`; whether
that is meant is unverified.

The preset is saved as `world_length`; loading a save without the line sets Normal.
