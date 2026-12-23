---
id: progression.decision-tier-gates-milestones
title: Tier gates open on N milestones; "keystone" means a skill perk (user ruling 2026-12-11)
kind: decision
area: progression
topics: [tiers, milestones, research]
sources: [docs/notes/decisions.md "Tier gates: milestones from any track", "#3663", "#3770"]
paths: [src/space/researchgate.cpp, resources/data/tiers.txt, src/space/skills.cpp]
confidence: doc-derived
supersedes: []
verified: 2026-12-22 591525d98 kb-factcheck-3893
status: draft
---
Ruling 2026-12-11 (#3663, #3770), in `docs/notes/decisions.md` under "Tier gates: milestones from any track": tier gates are called **milestones**, not keystones; #3770 extends the existing milestone code (`src/space/researchgate.cpp`, per-team `ResearchState.milestoneDone` latch), not a parallel concept. In code "keystone" already means a slotted skill-tree perk (`PerkKind::Keystone`, `src/space/skills.cpp`): never reuse the word for tier gates.
