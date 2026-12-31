---
id: progression.invariant-skills-stat
title: "Skills_Stat: base 1.0, additive capped effects, floor 0.1; Skills_Flag reads stat > 1.0"
kind: invariant
area: progression
topics: [skills, perks]
sources: [src/space/skills.cpp:Skills_Stat, src/space/skills.cpp:Skills_Flag, "#3433"]
paths: [src/space/skills.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 ddcb6fa9 kb-review-6
status: draft
---
`Skills_Stat(state, stat)` (`src/space/skills.cpp`) starts at 1.0 and adds, per owned perk effect on that stat: `per * min(rank,
perk ranks)` for normal perks, or `Skills_InfiniteBonus(per, rank)` for infinite perks; a keystone counts only while slotted;
an active synergy
(both its skills at the `synergy` row's level, `Skills_SynergyActive`, #3362) adds its `effect` values to the same sum;
the result is floored at 0.1. `Skills_Flag(state, flag)` is `Skills_Stat(...) > 1.0`, so a flag or drawback is written in
`skills.txt` as `effect <id> <flag> 1`. Do not assume stats multiply: effects add. A "minus" effect that pushes the sum below
0.1 is clamped at 0.1, not zero.
