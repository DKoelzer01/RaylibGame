---
id: progression.skills-framework
title: "Skills framework: XP curve, six tiers, keystone loadouts, legacy migration, swap range"
kind: subsystem
area: progression
topics: [skills, keystones, saves, multiplayer]
sources: [src/space/skills.cpp, resources/data/skills.txt, "src/space/skills.cpp:Skills_SwapBlockedAt", "src/space/skillplay.cpp:SkillPlay_StationDistance", "src/space/hostserver.cpp:NetMsg::SkillSlot", "docs/project/design/skills.md", "#167", "#3376", "#3377"]
paths: [src/space/skills.h, src/space/skills.cpp, src/space/skillplay.cpp, resources/data/skills.txt, src/space/gamesave.cpp, src/space/hostserver.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 42c3d624 kb-review-set-A
status: draft
---
Curve: RuneScape, total(L) = floor(sum_{n<L} floor(n + 300*2^(n/7)) / 4); level 1 = 0 XP, 99 = 13,034,431;
`Skills_XpForLevel(n)` is the step (step(1) = 0). Points = level. Tiers 1-6 open at `kSkillTierLevel` {1,15,30,50,75,99};
infinite perks open at 100 (bonus = max*(1-0.97^rank)). `skills.txt` lines: `skill <id> "<name>" [combat|work]`, kind, family,
legacy_skill, legacy_perk (the new id must be defined above). `synergy <id> <skill a> <skill b> <level> "<name>" "<text>"` rows (#3362) cost no point; their
`effect` lines add in `Skills_Stat` while both skills are at the level (derived from XP, not saved). Keystones count in `Skills_Stat` only while slotted
(`SkillState::slotted[Loadout]`); slots = 2 + one per skill of the loadout's group at 99; one keystone per family across both
loadouts; capstones are not slot-gated. Saved as `keystone_slot <combat|work> <perk>`; `gamesave.cpp` ReadPlayerLine routes
skill_xp, perk and keystone_slot to `Skills_LoadLine` (a new skill-line word must be added there too). Migration: legacy ids
are mapped when read (old skill XP summed into the new skill, perk ids via legacy_perk); no save version bump.
Swap range: `Skills_SwapBlocked()` reads the hook `gSkillNearestStation` (metres to the nearest station, negative = none; unset =
blocked) against `kSkillSwapRange` = 4 m; `Skills_SwapBlockedAt(d)` is the same rule for a given distance. `SkillPlay_Step`
refreshes the hook every 0.25 s sim time from `SkillPlay_StationDistance(world)`: plots' `SkillPlay_IsStationPart` parts
(Campfire, Bed, ResearchTable, Furnace, Kiln, Anvil; the list is a design GUESS, there is no crafting-bench part). The host
cannot use the local hook for a joined player: the `SkillSlot` case in hostserver.cpp calls
`SkillPlay_StationDistanceAt(body, feet)` with the remote player's feet, then `Skills_ApplySlot`. Tests: scenario
`skills/swap-station`, `net/skill-slot` (needs a GNS build, else a SKIP check), unit `SkillsSlotNetTest.*`.

**World XP rate (#883).** `worldXpRate` (src/space/skills.h) is the one world-wide XP multiplier: the New World screen
offers `kXpRates` (newworld.h: 0.5, 1, 2, 5), the save keeps it as `xp_rate` (clamped on load), and awards pass it as the
`rate` argument of `Skills_Event` / `Skills_AddXp`. Scale a world's XP there, not in the per-event amounts.

`Skills_AddXp` pays `xp * rate * WorldLengthFactor()`: the world length preset (short 0.6, normal 1.0, long 1.5) is applied there, not by callers (`progression.contract-world-length-scaling`).
