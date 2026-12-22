---
id: lighting.combat-skills
title: "Combat skills: XP events, perk stats, damage-share XP, joined players"
kind: subsystem
area: lighting
topics: [combat, skills, multiplayer, xp]
sources: [src/space/skillplay.cpp:SkillPlay_HitEvents, src/space/skillplay.cpp:SkillPlay_CritStatsOf, src/space/hostserver.cpp:Host_RemoteShotHit, src/space/animals.cpp:Animals_XpPaidOf, src/space/ranged.cpp:Ranged_MakeShot, "#3358", "#3433", "#3477", "#3361"]
paths: [src/space/skillplay.cpp, src/space/skillplay.h, src/space/skills.cpp, src/space/animals.cpp, src/space/ranged.cpp, src/space/hostserver.cpp, src/space/combat.cpp, resources/data/skills.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 42c3d624 kb-review-set-D
status: draft
---
**Skills and the one XP path.** Six melee/armour combat skills (blades, blunt, polearms, knives_unarmed, shields, armour; group combat) plus ranged ones are rows of `resources/data/skills.txt`. XP goes through `gSkillEvent -> Skills_Event`. Melee hits: `animals.cpp:MeleeFrame`; defence XP (parry, block, `armour_hit_<light|medium|heavy>`): `Combat_DefendEvents` (combat.cpp), paid by `Combat_Damage` for the local player and by the host for a joined one. `Skills_CombatXpScale(targetTier, gearTier, elite)` = 1.8^(tier-1), x3 elite, x0.1 when target tier + 2 < gear tier. `Skills_WeaponSkill(itemId)` maps `Weapon_ClassOf` to the skill ("" = fists). A composed weapon has `ToolType::Hands`, so "held item is a fist" must also test `Weapon_ClassOf == Tools` (`animals.cpp:HeldSkillItem`).

**Ranged.** A shot carries its launcher id (`ProjSpawn::launcher` / `ProjHit::launcher`, set in `Ranged_MakeShot`); the skill is `Skills_RangedSkill(item)` (Bow/Crossbow = bows, Firearm = firearms, Thrown/Sling = thrown; a thrown spear is Thrown, not Polearms).

**Perk stats** are read as `<skill>_<stat>` through helpers over any `SkillState`, so the local player and a joined player (kept by the host in `Remote::skills`) get one effect: `SkillPlay_CritStatsOf` (crit_chance, crit_dmg, added to `CritStats` before `Crit_Roll`), `SkillPlay_ApplyMeleePerks` (backhit when `fromBehind`), `SkillPlay_ApplyShotLaunch` (speed, crit, recover -> `ProjSpawn::recoverBonus`, lowers break chance). Additive stats (crit, recover) are written as a multiplier per rank in skills.txt and read as stat - 1. Armour stamina regen is read in `Combat_BlockStepFor` (combat.cpp), which the host also runs for a joined player. No hook yet for knockback on a creature or reload speed.

**XP scales by damage share (user ruling 2026-12-10, #3477).** `SkillPlay_HitEvents(...)`: fight = `SkillPlay_MeleeXp` x `kFightHits` (5, GUESS). `hit_<skill>` = fight x `kHitShare` (0.6) x clamp(min(dealt, healthBefore) / maxHealth, 0, 1); overkill pays nothing; dealt < 0 = unknown = the whole creature. `kill_<skill>` = fight x (1 - kHitShare), paid for melee too. The hit share paid per creature is capped via `Animal::xpPaid` (`Animals_XpPaidOf` / `Animals_SetXpPaid`), so healers (Vampiric, regen) cannot be farmed. Callers read species, elite flag, max health and health BEFORE the hit (a kill removes the animal).

**Joined players (#3433).** The host pays them: `hostserver.cpp:OnAnimalHit` (melee) and `Host_RemoteShotHit` (from `ranged.cpp:RemoteShotEvent`) apply the perks on `Remote::skills` and pay XP through `RemoteXp`. `MsgSkillState` carries the state, no protocol change. The host also runs their defence (`Combat_DamageFor`, `Combat_ApplyArmourPerks`, `Combat_BlockStepFor`), so block, parry and armour XP (`Combat_DefendEvents`) and shield and armour perks apply to them too.

**Traps.** A new perk stat must be added to `kRead` in the skills test (`EverySkillHasATreeAndEveryStatIsReadByTheGame`) only with its hook; `Skills_All().size()` is asserted in `ExcavationMergesMiningAndDigging`. A new `skill` line also needs at least one perk: the same stat test fails for a skill with no perk tree (only `smithing` is exempt, #3361). Tests: `SkillsCombat.*`, `SkillsCombatData.*`, `SkillPlayJoined.*`, scenario `skills/combat-xp`; the net path needs GNS (runner). Stat names are built dynamically (skill + "_" + suffix in SkillPlay_MeleeStatOf, skillplay.cpp), so a full name like blades_crit_chance never appears literally in the code and a grep for it finds nothing. kRead is one-directional: names listed there that skills.txt does not use are harmless. Ability ids are unique - ground_slam is already the excavation tree's ability, so grep skills.txt before reusing an id.

**Mobility stats (#3433).** Combat_MoveStepFor reads four general stats whatever weapon is held: jump_speed scales Player::jumpSpeed (5.0 default), sprint_speed scales the run multiplier (2.0 default), dodge_distance scales the 3 m dodge step (DefenseTune::kDodgeDistance), dodge_stamina scales the dodge's stamina cost (a negative per-rank value makes dodges cheaper); the no_dodge_roll flag gates the dodge. Skills_Stat returns a double: 1.0 with no perk, plus the per-rank effect values capped by the perk's ranks (Infinite perks use Skills_InfiniteBonus), plus active synergies (#3362), unslotted keystones skipped, floored at 0.1. Unit test TEST(Combat, MobilityStats).
