---
id: lighting.combat-damage
title: "Combat core: DamageEvent, the one entry for player hits, types, status, poise"
kind: subsystem
area: lighting
topics: [combat, damage, status, poise]
sources: [src/space/combat.cpp:Combat_DamageFor, src/space/combat.h:Combat_Damage, src/space/combat.h:DamageEvent, src/space/combat.h:DamageResult, src/space/damage.h:Damage_Apply, src/space/damage.h:StatusTune, src/space/damage.h:PoiseTune, src/space/animals.h:Animals_HitEvent, "#1215", "#1217", "#1218", "#1776"]
paths: [src/space/combat.cpp, src/space/combat.h, src/space/damage.cpp, src/space/damage.h]
confidence: code-verified
supersedes: [lighting.inv-player-damage-entry]
verified: 2026-12-22 24aa82a6 kb-factcheck-5495
status: reviewed
---
**One event.** Every hit is a `DamageEvent` (combat.h): amount, kind (`Melee, Bite, Projectile, Other`), source, knockback, type, status, poise, heavy / back / front flags, `parryable`, `hitWindow` (0.15 s, GUESS), `crit`, and a second component `extraAmount` / `extraType` (#3368, added elemental damage).

**Entry for hits on players.** `Combat_Damage(PlayerSession&, e)` forwards to `Combat_DamageFor(SurvivalState&, Player&, e)`, which servers and some traps call directly. An attack that subtracts health itself skips block, parry, dodge, armour, poise and knockback. Creatures take hits through `Animals_HitEvent`.

**Order inside `Combat_DamageFor`:**
1. Nothing happens if the target is dead, invulnerable or `amount <= 0`.
2. Dodge (`Combat4_On`): during dodge invulnerability a hit with `kind != Other` passes. A hit the host held for a parry (#3685) is judged later: invulnerable at the strike or at the judging time passes, after the parry check.
3. Parry (`Combat4_On`): `parryable`, not `Other`, facing the source, parry window overlapping `[t - hitWindow, t]` (`t` is now; for a held hit, the judging time, strike + the round trip capped at 150 ms): stopped whole, no stamina; one per tap.
4. Block: facing and blocking, the shield's share comes off both components and knockback is x0.4; 1.5 stamina per point stopped (scaled by armour load and skills). Too little stamina: guard breaks, hit lands whole. A held hit also takes a block that was up, facing it, at the strike (`Combat_DefenceNow`); stamina is checked and charged at the judging time.
5. `Combat1_On`: Energy x2 in water, `Damage_ApplyEvent`, then `Status_Apply(Status_FromHit(..))`.
6. `Combat3_On`: poise damage (`e.poise`, else total amount x 2.5; a block reduces it).
7. Health drops; `killed` at 0 (`Survival_Update` handles the death).
8. Knockback goes to `Player::pendingPush`, away from the source plus a 2 m/s lift (not in fly mode).

**Damage formula (damage.h).** Types Blunt, Slash, Pierce, Heat, Cold, Energy; resistances -1..1 (below 0: weakness). Each component is resisted on its own type, the two are summed, flat armour is subtracted once, and the floor is 10 % of the raw sum (user ruling, decisions.md "Combat: armour once"). Creatures: `animals.cpp:TypedAmount`; the Armoured elite factor and Shielded barrier apply after it.

**Status.** Burn 3/s for 4 s (water puts it out). Chill -30 % speed for 3 s, 3 stacks freeze 1 s. Bleed 2/s for 6 s per stack, up to 3 (slash heavies, back hits). Poison 1.5/s for 10 s, ignores armour (bites). Shock interrupts a wind-up.

**Poise (`PoiseTune`).** Stagger 1 s (2 s after a parry), next hit x1.5, player stagger 0.6 s, no wear for 1.5 s after a stagger. Heavy and two-handed wind-ups have hyper-armour.

**Crits (#3356)** come from `crit_chance` / `crit_dmg` affixes, a 5 % knife base (`kKnifeBaseCrit`) and skill stats (`SkillPlay_CritStatsOf`); a keystone can also force a back-hit crit (`SkillPlay_ApplyKeystoneHit`). They are rolled where the event is built, not in `Combat_DamageFor`: melee.cpp `Weapon_HitEvent` (host), animals.cpp `MeleeFrame` (local), ranged.cpp `ShotDamage`. A crit multiplies both components by 1.5 + bonus. A joined client's prediction never rolls (`Crit_RollAuthoritative`). Tests seed with `Crit_Seed`.

**Death.** `Combat_OnDeathFor`: peaceful, tools wear a tenth; easy and normal also lose a tenth of the total carried of each resource kind (inventory plus every held pack), rounded down to whole units; hard (or the death_drops grave setting) makes a grave. Others may loot it after 15 min, never inside the owner team's claim.

**Tests:** scenarios `combat/damage-types`, `combat/poise`, `combat/parry-dodge`; unit suites `Damage`, `Poise`, `Combat`. Switches: `RAYLIBGAME_COMBAT1/3/4=0`. Adding a `DamageEvent` field: check `lighting.contract-multiplayer`.
