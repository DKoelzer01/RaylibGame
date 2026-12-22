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
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
**One event type.** Every hit is a `DamageEvent` (combat.h): `amount`, `kind {Melee, Bite, Projectile, Other}`, `hasSource` + `source` (world `DVec3`), `knockback`, `sourceId`, `type`, `status`, `poise`, `faction`, `parryable`, `hitWindow` (0.15 s, GUESS), `heavy`, `fromBehind`, `fromFront`, and (#3368) the optional second component `extraAmount` / `extraType` (added elemental damage; 0 = none, no status of its own). `Damage_ApplyEvent` is described under "Two-part hits"; a block takes the same share off both, poise damage defaults to their sum, `dealt` is the sum.

**Invariant: one entry for hits on players.** `Combat_Damage(PlayerSession&, const DamageEvent&)` is the only way a hit lands on a player; it forwards to `Combat_DamageFor(SurvivalState&, Player&, e)`, which a server calls for remote players. Nothing else lowers a player's health for an attack. A hazard that skips it ignores shields and armour, cannot be parried or dodged, never staggers, and gives no knockback. Creatures take hits through `Animals_HitEvent(index, e, dealtOut)`. Drains that are not attacks (air, hunger) are survival's.

**Step order inside `Combat_DamageFor` (read on staging):**
1. Return unchanged if the target is dead, invulnerable (creative) or `amount <= 0`.
2. Dodge: with invulnerability time left and `kind != Other`, the hit passes (`dodged`).
3. Parry: `parryable`, `kind != Other`, facing the source inside the shield's arc, and the tap's window overlapping `[t - hitWindow, t]` on `SimTime()`: stopped whole, no stamina cost (`parried`); one parry per tap.
4. Block: while blocking and facing, the shield's share is taken off BOTH components (`stopped = (amount + extra) x share`) and knockback is x0.4, for 1.5 stamina per point stopped (`kBlockCostPerDamage` x `staminaScale`); without the stamina the guard breaks and the hit lands whole.
5. `Combat1_On()`: energy x2 in water, then `Damage_ApplyEvent` (see "Two-part hits" below), then `Status_Apply(Status_FromHit(...))`.
6. `Combat3_On()`: poise damage (`e.poise`, else amount x 2.5; reduced by a block); a break sets `staggered`.
7. Health is lowered; `killed` is set when it reaches 0 (the death itself happens in `Survival_Update`'s next step, then `Combat_OnDeath`).
8. Knockback goes into `Player::pendingPush`, away from the source plus a 2 m/s lift.

`DamageResult`: `dealt`, `blocked`, `guardBroken`, `killed`, `staggered`, `parried`, `dodged`.

**Types and resistances (damage.h, #1215).** Blunt, Slash, Pierce, Heat, Cold, Energy. Dealt = amount x (1 - resistance[type]) - flat armour, never less than 10 % of the amount (`StatusTune::kMinDamageShare`). Resistances run -1..1 (below 0 is a weakness).

**Status effects.** Burn 3/s for 4 s, water puts it out. Chill -30 % move and attack speed for 3 s; 3 stacks freeze for 1 s. Bleed 2/s for 6 s per stack, up to 3 (slash heavies and back hits). Poison 1.5/s for 10 s, ignores armour, a herb cures it (bites). Shock interrupts a wind-up for one step. Functions: `Status_FromHit`, `Status_Apply`, `Status_Step`, `Status_SpeedFactor`, `Status_CurePoison`.

**Poise (#1217, `PoiseTune`).** Stagger 1 s (2 s after a parry), x1.5 damage on the next hit, regen after 2 s unhit over 3 s, player stagger 0.6 s, no poise wear for 1.5 s after a stagger (GUESS). `Poise_CreatureMax` = 5 + 0.4 x health; `Poise_PlayerMax` = 15 + 4.5 x armour. Heavy and two-handed wind-ups have hyper-armour.

**Death and graves.** Peaceful: tools wear a tenth; normal: also a tenth of each resource stack; hard: a grave holds everything. Graves open to others after 15 min (`kGraveOpenToAllSeconds`) and decay after 14 days (`kGraveDecaySeconds`). Saved by `Combat_Save` / `Combat_LoadLine`.

**Hit feel.** `Combat_ShakeCamera`, `Combat_HitStop`: the local view only.

**Damage numbers (#3388, #3473).** `damagenumbers.cpp`: a ring of 64, spawned body-local and drawn through the body's pose. A joined client's melee prediction never rolls a crit (`Crit_RollAuthoritative(e, stats, predicted)`; the server rolls). `DamageNumbers_Taken(bodyNetId, playerLocal, ..)` is body-local (from `Player::bodyLocal`), never a world point. `DamageNumbers_Update` runs every frame in main.cpp; with `settings.damageNumbers` off nothing spawns.

**Switches:** `RAYLIBGAME_COMBAT1=0`, `RAYLIBGAME_COMBAT3=0`, `RAYLIBGAME_COMBAT4=0` (`lighting.switch-combat-steps`).

**Tests:** `combat/damage-types`, `combat/poise`, `combat/parry-dodge`; unit suites `Damage`, `Poise`, `Combat` (`lighting.test-map-unit-tests-combat`).

**In a spec:** build a `DamageEvent` (`type`, `kind`, `source`, `parryable`) and call `Combat_Damage`. **Do not:** subtract health directly; add a `DamageEvent` field without checking the messages that carry hits (`lighting.contract-multiplayer`).

**Two-part hits (user ruling 2026-12-10, #3475, PR #3565).** `damage.cpp:Damage_ApplyEvent`: with `extra <= 0` it returns exactly `Damage_Apply` (single-part hits unchanged). Otherwise each part goes through `Damage_ResistedPart` (amount x (1 - clamp(res.r[type], -1, 1)), no armour, no floor), the two are SUMMED, flat `res.armour` is subtracted ONCE from the sum (skipped for `ignoresArmour`, e.g. poison) and the floor is max((amount + extra) x `kMinDamageShare` (0.10, damage.h), afterArmour) on the total. Creatures take the same path through `animals.cpp:TypedAmount` (Armoured x0.7 and the Shielded barrier come after the total). Rulings: decisions.md "Combat: armour once".

**Crits are rolled once per hit event, on the server (#3356).** Crits exist only as affix stats (`crit_chance`, `crit_dmg` rows in `affixes.txt`) plus a 5 % base on knives (`kKnifeBaseCrit`, melee.h). `Crit_Roll(DamageEvent&, CritStats[, state])` runs where the event is built, NOT in `Combat_DamageFor`: the local melee sweep (`MeleeFrame`), the host `Weapon_HitEvent` (melee.cpp, heavy included, with the joined player skill crit) and `ShotDamage` (ranged.cpp; `ProjSpawn`/`ProjHit` carry critChance/critBonus from `Ranged_MakeShot` via `Weapon_CritStats`). A crit multiplies amount and extraAmount by `kCritBaseMultiplier` (1.5) + crit_dmg, sets `DamageEvent::crit`, leaves poise alone. `Crit_RollAuthoritative(e, stats, predicted)` returns false without touching e when predicted (a joined client number prediction). chance <= 0 returns false without advancing the generator; the 2-arg form uses a shared LCG reseeded in `Animals_Reset` (`Crit_Seed(0x5eed1234)`), so tests use `Crit_Seed` or the 3-arg form. Adding a live affix row changes `Gear_EligibleIds` and the live count in the gear tests. Combat XP: `lighting.combat-skills`.
