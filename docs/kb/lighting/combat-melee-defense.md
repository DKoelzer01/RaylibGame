---
id: lighting.combat-melee-defense
title: Melee phases, weapon classes, parry, dodge and shields
kind: subsystem
area: lighting
topics: [combat, melee, parry, stamina, weapons]
sources: [src/space/combat.cpp:Combat_DamageFor, src/space/melee.h:Melee_Step, src/space/melee.h:Weapon_ClassOf, src/space/melee.h:Weapon_BaseDamage, src/space/defense.h:Parry_InWindow, src/space/defense.h:Shield_Of, src/engine/playerinput.cpp, "#1216", "#1218", "#1776", "docs/notes/decisions.md Rulings 2026-11-24 Combat", "resources/data/shield_classes.txt"]
paths: [src/space/melee.cpp, src/space/melee.h, src/space/defense.cpp, src/space/defense.h, src/space/animals.cpp, resources/data/shield_classes.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-factcheck
status: reviewed
---
**Melee (melee.h, #1216).** A swing has phases WindUp, Hit, Recovery, timed on the 60 Hz sim clock. `Melee_Step` advances it; `Melee_SweepCapsule` finds what the arc touches. melee.h is pure logic; animals.cpp drives it for the player's swings, spar.cpp for sparring bots.
- Heavy attack: wind-up x1.6, damage x1.8, poise x2, stamina x1.7.
- A follow-up can chain from 1/3 of the recovery.
- Soft lock-on: `Act::LockOn` (default middle mouse, `playerinput.cpp`) takes the creature nearest the view's centre within `kLockConeDeg` and `kLockRange` (12 m); again lets go; dropped past `kLockKeep` (16 m). `Animals_LockOnView` eases the view; `Animals_LockOn` only returns the locked id.

**Weapons.** `WeaponClass {Tools, Knife, Sword, Axe, Mace, Spear, TwoHanded}`. `Weapon_ClassOf(itemId)`, `Weapon_TypeOf`, `Weapon_BaseDamage(itemId, data)`: hands 2; a tool 3 + 3 x tier; a composed weapon from its parts. `Weapon_TimeScale` = (weight ratio)^0.35 clamped to 0.85-1.2 (GUESS), then divided by 1 + the atk_speed affix. `Weapon_GemEffect` (rows in `resources/data/gems.txt`): ruby burn, sapphire chill, amethyst shock, peridot poison, obsidian bleed (the first status gem wins), quartz x1.5 poise. `Weapon_AddedDamage` (#3368): the copy's add_heat / add_cold / add_energy affix as flat points per light hit; `Weapon_HitEvent` and the player's own swing (`MeleeFrame` in animals.cpp) put it in the `DamageEvent`'s second component (x1.8 on a heavy); a bow or sling copy reads the `ranged` rows (`Gear_ModsOf("ranged", data)`) and `Ranged_MakeShot` puts the result on the shot (#3386). `Weapon_HitEvent` builds the `DamageEvent`.

**Defence (defense.h, #1218).**
- Stamina 100; sprinting costs 8/s. Dodge: 0.45 s, 3 m, 0.2 s invulnerable, 20 stamina, on the ground only. Out of stamina: winded 1.5 s (no heavies, no dodge, walk x0.7).
- Shields (`Shield_Of`): buckler stops 55 % within +-45 degrees; round (any other shield item) 75 %, +-60; tower 95 %, +-75, walk x0.7. Parry window = `DefenseTune::kParryBaseWindow` (0.22 s) x the multiplier in `resources/data/shield_classes.txt` (buckler 2.5, round 1.5, tower 0: block only; a `grace` row sets the missed-tap grace); stops, arc and raised walk are constants in defense.cpp. A block costs 1.5 stamina per health point stopped (`kBlockCostPerDamage`, combat.cpp). Taps within 1 s of the last shrink the window (x0.6 each, floor 0.4); skills scale window, stops and cost. All GUESS.
- Parry (ruling 2026-11-24, #1776): an RMB tap parries, holding blocks. The test is in `Combat_DamageFor`: the tap's window (the shield's) must overlap the attack's live span `[t - hitWindow, t]`, facing it (`lighting.combat-damage`); `Parry_InWindow(blockStartedAt, now, shield)` is the plain window helper. A parried hit (projectiles too) does no damage and costs no stamina; a parried melee attacker staggers 2 s, except a `parryResist` creature, which only loses a third of its poise. The window shows as a draining bar (`StatusBar_Active("parry")`).
- `DoubleTap` detects the dodge input.

**A/B switches:** `RAYLIBGAME_COMBAT2=0` (the old one-click hit, no lock-on), `RAYLIBGAME_COMBAT4=0` (no parry, dodge, sprint cost or winded state; the wooden shield as before).

**Tests.** `combat/melee` (contact lands inside the hit window; lock-on toggles), `combat/parry-dodge` (parried vs blocked by timing; the PARRY bar), `combat/weapons-composed` (a crafted bronze sword fights as `WeaponClass::Sword`), `combat/poise`. Unit: `Defense.Shields`, `Defense.ParryWindow`, `Defense.DoubleTap`, the `Melee.*` tests in melee.cpp (`lighting.test-map-unit-tests-combat`).

**Do not:** time a phase with wall time or frame time; melee runs on `SimTime()`.
