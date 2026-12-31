---
id: lighting.recipe-combat-test-setup
title: Recipes for combat unit tests
kind: recipe
area: lighting
topics: [unit-tests, combat, recipes]
sources: [src/space/skillplay.cpp, src/space/hostserver.cpp, src/space/skills.cpp, "#367"]
paths: [src/space/combat.cpp, src/space/skillplay.cpp, src/space/hostserver.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 d5cae55e
status: draft
---

# Recipes for combat unit tests

How to set up the pieces a Tier 1 combat test touches: the held weapon, stagger and
parry state, the camera, and the animal-hit path. Code-verified against the tree at
d5cae55e; every number below carries its unit.

## Weapon mass in Combat_Step

src/space/combat.cpp:Combat_Step reads the held weapon straight from the grid:
`grid()[Inventory::kGrid + hotbar.selected]` — the hotbar cell at index `selected`
(the hotbar starts at cell `Inventory::kGrid`). A copy counts as a weapon only when
its class role is `weapon` or `both`; then `Composed_Stats(id, data).weight` (kg) is
the weapon mass (src/engine/composed.h:ComposedStats::weight, kg).

Inventory layout (src/engine/inventory.h:Inventory): `kGrid = 50` cells (10 columns
x 5 rows, the main bag), `kHotbar = 10` cells, `kOffHand = 60` (the slot right after
the hotbar: kSlots = kGrid + kHotbar), `kCells = 61` slots in all.

Bare hands have no item and no spec damage: `Weapon_BaseDamage("", "") == 2.0`
(src/space/melee.cpp:Weapon_BaseDamage, points).

Weapon poise damage of the per-class base specs `kWeapons`
(src/space/melee.cpp:kWeapons, points of poise per light hit):

| class      | poise |
|------------|-------|
| tools      | 5     |
| knife      | 5     |
| sword      | 10    |
| axe        | 14    |
| mace       | 20    |
| spear      | 10    |
| two-handed | 30    |

A heavy swing multiplies the spec's poise by `MeleeTune::kHeavyPoise`
(src/space/melee.cpp:Melee_Poise); the table above is the light value.

## Stagger and parry state

The player's stagger ceiling scales with worn armour:
`Poise_PlayerMax = 15 + 4.5 x max(0, armour)` points
(src/space/damage.cpp:Poise_PlayerMax). Attack poise scales the same way on the
attacker side: `kAttackPoisePerDamage = 2.5` points of poise per point of damage
(src/space/damage.h:kAttackPoisePerDamage). In combat.cpp a hit without its own
poise costs `(amount + extraAmount) x 2.5` against
`Poise_PlayerMax(sv.resist.armour) + sv.armourPoise` (the worn set's poise, added by
`Combat_RefreshArmour`, src/space/combat.cpp:Combat_Step); with the
`light_stagger_immune` skill flag (#3433, src/space/skills.cpp) a light hit is
clamped below a stagger instead.

A fresh `PlayerSession` (src/space/survival.h:PlayerSession) starts with:
- `survival.staggers = 0` (times staggered so far),
- `rmbDownAt = -1e9` and `parryStartedAt = -1e9` (seconds, the raylib time clock:
  "never pressed" is a far-past timestamp, not a zero),
- `shieldStops = 0.75` (fraction of a hit stopped by blocking),
- `shieldParryWindow = 0.15 s` (the window at the shield raise in which a hit is
  parried rather than blocked).

`Armour_Totals` (src/space/armour.cpp:Armour_Totals) reads an `ArmourWorn` with its
slots' defaults (empty ids): empty slots are skipped, so a test can call it with no
data load and get zero totals.

## Camera in tests

`Player::applyToCamera` (src/engine/player.cpp:Player::applyToCamera) rewrites
`camera.position`, `camera.target` and `camera.up` every frame — but returns early
in `flyMode`. The main loop (src/space/main.cpp) skips the call while
`gScenarioCamera` (src/space/scenario.h:gScenarioCamera) is set, so a scripted
scenario's camera is not overwritten; `Combat_ShakeCamera`
(src/space/combat.cpp:Combat_ShakeCamera) still runs on the same line either way.

## Recipe: hitting an animal (OnAnimalHit)

Model: `TEST(HostMelee, TheHitCooldownIsPerCreature)`
(src/space/hostserver.cpp:HostMelee.TheHitCooldownIsPerCreature). Steps:

1. Load the skill tables: `Skills_Load("resources/data/skills.txt")`
   (src/space/skills.cpp:Skills_Load).
2. Write the animal lines into a scratch file (`UnitTest::ScratchFile()`,
   tests/unit/unit_helpers.h:UnitTest::ScratchFile) and parse them token by token
   with `Animals_LoadLine`, e.g. two thornbacks:
   `"animal thornback earth 1 2 3 0 500 1 0 0 0"` / `"animal_id 7134331"` and the
   same at the next cell / `"animal_id 7134332"` (500 = health, the animals sit at
   cells 3 and 4 of the earth body).
3. Build a planet body the remote stands on:
   `Planetoid body("earth", DVec3{0, 0, 0}, Vector3{0, 0, 0}, 1.0f, 7u, 20.0f)`
   (radius 20 m) and set `remotes[id].player.nearest = &body`.
4. Put the player within reach: the gate is `kAnimalReach = 4.5 m`
   (src/space/hostserver.cpp, host-side constant; #1108 also rewinds up to
   `kHitRewind = 0.2 s`), and the hit is checked at the remote's local position
   (`body.toLocalD(player.position).toFloat()`).
5. Seed the per-creature cooldown map `lastAnimalHit[{session, netId}]` with
   `GetTime() - 1000.0` (s): the cooldown is `kAnimalHitCooldown = 0.25 s` per
   creature, and `GetTime()`'s epoch differs per platform, so "hit long ago" is a
   relative seed.
6. Call `OnAnimalHit(UnitTest::FieldOnlyScene(), id, netId)`
   (src/space/hostserver.cpp:OnAnimalHit) — the field-only scene for code that only
   reads plain fields (tests/unit/unit_helpers.h:UnitTest::FieldOnlyScene).
7. Assert on the counters (`animalHits`, `animalHitsRefused`), then clean up:
   `remotes.erase(id)`, `sessions.pop_back()`, `Animals_Despawn(netId)` for each,
   and erase the seeded `lastAnimalHit` entries.

## Recipe: keystone conditions (SkillPlay_ApplyKeystoneHit)

`SkillPlay_ApplyKeystoneHit` (src/space/skillplay.cpp:SkillPlay_ApplyKeystoneHit,
last arguments `airborneOrDodged`, `fromFront`) applies the slotted perks to a
`DamageEvent`:

- `bleed_on_hit`: sets `e.status = Bleed` when it is `StatusKind::None`;
  `poison_on_knife`: sets `e.status = Poison` likewise, only when the held item's
  weapon skill is `knives_unarmed`.
- `low_health_dmg`: scales `e.amount` when the target's health fraction is below
  0.30 (else `not_low_health_dmg` scales it).
- `half_health_dmg`: scales when the target's health fraction is below 0.50.
- `armoured_dmg`: scales when the target's flat armour is above 0.
- `berserk_dmg`: scales with the player's missing health (half of the stat's part
  above 1 at no health left).
- `after_dodge_dmg`: scales when `airborneOrDodged`.
- `grounded_light_dmg` (#3433, Dragoon): scales when grounded — not `airborneOrDodged`
  — and not heavy.
- `front_dmg`: scales when `fromFront`.
- `backhit_crit` (#3433, Assassin): when the hit came from behind and is not already
  a crit, scales both `e.amount` and `e.extraAmount` by
  `kCritBaseMultiplier + max(crit_dmg - 1, 0)` (base multiplier 1.5,
  src/space/combat.h:kCritBaseMultiplier; the stat's part above 1) and sets
  `e.crit`; poise is left alone.

## Recipe: skill tables in memory

`Skills_LoadText(text)` (src/space/skills.cpp:Skills_LoadText) parses the tables
(`skill`, `xp`, `perk`, `needs`, `effect`, `ability`, `kind`, `family`,
`ability_def`, `legacy_skill`, `legacy_perk` lines) from an in-memory string; tests
pass `R"(...)"` raw strings. `Skills_Load(path)` (src/space/skills.cpp:Skills_Load)
reads the same format from a file and delegates to `Skills_LoadText`.

## Recipe: dropping a stack at the feet (Combat_Drop)

`Combat_Drop(PlayerSession&, const InvSlot&)` (src/space/combat.cpp:Combat_Drop) returns
false for an empty stack or no `player.nearest`. With the default
`gNetRole == NetRole::Offline` it calls `Combat_DropFor` at the body-local feet (a client
sends a request instead). A drop within `kDropMerge` (1 m) of an unarmed dropped pile of
the same owner joins it. Setup: a stack `Planetoid` (as in the src/space/cavegas.cpp unit
tests), `player.nearest = &body`, `player.position`. Check with `Combat_DroppedPiles()`
and `Combat_TakePileNear(body name, local, radius, out)`; clean up with `Combat_Reset()`.
