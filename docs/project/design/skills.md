# Skills (use-based XP, long trees, keystone loadouts)

State: Building for the first slices (8 skills with short trees shipped: #883, #919, #920); the overhaul below is
Designed (2026-12-09). Area: lighting for the combat skills, progression for gathering and crafting, ui-ux for the
Skills tab; route through the coordinator.
Tracking: #167 (skills: use-based XP and perk trees); feeds #3329 (rarity odds use the combat level).

Sources (2026-12-09):
- The user's rulings in the session of 2026-12-09, recorded on #167 (six comments) and in docs/notes/decisions.md
  "Gear, skills and endgame (user, 2026-12-09)"; the 2026-11-18 skills rulings (skills.txt header)
- Drafts with every node: Z:\claude-media\notes\skills\2026-12-09-skills-overhaul.md (framework),
  2026-12-09-combat-trees-draft.md (9 combat trees), 2026-12-09-noncombat-trees-draft.md (gathering, crafting, movement)

## What it is
Like Icarus, but with longer trees and a grind that stays relevant all game. Skills level by doing; each level gives a
point in that skill's tree. Skills never gate tech: tiers and quests gate what can be built, skills make you better at it.
Endgame combat stays hard and rewarding, and build choices (keystones, gear, weapon families) make play styles differ.

## Design
### XP and levels
- RuneScape XP curve: XP to level L = floor(1/4 x sum over n = 1..L-1 of floor(n + 300 x 2^(n/7))). Level 50 =
  101,333 XP; 92 = 6.5M (half of 99); 99 = 13,034,431. Level 99 is a soft max: levelling goes on without end.
- Pace: 60-100 hours of focused play to 99 in one skill; the existing XP-rate world setting speeds it up.
- XP scales with the target's tier and the difficulty, not the action count (GUESS: x1.8 a creature tier, elites x3,
  challenge tier bonus; targets more than 2 tiers below your gear give 10%). Gathering XP by the resource's tier.
- Death keeps costing some XP toward the next level (2026-11-18 rule).

### Trees
- Six tiers, open at skill level 1, 15, 30, 50, 75, 99 (tier 1 at level 1, so points can always be spent).
- Rank budget: each tier holds more ranks than the points earned while it is the newest open tier (GUESS ~25, 25, 35,
  40, 40, 10 ranks; ~175 finite ranks a tree, ~75 still open at 99), so you choose what to stack, can keep stacking
  early perks later, and late levels have a place to go.
- Tiers 1-3: passive stats and weapon-family moves. Tiers 4-6: keystones (an upside and a real drawback) and abilities.
  Level 99 opens the skill's signature capstone and a cosmetic mark.
- Past 99: each level gives a point for infinite perks with greatly diminished returns: bonus = max x (1 - 0.97^n)
  (GUESS), several per skill; the XP cost also doubles every 7 levels.
- Synergy perks need two skills at 30+ (e.g. spear and shield). Built (#3362): Phalanx (Polearms + Shields), Juggernaut
  (Blunt + Armour), Skirmisher (Knives and Unarmed + Thrown), Riposte (Blades + Shields: after a parry the next blade hit
  within 2 s does +25%, one hit uses it up, judged on the host; the pair and effect are the Planner's call), `synergy` rows
  in skills.txt, no point cost, numbers GUESS.
- Abilities cost stamina (or power) and have a cooldown; one per held weapon, bound from the family's learned abilities.
- Respec: the craftable item (2026-11-18), refunding points inside one skill.

### Choice cost: uncapped + loadout
- XP and perks are uncapped (one character can learn everything over time), but keystones work only while slotted.
- Two pools: a combat loadout and a work loadout; each has 2 slots plus 1 for each skill at 99 in its group, no maximum.
  At most one keystone per skill family. Swapped at a camp, bed or bench, never mid-fight.
- Gear can add a perk rank (Epic+) or count a keystone as slotted (an Ancient implicit) (design/gear-rarity.md).

### The skills (23)
- Combat, by weapon family: Blades, Blunt, Polearms, Knives and Unarmed, Shields, Armour (light, medium, heavy
  branches), Bows, Firearms, Thrown, and Arcane (spell damage, #3675; one skill for now, its tree with #2407). **Combat level** = the sum of the combat skill
  levels; it raises loot rarity odds (#3329).
- Gathering: Excavation (Mining and Digging merged; existing XP and perks map into it), Woodcutting, Foraging, Farming,
  Fishing (new), Husbandry (new: taming, breeding, a companion).
- Crafting: Smithing (new: anvil quality, salvage, reforging costs, sockets), Cooking (new), Alchemy (new; coordinate
  with progression's magic crafting), Building, Engineering (new: machine speed and power, never gates a machine). The save stores each machine's placer (the placing player's uuid, ` placer <uuid>` tag); machines from old saves or scripted placement load with an empty placer.
- Movement and survival: Athletics, Survival, Piloting (new; coordinate with space).
- Example keystones (all in the drafts): Blades Duellist (parries refund all stamina; plain blocks give no protection) or
  Reaver (heavies bleed and heal; no parry); Excavation Vein Miner (breaks a whole vein; wear x3, stamina x2) or Surgeon;
  Smithing Masterwork (quality above the 130% cap, 140% GUESS; double the strikes) or Mass Forge.

### Endgame scaling (with design/endgame.md)
- Enemies scale by place (planet < moon < ring, depth, POI tier, elites), plus endless challenge tiers inside trials.
- Per-player scaling, full (GW2-style): outside high-tier POIs a player's damage dealt and taken is scaled to a matched
  player for their own combat level and gear, so a low-level friend can join late, take part and earn loot. A POI's
  tier is a floor: high-tier POIs stay deadly. The server owns the scaling numbers.

## Build order (one PR each; combat first, then every other tree)
1. Framework: six tiers, keystone pools and slots, infinite perks, the RuneScape curve, target-tier XP; skills.txt format
   additions; save migration (Mining + Digging -> Excavation).
2. Melee and defence skills (Blades, Blunt, Polearms, Knives and Unarmed, Shields, Armour), their XP events, combat level.
3. Ranged skills (Bows, Firearms, Thrown; with #1221).
4. Per-player scaling and per-player loot (with #3329 slice 2).
5. Challenge tiers (trials, design/endgame.md).
6. Gathering and crafting trees, new skills (Fishing, Husbandry, Smithing, Cooking, Alchemy, Engineering, Piloting).
7. Synergy perks; Magic schools with #1001.

## Built: the Smithing tree, tiers 1-3 (#3361 slice 2)
Quality cap (Steady Hand, Fine Work: up to +15, never past 130; no effect from level 25), anvil repair (Careful Mending,
Master Mender: up to +25% of durability on top of half) and metal saved (Bar Saver, Thrifty Smith: up to 25% chance a
forged head keeps one unit). All numbers GUESS. The host computes them for a joined smith; no save or protocol change. The
keystones (Masterwork, Mass Forge) are not built.

## Built: slice 1, the framework (#167)
What the code does (src/space/skills.h/.cpp, resources/data/skills.txt), where it settles the design:
- Curve: the RuneScape table above, cached to level 500 and summed beyond (no cap). Level 1 is 0 XP, so a skill with no XP is
  level 1; points = level (level 1 already gives one), floored at 0 for a migrated over-spent tree.
- Tiers: `perk` lines carry tier 1-6 (open at 1, 15, 30, 50, 75, 99) and a max rank. `kind <perk> <passive|keystone|ability|
  capstone|infinite>`, `family <perk> <id>` (keystone family; default the skill). An infinite perk opens at level 100, has no
  rank cap and its `effect` value is the max bonus: bonus = max x (1 - 0.97^rank).
- Skill group: `skill <id> "<name>" [combat|work]` (default work). The loadout of a keystone follows its skill's group.
- Loadouts: slots = 2 + one per skill of that group at 99. A keystone works only while slotted; one keystone per family across
  both loadouts. Capstones are not slot-gated (GUESS: the signature perk at 99 is always on). Saved as `keystone_slot
  <combat|work> <perk>` lines. Joined (#3377): the server's SkillState text already carries the `keystone_slot` lines (the
  client runs `Skills_ValidateSlots` on it); a click on Slot or Unslot sends `SkillSlot` (NetMsg 65, kNetProtocol 96) and the
  host decides with `Skills_ApplySlot` (swap range at the remote player's feet, then the slot rules) and answers with a
  SkillState. A refusal is a chat line. Test: scenario `net/skill-slot`.
- Retraining joined (#5648): the client sends `SkillSpend` with `retrain:<skill id>`; the host runs `Skills_Retrain` (one manual
  from the inventory it keeps, nothing with no points spent) and answers with SkillState and InventoryDelta. Same test.
- Swap rule: `Skills_SwapBlocked()` reads the hook `gSkillNearestStation` (m to the nearest crafting station, bed or camp;
  within `kSkillSwapRange` = 4 m allows a swap). `SkillPlay_Init` sets the hook (#3376): `SkillPlay_Step` scans the plots of
  every body 4 times a second for the nearest Campfire, Bed, ResearchTable, Furnace, Kiln or Anvil (`SkillPlay_IsStationPart`,
  `SkillPlay_StationDistance`) and the hook returns that cached distance, -1 when none. GUESS: the part list (the game has no
  crafting bench part; crafting is by hand), so the set is a design call. Test: scenario `skills/swap-station`.
- Combat level: `Skills_CombatLevel` = the sum of the levels of the group-combat skills (an unstarted one counts 1). Six
  combat skills exist since slice 2A (below).
- Excavation: Mining and Digging are one skill. `legacy_skill <old> <new>` and `legacy_perk <old> <new>` lines in skills.txt
  map old save lines when they are read: XP of the old skills is summed, perk ids did not change so learnt perks carry over.
  No save version bump (the skill lines are read by name).
- The Skills tab shows six tier rows and a Loadouts section (a list).

## Built: slice 2A, melee and defence skills (#3358)
Skills `blades`, `blunt`, `polearms`, `knives_unarmed`, `shields`, `armour` (group combat) with the tier 1-3 nodes of the
draft that a stat hook can carry today; keystones, abilities and capstones (tiers 4-6) and every node needing a hook that
does not exist are slice B. All numbers GUESS.
- Weapon family to skill: `Skills_WeaponSkill(itemId)` from `Weapon_ClassOf`: sword, axe, greatsword -> Blades; mace,
  hammer, club, maul -> Blunt; spear -> Polearms; knife, dagger and bare hands -> Knives and Unarmed; other tools none.
- XP events through the existing `gSkillEvent` -> `Skills_Event` path (`SkillPlay_MeleeHitXp`, `SkillPlay_DefendXp`): a landed
  melee hit pays `hit_<skill>` (4); a block `block` (3) and a parry `parry` (6) pay Shields; a hit taken while the flat armour
  is above 0 pays `armour_hit_<light|medium|heavy>` (4, 5, 6) by the worn set's load class (`LoadClass_Name`), so the three
  branches are one skill. Melee and ranged hits of a joined player are paid and perked by the host (see "Joined players" below); a joined player's blocks, parries and armour hits are not counted yet.
- **By damage (user, 2026-12-10, #3477; melee and ranged alike, all numbers GUESS):** a fight pays `SkillPlay_MeleeXp x kFightHits`
  (5). A hit pays `hit_<skill>` with n = that x `kHitShare` (0.6) x min(1, damage dealt / max health), the damage counted only
  up to the creature's remaining health (overkill pays nothing extra); the kill pays `kill_<skill>` (melee too, 6) with n =
  that x (1 - kHitShare). The hit share paid per creature is capped at `kHitShare` (`Animal::xpPaid`), so healing or
  Vampiric creatures cannot be farmed; chip damage on a penned animal pays almost nothing. Host and local paths share
  `SkillPlay_HitEvents`.
- Scaling: `Skills_CombatXpScale(targetTier, gearTier, elite)` = 1.8^(tier-1), x3 elite, x0.1 when the target is more than 2
  tiers below the gear. The creature tier is `Creature_Tier(species, maxHealth)` (`creature_tiers.txt`, #3355; an unlisted
  species falls back to its max-health band `Skills_CreatureTier`: <=15, 30, 50, 80, above) and `Animal::elite` passes the
  x3 flag (`SkillPlay_MeleeXp`); the gear tier is the held weapon's light-hit damage band
  (`Skills_WeaponTier`: <5, 8, 12, 18, above), and a hit taken is tiered by its damage (`Skills_DamageTier`, no low-tier cap).
- Stat hooks (one each): melee `<skill>_<damage|poise|stamina|speed|reach|arc>` (animals.cpp `MeleeFrame`, via
  `SkillPlay_MeleeStat`); `shields_block` and `shields_parry_window` and `armour_load`, `armour_<class>_load`,
  `armour_<class>_flat` (combat.cpp `Combat_Step`).
- Test: unit `SkillsCombat.*`, `SkillsCombatData.*`; scenario `skills/combat-xp`.

## Built: ranged skills (#3359)
Skills `bows`, `firearms`, `thrown` (group combat; combat level is now the sum of nine). All numbers GUESS.
- Launcher to skill: `Skills_RangedSkill(itemId)` from `Launcher_ForItem` and the launcher class (`Skills_LauncherSkill`): Bow,
  Crossbow -> Bows; Firearm -> Firearms; Thrown (stone, spear) and Sling -> Thrown. A thrown spear pays Thrown, not Polearms.
  Firearms have no item yet (no `class=firearm` row): the skill and tree exist and train once one does.
- Shots carry their launcher (`ProjSpawn::launcher`, `ProjHit::launcher`, set in `Ranged_MakeShot`), so the XP and perks follow
  the weapon that fired, not the item in hand when the shot lands.
- XP (`PlayerShotEvent`, `SkillPlay_RangedHitXp`): a landed creature hit pays `hit_<skill>` (4), a killing hit also
  `kill_<skill>` (6), each x `Skills_CombatXpScale(Skills_CreatureTier(target max health), Skills_WeaponTier(shot damage))`
  (the species' real tier since #3486; #3355). A joined player's ranged XP
  and perks are paid by the host (#3433, "Joined players" below).
- Stat hooks: `<skill>_damage` on both damage parts of the hit (`ApplyShotPerks`), `firearms_poise` on its poise, `bows_draw`
  shortens the draw (`DrawAmount`, Ranged_Frame). Perks: Steady Aim, Quick Draw, Quiver Discipline (Bows); Powder Care, Ball
  Weight (Firearms); Strong Arm, Precision (Thrown).
- Skipped for slice B (#3433), no hook yet: weak-spot damage, projectile range, spread and recoil, reload speed (no firearm
  item and no reload step exist), bleed and root chances, bomb nodes, sling damage, stack size, Power Shot, Javelin Arm
  (Polearms, thrown-spear damage), every tier 4+ node. (Projectile speed, crit chance and damage, and arrow and thrown recovery
  are built: "Cheap stat nodes" below.)
- Test: unit `SkillsCombat.RangedSkillMapping`, `SkillsCombatData.*`, `SkillPlayRanged.*`, `Ranged.*`; scenario `skills/ranged-xp`.

## Built: Cooking (#3361)
- XP (GUESS): 5 per food a campfire finishes, to the player who started the cook (user, 2026-12-22): who put the food on
  a fire that had nobody's, or who set a stopped one going. Relighting pays only the hand-loaded food; food taken back
  stops counting. Belt-fed food and charcoal pay nothing. Host-counted.
- Tiers 1-3 (GUESS): campfire cook speed +10% x3 and +25% (same fuel); cooked food you eat fills +10% x3 and +25%.
- The cook is not saved: food still on the fire at a load pays no XP. A plot in the far summary sim pays none either.
- Not built: upper tiers, keystones.

## Built: Husbandry (#3361 slice 3)
- XP (GUESS): 3 for a feed that turns an unfed animal fed, 5 for collecting wool, milk or eggs. Host and joined players.
- Tiers 1-3 (GUESS): breeding speed +10% x3 and +25%; product yield +10% x3 and +25%. The breeding perk takes its share off
  the feeder's animal's remaining 5-minute wait at the feed (kept in the saved breed time: no save or net change).
- Not built: taming and a companion (no design), XP for a birth (no owner is recorded), upper tiers and keystones.

## Built: upper tiers for the gathering, movement and building trees (#3361 slice 1)
Excavation, Woodcutting, Foraging, Farming, Building, Athletics and Survival have tier 4 and tier 5 passives (15 ranks of 1%;
wear, hunger and cold 10 ranks of 2%) and infinite perks (max 10-20%), only on stats the game already reads. All numbers
GUESS. No keystones, abilities or capstones; no save or protocol change.
- Joined players: hunger, cold and fall_safe perks do not act for them (survival.cpp reads them for the local player only).
- Test: unit `SkillsData.TheOldTreesReachTheUpperTiers`.

## Open questions
- All tree numbers (GUESS) wait on a combat sim and an XP-rate sim (time to 99).
- Alchemy and Piloting trees: confirm with progression and space before building.

## Built: joined players' melee and ranged XP and perks (#3433, PR 1)
- The host keeps each joined player's `SkillState` (`Remote::skills`); `RemoteXp` adds XP and marks it dirty, so it reaches
  their client in the next `MsgSkillState` (a level-up at once). No protocol change.
- Pure helpers over any `SkillState` (skillplay.cpp): `SkillPlay_MeleeStatOf`, `SkillPlay_RangedStatOf`,
  `SkillPlay_ApplyMeleePerks` (damage, poise), `SkillPlay_ApplyShotPerks` (damage on both parts, poise) and
  `SkillPlay_HitEvents` (the `hit_<skill>` and, for a kill by a shot, `kill_<skill>` events); the local hooks use the same ones.
- Melee: `OnAnimalHit` (hostserver.cpp) applies the perks to the server-built `Weapon_HitEvent` and pays the held weapon's skill
  with the species' real tier and the elite flag. Ranged: `RemoteShotEvent` passes the shot's launcher and base damage through
  `gRemoteShotHit` to `Host_RemoteShotHit`, which applies the launcher's perks, lands the hit and pays hit and kill XP. The
  combat level (loot odds, #3425) now grows for a joined player, since `Host_HitCreature` reads their skills.
- Not yet for a joined player: block, parry and armour-hit XP and the shield and armour perks (`Combat_Step` does not run on the
  server), and Quick Draw (the draw is the client's).
- Test: unit `SkillPlayJoined.*`. The net path itself needs GNS (the runner); scenario `net/skill-melee-xp` (a joined player's melee hit raises their blades XP on their client; SKIPs without GNS).

## Built: cheap stat nodes (#3433, PR 2)
The tier 1-3 nodes of the draft whose stat already had a hook point. All numbers GUESS; stat names `<skill>_<what>`.
- Back-hit damage: Backstab (Knives and Unarmed T1, 10 ranks, +4%), `knives_unarmed_backhit`. `SkillPlay_ApplyMeleePerks` multiplies
  the hit when `fromBehind` (the host and the local hit share it).
- Crit chance and damage: Vital Points (Knives T2, 5 ranks, +1% chance), Ambush (Knives T3, 5 ranks, +6% crit damage; the draft's
  "from behind only" is dropped), Shot Placement (Firearms T3, 10 ranks, +0.5% chance). `SkillPlay_CritStatsOf` adds the stat minus 1 to
  the copy's `CritStats` before the roll: melee in `Weapon_HitEvent` (host) and the local melee loop, ranged in `SkillPlay_ApplyShotLaunch`
  (the shot carries it, rolled at the hit).
- Projectile speed: Light Shafts (Bows T2, 4 ranks, +4%), `bows_speed`; scales the shot's velocity as it leaves (`Ranged_MakeShot`
  with the shooter's `SkillState`, local or joined) and the aim arc.
- Recovery: Arrow Saver (Bows T1, 5 ranks, +3%), Recovery (Thrown T1, 5 ranks, +4%); `ProjSpawn::recoverBonus` lowers the kind's break
  chance (`Proj_Breaks`).
- Stamina regen: Balanced (Armour T2, 5 ranks, +2% in medium armour), `armour_medium_stamina_regen` (`Combat_Step`). Local player only:
  `Combat_Step` does not run for a joined player on the server.
- No hook yet, still skipped: knockback (a hit on a creature has none; only player hits read `DamageEvent::knockback`), reload speed
  (no reload step; no firearm item), bleed, noise, dodge, status, wear, poise nodes of the player, and the move nodes.
- Test: unit `SkillPlayExtras.*`, `Projectiles.RecoverBonusLowersBreaks`.
