# Gear rarity and affixes (the loot layer)

State: Slice 1 built and slice 2 (loot rolls, #3352) built (2026-12-09 and 2026-12-10; numbers GUESS): rarity, affix table, stat block hooks, tooltips. Area: lighting (combat and items); the anvil and stations with progression.
Tracking: #3329 (gear rarity and affixes), parent #166 (armour and weapons); #3330 (armour first slice, being reworked to
composed armour); #1446 (per-item instance data), #1449 (composed items), #1613 (anvil forging).

Sources (2026-12-09):
- The user's rulings in the session of 2026-12-09, recorded on #3329 (four comments) and in docs/notes/decisions.md
  "Gear, skills and endgame (user, 2026-12-09)"
- Affix table draft: Z:\claude-media\notes\gear\2026-12-09-affix-table-draft.md (the full table with ranges)
- design/combat-and-gear.md (the composed base layer this builds on)

## What it is
An ARPG / Minecraft Apotheosis-style loot layer over the composed gear: weapons, armour, tools and shields roll a rarity
and random affixes, are salvaged, reforged and socketed. Gear stays tier-gated, never level-gated: the material tier
(T0-T7, the factory ladder) is the item's tier and caps how strong its affixes roll.

## Design
### Two ladders
- **Material tier** (T0 hide/stone .. T7 composite): base stats from the parts and anvil quality (as built for tools),
  and the cap on affix ranges.
- **Rarity**: Common, Uncommon, Rare, Epic, Mythic, Ancient (six, Apotheosis-like). Colours GUESS grey, green, blue,
  purple, orange, red.
- Power curve: a Mythic of tier N is about a Common of tier N+1.5; the factory stays the spine, a great find carries you
  about a tier and a half.

### Affixes
- Count by rarity: Common 0, Uncommon 1, Rare 2, Epic 3, Mythic 4, Ancient 4 plus a fixed special effect (implicit).
- Each affix has a range at T0 and at T7 (linear between); the item's tier picks the range and the rarity raises the
  floor of the roll: Common-Uncommon 0-50%, Rare 20-70%, Epic 40-85%, Mythic 60-100%, Ancient 85-110%.
- No prefix/suffix split: exclusive groups (one added element, one of each resistance) and the rarity counts keep items
  sane. Some affixes have a minimum rarity (leech Rare+, all resistances Epic+).
- Data: `resources/data/affixes.txt` (id, item kinds, group, min rarity, weight, T0 range, T7 range, text). First draft
  of ~41 affixes in the affix table note: weapons (damage %, flat added heat/cold/energy, attack speed, crit chance and
  crit damage, bleed and poison on hit, poise damage, stamina cost, leech, armour penetration, reach, damage to elites,
  durability, ranged draw/projectile/ammo/weak spot), armour (flat armour, one resistance, all resistances, max health,
  poise, stamina regen, status resistance, thorns, health regen, weight, dodge cost, temperature comfort, oxygen),
  shields (block, parry window, block stamina, bash), tools (speed, yield, area, skill XP).
- Elemental damage is flat added; conversion may come later as a keystone.
- Crits exist only as affix stats (and a small base crit on knives).
- Gear boosts skills: +1 rank to a named perk (Epic+), and an Ancient implicit can count a named keystone as slotted.
- Resistances count toward the ~95% per-type cap (#166).

### Sources and odds
- Loot from POIs (tier fixed at worldgen), creatures (tier, elites), depth, the body (planet < moon < ring), bosses and
  trials (design/endgame.md).
- Rarity odds = the source's table x difficulty (a bump on Hard) x combat level (the sum of the combat skill levels,
  design/skills.md): GUESS each Rare+ weight x (1 + 0.02 x combat level), capped x3; very rare early, a reasonable chase
  mid to late game. Trials add +10% per challenge tier. Odds only; nothing is gated by level.
- Loot is rolled per player (multiplayer): each player who contributed rolls their own drop with their own odds.
- Ancient: endgame sources (moon and ring vaults, bosses, the deep underground, high trial guardians) and the T6-T7
  reforge with Ancient essence.
- Elite creatures (yes): a small chance per spawn, higher in high-tier POIs and on Hard, a visible tell; 8 modifiers
  first (Frenzied, Armoured, Venomous, Vampiric, Shielded, Splitting, Volatile, Tracker); better drops.

### Crafting loop
- Crafted gear starts plain; a crafting bench adds one chosen affix for rarity materials (shards salvaged from loot).
- Salvage: an item breaks into shards of its rarity. A reforging station (T2-T3) rerolls or raises rarity; raising
  needs shards of the next rarity; stations for higher shards sit at higher factory tiers.
- Moving up a material tier: a station transfers an item's affixes onto a plain base of the same or a higher tier for shards (same tier allowed: user 2026-12-10); the values
  re-roll inside the new tier's range (keep the affixes, not the numbers).
- Sockets: Common-Rare 0-1, Epic 1-2, Mythic-Ancient 2-3; a socketing station adds one up to the rarity's cap. Gems as
  in #166 (armour gems give the matching resistance; gem weapons split 80/20).
- Wear: at 0 durability the item gives no stats until repaired; affixes are never lost.
- Uniques (fixed affixes and an effect) and sets: later, as boss and trial drops.

### Engineering
- Rarity, affixes and rolls live in the per-copy item data (#1446). One stat-block function per item kind (weapons as
  today's Composed_Stats; armour `ArmourStats(parts, quality)`, #3330 rework) that affixes add to; the damage path stays
  one function.
- Multiplayer sends the copy data; a protocol number if the instance data's wire form changes.

## Build order (one PR each; after the #3330 armour rework)
1. DONE in the slice-1 PR: item copy data + rarity + affix table + stat block + tooltips (rarity colours, compare with worn). Notes: armour affixes scale by slot share (head 0.15, chest 0.40, legs 0.30, feet 0.15; revert by dropping the multiply in Gear_ModsOf, #2479); the elemental-damage affixes (add_heat, add_cold, add_energy) went live in #3368: a second component on the weapon's DamageEvent (`extraAmount`/`extraType`), flat points per light hit (x1.8 on a heavy, GUESS), resisted on its own type; bows, slings and thrown weapons carry it too since #3386: `Ranged_MakeShot` reads the launcher copy's record (`Weapon_AddedDamage`; a bow or sling copy uses the pseudo-class `ranged` of `Gear_ModsOf`) into `ProjSpawn::addedAmount`/`addedType`, and the shot's `DamageEvent` gets it as its second component (a quick bow shot scales it like the primary, GUESS); creature and spell shots carry none; a copy above Common prints "quality NNN%" not the grade word.
2. DONE in the slice-2 PR (#3352; numbers GUESS): loot rolls in ruin caches and creature drops, per opener and per killer.
   - Data: `resources/data/loot_rarity.txt`: `source` rows (chance that an opening or kill carries gear, rarity weights, a floor
     rarity, `endgame`), `creature` rows (species -> source and tier), `pool` rows (the weapons, tools and armour a ladder tier
     can hold, as class + head/handle/binding materials) and the `odds` row. Module: `src/engine/gearloot.*`.
   - Draw order (`GearLoot_Roll`): chance, pool entry, rarity, then `Gear_Roll`'s own draws (shared with `Gear_RollForTest`).
     Seed: FNV-1a-64 of "<worldSeed>|<source key>|<player id>" into `GearSplitMix`; a chest's key is "cache:<CacheId>", a
     kill's "kill:<netId>" (its world seed is the animal's spawn rng).
   - Odds: the source's weights; Rare+ weights x min(3, 1 + 0.02 x combat level) (`Skills_CombatLevel`), x1.25 more on Hard;
     Common and Uncommon never scale; Ancient only where the source has `endgame 1` (the deep vault); `floor` zeroes lower rarities.
   - Hooks: `Cache_Open` (a `CacheGear` out-param: the opener's id and combat level in, the copies out; the callers add them as
     instances after their inventory deltas) and `Kill` (animals.cpp) with its server path through `CreditKill`. Gear that
     doesn't fit is dropped at the player. Joined players need no protocol change: their inventory journal sends the instances.
   - Per player (#3421): a cache still opens once per world (shared non-gear loot goes to the opener). On opening, every
     living player within 24 m (`kCacheShareRadius`, GUESS) rolls their own gear, seeded by their id at their combat level,
     with the opener's team tier; the host delivers it (full bag: at their feet). A creature keeps the damage each player
     dealt (runtime only, host side, never saved; an effect's damage counts for the last hitter). On death the killing
     blow's player rolls as before, and every other player who dealt at least 10% of the species' health
     (`kGearContribShare`, GUESS) rolls their own. A creature felled by another creature gives those rolls too.
   - Ownership (#3474): an animal remembers its last hitter (`hitSession`, or `hitLocal` for the host's own player). A death by
     burn, bleed or poison goes through `KillBy`: a joined hitter's drops and gear reach `gAnimalKillCredit` (the host's
     `CreditKill`, rolled at that player's combat level), as a swing's do. A Volatile blast carries the volatile's hitter, so
     the neighbours it fells credit that player (host's own player: the plain local kill; no hitter: a ground pile, as before).
     Gear that does not fit a joined player's bag becomes a pile owned by them at their anchored feet (`netState`, as
     DropItems does), or a chat line when there is no body to set it on. A death with no hitter at all pays the host's
     own player on a listen server; on a dedicated server (`Headless()`, no local player) it is a ground pile at the creature
     (#3515). `gAnimalKillCredit` returns false when the hitter has left (`CreditKill`: session not in `remotes`); `KillBy` then
     lays the drops and rolled gear as a pile at the creature's body-local spot, owned by the departed player's name
     (`gAnimalSessionName`) when the host still knows it, else unowned. The rolls keep their seeds (`kill:<netId>`, the same
     player id and combat level as for a credited kill).
3. DONE in the slice-3 PR (#3353): salvage + crafting-bench affix. The bench is the anvil (a station within 4 m; the Gear bench section of the Crafting tab, `gearbenchplay.cpp`); engine `gearbench.cpp`, data `resources/data/gear_bench.txt`, shard items `shard_uncommon`..`shard_ancient`. Salvage destroys a copy above Common and gives shards of its rarity: yield lerps by item tier 0..7 (GUESS: Uncommon 1-3, Rare 2-5, Epic 3-8, Mythic 5-12, Ancient 8-20; Common gives nothing and cannot be salvaged). The bench works on a PLAIN copy (Common, no affixes) only: the player picks one affix eligible for its kind and Uncommon roll rules (`Gear_EligibleIds` at rarity 1), pays Uncommon shards (GUESS: 2 at tier 0 to 6 at tier 7), the value rolls inside the tier range at the Uncommon floor/cap from a seed, and the copy becomes Uncommon (r=1, one `a=` entry; GUESS). A joined player sends NetMsg GearBench (66, protocol 99); the server checks the anvil, the shards and the copy. (#3476) The bench refuses a malformed request (op, item, record, affix id) before touching the bag; a salvage whose shards do not fit is refused with the copy kept ("no room for the shards"), so item and shards are never both lost; `gear_bench.txt` rejects negative yields and costs below 1; affix values parse 64-bit and clamp to INT_MAX.
4. Reforging station, affix transfer, socketing station (#3354, three PRs). PR 1 DONE (reforge; numbers GUESS): the station is the anvil again (within 4 m, as the bench; no new part, so no per-tier stations yet: the T2-T3 and T6-T7 gating of the pinned ruling waits for a station with a factory tier). Ops 3 and 4 of NetMsg GearBench (protocol 102, no layout change: ops 3 and 4 need no affix). `GearBench_Reroll`: a copy above Common gets a fresh seeded `Gear_Roll` at the same rarity (same count, values inside the tier range at that rarity's floor/cap), for shards of its OWN rarity (GUESS: Uncommon 1, Rare 2, Epic 3, Mythic 4, Ancient 6, `reroll` rows). `GearBench_Raise`: rarity +1 for shards of the TARGET rarity (GUESS: Rare 3, Epic 4, Mythic 6, `raise` rows); the existing affixes keep their ids and re-roll their values at the new rarity's floor/cap, plus one new affix (`Gear_EligibleIds`, no repeated id or group) when the new rarity's count is higher. Uncommon to Ancient only: Mythic to Ancient is refused ("Ancient needs Ancient essence") because Ancient essence does not exist as an item yet, so the T6-T7 reforge is not built. UI: Reroll and Raise lines under each rarity copy in the Gear bench section; scenario `gear/reforge-ui`. PR 2 DONE (affix transfer; numbers GUESS): op 5 of NetMsg GearBench (protocol 103) carries a second record (`item2` + `data2`, the target; sent for op 5 only). `GearBench_Transfer(inv, srcCell, dstCell, seed)` moves the affixes of a copy above Common onto a plain (Common, no affixes) copy of the SAME gear kind (`Gear_KindsOf` equal) at a strictly higher item tier (`GearBench_TransferError` names the first rule broken): the target gets the source's rarity and affix ids in order, each value re-rolled inside the target tier's range at that rarity's floor/cap from a `GearSplitMix` seed (one draw per affix, deterministic per seed); the source copy is CONSUMED (a transfer moves the affixes, so keeping both would duplicate them; flag if the design wants the source kept). Cost: shards of the SOURCE's rarity (GUESS, `transfer` rows: Uncommon 2, Rare 3, Epic 4, Mythic 6, Ancient 8; above a reroll because the source is used up). The target must be plain (a target with its own affixes would need a rule for which to keep). The host validates both records (`findInstance` item + record, the anvil within 4 m, tier, kind, shards). UI: a Transfer button under each rarity copy picks the source, then "Transfer here" shows under each valid plain target; scenario `gear/transfer-ui`. Also fixed: `NetClient_GearBench` dropped ops 3 and 4 (a joined player's reroll and raise never reached the server). PR 3 DONE (socketing; numbers GUESS): the bench adds ONE socket per use to a composed copy (op 6, protocol 104, no affix) up to the cap for its rarity: Common, Uncommon, Rare 1; Epic 2; Mythic, Ancient 3 (the maxima of the ranges above; a minimum of sockets at drop, Epic 1 and Mythic 2, is not rolled yet). The copy's `k=N` key counts bench sockets and the total is `max(material sockets, k)` in `Composed_Stats`, so a bench socket never stacks on a material socket (bronze has 1: an Epic bronze sword takes one more). Cost: shards of max(rarity, 1) (GUESS, `socket` rows: Common and Uncommon 2, Rare 3, Epic 4, Mythic 6, Ancient 8); reroll and raise keep `k`. The sockets are filled by the existing gems (`Composed_SetGem`, #1219). UI: a Socket line under each copy; scenario `gear/socket-ui`.
5. Elite creatures (#3355), built in three PRs. PR A DONE (numbers GUESS, every spawn chance ships at 0 so play does not change):
   - Data: `resources/data/elites.txt` (8 modifiers in a fixed order, id 1..8: tell colour and numbers; `elite_chance` rows per
     spawn source surface/cave/poi_t1/poi_t3/trial: percent and the Hard multiplier, at most 40 percent; intended values 2, 3, 6,
     15, 25, x1.5 Hard) and `resources/data/creature_tiers.txt` (the real tier of all 13 species of animals.txt; an unlisted species
     falls back to its health band). Modules: `src/space/elites.*` (`Elite_Roll`), `src/space/creaturetier.*` (`Creature_Tier`).
   - Roll: once at spawn (`RollElite` in animals.cpp, called from `Animals_Spawn` with source surface and from `SpawnAt` with cave,
     or poi_t1/poi_t3 by the site's depth, a stand-in until POIs carry a tier): FNV-1a-64 of "<foliageSeed>|elite|<netId>" into
     `GearSplitMix`, never the animal's own rng. Only non-Passive creatures.txt species can roll (`Creature_CanBeElite`; `elite=0`
     opts out: ruin_sentinel, shade); one modifier per elite. Saved as an `animal_elite <id>` line (older builds skip it); the roll is
     not redone on load.
   - Drops: `LootOdds::elite`: chance x2.5, Rare+ weights x2.0, floor at least Uncommon (`odds` keys `elite_chance_mult`,
     `elite_rare_mult`, percent). XP: `SkillPlay_MeleeXp` reads `Creature_Tier` and the elite flag (x3).
   - `Kill` passes the elite id to `GearLoot_Roll`, falls back to creature_t1/t2 for a species with no loot row
     (`Creature_LootTier`) and drops its normal loot x1.5 (GUESS).
   - PR B (modifier effects, server side only; numbers GUESS, in `elites.txt`): Frenzied attack cooldown x0.7, wind-up x0.85 and
     speed x1.25; Armoured damage taken x0.7 and speed x0.9; Venomous every landed hit poisons the player (the existing status;
     the extra duration is not wired yet); Vampiric heals half the damage it deals, at most 25% of max health a fight;
     Shielded a barrier of 40% max health that regenerates after a delay (`eliteshield.*`, in `TypedAmount`); Splitting two
     pieces on death at 35% health and 0.6 damage, no drops, they never split again; Volatile an instant blast on death (radius
     3.5 m, 0.9 x the creature's damage, burns 4 s; queued by `Kill`, resolved in `Animals_Update`); Tracker sight, chase memory and hearing x2 and sees in the dark. The
     effects are `elitefx.*` (pure) plus hooks in animals.cpp.
   - PR C (the tell, the net, spawns on): each elite shows its mod's colour as a 35% tint (code models) or a halfway tint of the
     first four materials (.glb models), two pulsing wire boxes, a name tag in the tell colour with a shield bar when Shielded
     (within 40 m) and a rising puff every 0.4 s (within 25 m). The elite id rides in `AnimalNet.flags` (bit 8 = elite, bits
     16/32/64 = id-1; `Elite_NetBits`), so no protocol change; an older client shows no tell. Spawn chances are on (GUESS):
     surface 2%, cave 3%, poi_t1 6%, poi_t3 15%, trial 25%, x1.5 on Hard, at most 40%. Scenarios: `elites/tell` (day),
     `elites/tell-cave` (captures), `elites/strike` (Venomous, Vampiric and Volatile hit the player). Item 5 is done.
6. DONE in the slice-6 PR (#3356): `crit_chance` and `crit_dmg` are live rows (weapon and ranged kinds; the ranges were already in the table, all GUESS). One roll per hit where the hit event is built (`Crit_Roll`, combat.cpp: the local melee sweep, the host's `Weapon_HitEvent`, `ShotDamage`), from a shared LCG reseeded by `Animals_Reset` (`Crit_Seed`), so a server's crits repeat for a world and hit sequence; a 0% weapon never advances it. A crit multiplies `amount` and `extraAmount` by x1.5 + `crit_dmg` (GUESS base), sets `DamageEvent::crit` and leaves poise alone; knives and daggers have a base 5% chance (`kKnifeBaseCrit`, GUESS) on top of the affix. The floating numbers draw a crit bold and large from that flag; a heavy hit is not drawn differently (it never was). A joined client predicts its own number without the crit: the server rolls it (typed numbers over the net: #3391).
7. Later: uniques and sets.
7. Later: uniques and sets.

## Built: spell focus affixes (#3675)
Wand, staff and scepter are gear kind `focus`. An inscribed copy takes a bench affix (`focus_delay` or `focus_recharge`,
shorter waits between casts and after the last slot) like any plain item; the book stays on the copy. A plain (never
inscribed) focus has no record and is not offered. No sockets, no loot drops yet. All numbers GUESS.

## Open questions
- Affix numbers: tune after a combat sim against creature tiers and the 1.5-tier curve.
- Rarity colours (GUESS).
