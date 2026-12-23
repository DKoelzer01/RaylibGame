# Combat and composed gear

State: Shipped for steps 1-4 and 7 (features.md, 2026-12-08). Area: lighting (Lighting and Graphics owns combat).
Flag: RAYLIBGAME_COMBAT1, COMBAT2, COMBAT3, COMBAT4, COMBAT7 (each =0 turns that step off; no 5, 6 or 8 switch).
Tracking: #1215 (damage types, status effects), #1216 (attack phases, lock-on), #1217 (poise and stagger), #1218 (parry,
dodge, stamina), #1219 (weapons as parts, anvil, gems), #1220 (armour over the suit, load classes), #1221 (projectiles,
first ranged weapons), #1222 (multiplayer resolution), #166 (armour and weapons), #1446 (per-item instance data), #1449
(tools as composed items), #1776 (parry rework), #3015 (delete the old combat paths).

Sources (condensed here on 2026-12-08; the originals stay where they are):
- Combat and Weapons Design (#1002), sections 0-14: https://claude.ai/artifact/EH4w7X5sJ6YS6Hm9vMJ3XJ
- #166 (armour and weapons) issue body and its design comment with the user's answers
- #1215-#1222, #3015, #1446, #1449, #1776 titles and states (gh api, 2026-12-08)
- docs/notes/decisions.md, "Rulings 2026-11-19 to 2026-11-21" (weapons, composed tools), "Rulings 2026-11-22"
  (anvil quality), "Rulings 2026-11-23" (armour, anvil interaction, assembly window, shape-mode digging and lock-on),
  "Rulings 2026-11-24" (parry rework), "Knowledge-card review rulings" (2026-12-04)
- docs/kb/lighting (combat-damage, combat-melee-defense, switch-combat-steps), read for build status
- Anvil forging and the tool assembly window are written up in design/machines-and-logistics.md

## What it is
Weighty, readable melee and ranged combat in the Vintage Story / Valheim spirit: every attack has a visible wind-up, a
short hit window and a punishable recovery. One damage path serves players, creatures, turrets and traps, with damage
types, resistances, poise and status effects. Gear is tier-gated, never level-gated: weapons, tools and armour are
composed items built from material parts, with anvil quality, gem sockets and wear. The server decides every hit in
multiplayer.

## Design

### One damage path (source: design 1, 5, 10; kb combat-damage)
- Every hit is a `DamageEvent` (amount, kind Melee/Bite/Projectile/Other, source, knockback, type, status, poise,
  faction, parryable, hit window 0.15 s (guess), heavy, from behind/front, and an optional second component: `extraAmount`
  of `extraType`, the weapon's added elemental damage, #3368; a bow, sling or thrown shot carries it from the launcher copy through
  `ProjSpawn::addedAmount`/`addedType` to its hit, #3386). Each component is resisted on its own type
  (`Damage_ApplyEvent`), the resisted components are summed, flat armour is subtracted once from the sum and the 10%
  floor applies to the total (user, 2026-12-10, #3475); that total is the health lost and `DamageResult::dealt`, and the poise damage is the raw
  sum; the second component brings no status of its own. A block stops the same share of both components and its
  stamina cost covers the whole hit. `Combat_Damage` is the only way a hit lands
  on a player; creatures take hits through `Animals_HitEvent`. A hazard that skips it ignores shields and armour.
- Order inside the player path: dodge invulnerability, parry, block, damage types and status, poise, health, knockback.
- Types: blunt, slash, pierce (physical); heat, cold, energy (elemental). Dealt = amount x (1 - resistance) - flat
  armour, never under 10% of the amount. Resistances run -1..1 (below 0 is a weakness). Energy x2 in water.
- Status effects (all five, 2026-11-19; numbers 2026-11-21): burn 3/s for 4 s (water puts it out); chill -30% move
  and attack speed for 3 s, three stacks freeze 1 s; bleed 2/s for 6 s, stacks to 3 (slash heavies and back hits);
  poison 1.5/s for 10 s, ignores armour, a herb cures it (bites, ooze); shock interrupts a wind-up, x2 in water.

### Melee (source: design 2; kb combat-melee-defense)
- Phases on the 60 Hz sim clock: wind-up (cancellable into block or dodge in its first half), hit window (the arc is
  swept each step, one hit per target per swing, 70 ms hit-stop), recovery (a dodge may cancel the last third). Tap LMB
  for a light attack; hold through the wind-up for a heavy (wind-up x1.6, damage x1.8, poise x2, stamina x1.7). Two
  lights chain.
- Classes (light timings in ms wind-up/hit/recovery, reach, type, stamina; all guess): tools 250/100/300, 1.6 m,
  blunt (pick pierce), 6; knife 180/90/220, 1.5 m, slash, 6, back-hit bonus; sword 300/120/350, 2.0 m, slash (thrust
  pierce), 10; axe 380/120/450, 2.0 m, slash, 12; mace 450/130/550, 1.9 m, blunt, 14, breaks guards; spear
  350/110/400, 2.8 m, pierce, 10, throwable; two-handed 600/150/700, 2.4 m, slash/blunt, 20, no shield.
- Base damage from the parts, about 4 (stone) to 40 (titanium) for a light sword hit (guess). Weapon speed scales with
  weight, (weight ratio)^0.35 within 0.85-1.2 (guess).
- Hit detection: the swept arc against creature capsules (head/body/legs later); terrain and parts block swings.
- Optional soft lock-on: picks within 12 m, kept to 16 m. Its binding moved off the middle mouse button: first-person
  free look is on MMB and lock-on is unbound by default (2026-11-23, #1722; replaces the 2026-11-21 MMB binding).

### Stamina, shields, parry, dodge (source: design 3; #1776)
- Stamina 100, back at 25/s after 1 s; spent by attacks, blocks (1.5 per point stopped), dodges (20) and sprinting
  (8/s). At 0: winded 1.5 s (no heavies, no dodge, walk x0.7).
- Shields: buckler 55% within +-45 degrees, parry window 220 ms; round 75%, +-60, 150 ms; tower 95%, +-75, 100 ms, walk
  x0.7 while raised. Blocking with a weapon 40%, no parry.
- Parry (2026-11-24): an RMB tap parries, holding blocks. A parry succeeds when its window overlaps the attack's hit
  window; a parried projectile or melee hit does no damage and costs no stamina; a parried melee attacker staggers
  2 s. The window shows as a draining bar in a reusable status widget at the left edge. Bosses can flash red for an
  unparryable attack.
- Dodge: 0.45 s, ~3 m, 0.2 s invulnerable, 20 stamina, on the ground only. Double-tap a direction (on by default, can
  be turned off); a dedicated dodge key exists but is unbound (Alt is free look).

### Poise and stagger (source: design 4; kb)
Hidden poise worn down by hits; a break staggers 1 s (2 s after a parry), cancels the attack, and the next hit does
x1.5. Creature poise 5 + 0.4 x health; player poise 15 + 4.5 x armour; player stagger 0.6 s; regen after 2 s unhit.
Heavy and two-handed wind-ups have hyper-armour. Small creatures stagger on any heavy; bosses have unstaggerable phases.

### Ranged (source: design 7)
Real ballistic projectiles with the local body's gravity and drag, blocked by terrain and parts, shared with creatures
and turrets. Thrown rock and spear (T0, 15/20 m/s, hold RMB to aim), sling (T0-1, 30 m/s, stones and gravel), bow
(T1-2, 45-60 m/s, 0.8 s draw, zoom), crossbow (T2-3, 70 m/s, 2 s reload), muskets T3 and rifles and repeaters T4
(300-500 m/s, factory ammo, loud), suit energy weapons T4-5 (suit power, heat limits rate). Speeds are guesses. Arrows
and bolts are recoverable with a break chance by material. An arrow drops ~1.5 m over 40 m on Terra.

### Composed gear (source: design 6; decisions.md; #166)
- 2026-12-09: the rarity and affix layer on top of this is design/gear-rarity.md; skills (combat level, keystones) are
  design/skills.md; trials, bosses and raids are design/endgame.md. Armour (#3330) is being reworked to composed
  armour (plate, lining, fittings) as below.
- Weapons and all tools are composed items (#1449): one item per class (tool_pickaxe, weapon_sword...), with head,
  handle and binding materials, anvil quality, sockets and wear stored on the copy (#1446). Mining tier comes from the
  head material. Stats from part_materials.txt (hardness, toughness, density, sockets).
- Quality 75-130 with grades Crude, Common, Fine, Masterwork, from the anvil minigame; machines make 100. (The
  design's "skippable timing bar worth a few percent", 2026-11-19, was replaced by the 2026-11-22 anvil ruling.)
- Gem sockets: ruby burn (heat), sapphire chill (cold), amethyst shock (energy), quartz x1.5 poise, emerald
  durability. A gem weapon splits the hit 80% base type, 20% gem element. At MV/HV tech modifiers take over (powered
  edges, servo assist, heating elements).
- Disassembling a composed item returns the raw materials its parts were made of, scaled by the tier yield and the
  item's remaining durability. Belts, inserters and machines refuse items with data, except an assembler in
  Disassemble mode.
- Armour (#166, #1220): four slots over the suit (head, chest, legs, feet; suit = life support, armour = protection).
  Each piece is a composed item of plate (hide to composite: protection), lining (fibre, wool, leather, fur: blunt
  padding and heat/cold) and fittings (durability). Flat armour = slot share (head 0.15, chest 0.40, legs 0.30, feet
  0.15) x (1 + 2 x plate hardness) x quality. Resistances from per-material profiles in data (metal good vs slash, poor
  vs blunt; hide the reverse); materials alone capped at 75% per type, affixes,
  perks and wards raise it to 95% (#3687); a full hide set stays at ~42% (user, 2026-12-09); later space-age
  tech stacks further. Weight sets the load class: light under 15 kg, medium under 25, heavy above (guess); load
  classes cost stamina only, no speed penalty; servo legs lift one class. A gem in armour gives the matching
  resistance (ruby +0.15 heat). Suit modules add an energy shield (MV) and plating.
- After your first hit on a species its inspect line shows "weak: blunt, resists: slash"; armour tooltips show flat
  value, per-type percentages and load class.

### Floating damage numbers (#3388; spec Z:\claude-media\notes\ui\2026-12-09-3388-damage-numbers-spec.md)
- A hit leaves a number that rises and fades (0.8 s, ring of 64, `src/space/damagenumbers.cpp`), coloured by damage type
  (`resources/data/damage_colours.txt`, Okabe-Ito-leaning; an unknown-type row for a client's taken damage). A hit with a
  second component (#3368) shows two numbers side by side, the hit's dealt damage split by the components' raw share. A
  crit (the flag exists, nothing sets it until #3356) is larger and fake-bold (the default font has none). Semi-transparent
  (peak 0.8) with a black outline; sizes scale with screen height; setting Settings > Gameplay "Damage numbers" (on).
- Emitted from `MeleeFrame` and `PlayerShotEvent` (the local player's hits on creatures, single player and host) and from
  `Combat_Damage` (damage taken, shown with a "-", below the centre, not rising). Positions are body-local and rebuilt
  each frame through the body's pose (a body moves). Not shown: other players' hits, dodged or parried hits, spells.
- A joined client predicts numbers for its own melee swings and shows damage taken in white from `MsgDamage.amount`
  (before resistance); its shots and spells show none. Typed numbers there need a protocol byte: #3391.
- (#3473) A joined client's predicted melee number never carries a crit: the crit is rolled only on the authoritative
  path (`Crit_RollAuthoritative(e, stats, predicted)`, `MeleeFrame`), so the prediction is the plain hit and the server
  rolls its own. A taken number is spawned body-local on the player's body (`DamageNumbers_Taken(bodyNetId, playerLocal,
  .. sourceLocal ..)`, doubles, from `Player::bodyLocal`), so it turns with the planet instead of flying off a world
  point. Numbers age every frame (`DamageNumbers_Update` in main.cpp, also with the HUD hidden or the inventory open); with
  the setting off nothing spawns (`DamageNumbers_Spawn` returns early), so nothing pops up later when it is turned on.
- Draw is after the 3D pass and the name plates, before the HUD (main.cpp, next to `Avatar_DrawNameplates`). Scenarios
  `ui/damage-numbers`, `ui/damage-numbers-taken`; numbers GUESS (user to confirm in play).

### Tier placement (source: design 14, Factory page 7.2)
The factory ladder supersedes the design's old tier labels: thrown weapons, knives, sling and hide armour at T0-1; bow,
cast bronze heads and bronze armour at T1; crossbow and forged iron at T2; muskets, steel weapons and armour, shields
at T3; rifles and repeaters at T4; energy shield module at T5; titanium armour at T6; solid rocket boosters (optional)
at T7. No tier task asks for a weapon; combat gear is never required by research.

### Enemies and multiplayer (source: design 8, 9)
Enemies scale with depth band, dungeon tier and difficulty, never player level; variants step x1.5 health, x1.25
damage (guess); peaceful has none. Multiplayer: the server resolves every hit with the same phases and sweeps, keeps
250 ms of positions and rewinds up to 200 ms (guess), simulates projectiles, and applies player damage; clients predict
a flinch. Friendly fire is a server setting, off by default; PvP off by default and never inside a team's claim.

## Phase I explore+combat route (T1-T3) (#3772)
Explore+combat is a full route through phase I - at least 3 keystones in each of T1, T2, T3 (user rulings
2026-12-11, #3663; T0 is a tech-only tutorial; branches start at T1). Depth and find checks are evaluated by the
keystone system (sibling issue); this section defines only the route: reachable content, data rows, keystone rows,
site states. Every number here is GUESS. Cross-references: underground.md, endgame.md, progression-ladder.md, #1465,
#2072, #3095.

### What each tier reaches
- T1 (bronze, shallow band 25-250 m): a new shallow ruin tier - underground ruins in the shallow band. Today's
  underground ruins start at 250 m (underground.md depth bands); the surface ring ruin near the start exists and is
  unguarded (structures.cpp RingSite, #164); dungeons lie under some ruins (#719). A Ruin Sentinel guards shallow
  ruins: the ruin_sentinel row in creatures.txt (#1228, tier 3 in creature_tiers.txt) "spawns there when they come"
  (creatures.txt comment). Hunter's bow: weapon_bow with arrow_flint / arrow_bronze (items.txt; bow is T1 per
  "Tier placement").
- T2 (iron, the 250 m edge): crossbow hunt - the crossbow item is new (not in items.txt today; crossbow is T2 per
  "Tier placement"); targets a cave_scavenger group (#1225, squad=1) and a tunnel_lurker. Reach 250 m: the middle-band
  edge; heat starts at 250 m and the cooling vest is T3 (underground.md), so T2 reaches 250 m without heat gear
  (GUESS). Surface ruins: sites built with the building generator (#3563) placed in the 250 m edge band (ruling
  2026-12-11, decisions.md 'Explore sites'); surface ruin placement is new (worldgen/structures). GUESS.
- T3 (steel, heat gear): 400 m under the cooling vest - cooling_vest exists (items.txt; suit_modules.txt: "heat
  rating 1: the middle band (250-500 m) without harm"). A ruin cache at 250-500 m - caches.txt and cache_openers.txt
  exist (#2072; ruling 2026-11-27: opens with grid power, a part or a tool; a key comes later); ruincache.cpp already
  rolls rewards per band. First Terra rift sighting: locate and reach a natural rift (ley-storm eye or crystal arch, #3804); repair and jumping
  stay at T4+ (#3804 rules short-hop rifts from T4-T6), so the T3 row is find-only. Rift placement is new (worldgen).
  GUESS.

### Keystone rows
The keystone system is the sibling issue; each row says what its check measures; all counts GUESS.

| id | trigger | count |
|---|---|---|
| explore_t1_bow | kill a tunnel_lurker with weapon_bow | 1 |
| explore_t1_shallow | reach 100 m depth and bring back 1 find (ruin_schematic stands in for a tier find, items.txt) | depth 100 m once, 1 find |
| explore_t1_sentinel | kill a ruin_sentinel inside a shallow ruin | 1 |
| explore_t2_crossbow | kill a cave_scavenger and a tunnel_lurker with the crossbow | 1 each |
| explore_t2_depth250 | reach 250 m depth | 1 |
| explore_t2_surface_ruins | find and enter a surface ruin built with the building generator (#3563) | 1 |
| explore_t3_depth400 | reach 400 m depth wearing cooling_vest | 1 |
| explore_t3_cache | open a ruin cache in the 250-500 m band | 1 |
| explore_t3_rift | locate and reach a natural rift (#3804); find-only, no repair | 1 |

### Site states
Every reachable site (shallow ruin, surface ruin, camp, rift site) carries two saved states, "entered" (a player has been
inside) and "cleared" (guards or boss down / objective done), saved per world team-scoped like the quest book,
checkable by the keystone system and the UI. Both are new: no site state exists today (the quest book saves tier,
tasksDone, treeDone, counts, obtained, visitedMoon - survival.h, teamquests.cpp).

### Data rows (existing vs new)
- Existing: resources/data/creatures.txt (tunnel_lurker, cave_scavenger, ruin_sentinel rows), creature_tiers.txt
  (tier rows), items.txt (weapon_bow, arrows, cooling_vest, crowbar, ruin_schematic), caches.txt and
  cache_openers.txt (#2072), loot.txt (ruin_common, ruin_rare, dungeon_rare rows), elites.txt (surface, cave,
  poi_t1, poi_t3, trial source rows), structures.cpp/h (#164 sites), tiers.txt (quest-book tasks).
- New: the crossbow item; shallow underground ruin placement (worldgen/structures); surface ruin placement with the
  building generator (#3563) and the first natural rift (#3804, find-only); the saved site states above; kill/depth
  counters for the keystones (sibling issue).

### Conflicts (listed, never overridden)
1. (Resolved 2026-12-11, decisions.md 'Explore sites': no boss or trial before T5.) The T2 first-boss and T3 trial rows
   were replaced with surface ruins and the first Terra rift (#3837). endgame.md keeps the rank-1 trial at T5 and the
   first lair boss at T6.
2. "No tier task asks for a weapon; combat gear is never required by research" (this file, "Tier placement";
   progression-ladder.md): these keystones are milestones, not tier tasks - tiers must stay openable without them
   (GUESS; confirm with the keystone sibling issue).
3. The #3663 rulings (2026-12-11) are not yet in decisions.md (no hit on staging); record them when the keystone
   system lands.
4. creatures.txt header: the ruin_sentinel placement is a GUESS pending user decision U1 - the shallow ruin tier
   depends on it.
5. The #2072 cache-opener ruling (2026-11-27, decisions.md): caches open with power, a part or a tool, a key later.

## Decisions
- 2026-11-19 (design 13): heavy = hold LMB; dodge by double-tap and an unbound dedicated key; optional soft lock-on;
  muskets T3, rifles and repeaters T4; arrows recoverable with a break chance; friendly fire a server setting, off;
  all five status effects now; weapon weight only through the load class; three shields, four armour pieces over the
  suit, load classes. The anvil timing bar answer was later replaced (2026-11-22).
- 2026-11-21 (design 14): status effect numbers; double-tap dodge on by default; the factory ladder sets the tiers;
  Lighting and Graphics owns combat; steps 1-4 first, then the creature framework, steps 5-7 with the ladder, step 8
  after.
- 2026-11-19 to 21: weapons start with per-item instance data (#1446); all tools are composed items (#1449);
  disassembly returns raw materials (2026-11-22, L7c).
- 2026-11-22: anvil quality (see machines-and-logistics.md).
- 2026-11-23 (#166): three-part armour and per-material profiles, cap ~95% (not the proposed 60%); a full hide set
  ~50-60% (superseded: stays at ~42%, user, 2026-12-09 and 2026-12-22, #3687); load classes cost stamina only, no speed penalty; gems in armour and 80/20 gem weapons; weakness shown after
  the first hit; order armour + stats, load classes, gems, UI, tech modules.
- 2026-11-23 (#1722): free look on the middle mouse button; lock-on unbound by default (stays rebindable).
- 2026-11-24 (#1776): parry rework (RMB tap parries, hold blocks; parries negate projectiles and melee; a melee parry
  staggers; the draining parry bar, #1777).
- 2026-11-30 (#2578, U2): spell damage on other players once #1222 is merged, under the friendly-fire setting.
- 2026-12-04 (#2986): the old paths behind RAYLIBGAME_COMBAT1/2/3/4/7=0 and RAYLIBGAME_CREATURES=0 are deleted once
  combat is playtest-confirmed in develop (#3015).

## Build status and steps
Each step is a PR with an A/B switch and a test (design 11).
1. Damage types and status effects (#1215): closed, in staging; needs playtest.
2. Attack phases, arc sweep, soft lock-on (#1216): open, fixed in open PR, playtest confirmed.
3. Poise and stagger (#1217): closed, playtest confirmed.
4. Parry and dodge (#1218): open, fixed in open PR, playtest confirmed; parry rework #1776 closed.
5. Weapons as parts, anvil, gem sockets (#1219): open, needs playtest. Composed weapons fight in game (scenario
   combat/weapons-composed); #1446 and #1449 open.
6. Armour over the suit and load classes (#1220): open, PR #3330 (composed armour; numbers GUESS). Built: classes
   armour_head/chest/legs/feet in composed_classes.txt; per-material profiles in armour_materials.txt (plate: flat,
   resist, poise, kg; lining: heat/cold padding; fittings: flat, kg); `ArmourStats(slot, plate, lining, fittings,
   quality)` (src/space/armour.h) is the one stat function (flat, resist[6], poise, weight, durability) that affixes
   add to later; `Armour_Totals` sums the worn pieces (materials capped at 0.75, affixes to 0.95, #3687); `Combat_RefreshArmour` feeds the one damage path
   (flat reduction plus resistances, poise 15 + 4.5 x armour + piece poise); load classes cost stamina only (x1,
   x1.25, x1.6); each landed hit wears every worn piece one point, a worn-out piece protects nothing but stays worn.
   A full hide set (leather plate) stops 42% of an 8 slash hit (user, 2026-12-09: keep it, leave room for affixes
   and the Armour skill tree). Pieces are made at the anvil from plates, a lining and fittings (machine_recipes.txt,
   quality = the anvil's) or assembled by hand (recipes.txt, 100%). Not built: replication to joined players (worn
   armour is local to the host or single player, like the suit; needs a protocol bump), gems in armour, servo legs,
   the energy shield and plating suit modules. The flat value comes from the data row, not (1 + 2 x plate hardness).
7. Projectiles and first ranged weapons (#1221): open on GitHub, but features.md lists step 7 as shipped and the
   COMBAT7 switch exists (throws, sling, bow).
8. Multiplayer resolution (#1222): open, fixed in open PR.
9. Gems and tech modifiers, crossbow, firearms, energy weapons and shield: as their tiers come; not started (unknown).
- #3015 (delete the old paths): open, deferred, waiting on the develop playtest.

## Open questions
- #1221 is open while features.md calls step 7 shipped; what remains on it is not recorded here.
- Load class weight thresholds (15 and 25 kg) and armour weights per material are design guesses with no ruling.
- Boss rules (unparryable attacks, unstaggerable phases) have no build issue in these sources.

## Not reached
- None of the assigned sources failed. Issue comments on #1215-#1222 were not read (titles and states only, as asked).
