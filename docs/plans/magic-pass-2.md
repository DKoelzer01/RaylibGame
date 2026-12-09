# Magic design pass 2: what is left, and who builds it (#1001)

Status: draft for review, 2026-11-29. Design only: no code, nothing filed, nothing committed.
Base design: the Magic doc, https://claude.ai/artifact/QiR81H8phuCeuERszbm5Nf (sections 0-14; its decisions stand).
This pass does not change that doc. It records what has been built since, pins the open design points of the
remaining steps, and splits them into tasks by owner (user ruling 2026-11-23: crafting, machines and essence
logistics are Progression's; spells, rituals and the adventure side are UI/UX and Adventure's).

Values marked GUESS are starting points for the user to confirm. Open questions are in section 8.

> **Out of date in two places (noted 2026-12-08).** (1) Step 6, Spells: the plan below (a `spells.txt` of shapes, effects
> and modifiers, U2-U8) was replaced by the spell grammar, #2578 (rulings 2026-11-30 in docs/notes/decisions.md), with
> phases 1-3 and part of phase 4 on staging; see docs/project/design/spells.md. (2) The ladder: the `ladder` branch was merged
> into staging and retired on 2026-11-29 (PR #2381, merge ladder into staging), so the "after #2381" gates and the
> PartType warning in sections 4-6 no longer hold; everything on `ladder` is on staging. The rest of this pass is
> condensed in docs/project/design/magic-crafting.md; the section 8 questions are tracked in docs/project/questions.md.

## 1. What exists now (staging, aa16fccf)

All of it is behind `RAYLIBGAME_MAGIC=1` (`Magic_Enabled()`, src/space/magic.cpp:73); off by default.

| Step | Issue | State | Where |
|---|---|---|---|
| 1 Mana field, 16 kinds, algebra | #1248 (mana field) | merged | `mana.*`, `manafield.*`, `resources/data/mana.txt` |
| 2 Magic sight, pool (100 Aether), study | #1249 (magic sight) | merged | `magicsight.*`, `MagicPlayerState` in `PlayerSession` |
| 3 Discovery, First Sight, Arcane quest line | #1250 (discovery) | merged | `magicdiscovery.*`, `quests.txt` (arcane line) |
| 4 Aspects, tome, tome tab, research cross links | #1251 (aspects and tome) | merged | `tome.*`, `tometab.*`, `aspects.txt`, `tome.txt`, `research.txt` (4 magic nodes) |
| 5 Siphon, jars, dynamo, research table | #1252 (siphons and jars), #1327 (research table) | merged | `magicmachines.*`; PartTypes ResearchTable, ManaSiphon, ManaDynamo |
| 7 Alchemy v1: distillery, tank, cauldron, phials, 6 potions | #1254 (alchemy v1) | merged | `alchemy.*`, `potions.*`, `alchemy.txt`; PartTypes Distillery, EssenceTank, Cauldron |
| 8a Strain and burden model, cures, late pages | #1255 (strain and burden) | merged | `burden.*` |
| 6 Spells | #1253 (spell grammar v1) | not started (replaced by the spell grammar #2578, phases 1-3 and part of 4 on staging by 2026-12-08) | - |
| 9 Altar, transmutation | #1256 (altar and transmutation) | not started | tome page `transmutation` exists, nothing behind it |
| 10 Wards, sending runes, machine integration | #1257 (wards and integration) | not started | research node `sending_runes` exists |
| 11 Generators, more spells, Arcane skill, MP | #1258 (generators and more) | not started | - |
| 12 Rituals | #1259 (rituals) | not started | - |

Facts that shape the rest:
- **Essence is integer.** Essence is `essence_<aspect>` items in machine slots (`Factory::AddFluidPrefix`,
  src/engine/factory.h:236-249); only `Factory::MoveFluids` moves them, between ticks, from the alchemy pass twice a
  second. One aspect per tank, phial or pipe run; a mixed run moves nothing. This already fits the deterministic sim.
- **Mana is items.** Jars (`jar_<kind>`, 9 kinds) ride belts; the siphon is a normal factory machine whose jar recipe
  the game picks from the node under it (`MagicMachines_Update`, main thread).
- **The mana algebra is float** (`Mana_CombineAmounts(int, float, ...)`, src/space/mana.h:51-56). It cannot run in
  the factory thread as it is.
- **Tome pages gate nothing yet** (tome.txt:7; #1348 (tome pages gate recipes) is open). Pages `shrine` and
  `transmutation` unlock machines that do not exist (no such PartType in src/engine/plots.h:61-66).
- **Per-player magic state is single-player shaped.** `gamesave.cpp:123` saves only `LocalSession().magic` and
  `Potion_Local()`; a joined client cannot use phials or drink (#1400 (phials and potions in a joined game)).
- **Combat pieces for spells:** `DamageType`, `StatusKind`, `Status_Apply`, poise exist (src/space/damage.h, ladder).
  Projectiles as a shared system do not (#1221 (projectiles and ranged weapons) is open; today a private
  `struct Projectile` in animals.cpp:832).
- **Multiblocks** (#1429 (multiblock machines)): casings, hatches, controller ghost and wrench forming are on
  `ladder` only (`multiblocks.txt`, `multiblockmodels.h`).
- **Weather is a pure function** of place and world time (`Weather_At`); a ritual that changes it breaks that.

## 2. The shape of the remaining design

Two resources, one rule each:
- **Mana** (9 then 16 kinds): gathered from the world (siphons, generators), carried as jars on belts, spent by
  players (spells) and by mana-driven machines.
- **Essence** (16 aspects): made from things (distillery), carried in pipes, spent by alchemy, the altar and
  infused machines.

They meet in one place (question Q1): a full jar poured into an essence tank becomes essence of the same-named
aspect (the first nine aspects share the mana kinds' names by design, aspects.txt:6). Machines then need one feed
type, the pipe. GUESS: 1 jar = 8 measures.

### 2.1 Machines and crafting (Progression)

| Thing | Tier | Gate (both needed) | Power | What it does |
|---|---|---|---|---|
| Research table, siphon | 3 | pages `research_table`, `siphon` | none | exist; get their page gates (#1348) |
| Mana dynamo | 4 | node `mana_dynamo` (+ page `insight`) | makes LV | exists |
| Distillery, tank, cauldron | 4 | pages `distillery`, `cauldron` | LV (distillery) | exist |
| Transmutation circle | 3 | page `transmutation` | none, by hand | 40% back, strain + burden |
| Runic workbench | 3 | page `shaping_bench` (new) | none, by hand | components at the tech yield (0.5), strain; #1614 PR 8a |
| Transmutation chamber | 4 (LV), 5 (MV) | node `transmutation_chamber` (new, tier 4, `tome transmutation`) | LV / MV | 75% / 85% cap, no burden |
| Infused machining | 4 | node `infused_machining` (tier 4, `tome shaping_infusion`) | the machine's | essence feed on lathe, wiremill, press, compressor, assemblers: 0.35 yield, 1.5x speed; #1614 PR 8b |
| Infusion altar | 5 | page `infusion_altar` (new) | essence + jars | multiblock; infused tools, charms, foci, ritual stones |
| Mana mixer | 5 | node `alchemy` (tier 5) + page `insight` | MV | the algebra on essences: combine, invert, cancel, from-Aether |
| Infusion coil | 5 | node `alchemy` | MV in | EU into Aether essence at 30% GUESS |
| Environmental generators | 3-5 | Artifice pages, one each | none | sun mirror, wind chime, tide bell first; then lightning rod focus, frost well, geothermal focus, decay altar |
| Sending runes | 6 | node `sending_runes` | Aether per stack | paired stones, short hops (Q7) |

Rules:
- **Tier variants (Q9):** the #1427 rule (a variant per later tier, x2 speed for x3 EU/t) applies to the electric
  magic machines (distillery, mixer, chamber, coil). Mana-driven ones (siphon, generators, altar, runes, circle,
  bench) have one form; they scale by count and by better nodes.
- **Yield order is a test:** hybrid 0.35 < tech 0.5 = magic 0.5 < hand 1.0 (metal per component, ruling 2026-11-22);
  the existing #1614 structure test gets the magic and hybrid rows.
- **Transmutation:** one material into another that shares at least one aspect, paid in Aether essence. Yield in
  permille of aspect points: circle 400, page `refined_circle` 550, page `true_circle` 700, LV chamber 750, MV 850
  (the cap). Gem outputs only from gem inputs, capped at 500. A structure test checks "never cheaper than mining the
  same material at the same tier" against the #1614 minutes table (report only, like the budget).
- **Siphons share a node** (#1347): a node gives 2 jars a minute in total GUESS (today: 2 per siphon); N siphons on
  one node each take N x 600 ticks a jar.
- **No % research bonuses** (ruling 2026-11-20): magic's research nodes unlock the machines above, nothing else.
  The Magic doc's "Research boosts" bullet in section 7 is superseded and should be struck when the doc is revised.

### 2.2 Spells (UI/UX and Adventure)

- `resources/data/spells.txt`: shapes, effects, modifiers, each with a base cost in Aether. v1: shapes touch, self,
  projectile; effects burn (Fire), heal (Life), light (Fire), dig (Void); modifiers power, range.
- Cost in integer tenths of Aether: `sum(parts) x 13/10 per modifier x kind factor` (own kind x1 and hits x1.25;
  Aether x1.5; inverse kind: cannot cast). Pool 100, from `MagicPlayerState::pool`; `MagicSight_Available` already
  subtracts the sight reserve.
- A **focus** is an unstackable item whose instance data (#1446 (item instance data)) holds its spell parts; three
  items by capacity: 3, 5, 7 parts (Q6). Cast with the off hand; wind-up like a melee attack; a stagger interrupts.
- Strain per cast = cost / 10 GUESS; Void and Rot effects add 1 burden each (the doc's 1-5 range).
- The server owns the cast: the client sends "cast focus slot N at aim", the server checks pool and focus, applies
  `Damage_Apply` / `Status_Apply`, and replicates the effect as the creature fx messages do.
- Order: touch and self first (no dependency on #1221 (projectiles and ranged weapons)); the projectile shape lands
  after it and reuses its projectile system.

### 2.3 Rituals and the altar (shared)

- The **altar** is a #1429 multiblock: a core and four pedestals GUESS, fixed shape, formed with the wrench like
  the others. Progression builds the structure and its recipe engine (`altar.txt`: centre item + pedestal items +
  essences by pipe -> product, ticks). It runs in the factory sim like any formed multiblock.
- A **ritual** is an altar recipe whose product is an effect, not an item (`rituals.txt`: inputs as above, then
  `effect <kind> <amount>`). The sim finishes the recipe and raises a "ritual done" event; the server applies the
  effect on the main thread. UI/UX owns the effects and the player side.
- v1 rituals: **purification** (Aether 8, Life 8, one creature essence item; -50 burden for the player who started
  it; `Burden_Cure` exists). **Weather calling** second (Q4).
- No instability or random failure in v1 (Q3): a complete, fed altar always works. Starting a ritual by hand adds
  strain and 2 burden GUESS.

### 2.4 Adventure hooks (UI/UX and Adventure)

- **Shrine** (page `shrine` exists): a placeable part; sleeping in a bed within 16 m removes 10 burden a night
  (`Burden_Cure`), symptoms pause inside. The first cure a player can build; needed before spells add burden.
- **Burden symptoms:** #1255 (strain and burden) merged as "step 8a" (the model). The visible half (edge shimmer,
  the wisp, the shade) was not found in the tree and is planned here as its own task.
- **Finds:** tome pages in ruin caches (the `RuinCache` part, #2072 (ruin caches), is on staging) and, later, in
  underground structures (#1468 (underground structure system)); creature essences as drops (Glimmer Wisp: air and
  Aether; Ember Fiend: fire; Bone Caller: rot) feeding the altar and purification.
- **Arcane quest line:** new loose steps after `a2`: build a research table, fill a jar, brew a draught, sleep at a
  shrine, cast a spell, complete a ritual. Any route satisfies a step (doc section 1).
- **Arcane skill** (the skills model of #883 (skills slice 1)): XP from casting, studying, rituals; perks hold all
  % numbers (pool size, strain, burden gain, sight range), per the 2026-11-20 ruling.
- Familiars: later, not planned here (decided).

## 3. Multiplayer and determinism

- The factory sim is a deterministic 20 Hz integer thread. Everything magic that runs in it uses integer measures
  and **permille** rates. The float algebra in mana.h stays for UI and spells; the mixer and chamber use a new
  integer twin (task P2) with pinned rounding (floor).
- **World-dependent rates never enter the sim as floats.** A generator's or siphon's rate depends on the mana
  field, weather and time of day. The main thread (server) samples it and sets a discrete recipe or recipe time
  between ticks, the pattern `MagicMachines_Update` already uses for the siphon's jar. Rate steps: 0, 1, 2, 4 GUESS.
- Joined clients run no sim (`Factory::SetRemote`); they see `MachineView`. New machine state a client must see
  (mixer mode, altar progress, rune pair) goes in `MachineView` or a part's material bits.
- **Far plots** use the summary sim (#1261). Generators and pipe-fed machines need the #1402 (far plots' summary
  sim and essence) treatment: a far generator runs at its rate from the last visit GUESS.
- The server owns pool, strain, burden, potions, aspects (per player) and tome pages (per team). Today only the
  host's own state is saved (task U1). Burden symptoms touch only their player.
- Weather calling needs a server-owned override list (region, kind, until-time) replicated to clients, layered on
  the pure `Weather_At` (Q4).

## 4. Save and protocol

- **Part types append at the end** of `PartType` (src/engine/plots.h), after everything the ladder has. Saves go by
  name since save 14 (`part_palette`), but NetPart ids go by order. **Until PR #2381 (merge ladder into staging)
  lands, no magic task may add a PartType on staging:** it would shift the ladder's ids. Every task below that adds
  a part is marked "after #2381".
- New parts, in the order they should be appended (one protocol bump per PR that adds any):
  Progression: `TransmutationCircle`, `TransmutationChamber`, `ManaMixer`, `InfusionCoil`, `RunicWorkbench`,
  `AltarCore`, `AltarPedestal`, `SunMirror`, `WindChime`, `TideBell`, `SendingRune`. UI/UX: `Shrine`.
  `IsMachine()` (plots.h:71) lists machines by range and by name: each new machine is added there.
- **kNetProtocol:** reserve in `tools/ci/protocol_reservations.txt` in the PR, never ahead (staging's highest is 66;
  61-64 belong to open PRs). Tasks that need a number: U1 (magic state to its owner), U3 (cast message), P5 (phial
  MachineAction), each part-adding PR, the altar's ritual event, the weather override.
- **kSaveVersion** (14 now): per-player magic state on a server (U1) and focus instance data change the save;
  reserve the next version in that PR and add the migration step (#1693 (versioned saves)). Until magic is on by
  default, magic lines stay optional ("magic_" lines are skipped when absent), so no migration is needed for worlds
  without magic.
- Everything stays behind `RAYLIBGAME_MAGIC` until the user flips it (Q5).

## 5. Risks

1. **The ladder merge.** PR #2381 (merge ladder into staging) is a conflicting draft. Research gating of recipes and
   placement, multiblocks, item instance data and #1614 components all live on `ladder`; about half the tasks wait
   on it. The tasks marked "now" are chosen to need none of it.
2. **Two logistics (jars and pipes)** confuse players and double the machine inputs if Q1 goes the other way.
3. **Conduits rework** (#1620 (conduits rework)) will replace pipes. The alchemy pass plans runs from plot layout;
   new pipe-fed machines must go through `Alchemy_PlanRun` roles, not their own pipe walking, so one rewrite covers
   them all.
4. **Env-rated machines on far plots** can over-produce (the #1402 problem, larger with generators).
5. **Spells depend on combat still in motion** (#1221 (projectiles and ranged weapons)); v1 avoids it with touch
   and self.
6. **Weather calling** breaks a pure function that clients rely on; it is the only magic feature that changes
   world state for everyone. Held as Q4.
7. **Balance is all guesses.** Transmutation against mining, mana dynamo EU, generator rates: the tests are
   structure and report only, so a playtest sets the numbers.
8. **Hidden content never playtested:** magic has been off by default through seven merged steps. The longer the
   flag stays off, the more lands unplayed (Q5).

## 6. Tasks

Owner: P = Progression, U = UI/UX and Adventure. Size: XS < 1 h, S half a session, M a session, L 2-3.
"now" = can start on `origin/staging` today. "after #2381" = needs PR #2381 (merge ladder into staging) merged;
base on `origin/staging` after it. cw = suited to `code_worker` with the pinned spec below.

| # | Title | Owner | Size | Depends on | Verified by |
|---|---|---|---|---|---|
| P1 | Siphons on one node share its rate (#1347) | P | S | now | scenario `magic/machines`: two siphons, jar count over 2 min |
| P2 | Integer mana algebra (permille), cw | P | XS | now | unit tests (pinned values) |
| P3 | `transmute.txt`: data model, validator, yield function, cw | P | S | now | unit tests |
| P4 | Jar into essence tank (1 jar = 8 measures), tank refuses a cancelling kind | P | S | now; Q1 | scenario `magic/alchemy` step |
| P5 | Phial fill and pour as a MachineAction (the factory half of #1400) + run line in MachineView (#1401) | P | M | now; protocol | join scenario `net/alchemy-phial` |
| P6 | Far plots: summary sim treats fluid outputs and env-rated machines (#1402) | P | S | now | unit test on the summary estimate |
| P7 | Tome pages gate magic recipes and placement (#1348) | P | S | after #2381 | scenario `magic/gating` |
| P8 | Transmutation circle (hand) | P | M | P3; after #2381 (part) | scenario `magic/transmute` |
| P9 | Transmutation chamber LV + MV, research node | P | M | P8 | scenario `magic/transmute` chamber steps; yield-order test |
| P10 | Mana mixer and infusion coil (MV) | P | M | P2, P4; after #2381 | scenario `magic/mixer` |
| P11 | Environmental generators 1: sun mirror, wind chime, tide bell | P | M | P6; after #2381 | scenario `magic/generators` (day/night, calm/storm) |
| P12 | Runic workbench (#1614 PR 8a) | P | M | #1614 components; after #2381 | #1614 structure test, magic row |
| P13 | Essence-infused machines (#1614 PR 8b) | P | M | P12, P4 | structure test: hybrid < tech = magic < hand |
| P14 | Infusion altar: multiblock + `altar.txt` recipe engine | P | L | #1429 forming; after #2381 | scenario `magic/altar` + capture |
| P15 | Sending runes | P | M | Q7; after #2381 | scenario `magic/runes` |
| P16 | Generators 2: lightning rod focus, frost well, geothermal focus, decay altar | P | S-M | P11 | scenario `magic/generators` |
| U1 | Per-player magic state on the server: saved per player, sent to its owner; potions for remote players (rest of #1400) | U | M | now; protocol + save | join scenario `net/magic-state` |
| U2 | `spells.txt`: data model, validator, cost function, cw | U | S | now | unit tests (pinned values) |
| U3 | Casting v1: focus items, touch and self, burn/heal/light/dig, pool, strain, server-owned cast (#1253) | U | L | U1, U2; after #2381 (instance data, damage.h) | scenario `magic/cast` + capture |
| U4 | Shrine part and the night cure | U | S-M | after #2381 (part) | scenario `magic/shrine` |
| U5 | Burden symptoms, the visible half (shimmer, wisp, shade) | U | M | U1 | capture + scenario `magic/burden-bands` |
| U6 | Arcane quest steps a3-a8 in quests.txt, cw | U | XS | now | quests validator unit test |
| U7 | Finds: tome pages in ruin caches, creature essence drops | U | S | now (caches are on staging) | scenario `magic/finds` |
| U8 | Projectile shape for spells | U | S | U3, #1221 | scenario `magic/cast` projectile step |
| U9 | Rituals v1: `rituals.txt`, the ritual event, purification (#1259) | U | M | P14, U1 | scenario `magic/ritual` |
| U10 | Arcane skill tree | U | S | U3 | skills unit test + Skills tab capture |
| U11 | More shapes and effects: beam, area, rune; chill, shock, bleed, poison (#1258) | U | M | U3, U8 | scenario `magic/cast` steps |
| U12 | Wards: light ward, growth ward (U); smelting ward, stasis ward (P) | U + P | M each | U4, P14 | scenarios `magic/wards-*` |
| U13 | Weather calling | U | M | U9; Q4 | join scenario (client sees the called rain) |

Suggested order. Now, in parallel: P1, P2, P3, P4, P5, P6 and U1, U2, U6, U7. After #2381: P7, U4, then P8-P11 and
U3, U5. Then the altar (P14) and rituals (U9). The first playable slice (Q5) is P1, P4, P7, U1, U4, U3.

### Pinned specs for the code_worker chunks

**P2, integer mana algebra.** In `src/space/mana.h/.cpp`, beside the float functions:
- `int Mana_RatePermille(const std::string& name)`: `round(Mana_Rate(name) * 1000)`; mana.txt gives combine 800,
  split 700, invert 700, cancel 900, alone 600, from_aether 850.
- `struct ManaYieldI { int kind = -1; int out = 0, usedA = 0, usedB = 0; };`
- `ManaYieldI Mana_CombineMeasures(int a, int nA, int b, int nB, int bonusPermille = 0)`: n = min(nA, nB);
  cancelling pair: kind = Aether, rate "cancel"; two different bases: kind = `Mana_Combine(a, b)`, rate "combine";
  else kind -1 and nothing used. `out = n * 2 * min(900, rate + bonus) / 1000` (integer floor), `usedA = usedB = n`.
- `ManaYieldI Mana_InvertMeasures(int a, int n, int bonus = 0)`: kind `Mana_Inverse(a)`, `out = n * min(900, 700 + bonus) / 1000`.
- `ManaYieldI Mana_ToAetherMeasures(int a, int n, int bonus = 0)` (rate "alone"; Aether in: kind -1) and
  `Mana_FromAetherMeasures(int base, int n, int bonus = 0)` (rate "from_aether"; non-base: kind -1).
- GoogleTest block `ManaInt`: fire 10 + air 10 -> storm 16; fire 10 + frost 10 -> aether 18; fire 10 + fire 10 ->
  kind -1; fire 7 + air 10 -> storm 11, usedA 7, usedB 7; invert fire 10 -> frost 7; to-aether earth 10 -> 6;
  from-aether water 20 -> 17; combine with bonus 200 -> rate capped at 900: fire 10 + air 10 -> 18.

**P3, transmute.txt.** `resources/data/transmute.txt` + `src/space/transmute.h/.cpp` (research.cpp is the model):
- Lines: `set <name> <permille>` for `circle 400`, `refined 550`, `true 700`, `chamber_lv 750`, `chamber_mv 850`,
  `gem_cap 500`, `aether_per_point 1`; `gem <item>` lines list the gem items; `deny <item>` lines exclude items.
- `int Transmute_Points(item)`: the sum of the item's aspect amounts in aspects.txt ("of item:" lines); 0 if none.
- `bool Transmute_Allowed(from, to, std::string* why)`: both have points, share at least one aspect, neither
  denied, and `to` a gem only when `from` is a gem.
- `int Transmute_OutPer1000In(from, to, int ratePermille)`:
  `floor(1000 * points(from) * min(rate, gemCapIfGem) / (points(to) * 1000))` in units of `to` per 1000 `from`;
  `int Transmute_AetherCost(to, int count)`: `points(to) * count * aether_per_point`.
- Tests: the shipped file validates; unknown item, rate over 850 and duplicate `set` are refused; no shared aspect
  is refused; gem from non-gem is refused; a gem pair at rate 850 uses 500.

**U2, spells.txt.** `resources/data/spells.txt` + `src/space/spells.h/.cpp`:
- Lines: `shape <id> | <name> | cost <tenths>`; `effect <id> | <name> | kind <mana kind> | cost <tenths> | damage
  <type> <amount> | status <kind>`; `modifier <id> | <name> | factor <permille>`.
- Shipped v1: shapes touch 20, self 10, projectile 40; effects burn (fire, 60, heat 12, burn), heal (life, 80),
  light (fire, 30), dig (void, 50); modifiers power 1400, range 1300. All GUESS.
- `struct Spell { int shape; std::vector<int> effects, modifiers; }`;
  `int Spell_CostTenths(const Spell&, int kindUsed)`: `(shape + sum effects)`, times each modifier's factor / 1000
  in order (floor each step), then x1500/1000 when `kindUsed` is Aether; returns -1 when `kindUsed` is the inverse
  of any effect's kind (`Mana_Inverse`); `Spell_Parts(const Spell&)` = 1 + effects + modifiers (focus capacity).
- Tests: touch+burn on fire = 80; on Aether = 120; on frost = -1; touch+burn+power on fire = 112; +range = 145;
  parts of that spell = 4; the validator refuses an unknown mana kind and a duplicate id.

**U6, Arcane quest steps.** Append to the arcane line in `resources/data/quests.txt`, each requiring the one
before, reward `-`: a3 `do arcane_table 1` "Build a research table"; a4 `do arcane_jar 1` "Fill a mana jar";
a5 `do arcane_brew 1` "Brew a draught"; a6 `do arcane_shrine 1` "Sleep by a shrine"; a7 `do arcane_cast 1`
"Cast a spell"; a8 `do arcane_ritual 1` "Complete a ritual". The task counters are raised by the feature tasks
(P7, P1, existing cauldron, U4, U3, U9); this chunk is data plus the validator test only.

## 7. What this pass supersedes in the Magic doc

- Section 7 "Research boosts" (percentages): superseded by the 2026-11-20 ruling; content unlocks only.
- Section 3.2 "mana pipes carry one kind like a fluid": replaced by jars on belts plus jar-into-tank (if Q1 is
  accepted).
- Section 10 steps 6 and 9-12: replaced by the task table above.

## 8. Open questions for the user

1. **Q1, one feed for machines.** Jars pour into essence tanks as the same-named aspect (1 jar = 8 measures GUESS)
   and every magic machine takes essence by pipe only? *Recommendation: yes.* The alternative (mana pipes as a
   second fluid family) doubles pipe rules and machine inputs.
2. **Q2, infused machines.** Keep the essence pipe feed from the #1614 cascade, or the research digest's catalyst
   item in a machine slot? *Recommendation: the pipe feed* (already ruled into #1614; no new item family).
3. **Q3, the altar.** A #1429 multiblock with a fixed shape (core + 4 pedestals GUESS) and no instability or random
   failure in v1? *Recommendation: yes;* a stability mechanic can come later as an optional harder recipe class.
4. **Q4, weather calling.** It needs a server-owned weather override on top of the pure weather function.
   *Recommendation: build purification first, hold weather calling until after the first rituals playtest;* then
   one call per team per in-game day GUESS, rain or clear only, storms later.
5. **Q5, the first playable slice and the flag.** Magic has never been on by default. *Recommendation: the slice is
   gating (P7), siphon sharing (P1), jar-into-tank (P4), server magic state (U1), the shrine (U4) and touch/self
   spells (U3); flip `RAYLIBGAME_MAGIC` on by default only after you have playtested that slice.*
6. **Q6, the focus.** Three plain focus items (3, 5, 7 parts) with the spell in instance data, or a composed item
   with materials and anvil quality like tools (#1449)? *Recommendation: three plain items in v1;* composed foci
   after the altar exists to make them.
7. **Q7, sending runes against the logistics plan** (#1695 (logistics beyond belts)). *Recommendation: hold P15
   until #1695's tubes are designed;* then runes are the short hop (within one plot or 64 m GUESS, 1 Aether measure
   a stack GUESS) and never the cheaper long-distance answer.
8. **Q8, tier variants.** Electric magic machines follow the #1427 variant rule; mana-driven ones have one form.
   *Recommendation: yes.*
9. **Q9, the owner split of wards and generators.** Proposed: generators, the smelting and stasis wards and the
   altar structure to Progression; the shrine, the light and growth wards, ritual effects and burden symptoms to
   UI/UX. *Recommendation: as proposed;* the coordinator can re-route.

## 9. Not verified in this pass

- Nothing was built or run (no machine slot); every "exists" claim is from reading staging aa16fccf and ladder
  b7de2d55 through the code index, not from a test run.
- Where the ladder's research gating of recipes and placement lives (function names): not found in research.h; P7's
  size assumes a single check point exists.
- Whether tome pages (per team) are saved and sent by `TeamStore` (#1886): not checked; U1 must check it.
- Whether the warding charm item and the burden symptoms' visible half exist: `burden.h` mentions the charm; no
  item or symptom drawing code was found, but the search was by name only.
- The state of #1614 components PRs 8a/8b and of #1429 forming on `ladder` beyond "the files exist".
- The research report r-5832c2c5 in full: only its three-line digest was read.
