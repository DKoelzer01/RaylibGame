# Magic crafting and essence

State: Flagged (features.md, 2026-12-08). Area: progression (spells and the adventure side: ui-ux).
Flag: on by default (#3792); RAYLIBGAME_MAGIC=0 turns it off (`Magic_Enabled()`, src/space/magic.cpp). Ruling 2026-12-11:
magic goes on by default now; problems are fixed from playtests (decisions.md, "Magic as a full
route"). Tracking: #1001 (magic design pass), #1402 (far plots' summary sim), #2394-#2399 (pass 2 tasks P11-P16), #2409
(wards), #3771 (magic route through phase I), #3793 (drawn glyphs for rituals and runes).

Sources (condensed here on 2026-12-08; the originals stay where they are):
- Magic Design (#1001): https://claude.ai/artifact/QiR81H8phuCeuERszbm5Nf (sections 0-14 and the pass 2 summary)
- docs/plans/magic-pass-2.md (pass 2, 2026-11-29; linked, not copied whole)
- #1001 (magic design pass) issue body and its 2026-12-01 comment (pass 2 ruling)
- docs/notes/decisions.md, magic lines (alchemy 2026-11-2x, #1614 yield order 2026-11-22, sessions split)
- docs/kb/ui-ux/contract-magic-split.md (who owns which part)

## What it is
An optional magic path beside tech, Thaumcraft / Ars Magica style: alchemy, magic crafting and custom spells (#170).
Nothing on the core path to the rocket needs magic, but magic and tech convert into each other at a loss and cross-link,
and magic plus tech together give the best yields. Magic is found in the world, then learned by studying things. This
file covers mana, essence, alchemy, machines, transmutation, strain and burden, rituals and the tome; the spell grammar
is in spells.md and the looks in magic-visuals.md. (source: Magic Design sections 0-1)

**Ruling 2026-12-11 (decisions.md, "Magic as a full route", "Glyphs and wards"):** magic is no longer optional beside
tech; it is a full route that can open every tier through magic milestones (#3663 (tier gates open on N milestones)).
It is the power of place (ley lines, weather, geology). The magic-only route's machines use no electricity and no tech
parts; magi-tech machines (mana to EU and back, e.g. the mana dynamo) are optional extras that unlock only after both
systems progress. Late magic (T7-T15) is a planet-wide ley grid plus spell mastery, and the Vigil seal at T14 (T15
since the later ruling; "Late magic" below) draws on both. Drawn glyphs return for rituals, runes and wards (sigil + rings circles, inks and a wand). "Nothing on the core
path needs magic" still holds for tech; magic now needs no tech either. Ruling 2026-12-11 (#3794 (magic-only
machines and magi-tech)): the EU-powered machines in the table below (distillery, transmutation chamber LV/MV, mana
mixer, infusion coil, mana dynamo) all become magi-tech: they stay EU-powered behind the both-routes gate. The
magic-only route gets new essence and ley machines instead.

## Design
Principles (section 0): mana comes from the simulated world (geology, water, heat, weather, geodes); plain English
names in the game, Latin only as tome flavour; mana kinds, spells, rituals and recipes are data files; strain makes
magic riskier than tech but never unfair.

Discovery (sections 1-2)
- No fixed gate. First contact by any route: a damaged tome page in loot, a ley node that wakes when touched, a resonant
  geode crystal on a ley line, or a magic creature's drop. The first find gives the tome page First Sight and opens the
  tome tab; the Arcane quest line then guides loosely (any route satisfies a step).
- Aspects: about 16 (aspects.txt); the first nine share the mana kinds' names, the rest are material aspects (Metal,
  Crystal, Plant, Beast, Light, Order, Motion). Research spends an item at the research table for aspect points; with
  magic sight on, looking at a formation or creature and holding a key studies it without destroying it.
- Magic sight: a permanent self-buff from First Sight; survives death, sleep and reloads; a key toggles the overlay
  (ley ribbons by kind, node glows, density, aspect motes). Attunement pages extend range 50 / 150 / 400 m (guess).
- Tome: four branches (Alchemy, Artifice, Wards and rituals, Attunement); pages cost aspect combinations; pages per team,
  aspects per player. Shaping (Artifice, #1614): runic workbench, then runic automata, then infused machines; Shard for
  cutting (rods, screws, wire), Steam for force (plates, gears), Magma for heat (coils, alloys).
- Cross links: no tech core node ever needs a tome page. Tech branch nodes that need pages: resonance tuning (tier 3,
  First Sight), scholar's ward (tier 4), insight runes (tier 5). Data: `needs tome:<page>` on research nodes,
  `needs node:<id>` on tome pages.

Mana: four bases and a small algebra (section 3)
- Bases Earth, Water, Fire, Air, interchangeable. Ley lines follow faults (Earth), karst and rivers (Water), volcanic
  provinces (Fire), ridges and wind (Air; flow rises with wind, peaks in storms). Nodes where lines cross or meet big
  formations, a few per 10 km2 (guess). Density is a field like temperature.
- Operators, one step deep: Combine (A + B, 6 compounds), Invert (~A, the four bases and Life), Cancel (A + ~A gives
  Aether, the conversion hub). No compound of compounds; a spell runs on one kind; a kind and its inverse never share a
  jar or pipe.
- The 16 kinds: Earth, Water, Fire, Air; Steam (Fire+Water, force), Magma (Earth+Fire, melting), Life (Earth+Water, heal
  and grow), Storm (Fire+Air, energy), Mist (Water+Air, concealment), Shard (Earth+Air, cutting); Frost (~Fire), Void
  (~Earth, dig), Still (~Air, hold), Drought (~Water, drain), Rot (~Life, decay); Aether (neutral).
- Status effects by kind: burn (Fire, Magma heavy), knockback (Steam), shock (Storm), bleed (Shard), chill (Frost),
  root (Still), poison (Rot). Creatures resist their own kind and take extra from its inverse.
- Conversion (guess, raised toward 90% by pages and machines): combine 1+1 gives 1.6 (80%); split back 70% each;
  invert 70%; cancel 1+1 gives 1.8 Aether (90%); a kind alone into Aether 60%; Aether into a base 85%.
- Integer form for the factory sim (pass 2, P2): permille rates combine 800, split 700, invert 700, cancel 900, alone
  600, from_aether 850; bonus capped at 900; floor rounding. The float algebra stays for UI and spells.

Two resources, one rule each (pass 2 section 2; ruled Q1)
- Mana is items: jars (`jar_<kind>`) ride belts; siphons and generators fill them; players and mana machines spend them.
- Essence is integer `essence_<aspect>` items moved only by `Factory::MoveFluids`, one aspect per tank, phial or pipe
  run (a mixed run moves nothing). A full jar poured into an essence tank becomes the same-named aspect: 1 jar = 8
  measures; a tank refuses a cancelling kind. Every magic machine takes essence by pipe only.
- World-dependent rates (field, weather, time of day) never enter the 20 Hz integer sim as floats: the main thread
  samples them and sets a discrete recipe or recipe time between ticks; rate steps 0, 1, 2, 4 (guess).
- Siphons on one node share its rate: 2 jars a minute in total (guess); N siphons each take N x 600 ticks a jar.

Machines and crafting (pass 2 section 2.1)
| Thing | Tier | Gate | Power | Does |
|---|---|---|---|---|
| Research table, siphon | 3 | pages | none | exist |
| Mana dynamo | 4 | node `mana_dynamo` + page `insight` | makes LV | mana to EU ~50% (Storm ~70%) |
| Distillery, essence tank, cauldron | 4 | pages | LV (distillery) | exist; 6 potions |
| Transmutation circle | 3 | page `transmutation` | by hand | 40% back, strain and burden |
| Runic workbench | 3 | page `shaping_bench` | by hand | components at the tech yield (0.5), strain |
| Transmutation chamber | 4 LV / 5 MV | node `transmutation_chamber` | LV / MV | 75% / 85% cap, no burden |
| Infused machining | 4 | node `infused_machining` + page `shaping_infusion` | machine's | 0.35 yield, 1.5x speed |
| Infusion altar | 5 | page `infusion_altar` | essence + jars | multiblock; tools, charms, foci, ritual stones |
| Mana mixer | 5 | node `alchemy` + page `insight` | MV | the algebra on essences |
| Infusion coil | 5 | node `alchemy` | MV in | EU into Aether essence at 30% (guess) |
| Environmental generators | 3-5 | one Artifice page each | none | sun mirror, wind chime, tide bell; then lightning rod focus, frost well, geothermal focus, decay altar |
| Sending runes | 6 | node `sending_runes` | Aether per stack | paired stones, short hops |
- Yield order is a test (metal per component): hybrid 0.35 < tech 0.5 = magic 0.5 < hand 1.0.
- Transmutation: one material into another sharing at least one aspect, paid in Aether essence; yield in permille of
  aspect points: circle 400, page `refined_circle` 550, page `true_circle` 700, LV chamber 750, MV 850 (cap). Gems only
  from gem inputs, capped at 500. Never cheaper than mining the same material at the same tier (report-only check).
  Data: `resources/data/transmute.txt` (`set`, `gem`, `deny` lines; `aether_per_point 1`).
- Potions (cauldron over heat): healing, night vision, water breathing, cold or heat resistance, mining haste, the
  cleansing draught (~8 planned, 8 built).
  Heat resistance is the Quench draught (#3668): heat rating 1 (to 500 m) for 5 minutes (GUESS).
  The Clearbreath draught (#3668): gas no longer drains oxygen faster, 5 minutes (GUESS); the air stays unbreathable.
- Wards: smelting (Magma, around a chest), growth (Life, farmland), light (no darkness spawns), stasis (Still, no
  spoilage). Weather calling (late ritual). Familiars later, after the creature framework.
- Ruling 2026-12-11 (#2409, #3793): wards are drawn glyph circles. New kinds: keep-out (defence), smite (offence, an
  aspect bolt at hostiles), updraft/path (mobility), tidy and keep (gathers drops, stops spoiling, keeps weather off).
  Hand-charged simple forms early (keep-out and tidy at T3, path at T4); pipe-fed stronger forms with smite at T5-T6;
  the T6 pipe-fed ward is a persistent milestone. Rituals start as small chalk-circle or shrine rituals at T2; the
  altar (T5) is the larger pipe-fed form. Sending runes wait until the tubes (#1695) are built. Mana dynamo and the
  other mana-EU machines are magi-tech: optional, unlocked after progressing both systems.
- Glyph vocabulary, ruling 2026-12-11 (#3793; decisions.md "Glyph vocabulary"): sigils are all 17 aspects
  (resources/data/aspects.txt), each unlocked once the player has studied enough of it (threshold GUESS). Six verbs at
  T1-T3 (first ring): Push, Draw, Bind, Shape, Mend, Ward; more later. Four modifiers at T1-T3 (outer rings): Range,
  Strength, Duration, Target (self, touch, area); each ring adds strain; ring cap T1 one, T2 two, T3 three. Aspects and
  verbs are shared with the spell grammar (#2578 (spell grammar)): glyph circles are placed magic, spells are cast
  magic; learning a glyph also teaches its spell word.
- Pending a dedicated magic design session (#3664 (design phases III-IV), before any T7 magic content is built): spell
  mastery, the ley grid, and waystones and gates (magic's own off-world travel; each route has its own, space.md).
  *(Held 2026-12-11: "Late magic" below.)*

Late magic (user, 2026-12-11 magic session 2, #3808 (late magic); decisions.md "Late magic")
- **Spell mastery:** a rank per verb and aspect; use (casting, drawing glyphs, rituals) fills the bar and a magic trial
  (a puzzle or duel at a shrine) confirms each rank. Higher ranks allow more rings, cut strain and unlock advanced
  forms. One mastery milestone per tier.
- **Ley grid:** anchor stones on ley nodes, linked along ley lines, carry mana and essence across the planet (magic's
  power and logistics); rituals attune the regions around anchors. Coverage and aspect balance set its strength.
  #2864 (mana supply parts)'s extractors and mana links must fit it.
- **One shared world grid:** players, civs and NPC factions build on and draw from it; others can disrupt its balance
  and factions can contest nodes.
- **Travel:** waystones (attuned stones on the grid) for short hops on Terra from T4; gates (big glyph circles) open to
  another body from T8 when the grid is strong and the body aligns.
- **Magic-only machines (#3794): both** glyph works (circles on crafted stone, wood or crystal frames, fed by grid
  mana: a Shape circle crushes or forms, a Draw circle moves items) and familiars or golems for hauling and farming.
- **Magic tiers** grow by materials (inks, crystals, frames) and grid size (a region, a continent, the planet, other
  bodies), not voltage.
- **The seal:** a planet-scale glyph circle across the grid's anchors with the relic's aspect as sigil; needs high
  mastery in the binding verbs and a grid strong in every aspect. It is magic's answer to the Vigil, now at T15 (was
  T14); the circle-seal postgame takes the ley grid to the stars. The Vigil's escalation corrupts nodes (void and rot
  surges); a magic player defends and cleanses the grid.
- Build order: anchors and links, mastery ranks, waystones, glyph works, familiars, gates, the seal.

Strain and burden (section 6)
- Strain: from big spells, hand transmutation and rituals; drains over minutes (faster in bed); high strain raises
  costs; at the top a backlash (damage and an emptied pool), never lethal (stops at a quarter of health, guess).
- Burden (Onus): lasting, barely drains (1 point per in-game day without casting, guess). Builds from a quarter of
  strain gained over half strain, and from hand transmutation, Void and Rot spells, rituals and backlashes (1-5 each,
  guess); never from tech, magic sight or machine-run magic.
- Bands 0-19 Clear; 20-39 Unsettled (edge shimmer, whispers, regen -10%); 40-59 Marked (a harmless wisp, costs +10%,
  sight flickers); 60-79 Frayed (5+ part spells can fizzle and refund half, strain drains 25% slower, animals shy);
  80-100 Overburdened (a weak telegraphed shade once a day, drops Rot and Aether essence; backlash at lower strain).
  Symptoms never touch builds, items or other players, never kill, never fire while loading, paused, in a menu, asleep,
  in a fight or inside a shrine.
- Cures: a shrine (16 m; 10 burden per night slept, guess), the cleansing draught (-15 once a day), a warding charm
  (-25% gain), the purification ritual (-50), Attunement perks.
- Rituals: an altar recipe whose product is an effect (`rituals.txt`, `effect <kind> <amount>`); the sim raises a
  "ritual done" event and the server applies it. Purification: Aether 8, Life 8 and one creature essence item. Starting
  a ritual by hand adds strain and 2 burden (guess). A complete, fed altar always works in v1.

Multiplayer and saves (Magic Design section 9; pass 2 sections 3-4)
- The server owns pool, strain, burden, potions, aspects (per player) and tome pages (per team) and every cast.
- New PartTypes append at the end of `PartType`; one protocol bump per PR that adds any; reserve numbers in
  `tools/ci/protocol_reservations.txt` in the PR. Magic save lines stay optional until magic is on by default.
- Weather calling needs a server-owned override list (region, kind, until-time) on top of the pure `Weather_At`.

## Phase I magic tiers (T1-T3)

Phase I = the early game: tech tiers 0-3 of resources/data/tiers.txt (T0 stone tools, T1 bronze, T2 bloomery iron
and press, T3 research, steel and lab). The term was undefined before; this section defines it for magic. User
rulings 2026-12-11 (#3663): T0 is a tech-only tutorial and branches start at T1; first contact moves from T3 to T1;
magic is a full route playable without tech past its tier. Keystones are milestone markers (id, trigger condition,
measurable count) and give no % numbers (2026-11-20 ruling); implemented they become task lines of tiers.txt. This
section changes no data. Every count is GUESS.

### T1 - first contact and the hand circle (bronze age)
Reachable: the mana field #1248 (ley nodes wake near spawn and on the surface), magic sight #1249 (permanent buff
from First Sight), crystal and First Sight #1250 (MagicRoute::Node and ::Crystal, src/space/magicdiscovery.cpp),
tome pages #1251, the hand-drawn transmutation circle #2391 (PRs #2755, #2806), Arcane quest steps a0-a5
(quests.txt). Gate moves: the first_sight_page loot rows of loot.txt (camp_supplies 0.1, ruin_common, ruin_rare
0.3, dungeon_rare) gain a guaranteed T1 source - a page or resonant crystal within 200 m of spawn (GUESS). Cache
draws stay (caches.txt `page 6` small, `page 8` vault, `page 10` deep_vault; first_sight excluded, discovery gives
it). The tome.txt row `page transmutation` (branch alchemy, cost order 8 crystal 6 earth 4, unlocks machine:transmutation_circle) says `needs research_table`; PROPOSAL (data change, not made here): change that `needs` to `first_sight`, the smaller fix (three `needs` values in one file, versus new cache/loot rows), so the T1 keystone waits on no T3 content. T1 reach then comes from found pages (costing no aspects) and aspect purchase (aspects.txt); the alchemy branch and the four-branch tome tree stay, and no research.txt row changes. research.txt `node resonance_tuning |
tier 3 | branch magic | tome first_sight` stays at tier 3 - an optional tech branch node; no core node needs a page
(magic never gates tech).
Keystones:
- magic_t1_field - trigger: magic sight on; count: 5 distinct ley nodes scanned (GUESS).
- magic_t1_page - trigger: First Sight read; count: 2 tome pages owned by the team (GUESS).
- magic_t1_circle - trigger: hand circle built; count: 20 items transmuted (GUESS).

### T2 - siphon, jars, shrine and the small ritual (iron age)
Reachable: the mana siphon and jars #1252 (siphons share a node, #1347), the shrine #2402, crystal attunement, and
the small ritual without the altar. Gate moves: PROPOSAL (data change, not made here), as in T1: `needs research_table` on the rows `page siphon` (branch artifice, cost crystal 6 order 4 earth 2, unlocks machine:mana_siphon recipe:mana_jar) and `page shrine` (branch wards, cost earth 6 life 6 order 4, unlocks machine:shrine) becomes `needs first_sight`. The unlock key `machine:shrine` is a tome gate key (Tome_MachineAllowed, src/space/tome.cpp), not a machines.txt row: the shrine is a PartType::Shrine part (src/space/shrine.cpp; items.txt) crafted by recipes.txt `shrine 1 = stone 20, fibre 4` (#2402). machines.txt `mana_siphon | 0 | none | 0` and machine_recipes.txt's nine `mana_siphon` jar rows (one mana_jar per 600 ticks = 30 s each, GUESS) stay unchanged. The small ritual is new data: rituals v1 #1259 waits
on the infusion altar #2397 (P14 open) and rituals.txt does not exist yet; v1 designs a shrine-only ritual, one
effect line (`effect <kind> <amount>`; model: purification, Aether 8 and Life 8 plus one creature essence, all
GUESS), no altar. Ownership: rituals are UI/UX and Adventure's (2026-11-23 split); the tier placement is
Progression's.
Keystones:
- magic_t2_crystal - trigger: sight held on a resonant crystal; count: one day-night cycle held, 3 aspects found (GUESS).
- magic_t2_ritual - trigger: small ritual started at a shrine; count: 1 ritual completed, no altar (GUESS).
- magic_t2_siphon - trigger: siphon placed on a ley node; count: 3 jars filled (GUESS).

### T3 - research table, the fed circle, attuned sight (research age)
Reachable: aspect research at the research table (tome.txt `page research_table`, branch alchemy, cost order 4
crystal 2, needs first_sight, unlocks machine:research_table), the transmutation circle fed by a siphon jar, and
the attunement pages (tome.txt `page wider_sight`, cost air 6 light 4 order 2, needs first_sight, effect
sight_tier 1, 150 m, GUESS). No row moves in T3: `page research_table` and `page wider_sight` already hang off first_sight, which T1 now reaches; with the T1/T2 re-gate proposal nothing at T1 or T2 needs research_table. research_table stays aspect-purchase only (not in caches.txt draws or loot.txt rows; quests a0-a5 grant no reward), reachable from T1 on (cost order 4 crystal 2). The
tech cross-links stay: research.txt `node mana_dynamo` tier 4 and `node alchemy` tier 5 are beyond Phase I.
Keystones:
- magic_t3_research - trigger: research table built; count: 5 aspect points spent or 3 pages owned (GUESS).
- magic_t3_fedcircle - trigger: circle fed by a siphon jar; count: 10 minutes (600 s) of continuous running (GUESS).
- magic_t3_sight - trigger: wider_sight page read; count: sight_tier 1 held at 150 m (GUESS).

### Conflicts listed, not overridden
- The keystone draft (2026-12-11, magic rows quoted in #3771) put "first contact complete" in T3; the 2026-12-11
  #3663 ruling moves first contact to T1 - magic_t1_page and the Arcane steps a0-a5 carry it, and the freed T3
  slot takes magic_t3_sight. The other eight draft keystones are kept, with the ids above.
- The 2026-12-11 #3663 and #3771 rulings are now in decisions.md ("Tier gates: milestones from any track", "Magic as
  a full route"). "Keystone" in this section means the tier-gate milestone (naming ruling 2026-12-11); skills.md keeps
  "keystone" for skill perks. The #3771 rulings add to T1 a plain wand, a starter spell and magic tools so the route
  needs no tech; the small ritual (T2) is a chalk-circle or shrine ritual.
- "No fixed gate" (2026-11-19) is unchanged: tier placement says where content is reachable; every discovery route
  still satisfies first contact.
- Unchanged: the yield order (2026-11-22 #1614: hybrid 0.35 < tech 0.5 = magic 0.5 < hand 1.0), the four-branch
  tome tree, aspects per player, pages per team.

## Decisions
- 2026-11-19 (Magic Design section 12): natural discovery, no fixed gate; four interchangeable base kinds with derived
  kinds by combination and inversion; strain with a lasting part (burden); tome pages per team, aspects per player;
  transmutation lossy at first, better with research and machines; familiars later; stylised glows by aspect, no gore;
  magic sight is a permanent buff, not a handheld instrument; plain English names, Latin as flavour.
- 2026-11-20: optional branch nodes give content (new methods), never % numbers; all % bonuses live in the skill tree.
  This replaces section 7's "research boosts" percentages.
- 2026-11-21 (section 14): burden 20+ shows a few optional Void and Rot mastery pages, never needed; Air and Storm mana
  use the existing seeded weather state (#1162), Air also from altitude; first slice 9 of 16 kinds (four bases, Aether,
  Frost, Storm, Shard, Rot), the other seven come with alchemy and wards; magic sight free while hidden, 10% of the
  pool reserved while shown; gems capped at 50% from gem inputs; dying does not lower burden; no inversions beyond the
  16 kinds in v1; the Factory tier 3 node is "resonance tuning", needing First Sight.
- Alchemy (decisions.md): one generic essence fluid with the aspect tagged per container or network; spills fizzle (no
  world spill yet, #1414); no ley thread (#1249).
- 2026-11-22 (#1614, decisions.md): yield order magic + tech together best, tech alone = magic alone, hand worst; a
  structure test fixes the order.
- 2026-11-23 (decisions.md, contract card): magic split by feature: crafting, machines and essence logistics are
  Progression's; spells, rituals and the adventure side are UI/UX and Adventure's.
- 2026-12-01 (#1001 comment, "User ruling"): pass 2 Q1-Q9 all as recommended: Q1 one feed (jars into tanks, 8 measures,
  pipe only); Q2 essence pipe feed for infused machines; Q3 altar a #1429 multiblock, core and 4 pedestals, no
  instability in v1; Q4 purification first, weather calling after the first rituals playtest (one call per team per
  in-game day, rain or clear); Q5 first slice P7, P1, P4, U1, U4, U3, flag on by default only after Dewey playtests it;
  Q6 three plain focus items in v1; Q7 hold P15 until #1695's tubes are designed (runes: plot or 64 m, 1 Aether measure
  a stack); Q8 electric magic machines follow #1427 tier variants, mana-driven ones have one form; Q9 owner split as
  proposed. The GUESS values stand as defaults until changed. Recorded in decisions.md (2026-12-08). Q5 and Q7
  superseded 2026-12-11 (below).
- 2026-12-11 (#3771, #3793; decisions.md "Magic as a full route", "Glyphs and wards"): magic on by default now; magic
  a full route with its own tech-free machines, magi-tech optional; T1-T3 re-gated plus a wand, starter spell and magic
  tools at T1; drawn glyphs back (freehand or quick-picked, a composable grammar, sigil + rings, inks and wand, taboo
  glyphs on living things); circle rituals at T2, altar at T5; wards spread T3-T6 with new kinds; sending runes wait for
  built tubes; late magic is a ley grid plus spell mastery.
- Later 2026-12-11 (#3793, #3664): glyph vocabulary (17 aspect sigils unlocked by study, 6 verbs, 4 modifiers with a
  ring cap per tier, shared with the spell grammar); magic travels off-world by waystones and gates; spell mastery, the
  ley grid and waystones/gates wait for a dedicated magic design session.
- Latest 2026-12-11 (#3808): late magic ruled (mastery by practice and trials, a shared anchor grid, waystones and
  gates, glyph works and familiars, tiers by materials and grid size, the seal at T15; see "Late magic").
- Superseded by pass 2: Magic Design section 3.2 "mana pipes carry one kind like a fluid" (now jars plus
  jar-into-tank); section 10 steps 6 and 9-12 (now the pass 2 task table).

## Build status and steps
Original steps 1-5, 7 and 8a merged before pass 2 (mana field #1248, magic sight #1249, discovery #1250, aspects and
tome #1251, siphon and jars #1252, research table #1327, alchemy v1 #1254, strain and burden model #1255). Pass 2
tasks (checked via gh api on 2026-12-08; the task issues stay open because PRs say "Completes", so merged PRs are the
evidence):
| Task | Issue | State |
|---|---|---|
| P1 siphons share a node | #1347 | merged (PR #2474) |
| P2 integer mana algebra | #2388 | merged (PR #2447) |
| P3 transmute.txt | #2389 | merged (PR #2448) |
| P4 jar into essence tank | #2390 | merged (PR #2499) |
| P5 phial MachineAction, run line | #1400, #1401 | merged (PRs #2536, #2570) |
| P6 far plots summary sim | #1402 | partly: test PR #2705 merged; issue open |
| P7 tome pages gate recipes | #1348 | merged (PR #2680) |
| P8 transmutation circle | #2391 | merged (PRs #2755, #2806) |
| P9 transmutation chamber LV/MV | #2392 | merged (PR #2794) |
| P10 mana mixer, infusion coil | #2393 | merged (PRs #2651, #2812) |
| P11 generators 1 | #2394 | open |
| P12 runic workbench | #2395 | open |
| P13 essence-infused machines | #2396 | open |
| P14 infusion altar | #2397 | open |
| P15 sending runes | #2398 | open, held by Q7 |
| P16 generators 2 | #2399 | open |
| U1 server magic state | #2400 | merged (PR #2446) |
| U2 spells.txt | #2401 | merged (PR #2413); see spells.md |
| U4 shrine | #2402 | merged (PR #2507) |
| U5 burden symptoms | #2403 | partly: shimmer and wisp merged (PR #2501); the shade unknown |
| U6 Arcane quest steps | #2404 | merged (PR #2411, steps a6-a11) |
| U7 finds | #2405 | merged (PR #2485) |
| U9 rituals v1 | #1259 | open (waits on P14) |
| U10 Arcane skill tree | #2407 | open |
| U12 wards | #2409 | open |
| U13 weather calling | #2410 | open, held by Q4 |
U3, U8 and U11 (casting and shapes) became the spell grammar, #2578: see spells.md. Flag: on by default since #3792 (user ruling 2026-12-11; Q5 kept it off until Dewey playtested the first slice,
superseded); RAYLIBGAME_MAGIC=0 turns it off. P15 is held until the tubes (#1695) are built (2026-12-11).

## Open questions
- The 2026-12-01 pass 2 ruling is recorded: decisions.md "Magic pass 2 answers (user, 2026-12-01, #1001 comment; recorded here 2026-12-08)"; features.md says "pass 2 answered 2026-12-01, recorded" (checked 2026-12-11).
- Magic Design section 9 and pass 2 section 9 leave unchecked: whether tome pages are saved through the team store
  (#1886), whether the warding charm item exists, and where the shade symptom stands.
- All balance numbers (transmutation against mining, dynamo EU, generator rates, siphon rate) are GUESS until a playtest.

## Not reached
- Research digest r-5832c2c5 (on the deweyserver share): not read from here; only its summary in #1001's comment.
