# Spell grammar after phase 1: plan for phases 2 to 7

For #2578 (Noita-style spell grammar gated by focus tier). Plan only, 2026-11-30: nothing here was built or run.
Sources: `build/spec-spell-phase1.md` (revision 2 + spike results), `build/research-spell-grammar.md` (roadmap
revision 3 and rulings rounds 1-6, which are binding), #1001 (Magic design pass) and its comments, the design note on
#1221 (Combat 7: projectiles and ranged weapons), the plan comment on #2581 (full translucency render path), and
lookups on staging `d0762fdd`. Every gameplay number is a GUESS. Sizes use CLAUDE.md (S half a session, M one, L 2-3).

**Phase numbering.** #2578's body says "7 phases after v1"; the research roadmap revision 3 has phases 1-10. This
plan uses revision 3's numbers and details phases 2-7 as asked; phases 8-10 (parity and balance, earthworks,
automation) are listed in section 5 only.

**Facts checked for this plan**
- `src/space/projectiles.h` is on staging (outline only): `Projectiles_Spawn`, `Projectiles_SetListener(listener, fn)`,
  `ProjEvent {Terrain, Part, Creature, Player, Expire}`, `ProjNext {Continue, Stop}` (no `Bounce`), kinds `Stone,
  Spear, Dart`. Unverified: how spawns replicate, the budgets, whether `ProjSpawn::id` can carry a plan-node tag (the
  #1221 note planned a `tag` field; the header shows none).
- #1222 (Combat 8: multiplayer resolution, server projectiles) is "In review", #1221 "In progress"; the core's owner
  is Lighting and Graphics.
- #2581 is "In progress" with Lighting and Graphics: nine S/M PRs, one protocol bump, no save change; its plan
  rejects dither as the main path.
- Not read: `spellrun.cpp`, `spellcompile.cpp`, `spellhost.cpp` as merged. Function names here quote the spec.

## 1. Overview

| Phase | Theme | Adds | Depends on | Size | Owner | Protocol / save | Order |
|---|---|---|---|---|---|---|---|
| 2 | Carriers that fly | `bolt`, `burst`; `shock`, `bleed`, `poison`; `if_creature`; hits and heals on other players; carrier visuals and sounds | F1 + F2; projectile core (#1221); #1222 for player damage; Art; audio | L | UI/UX and Adventure; Lighting and Graphics for core changes | 1 protocol number (GUESS: depends on how the core replicates spawns, unverified); no save | First |
| 3 | In-flight grammar | `on_end`, `each_bounce`, `pulse`; `speed`, `bounce`, `pierce`, `flat`, `seek`, `chain`, `split`, `area`, `duration`; `triple`; `orb`, `beam`; `if_ground`, `if_wet`, `if_dark`, `if_ley` | 2; `Bounce` in the core; #1222's rewind for `beam`; fluids and lighting for two conditions | M | UI/UX and Adventure; tokens to code_worker | 0-1 protocol number; no save | After 2 |
| 4 | Authoring and sharing | Editor polish, dry-run dummy, aim preview; scroll item; library; team spellbook; starter wand quest; book cleanup; hold-to-cast | G; #2404 (Arcane quest steps a3-a8) | L | UI/UX and Adventure | 1 protocol number (2-3 messages); save: spellbook blocks, no version bump expected | Beside 2-3, once G is merged |
| 5 | Small world effects | 5a: real light sources, `rune` (ley and shrine hosts), `blink`. 5b: `dig`, `place:<filler>`, `conjure` (mana-field material, 10 s), the material table | 3; #2581 for the field look; #2402 (shrine part); terrain engine; claims | L (5a M, 5b M-L) | UI/UX and Adventure; Lighting and Graphics for the fold mask and material table | 2-3 protocol numbers; **save version bump** (`spell_runes`, temporary ground) | After 3; 5a first |
| 6 | Physics and targeting | 6a: `push`, `pull`, `leap`, `float`, `anchor`, `lift`; creature mass and counter-magic data; `mark`; players lockable. 6b: propel / hover flight, armour enchant | 3; creatures and combat (#1215-#1222, Plan 12); the tech pack design for 6b | L (6a M, 6b M) | UI/UX and Adventure; Lighting and Graphics for creatures | 1 protocol number (buffs in `MsgMagicState`); no save bump expected | Beside 5 |
| 7 | Mana supply and kinds | 7a: pool by focus tier, essence consumables, jar-fed and ley-fed casting. 7b: `drain`, `douse`, freeze. 7c: inverse-kind world interactions | 5 (expiry list); Progression (essence, jars #2390 (jar pours into an essence tank)); fluids (Water); a design pass for 7c | L (7a M, 7b M) | UI/UX and Adventure; Progression for essence items; Water for the adapter | 1-2 protocol numbers (fluid replication unknown); no save expected for 7a | After 5; 7a may follow 2 |

Total for 2-7: about 14-16 sessions (GUESS: five L at 2.5, one M at 1-1.5), plus #2581 and three design passes
(inverse-kind interactions, world taint for phase 10, armour-enchant flight).

```
F1 -> F2 -> [2] -> [3] -> [5a] -> [5b] -> [7b]
G  -> [4]                \-> [6a] -> [6b]
            [2] -> [7a]             [7c] after its design pass
```

## 2. The phases

### Phase 2: carriers that fly

**Scope.** `SpellRun` learns carriers that exist over time. `bolt` rides the shared projectile core (listener 1);
`burst` is an instant sphere at a point. Hits on creatures and players resolve on the server; clients fly a visual.
Also here because the spec defers them to "phase 2": `if_creature` (it needs targets that are not creatures), and the
removal of `SpellGraph_FromLegacy` and the v1 text form of `RAYLIBGAME_MAGIC_SPELL`.

**Decisions and recommendations**

| Decision | Recommendation |
|---|---|
| Where flight lives | In the projectile core, not in `SpellRun`. Add to `SpellWorldApi` a `Launch(ctx, planNode, carrierToken) -> carrier id` and an inbound `SpellRun_OnCarrier(castId, planNode, event, at, target)` called by listener 1. `SpellRun` stays pure; tests use a fake that "lands" a carrier after N ticks |
| Token keys | Carrier keys `flies <projectile row>`, `speed <dm/s>`, `life <tenths of s>`, `radius <dm>`; `finds` gains `area` for `burst` (creatures and players within the radius, at most 8 targets (GUESS), nearest first) |
| End of an instance | No queued event **and** no live carrier; refund (b) is paid then. A carrier's `life` adds to `lastTick`; a bolt lives at most 6 s (GUESS) under the 840-tick cap |
| `on_hit` on a bolt | Releases on Creature and Player events; terrain and part hits end the bolt with no release (`on_end` is phase 3). An expired bolt refunds its payload, reason Miss |
| Determinism | The golden trace stays integer-only in the fake world. Real flight is float: scenarios check outcomes, never positions |
| Players as targets | Heals on other players in this phase. Damage only once #1222 is merged, under the friendly-fire setting and claims (ruling 4 on #2578). Question U2 |
| `SpellFx` | If the core already replicates spawns and ends (unverified), spells add only the kind colour; else `SpellFx` gains kinds 2 Spawn and 3 End |
| New damage effects | `shock`, `bleed`, `poison` are data rows on the existing `damage` handler (the spec's `status` key lists them): code_worker, with tome page lines |

**Risks.** The core's header differs from the #1221 note (no `tag`, no `Bounce`): agree both with Lighting and
Graphics before coding. Density sampling cost with many carriers on a dedicated server is unmeasured: the bench is
the gate. Projectile kills must use the PR K kill-credit helper.

**Tests.** Unit (fake world): bolt life counts in `lastTick`; a bolt hit releases `on_hit`; an expired bolt refunds
its payload; a burst hits every target in its radius and caps at 8; an instance ends only when its carriers are
gone; a second golden trace. Scenarios (runner): `magic/spell-bolt` (creature at 15 m: health on the hit tick, kill
credit to the caster), `magic/spell-bolt-wall` (no damage, Miss refund), `magic/spell-bolt-join` (host and client
agree on health), `magic/spell-bolt-bench` (32 carriers x 8 casters: ms per step, report-only). Capture: a bolt and a
burst at dusk.

**Issues to file**
- Spell phase 2: flying carriers in the runtime (`Launch`, carrier events, instance end rule)
- Spell phase 2: `bolt` on the shared projectile core (listener 1, `spell_bolt` row, plan-node tag)
- Spell phase 2: `burst` carrier and area delivery
- Spell phase 2: `shock`, `bleed`, `poison` effects and `if_creature` (data, pages, tests)
- Spell phase 2: spell hits and heals on other players (friendly-fire setting, claims)
- Spell phase 2: carrier visuals, lights and sounds per mana kind
- Spell phase 2: remove `SpellGraph_FromLegacy` and the v1 text form

### Phase 3: in-flight grammar

**Scope.** Everything that multiplies or bends a carrier. Mostly data plus one compiler rule per token class, so the
bulk goes to code_worker with a trace test per token. Absorbs #2408 (more spell shapes and effects) except `rune`.

**Decisions and recommendations**

| Decision | Recommendation |
|---|---|
| Static multipliers | `each_bounce` expands its payload once per allowed bounce (the `bounce` modifier's count, 2 by default); `pulse` 4 times at 15-tick spacing; `split` N carriers in a fan. All count against `maxExpanded`, so the wand stays small without a tier lock (rulings round 2) |
| Refunds | A bounce or pulse that never happened refunds its payload at instance end (reason Ended, silent like Branch if the first one fired) |
| `bounce` | Needs `ProjNext::Bounce` and the surface normal in `ProjHit`: a small core PR by Lighting and Graphics |
| `seek`, `chain` | Server-side target choice each 6 ticks (nearest hostile within 12 m (GUESS), or the hint); `chain` re-delivers to the next target within 6 m, at most 2 jumps a modifier |
| `beam` | Instant line through #1222's rewind (the note on #1221 says so). If #1222 is not merged, `beam` moves to phase 6 with `mark` |
| `orb` | A slow projectile row (2 m/s, 6 s (GUESS)), for `pulse` |
| Conditions | `if_ground` (a terrain hit), `if_wet` (fluid at the point), `if_dark` (light level near zero), `if_ley` (`lineFlow` above a threshold), sampled at scope start as in phase 1. Unverified: that a dedicated server has the light grid |
| `area`, `duration` | Generic modifiers defined now so phases 5 and 6 reuse them |

**Risks.** `split x pulse x echo` is bounded only by `maxExpanded` (40 on a scepter) and the pool. Client visuals
drift on bounces: the server's bounce event snaps them. If the light grid is client-only, `if_dark` moves to 5a.

**Tests.** Unit: a golden or error case per new token; expansion counts for `each_bounce`, `pulse`, `split`; unused
bounces refund; `chain` jumps twice; `seek` prefers the hint; the fuzz test with the new classes. Scenarios:
`magic/spell-bounce` (two payloads in a corridor), `magic/spell-combo` (research example 6 on a staff deck),
`magic/spell-conditions`. Extend `magic/spell-bench` to the worst scepter plan.

**Issues to file**
- Spell phase 3: triggers `on_end`, `each_bounce`, `pulse` (compiler expansion, refunds)
- Spell phase 3: flight modifiers `speed`, `bounce`, `pierce`, `flat`, `split`, `area`, `duration`
- Spell phase 3: `seek` and `chain` targeting on the server
- Spell phase 3: `orb` and `beam` carriers
- Spell phase 3: `triple` and the conditions `if_ground`, `if_wet`, `if_dark`, `if_ley`
- Projectile core: `ProjNext::Bounce` and the hit normal (Lighting and Graphics)

### Phase 4: authoring and sharing

**Scope.** What phase 1 cut from the editor (box select, zoom, undo, keyboard navigation, the dry-run dummy, the aim
preview, step hover), the three sharing routes of rulings round 3 (scroll item, blueprint-style library, team
spellbook; no text copy and paste), the onboarding of round 5 (starter wand, one pre-made spell, a guided first
build quest), and the spec's deferred cleanup of orphan focus books.

**Decisions and recommendations**

| Decision | Recommendation |
|---|---|
| Scroll storage | A scroll is an item with the record `b=<id>` and a one-slot book: the same server-owned table, no new limit to fight (records are cut at 255 characters on the net, per the spec). Writing a scroll copies the canonical text into a new book |
| Scroll use | Inscribing from a scroll copies it into a focus slot and keeps the scroll (GUESS; a consumed scroll makes sharing a chore). It "protects" a spell from a lost grave (rulings round 3). Question U5 |
| Library | Personal, per player, server-owned, 32 programs (GUESS); team spellbook 64, in the team store beside blueprints (`decisions.md` gives blueprints "team plus personal"). Both are lists of (name, canonical text, author) |
| Locked tokens | A shared program with locked tokens can be viewed (the `Locked` error names the pages) but not inscribed |
| Book cleanup | A sweep at world load over every `b=` record in inventories, chests, machines, graves and piles; books unreferenced for two loads in a row are dropped (GUESS). Unverified: one place that enumerates all item records |
| Undo | A draft history of canonical texts (at most 50), not command objects |
| Hold to cast | Holding re-casts when `waitMs` ends; an accessibility toggle, off by default |
| Quest | Extend #2404 (Arcane quest steps a3-a8): craft a wand, cast the starter, write Spellcraft, add `on_hit -> self -> heal`, inscribe |

**Risks.** Zoom changes every hit test of the custom canvas: do it last or cut it. A sweep that drops a live book is
data loss: the two-load grace and a log line per dropped book. Team spellbook edits race: last write wins, versioned.

**Tests.** Unit: the sweep keeps referenced books and needs two loads; spellbook text round-trips; a scroll inscribe
copies canonical text; a shared spell with a locked token is refused; undo and box select on the draft model without
ImGui. Scenarios: `magic/scroll-share` (join: A writes and drops a scroll, B inscribes it), `magic/spellbook-team`
(an entry reaches the other member within 1 s and survives a reload), `magic/starter-quest`. Captures: the editor
and the library pane.

**Issues to file**
- Spell phase 4: editor polish (undo, box select, zoom, keyboard navigation)
- Spell phase 4: dry-run dummy and aim preview
- Spell phase 4: scroll item (write, inscribe from, loot)
- Spell phase 4: personal spell library and team spellbook (messages, save block)
- Spell phase 4: starter wand quest (extends #2404)
- Spell phase 4: focus-book sweep for destroyed items
- Spell phase 4: hold-to-cast toggle

### Phase 5: small world effects

**Scope.** 5a: `light` becomes a real source (the spec: "real light sources are phase 5"), the `rune` carrier (placed,
waits, 8 a caster, 5 min, unlimited on a ley line or in a shrine, saved), `blink`. 5b: terrain at wand and staff
volumes on today's edit path (sphere strokes, 4 m3 and 60 m3 a cast): `dig` with a pickaxe-tier strength and full
yield, `place:<filler>` consuming 2 filler a m3, `conjure` with the single tinted mana-field material and a 10 s life
that `duration` extends. The edit queue, sliced jobs, volume carriers and undo are phase 9, not here.

**Decisions and recommendations**

| Decision | Recommendation |
|---|---|
| Split | Ship 5a first: it has the save bump and no terrain risk. 5b follows with the material work |
| Rune state | New server world state `spell_runes` (owner, body, position, normal, book-independent canonical program, host kind, expiry tick) with a `kSaveVersion` bump and a migration step. A rune stores its program text, not a book id, so it outlives its focus |
| Rune light | Each side adds a light-grid source from the replicated rune list. Whether the server needs the grid (creatures react to light, #1740 (creature lifecycle)) is unverified |
| Token parameter | `place` needs an item id, but a node's `param` is 0..999. Recommend a per-world filler index table shown as a picker (the id never enters the program text); a `g2` format with string params is the alternative and costs a converter |
| Dig tier | `min(researched dig page I-IV, focus cap)` (session default on #2479). Needs a `maxTier` byte in `TerrainEdit` and `MsgTerrainEdit` so clients fold the same result: one protocol number, Lighting and Graphics reviews |
| Conjure look | Wait for #2581's terrain PRs rather than build the dither interim (its plan rejects dither as the main path). Until then `conjure` can merge behind the flag with an opaque emissive placeholder |
| Expiry | A server-only list of temporary jobs, saved with the runes, replayed as a carve masked to the field material; catch-up at load |
| Claims and occupancy | Every edit passes `ClaimBlocks`; a fill keeps 1 m from players, animals and parts |
| `blink` | Destination not in solid, within 30 m, same body (`Host_TeleportPlayer`, unverified for remotes) |

**Risks.** Material code switches on the id in at least five files (research 3.1.1): the material table goes first
(S). Orphaned temporary ground after a crash: the saved list. A dig under a lake floods a base: claims only.

**Tests.** Unit: runes round-trip the save, expire at 5 min, never on a ley line, a ninth ends the oldest; `maxTier`
leaves hard rock; expiry carves only the field; `place` stops when filler runs out; the generator never emits the
field id. Scenarios: `magic/rune-trap`, `magic/rune-save` (with the migration golden), `magic/spell-dig` (yield,
`c.hashState("edits")`), `magic/spell-conjure` (there at 5 s, gone at 11 s, a player-placed block inside stays),
`magic/spell-dig-join` (edit hashes agree), `magic/spell-claim` (refused, no mana spent). Captures: a rune light in
a cave, a conjured span.

**Issues to file**
- Spell phase 5a: `light` as a replicated light source
- Spell phase 5a: `rune` carrier, the `spell_runes` save section and migration
- Spell phase 5a: ley-line and shrine rune hosts (with #2402)
- Spell phase 5a: `blink`
- Spell phase 5b: voxel material table (one row per material)
- Spell phase 5b: `maxTier` mask in `TerrainEdit` and `MsgTerrainEdit`
- Spell phase 5b: `dig` with tier and yield
- Spell phase 5b: `place:<filler>` and the filler picker
- Spell phase 5b: `conjure`, the mana-field material and the expiry list

### Phase 6: physics and targeting

**Scope.** 6a: movement effects as server-side buffs and impulses; the mass model and counter-magic data hooks on
creatures (resist, reflect, dispel, mass: rulings rounds 4 and 6: data only, nothing is immune); the `mark` carrier
on the lock-on target; players always lockable (round 4). 6b: flight as a propel or hover spell, or an enchant on
armour that follows the tech pack design (rulings round 1).

**Decisions and recommendations**

| Decision | Recommendation |
|---|---|
| Buffs | A per-player list on the server (kind, strength, end tick), applied after `Suit_ApplyStatsTo` in the remote step, replicated to the owner in `MsgMagicState` with a start tick so prediction agrees (research 3.3) |
| Hover ownership | One function combines suit and spell (`canHover = suit OR buff`) so neither clears the other |
| Creature impulse | New `Animals_Impulse(id, dv)` with `dv = impulse / mass`; the animal movement model is unverified, so start with a spike by Lighting and Graphics |
| `mark` | The existing `hint` in `CastRequest` carries the lock target (no message change); the server checks range, line of sight, life, team, friendly fire and claims. No valid target: Refused, nothing spent |
| PvP | Push, pull, lift and anchor on another player are hostile: the friendly-fire setting governs; nothing inside the target's own claim |
| Flight | Never the creative-fly pose path (#1922 (creative flight rubber-banding)); hover physics stepped by the server with upkeep (1 mana a second, GUESS). 6b waits for the tech jetpack / hoverpack design |
| Armour enchant | A new delivery target kind `armour` (`finds armour`), the effect stored in the armour's item record; needs its own short design note |

**Risks.** Rubber-banding if the client lacks the buff before its next predicted step. `float` must really slow the
landing (`gravityScale`'s use in the gravity step is unverified). Boss counter-magic is creature work, not here.

**Tests.** Unit: buffs expire on their tick; hover is suit OR buff; an impulse scales with mass; `mark` is refused out
of sight; resist scales damage. Scenarios: `magic/spell-leap-float` (research example 15: landing under 6 m/s, no
fall damage), `magic/spell-pull` (the creature ends within 2.5 m), `magic/spell-buff-join` (a client leaps: zero
position corrections), `magic/spell-push-pvp` (off by default). Capture: leap and pull.

**Issues to file**
- Spell phase 6a: movement buffs on the server and in `MsgMagicState`
- Spell phase 6a: `push`, `pull`, `leap`, `float`, `anchor`, `lift`
- Spell phase 6a: `Animals_Impulse` and creature mass data
- Spell phase 6a: counter-magic creature data (resist, reflect, dispel)
- Spell phase 6a: `mark` carrier and players as lock-on targets
- Spell phase 6b: propel and hover flight spell
- Spell phase 6b: armour as an enchant target (design note first)

### Phase 7: mana supply and kinds

**Scope.** 7a: the pool grows with focus tier, consumable essence (potions, crystals), jar-fed and ley-fed casting
(the spec's question 3: "bring x1.0 back"; research 1.4: a single-kind program fed its kind costs x1.0 and gains
x1.25 effect). 7b: `drain`, `douse` (water only, 2 m3 a cast), freeze (`chill` on water makes spell ice that expires
through the phase 5 list and pours its water back). 7c: violent interactions where inverse kinds meet in the world
(rulings round 2), after a design pass. Batteries, ley extractors and engines are phase 10 (Progression).

**Decisions and recommendations**

| Decision | Recommendation |
|---|---|
| Choosing the source | Automatic, no new input: a single-kind step uses, in order, a ley line of that kind underfoot (`lineFlow` above a threshold), then a jar of that kind in the inventory, then the pool. The HUD shows the source icon. The spec says the x1.5 is "one constant in `spellcompile.cpp`": it becomes a per-step factor chosen at the fire tick, with the price shown both ways in the editor |
| Jar accounting | Integer permille of a jar (#2388 (integer mana algebra in permille)); 1 jar = 8 measures is a GUESS on #2390. Refunds go back to the source that paid |
| Pool by tier | Wand 100, staff 150, scepter 220 mana (GUESS), from the held focus; `TooCostly` already takes `poolMaxTenths` |
| Essence consumables | Progression owns the items and recipes; the spells side only exposes "add N mana of kind K to the pool" |
| Fluid adapter | Water session writes `SpellFluid_Take/Pour` with the caps; never `AddSource`. First task: find how fluid changes reach clients (research: "not checked") |
| 7c | An on-demand design pass (Fable or Opus) before any issue beyond the tracking one |

**Risks.** Standing on a ley line is strictly better: phase 8's parity pass must price it. A refund can overfill a
jar: clamp. Fluid replication cost is unknown.

**Tests.** Unit: source order ley, jar, pool; a kind-fed burn costs 8.0 mana against 12.0 on Aether; mixed kinds
always pay Aether; a refund returns to the jar; the pool maximum follows the focus; ice expires and pours back.
Scenarios: `magic/spell-jar-fed`, `magic/spell-ley-fed`, `magic/spell-douse-shock` (research example 8),
`magic/spell-freeze-cross` (example 2), a join variant for fluids. Capture: an ice disc on a lake.

**Issues to file**
- Spell phase 7a: cast source selection (ley, jar, pool) and kind-fed pricing
- Spell phase 7a: pool size by focus tier
- Spell phase 7a: essence consumables restore mana (Progression)
- Spell phase 7b: fluid adapter for spells (Water)
- Spell phase 7b: `drain`, `douse` and freeze with spell ice
- Spell phase 7c: design pass: inverse-kind interactions in the world

## 3. Decisions for the user

| # | Question | Recommendation |
|---|---|---|
| U1 | #2578 says 7 phases, the research roadmap 10. Is "phases 2-7" this plan's reading (revision 3's numbers, with 8 parity, 9 earthworks, 10 automation after)? | Yes |
| U2 | Do spells damage other players from phase 2 (research) or only from phase 6 (the phase 1 spec's table)? | Phase 2 for heals; damage as soon as #1222 is merged, under the friendly-fire setting (off by default) |
| U3 | Who owns each phase? | UI/UX and Adventure builds 2-7; Lighting and Graphics owns the projectile core, fold mask, material table and creature impulse; Water the fluid adapter; Progression essence items; Art the carrier, rune and focus looks |
| U4 | Run phase 4 beside 2-3 in a second session, or after them? | Beside: it shares only `spelleditor.*` with nothing in 2-3 |
| U5 | Is a scroll kept or consumed when inscribed from? | Kept |
| U6 | Library sizes (32 personal, 64 team) and may any member edit the team spellbook? | Start there; any member |
| U7 | Split phase 5 into 5a (lights, runes, blink) and 5b (terrain), with the save version bump in 5a? | Yes |
| U8 | `conjure`: wait for #2581's terrain pass, or ship an opaque emissive placeholder behind the flag first? | Placeholder behind `RAYLIBGAME_MAGIC` so gameplay tests are not blocked; no dither path |
| U9 | Dig yield full and no Mining XP (session defaults on #2479): confirm? | Confirm |
| U10 | Is `beam` (instant line) in phase 3, or held for phase 6? | Phase 3 if #1222 is merged by then |
| U11 | Hold-to-cast toggle (phase 4)? | Yes, off by default |
| U12 | Kind-fed casting picks its source automatically (ley, then jar, then pool)? | Yes; a per-slot "pool only" switch later if players ask |
| U13 | Pool by focus tier 100 / 150 / 220 mana | Start there; tune in the phase 8 parity pass |
| U14 | Spell flight (6b): wait for the tech pack design, or ship propel / hover first with its own numbers? | Ship the hover spell with the flight pack's physics; the armour enchant waits |
| U15 | Does refunded mana take back strain (spec question 2, default no)? Still open in the research | Keep no |
| U16 | Three design passes (inverse-kind interactions, world taint, armour enchant): order them now? | Inverse-kind first (it blocks 7c); taint with phase 10 |

## 4. What can start beside F1, F2 and G, and what must wait

| Can start now | Why it is safe | Who |
|---|---|---|
| Phase 2 spec (`Launch` and carrier events, token keys, `SpellFx` choice) and the two core requests (plan-node tag, `Bounce` + normal) | Paper and an agreement | On-demand Opus or Fable; Lighting and Graphics |
| Token rows, page lines and tests for `shock`, `bleed`, `poison` | Data on the merged tokens and compiler | code_worker |
| `SpellRun` fake-world tests for flying carriers, written to fail (the spike S5 pattern) | `spellrun.*` is not in F1, F2 or G per the spec's file table | code_worker |
| Voxel material table refactor (5b prerequisite); #2581 PRs; creature mass and counter-magic data fields | Engine and creature data only | Lighting and Graphics |
| Read-only checks: fluid replication to clients, the light grid on a dedicated server, the animal movement model, an enumeration of all item records | Each closes an "unverified" above | Water; Lighting and Graphics; UI/UX |
| Design passes: inverse-kind interactions, armour-enchant flight | No code | On-demand Fable or Opus |
| Library and team spellbook data model (no UI, no messages yet) | New files on `focusbooks.*` (PR E) | UI/UX; its messages after F2 reserves its protocol number |

| Must wait | For |
|---|---|
| Any change to `spellhost.cpp`, `magicsight.cpp`, `spellfx.*`, the cast messages; `bolt` in the game; removing `SpellGraph_FromLegacy` | F1 and F2 merged |
| Editor polish, scroll and library UI, dry-run, aim preview | G merged |
| Starter wand quest | F1 and G |
| Spell damage on players, `beam`, PvP pushes | #1222 merged |
| Phase 3 | Phase 2 and the core's `Bounce` |
| Runes, world effects | Phase 3; the save version reservation |
| `conjure`'s final look | #2581's terrain PRs |
| 6b flight | The tech pack design |
| 7b, 7c | Phase 5's expiry list; the Water adapter; the design pass |

## 5. After phase 7 (from roadmap revision 3, not planned here)

| Phase | Slice | Size | Owner (GUESS) |
|---|---|---|---|
| 8 | Parity and balance: scripted tier-by-tier comparison against #1614 (machine components cost model), worst-case bench, the full page set | M | UI/UX and Adventure with Progression |
| 9 | Earthworks: edit queue, sliced jobs, `bore` `wall` `floor` `span`, 800 m3 scepter volume, undo, job log | L | Lighting and Graphics (terrain engine) with the spells session |
| 10 | Automation: spell engines in loaded plots, mana batteries and ley extractors, world taint | XL | Progression; a taint design pass first |

Where the phase 1 spec's deferred items land: `SpellGraph_FromLegacy` removal, `if_creature` (2); hits on players (2
or 6, U2); book cleanup, scrolls, library, team spellbook, starter quest, editor polish (4); real light sources,
`dig`, `place`, `conjure`, runes (5); push, pull, flight, `mark` (6); casting at x1.0 (7); the `after + echo` heal
balance (8); instances in flight stay unsaved (no phase).
