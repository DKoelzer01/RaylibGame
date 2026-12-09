# Spell grammar research: Noita-style casting for RaylibGame

Read-only research, 2026-11-29, worktree `RaylibGame-c9`, branch `c9ui-1253-cast` (casting v1, #1253 (spell grammar v1: foci, casting and the pool)).
Line numbers are from this worktree; shared-branch lookups were against staging `5dff9a0a`. Nothing was built or run.
Every number in this report is a GUESS for the user to tune. Notes on other games are from memory, not fetched.

## 0. Summary

- Today a spell is one shape + effects + modifiers (`src/space/spells.h:32`), costed by `Spell_CostTenths` (`spells.h:35`), cast by
  `Cast_Attempt` (`src/space/spellcast.cpp:28`), and its effects run **on the client against the local session**
  (`src/space/magicsight.cpp:146-166`: heal writes `LocalSession().survival`, burn calls `Animals_HitEvent` on the aimed animal).
  Light and Dig are not wired. There is no spell projectile, no cast message, no server-side spell code.
- Recommendation: an **ordered sequence of parts with Noita's draw rules, compiled at edit time into a finite tree**. The
  runtime never loops: recursion and repeats are unrolled by the compiler against the focus's caps. Cost, strain, burden,
  node count and terrain-edit count are all known before the cast and shown in the editor.
- The server compiles and runs the program from the focus item's own record; the client sends only "cast slot N, aim".
- Largest missing piece: a server-side spell world (projectile entities, event queue, world-effect adapters). It should be
  one projectile core shared with #1221 (Combat 7: projectiles and ranged weapons) and #1222 (Combat 8: server projectiles).
- Scope: 10 phases after casting v1 lands, about 18 sessions.
- **Revision 2 (user's added scope, 2026-11-29):** temporary ground is a new mana-field material paid in mana alone
  (`conjure`); permanent ground is a filler chosen in the spell and consumed by volume (`place:<filler>`); digs yield
  material at a strength tied to progression; large terrain works are budgeted by tier and mana and made safe by
  infrastructure, not capped away (new section 3.1, new materials in 3.1.1); spells can be automated by a machine or a
  ley-fed rune (3.2); physics effects (push, pull, lift, float, fly, leap) and a lock-on carrier are in the grammar (3.3).

## 1. Recommended grammar

### 1.1 Parts (the token types)

A spell is an ordered list of **parts** (the name the code already uses: `Spell_Parts`, `foci.txt` "parts"). Six classes:

| Class | What it is | Examples (ids) | Draws |
|---|---|---|---|
| Carrier | The thing that exists in the world and delivers effects. Replaces "shape". | `touch`, `self`, `bolt` (today's `projectile`), `orb` (slow, floats), `beam` (instant line), `burst` (sphere at a point), `rune` (placed, waits), `mark` (straight onto the lock-on target, 3.3) | its effects |
| Carrier, earthworks | Carriers whose delivery is a volume (3.1). | `bore` (a cylinder along the aim), `wall` (an upright box at the aim), `floor` (flatten a disc at a height: carve above, fill below), `span` (a box from the caster's feet to the aim: bridge or ramp) | its effects |
| Effect | What happens where the carrier delivers. Has a mana kind. | `burn` fire, `chill` frost, `shock` storm, `bleed` shard, `poison` rot, `heal` life, `light` fire, `dig` void, `place:<filler>` earth (permanent; the part stores a filler item id, 3.1), `conjure` (temporary mana-field ground in the spell's kind, 3.1.1), `hold` still, `drain` drought, `douse` water, `blink` air | 0 |
| Effect, physics | Changes how the target moves (3.3). | `push`, `pull` (steam or air), `leap` (air: the caster along the aim), `lift` (air: hover), `float` (mist: slow fall), `fly` (air: levitation with upkeep), `anchor` (still: cannot be pushed) | 0 |
| Modifier | Changes the next carrier's numbers. | `power`, `range`, `area`, `duration`, `speed`, `bounce`, `pierce`, `flat` (no gravity), `seek` (homes; on the lock-on target when there is one), `chain`, `split` (N copies in a fan) | 0 (prefix) |
| Trigger | Gives the next carrier a payload. | `on_hit`, `on_end`, `after` (timer), `each_bounce`, `pulse` (every 0.25 s, up to 4) | 1 group after the carrier |
| Multicast | Casts several groups at once. | `twin` (2), `triple` (3) | N groups |
| Control | Compile-time structure and run-time tests. | `repeat` (x3), `echo` (re-cast the enclosing group), `if_creature`, `if_ground`, `if_wet`, `if_dark`, `if_ley`, `if_hurt`, `else` | 1 group (2 with `else`) |

### 1.2 Ordering semantics (the draw rules)

Recursive descent over the sequence, left to right. "Draw" means "parse the next group".

```
program := group*                         one group is fired per cast (see 1.5)
group   := multicast | control | cast
multicast := (twin|triple) group{N}
control := repeat group | echo | if_x group [else group]
cast    := modifier* trigger* carrier effect* payload{number of triggers}
payload := group
```

- **Modifiers bind forward** to the next carrier only. Modifiers in front of a multicast apply to every carrier it draws
  (as in Noita). Nothing is inherited into payloads except the cast's mana kind.
- **Effects bind backward**: they follow their carrier until a part that is not an effect. This keeps today's
  shape + effects model as the simplest program (`bolt burn`, `self heal`).
- **A trigger's payload is cast from the event**: origin = where the event happened, direction = the carrier's velocity
  (surface normal for `rune`), target = the creature or player hit, if any. `self` in a payload is always the caster.
- **No wrap-around.** A draw past the end of the sequence yields nothing (the editor shows "nothing to draw" as a warning).
  Noita's wrapping, shuffle, hand and discard are deliberately out (see 1.8).
- **`echo`** is the recursion: as a payload it means "cast the group this trigger belongs to again". The compiler unrolls
  it to the focus's echo depth and stops; there is no run-time recursion.
- **Conditions** are tested when the payload fires, on the event's context (hit a creature, hit ground, point is in fluid,
  light level at the point is near zero, a ley line of any kind flows at the point, caster under half health).

### 1.3 The compiled plan and the caps

`Spell_Compile(parts, focusType, unlockedParts)` returns a **plan**: a flat array of nodes (carrier, resolved numbers,
effect list, trigger kind, condition, child indices), or an error with the index of the offending part. Pure, integer
math (tenths and permille as today), same code on client (editor) and server (validation).

| Cap (per focus, in `foci.txt`) | Wand | Staff | Scepter | Why |
|---|---|---|---|---|
| Sequence capacity (parts) | 5 | 9 | 14 | Today 3/5/8 (`resources/data/foci.txt:6-8`); a trigger chain needs at least 5 |
| Effects per carrier | 1 | 2 | 4 | Today's `effects` column |
| Trigger depth | 1 | 2 | 3 | Payload inside payload |
| Multicast width | none | twin | triple | |
| Control parts | none | `repeat` | all | |
| Echo depth | 0 | 0 | 3 | |
| Expanded nodes per cast | 4 | 12 | 40 | The hard bound on work per cast |
| Terrain volume per cast | 4 m3 | 60 m3 | 800 m3 (about 51,000 lattice points) | A budget, not a wall: more goes through sustained casting or automation (3.1, 3.2) |
| Dig strength (pickaxe tier equivalent) | from the `dig` page tier, at most 1 | at most 3 | at most 4 | `PickTierFor` (`src/engine/tools.h:39`); see 3.1 |
| Slots | 2 | 4 | 6 | Unchanged |
| Wind-up / cast delay / recharge | x1.0 / 0.25 s / 0.8 s | x1.15 / 0.35 s / 1.2 s | x1.3 / 0.5 s / 1.8 s | Wind-up as today (`foci.h:17`) |

### 1.4 Fit to this game's mana rules

- **Cost** is paid once, up front, for the whole expanded tree: each node is (carrier + effects) x its modifiers' factors,
  as `Spell_CostTenths` does now; `repeat`, `split`, `each_bounce`, `pulse` and `echo` multiply by their static count; an
  `if/else` pays the dearer branch; a trigger adds x1.1 to its payload. The pool (100 Aether, `magicsight.h:27`) is the
  natural limiter: a program dearer than the pool's maximum cannot be inscribed.
- **Terrain is priced by volume**, not per edit: `dig` about 0.04 mana a m3 of soft ground and 0.10 of rock;
  `conjure` about 0.12 a m3 (x duration), no items; `place:<filler>` about 0.03 a m3 plus 2 of its filler a m3 from
  the caster (the terrain tool's rate, `terraintool.h:94`). The editor shows the worst case (the whole shape solid or
  empty); the cast charges what the shape really holds or adds, and refunds the rest. A `place` that runs out of
  filler stops there, slice by slice. An 800 m3 rock dig is about 80 mana: one scepter cast, 40 strain.
- **Kinds.** A program whose effects are all one kind can be fed that kind (a jar, or standing on its ley line) at x1.0
  cost and x1.25 effect (the magic doc 3.1); any program runs from the pool on Aether at x1.5 (`spells.h:34`). Two inverse
  kinds (Fire and Frost) **on one carrier are a compile error** ("they cancel"). Inverse kinds on different nodes are
  allowed only on Aether and add dissonance strain (+5 per inverse pair).
- **Strain**: unchanged rule, new measure: a "big spell" is 5 or more expanded nodes (today 5 parts, `spellcast.h:26`);
  strain = spent x 0.5 (`spellcast.h:24`). A 90-mana scepter cast leaves 45 strain: two in a row is a backlash.
- **Burden**: 2 per Void or Rot effect node in the expanded tree (today 2 per cast, `spellcast.cpp:40`), capped at 5 per
  cast (the doc: "1-5 each"). The warding charm still cuts it.
- **Misfire** at Frayed and above: the whole cast fizzles for half, as now (`spellcast.cpp:35-37`).
- **Tome pages**: every part names the page that unlocks it (`TomePage::unlocks`, `src/space/tome.h:25`); classes come in
  page order: carriers and effects, then modifiers, triggers, multicast, control. Team-scoped, as the tome already is.

### 1.5 The focus state machine (deck cycling, no shuffle)

Each slot holds one sequence. A cast press fires the **next top-level group** of the active slot, then waits the cast
delay; after the last group the focus recharges and returns to the first group.

`Idle -> WindUp(group) -> Fire -> CastDelay -> Idle (next group) | Recharge (after the last group) -> Idle`

- A stagger during the wind-up interrupts it and spends nothing (`Windup_Step`, `spellcast.cpp:106`).
- Switching slots resets the position. Position is not saved.
- Simpler variant if the user prefers: one slot = one group, no cycling, only cast delay. It loses the "three chills then
  a shard" style of combo (example 6) and saves about half a session.

### 1.6 Worked examples

Costs use today's table (`resources/data/spells.txt`) plus guessed new parts; they show the arithmetic, not the balance.

| # | Problem | Program | What happens | Focus |
|---|---|---|---|---|
| 1 | Tunnel and keep the party alive | `bounce each_bounce bolt dig burst heal` | A void bolt carves a 1 m sphere at each of 2 contacts (the rock goes to the caster's inventory); each bounce releases a heal burst. 3 nodes, about 8 m3, +2 burden. | Staff |
| 2 | Cross water | `flat pulse bolt burst chill` | A flat-flying bolt pulses 4 frost bursts; each freezes the water surface under it into an ice disc. 5 nodes. Needs the freeze adapter (section 3). | Staff |
| 3 | Bridge a ravine | `range duration span conjure`, or `range span place:stone` | A 2 m wide deck from the caster's feet to the aimed far edge, 30 m, about 60 m3. Conjured: a glowing amber field, 7 mana, gone after 2 minutes. Placed: real stone for 120 stone from the pack and 2 mana. | Staff |
| 4 | Light a cave | `split on_hit bolt rune light duration` | Three bolts fan out; where each lands it leaves a glowing mark for 5 minutes. 6 nodes. | Staff |
| 5 | Heal allies at range | `seek chain chain bolt heal` | A bolt homes on the nearest hurt ally, heals, and jumps to two more within 6 m. 1 node. | Wand |
| 6 | Combat combo (deck) | `bolt chill` `bolt chill` `bolt chill` `power bolt bleed` | Four groups fired in turn: three chills freeze (`kChillFreezeStacks`, `src/space/damage.h:29`), then a heavy shard hit. | Staff |
| 7 | Trap | `on_hit rune hold twin burst burn after burst shock` | A rune that roots what steps on it, burns at once and shocks a second later. 4 nodes. | Scepter |
| 8 | Wet then shock | `on_hit bolt douse burst shock` | The bolt pours 0.2 m3 of water where it lands; the shock burst gets the water bonus (`kShockWaterFactor`, `damage.h:33`). | Staff |
| 9 | Escape | `if_hurt on_hit bolt self blink else bolt burn` | Under half health the bolt carries you to where it lands; otherwise it is a fire bolt. | Scepter |
| 10 | Long corridor | `on_end pierce bolt dig echo` | A boring bolt digs, and at its end casts itself again, 3 deep: four segments. 4 nodes, +5 burden. | Scepter |
| 11 | Ley lantern | `rune light duration` on a Fire line | A rune placed where `lineFlow` (`src/space/manafield.h:71`) is above a threshold is fed by the line and does not expire. | Wand |
| 12 | Mine shaft | `area area range bore dig` | A 3 m wide, 40 m long bore along the aim: about 280 m3 in one cast, ore and stone to the inventory (overflow drops as piles). Rock above the spell's tier is left standing. | Scepter |
| 13 | Level a building site | `area area area floor dig place:dirt` | Everything above the caster's feet within 12 m is carved, every hollow below is filled with dirt: a flat pad. The dig's yield is credited first, so the cut pays for the fill where it can. Mixed Void and Earth, so Aether pricing. | Scepter |
| 14 | Yank a creature in | `mark pull` then `mark hold` | The locked-on creature is pulled to 2 m in front of you; the next press roots it. Deck cycling, no aiming. | Staff |
| 15 | Leap and land | `self leap after self float` | A jump along the aim (12 m/s), then one second later slow fall for 4 s: no fall damage. | Wand |
| 16 | Vortex trap | `on_hit rune pull twin burst burn after burst push` | A rune that drags in whatever steps on it and everything within 5 m (creatures, loose piles, projectiles), burns, then throws it all outward. | Scepter |
| 17 | Wings | `duration self fly` | Levitation with steering while it holds 20% of the pool and drains 1 mana a second; when it ends, 2 s of `float` come free. | Scepter |

Example 1 cost: bolt 4.0 + dig 5.0 = 9.0, x1.3 bounce = 11.7; payload burst 3.0 + heal 8.0 = 11.0, x1.1 trigger, x2 bounces = 24.2;
total 35.9 mana on Aether pricing x1.5 = 53.9 (mixed Void and Life), or split into two pure-kind spells for less.

### 1.7 What Noita does: copy / don't copy

| Copy | Don't copy |
|---|---|
| A linear sequence where order is the syntax | Shuffle wands and random draw order (unreadable, bad for a planned build) |
| Modifiers apply to the next projectile; multicast draws N | Wrap-around draws and the hand/discard quirks (the source of most "exploit" builds, and of unbounded mana-free loops) |
| Trigger, timer and expiration payloads, nestable | Unbounded recursion tricks (Greek letters, Divide By chains); `echo` and `split` give the idea with a static bound |
| Cast delay and recharge as separate numbers | Limited-use charges and always-cast (item economy the game doesn't need yet) |
| Capacity and stats on the wand as the gate | Wands as random loot; here foci are crafted and parts come from tome pages |
| Conditionals as parts (Requirement spells) | The falling-sand chain reactions: world effects go through capped adapters (section 3) |

Other systems worth a look: **Psi** (Minecraft mod): a spell is compiled and its complexity, potency and cost are checked
against the casting device's stats before it can be used; the closest match to "focus caps + live readout". **Mages of
Mystralia**: behaviours, augments and triggers linking one spell to the next; shows how to teach trigger chains with
puzzles. **Hex Casting**: a full stack language; a useful upper bound on what not to build (no variables, stack or
arithmetic here). The current design's basis, Ars Nouveau (form + effect + augment), is the degenerate one-node case.

### 1.8 Deliberately left out

Variables, arithmetic and free-form scripting; run-time loops; summoning (familiars are decided as "later", the magic doc);
building parts by spell (multiblocks are "no auto-build", `docs/notes/decisions.md:168-169`); fire spreading on terrain
(no such system exists); damage to built parts; spell-vs-spell collisions.

## 2. Execution model

### 2.1 Shape

```
edit time   parts (item record) --Spell_Compile--> plan (finite tree)          client and server, pure
cast        CastRequest(slot, aim) -> server: read the focus record, compile, Cast_Attempt, spawn root node
run         SpellWorld: entities (carriers in flight) + event queue + per-tick budgets -> world-effect adapters
replicate   SpellFx (spawns, ends, events), existing TerrainEdit / Damage / Animals / MagicState messages
```

It is a tree walker, not a bytecode VM: an event (hit, bounce, timer, end) on an entity looks up its node's children and
spawns them. Because the plan is finite and every entity has a lifetime, a cast always ends.

### 2.2 Budgets

| Budget | Value | Enforced |
|---|---|---|
| Expanded nodes per cast | 4 / 12 / 40 | Compile time |
| Trigger depth, echo depth | 1-3, 0-3 | Compile time |
| Mana for the whole tree | <= pool max | Compile time and `Cast_Attempt` |
| Live entities | 32 per caster, 256 per server | Spawn: the oldest of that caster ends early |
| Entity lifetime | 10 s (creature shots use 6 s, `src/space/animals.cpp:864`); runes 300 s, 8 per caster | Step |
| Node spawns processed | 64 per tick, the rest next tick | Event queue |
| Terrain volume | 4 / 60 / 800 m3 per cast; applied through the body's edit queue at a server rate (3.1), never a hard total | Adapter and queue |
| Fluid moved | 2 m3 per cast | Adapter |
| Sub-steps per entity per tick | 8 (speed cap 120 m/s at 0.25 m steps) | Step |

### 2.3 Simulating carriers

- **Where it steps**: on the sim thread in the fixed 60 Hz step (`docs/notes/architecture.md:24-26`: `SimTime()`/`SimDt()`),
  on Offline and Host only (`gNetRole`). `Planetoid::densityAt` is a main-thread helper (`src/engine/worldtypes.h:165`), so
  the spell world is not a job. The factory's 20 Hz thread is not involved.
- **Model to copy**: creature shots (`animals.cpp:833-898`): body-local position and velocity, gravity toward the body's
  centre, `densityAt(pos) >= ISO_LEVEL` for the ground (`animals.cpp:870`), a segment-to-capsule test for players
  (`Melee_SegmentDistance`, `animals.cpp:874, 887`), remote players from `gAnimalTargets` (`src/space/animals.h:133-134`).
- **Precision traps**:
  - Creature shots keep `Vector3` body-local positions. At planet radius a float has a coarse step (about 0.5 m at
    6,000 km, a few mm at 50 km; the bodies' radii were not checked). Keep spell entities as `FramePos` (`src/engine/frames.h:28`:
    body NetId, `DVec3` position and velocity in the body's Fixed frame) and convert to float only at the `densityAt` /
    `TerrainEdit` boundary, the way `MsgTerrainEdit` carries a `DVec3` centre (`src/engine/netproto.h:309`).
  - Never the render origin: frames.h:8-9 forbids it, and creature code still passes `world.renderOrigin` in places.
  - Point sampling tunnels through thin walls: sub-step so a step is at most one lattice cell (0.25 m, `decisions.md:63`).
  - Gravity: use `Frames_Acceleration` (`frames.h:57`) when `RAYLIBGAME_FRAMES=1`, else the body's g; fluids already scale
    by the body's g (#1942 (fluids scale by g)). Creature shots hard-code 9.81 (`animals.cpp:868`).
  - Bodies have a `scale` (`hostserver.cpp:1895` multiplies by `p->scale`): radii and reach must be scaled the same way.
- **Hits**: terrain by density; creatures by `Animals_Nearest` (`animals.h:98`) as the broad phase and a segment test
  against `Animals_Position` (`animals.h:99`); players by the capsule above; parts need a plot-cell ray query (the terrain
  tool is already blocked by parts, `decisions.md:26-27`; the function was not located in this pass).
- **Bounce**: reflect on the density gradient (`field->normal(hit, edits)`, as `hostserver.cpp:1901`).

### 2.4 What the protocol must carry

`kNetProtocol` is 75 on staging (`netproto.h:20`); 74 is MagicState (`tools/ci/protocol_reservations.txt:56`). About seven
new numbers over the phases, each reserved when its PR is cut: the three below, the dig tier in `MsgTerrainEdit`, the
chunk-restore message for undo (3.1), the spell engine part type in `NetPart` and its `MachineAction` (3.2).

| Message | Direction | Content | Model |
|---|---|---|---|
| `CastRequest` | client -> server | seq, slot, aim direction, the lock-on target's NetId (0 none), (start of wind-up, so the server fires when it ends) | `MsgEditRequest` (`netproto.h:323`) |
| `FocusEdit` | client -> server | the focus's inventory cell, slot, the new part list | `MsgSetGem` (`netproto.h:278`); answered by an `InventoryDelta` with `newData` (`netproto.h:337`) |
| `SpellFx` | server -> client | spawns (id, node kind, body, pos, vel, colour kind, seed), ended ids, events (bounce, burst, rune armed) ; unreliable | `MsgCreatureFx` (`netproto.h:293-299`) |

Reused as they are: `MsgTerrainEdit` broadcast in the server's order (`netproto.h:307`, `hostserver.cpp:1973-1974`),
`MsgDamage` (`netproto.h:289`), the Animals snapshot, `MsgVitals`, and `MsgMagicState` for pool, strain and burden
(`netproto.h:282`, #2400 (per-player magic state on the server)). The cast outcome (fizzle, no mana, refused) rides with the
MagicState update plus a refusal code, as edits do (`MsgEditRefused`).

### 2.5 Prediction and authority

- Authoritative on the server: the cast decision, the pool, every hit, every world change, the misfire roll (the seeded
  stream `spellcast.h:32` already asks for; today it is a static LCG on the client, `magicsight.cpp:185-186`).
- Predicted on the casting client: the wind-up animation and sound. The request goes out at wind-up **start**, so the
  server's spawn arrives about when the wind-up (0.35 s and up) ends: no visible latency at normal pings.
- Visual only on clients: carriers fly from the spawn message with the same integration code (as creature shots: "it
  flies them itself", `netproto.h:290`); bounce and end events correct them. A client never applies damage or edits itself.

### 2.6 Anti-cheat

- The client never sends a program with a cast. The server reads the held focus from its own copy of the inventory
  (`HeldItem`, `RemoteHeldData`, `hostserver.cpp:1235-1236`), compiles it and runs that.
- `FocusEdit` is validated: the item is a focus the player holds, every part is unlocked for the player's team
  (`Tome_Team`, `TomeState::Has`, `tome.h:50-52`), and `Spell_Compile` passes for that focus type. A bad edit changes nothing.
- Rate: a `NetGuard` limit for `CastRequest` (about 6 a second, burst 12; `src/space/netguard.cpp:11-36`) in front of the
  server's own cast-delay and recharge clock, as edits have a token bucket behind theirs (`hostserver.cpp:1916-1924`).
- Aim origin is the server's player eye (`hostserver.cpp:1891-1894`), never a client position.
- Claims: every terrain edit and creature hit from a spell passes `ClaimBlocks` (`hostserver.cpp:1615`; used for edits at
  `:1897` and animals at `:1221`).

## 3. World-effect API

"Server-safe" = callable on the host with its own validation and replication already in place.

| Interaction | Exists? | Where | To build | Danger / cap |
|---|---|---|---|---|
| Carve terrain (dig) | Yes, engine | `ApplyTerrainEdit(s)` `src/engine/world.h:178-179`; `TerrainEdit` sphere or oriented box `src/engine/voxel.h:102-122`; mantle check `editable` `voxel.h:137` | The edit queue, tier mask and volume yield of 3.1; a spell wrapper beside `OnEditRequest` (`hostserver.cpp:1885-1977`) | **High**: see 3.1 |
| Large edit batches | Yes | `FoldTerrainEditsAsync` / `PublishTerrainFold` `world.h:184-191`, `world.cpp:1999-2021` | 3.1 | A publish fails if any other edit landed meanwhile (`world.cpp:2015`) |
| Fill terrain (place) | Yes | `TerrainEdit.fill` + `paint` `voxel.h:112-113`; volume measure `TerrainTool_PlaceCost` `src/engine/terraintool.h:94` (reuse it to price mana) | Same queue. `place:<filler>`: the stored filler by volume (`TerrainTool_FillerMaterial`, `terraintool.h:101`). `conjure`: a mana-field material, no filler, expiry (3.1.1) | Burying players, animals or builds; orphaned temporary ground |
| Remove fluid (drain) | Yes | `Fluid::Take` `src/engine/fluid.h:109` | Adapter with the 2 m3 cap | The sea and rivers are infinite and free to take (`fluid.h:107-108`): harmless but pointless |
| Add fluid (douse) | Yes | `Fluid::Pour` `fluid.h:110`; kinds `fluid.h:102-105` | Adapter, water only at first | Flooding builds; never expose `AddSource` (`fluid.h:123`: a permanent spring) |
| Freeze water to ice | No | `VoxelMaterial::Ice` exists but planets draw it as snow (`voxel.h:79, 492`) | Take the water, fill with the new spell-ice material; it melts through the temporary-ground expiry (3.1.1), which pours the water back | - |
| Flooding from a dig | Yes, by design | `Fluid::OnTerrainEdit` `fluid.h:51`, called after every fold (`world.cpp:2050-2051`); "the sea can flood a channel", `decisions.md:108` | A batch notifies at most 64 of its strokes (`world.cpp:2050`): big jobs need a per-region notify | A bored tunnel under a lake drains it into a base: claims |
| Fluid state in multiplayer | Not checked | - | Find how fluid changes reach clients before phase 6 | Unknown cost |
| Fire, heat or cold on terrain | No | Burn is a creature and player status only (`damage.h:20, 27`) | Nothing in v1 | Leave out |
| Dynamic light (carrier glow, flashes) | Yes, client | `Scene::localLights` `src/engine/scene.h:61`; fillers `Events_AddLights` `src/space/events.h:26`, `Animals_AddLights` `animals.h:56` | A `Spells_AddLights` per frame from the client's visual entities | Tile list holds 15 lights a tile (`src/engine/locallights.h:7`) |
| Static light (rune light) | Partly | `LightGrid::AddSource/RemoveSource` `src/engine/lightgrid.h:53-54`; game grid `LightLevel_At` `src/space/lightlevel.h:20` | Runes as replicated, saved entities that each side adds as a source; the server needs the grid too because creatures react to light (#1740 (creature lifecycle)) | 8 runes a caster |
| Damage to creatures | Yes | `Animals_HitEvent` `animals.h:107`, `Animals_HitNetEvent` `animals.h:151` (drops); types `damage.h:19`, statuses `damage.h:20` | A data map from effect to type and status (today two string compares, `magicsight.cpp:161-162`) | Kill credit and drops to the caster (`hostserver.cpp:1243-1252`) |
| Statuses root, knockback | No | `mana.txt:20, 29` name them; `StatusKind` has only burn, chill, shock, bleed, poison | Add Root; knockback as an impulse | - |
| Damage to players | Yes | `Combat_DamageFor` `src/space/combat.h:57`; remote hook `hostserver.cpp:1194-1206`; parry and dodge apply (`combat.h:38-39`) | Friendly-fire rule (`DamageEvent::faction`, `combat.h:37`) | PvP griefing: decision 4 |
| Heal a player | Local only | `magicsight.cpp:152` writes the local session | Server: the remote's `survival.health`, then `MsgVitals` | - |
| Heal a creature | No | - | `Animals_Heal(index, amount)` for tamed animals | - |
| Push / pull / leap | Players: yes | `Player::pendingPush` `src/engine/player.h:109-111` (applied at `player.cpp:526-544`); knockback uses it (`combat.cpp:198`) | Animals, piles and carriers: 3.3 | Shoving players off cliffs: counts as PvP |
| Lift / float / fly | Players: mostly | `canHover`, `hovering` `player.h:45-48`; `gravityScale` `player.h:53` ("spells/effects (e.g. featherfall)") | Timed buffs on the server: 3.3 | Flight speed against streaming; fall at the end |
| Hold / stagger | Partly | `Poise_Stagger` `damage.h:103` | Root status | - |
| Teleport (blink) | Yes, for ops | `Host_TeleportPlayer` `src/space/hostserver.h:59` | Destination checks: not in solid (`densityAt`), within 30 m, same body | Clipping into terrain (#1442 (inside-solid flag)) |
| Ley and mana queries | Yes | `ManaField::lineFlow` `manafield.h:71`; `Magic_Field` `src/space/magic.h:14`; seed-derived, so the server agrees | - | - |
| Particles, sound | Yes, client | `Particles_Emit` `src/engine/particles.h:41` | Bursts keyed by mana kind colour (`mana.txt`) | Reduce-flash setting |
| Summon | Exists | `Animals_Spawn` `animals.h:94` | Leave out | - |
| Place or break parts | Exists | `OnPartRequest` `hostserver.cpp:2057` | Leave out | - |

### 3.1 Terrain at scale: mining, building, earthworks

**Rules (user, 2026-11-29).** Temporary ground (`conjure`) is a mana-field material: mana by volume, no filler, it
expires (3.1.1). Permanent ground (`place:<filler>`) is a real filler chosen when the spell is written: the part stores
the filler's item id, and the cast consumes it from the caster by volume. Missing materials are not blockers: the
magic adds the voxel materials it needs. `dig` gives what it removes. Dig strength is a pickaxe tier: `spell tier = min(tier of the researched dig page, the focus's cap in 1.3)`, and a
lattice point is carved only when `PickTierFor(material, item) <= spell tier` (`src/engine/tools.h:39`; tiers 0-4,
`tools.h:17`). Harder rock and ore stay standing, as a pick's `DigRule.why` refuses them today (`tools.h:29-35`).

**How the budget scales (no hard wall).**

| Lever | Wand | Staff | Scepter | Spell engine (3.2) |
|---|---|---|---|---|
| Volume per cast | 4 m3 | 60 m3 | 800 m3 | the stored spell's own |
| Carriers | `burst`, `bolt` | + `bore`, `wall`, `span` | + `floor` | whatever the inscribing focus allowed |
| Sustained (holding cast: pool, regen, recharge) | ~10 m3 a minute | ~200 | ~3,000 | ~2,000 a minute per engine, fed by essence |
| What limits it | mana, strain | mana, strain | mana, strain, jars | essence, output buffer, the team's share of the queue |
| Permanent fill also needs | 8 filler | 120 filler | 1,600 filler (16 stacks at 100, if stacks are 100) | filler from its input buffer (belts) |
| Temporary ground alive at once, and its life | 8 m3, 60 s | 120 m3, 2-5 min | 1,600 m3, 10 min | while essence feeds it |

At 0.25 m a lattice step (`decisions.md:63`), 800 m3 is 51,200 points: the "50k voxel" edit is one scepter cast. A
quarry of 100 x 100 x 30 m (300,000 m3) is about 2.5 hours for one engine, or 6 scepter-hours by hand.

**What exists.** Edits are not a list replayed for ever: each stroke is folded into a lattice of density deltas (8 m
chunks of 32^3 samples in sparse 4^3 bricks, plus a placed-material channel; `src/engine/terraindeltas.h`), an immutable
snapshot that shares every untouched chunk (`world.cpp:1984-1997`). Sampling cost does not grow with the number of
strokes. A fold can run on a worker (`FoldTerrainEditsAsync`, `world.cpp:1999-2012`) and be published on the main thread
(`PublishTerrainFold`, `world.cpp:2014-2021`). After a publish, `AfterTerrainEdits` (`world.cpp:2023-2052`) re-requests
every existing node the batch's bounding box reaches at urgent priority, updates trees once, and wakes fluids.

**What to build (the "terrain job" path).**

| # | Piece | Why | Detail |
|---|---|---|---|
| 1 | A per-body **edit queue** on the server | `PublishTerrainFold` returns false when any other edit landed since the fold began (`world.cpp:2015`); with players digging nearby a big fold would starve | Every edit (hand strokes too) enters the queue; one fold in flight per body; small strokes ride in the next batch (at most one fold of delay, target under 50 ms) |
| 2 | **Jobs sliced in space** | `AfterTerrainEdits` uses one bounding box per batch and one `rmax` (`world.cpp:2028-2040`): a 40 m bore as one batch re-requests every node along it at once | A job is a list of `TerrainEdit` boxes and spheres (`voxel.h:102-122`); the queue cuts it into roughly cubic slices of at most ~8,000 points and publishes one slice per fold. An 800 m3 cast lands as 7 slices over about a second: it reads as a sweep, which is also the visual |
| 3 | **Tier mask** in the fold | `softOnly` exists (`voxel.h:102-122`); a spell needs "nothing above tier N" | A `maxTier` byte in `TerrainEdit`, tested per point in `TerrainDeltasBuilder::apply`. It must travel in `MsgTerrainEdit` so clients fold the same result (one protocol number) |
| 4 | **Yield by volume** | `TerrainTool_DigYield` (`terraintool.h:81-90`) is one sphere with the materials "as drawn" at the hit point | The fold worker counts removed solid points per material (x 1/64 m3) and returns the tally with the fold; items per m3 from the same table the pick uses; placed ground gives back 1.8 of 2 as today (`terraintool.h:83`). Into the caster's inventory, overflow as piles. No dig XP (or `Skills_DigShare`, `hostserver.cpp:1885-1977`) |
| 5 | **Volume carriers** | Bridges, ramps, walls and pads from sphere strokes cost dozens of parts | `bore`, `wall`, `floor`, `span` each emit a few oriented boxes. No new brush math: edits live only in the delta lattice, which the CPU builder authors |
| 6 | **Undo** | A wrong 800 m3 fill is hours of digging | The job keeps the old snapshot's pointers to the chunks it touched (free: snapshots share chunks). Undo within 60 s, last 3 jobs per caster, only if no later edit touched those chunks: restore them, take the yield back, no mana back. Replicate as a chunk replace (the receiving half exists for late join: "Replace one region's chunks", `world.cpp:2667`) |
| 7 | **Replication** | `MsgTerrainEdit` is one stroke (`netproto.h:307`) | A job goes out as its box list in the server's order (a box is ~40 bytes; an 800 m3 job well under 1 KB); clients run the same queue and fold on their own workers. Late joiners already get regions as RGN5 bytes (`world.h:195-199`, #776 (late-join sync)) |
| 8 | **Fluid notify per slice** | A batch wakes fluids for at most 64 of its strokes, by centre and radius (`world.cpp:2050-2051`) | One notify per slice with the slice's bounding sphere; `floor` and `bore` under water are expected to flood (`decisions.md:108`) |
| 9 | **Occupancy and claims before paying** | Burying a player, an animal or a build | The job's whole box is checked against `ClaimBlocks` (`hostserver.cpp:1615`) and the mantle (`voxel.h:137`). A fill leaves a 1 m margin around player capsules, animals and parts; a carve stops 1 m short of another team's parts |
| 10 | A **job log** on the server | Griefing forensics | Who, where, volume, carve or fill; an op command restores a job's chunks while they are untouched |

**Costs that must be measured before merge (none are known).**

| Question | Evidence so far | Test |
|---|---|---|
| Fold time for 8,000 and 51,200 points | Structure-site batches took 150-420 ms on the main thread before the async fold (#1791 (structure sites stall the main thread)) | A `magic/earthworks-fold` bench, -O3, quiet slot: ms per slice on the worker, ms of publish on the main thread (budget 2 ms) |
| Remesh burst | Every reached node of every LOD level is re-requested ahead of background work (`world.cpp:2036-2042`); coarse nodes read edits two strides out | The same bench: nodes requested per slice, frames until the last upload, worst frame |
| GPU and CPU agreement | The base field is bit-exact between `terrain_density.comp` and the CPU (`architecture.md:5-9`); how delta chunks reach the GPU block sampler (`voxel.h:581`) was not located | Add a large box carve and a `span` fill to `--test-terrain-gpu` on the runner |
| Save and sync size | RGN5 run-length codes each chunk, 16^3 chunks a file (`world.cpp:2429-2431, 2514`); a dense chunk is 64 KB raw; flat-cut boxes should code small, ragged sphere chains large; bricks came from "20k strokes held 918 MB" | The bench writes the save: bytes per m3 for a bore, a pad and a quarry; late-join time for a 300,000 m3 quarry (`kSyncPiece` is 16 KB a message, `netproto.h:385`) |
| Far edits | Nodes that do not exist are built later with the new deltas (`world.cpp:2026-2027`), so an edit nobody sees costs only its fold | Assert zero node requests for a job 2 km from every player |
| Float agreement between a Windows client and the Linux server on a big fold | Strokes already rely on it | Hash the touched chunks on both sides in the join scenario (`c.hashState("edits")`, `scenario.h:99`) |

**Griefing limits** (limits on where and how fast, not on how big): claims on every job; the team's share of the
queue (40 m3 a second by default, a server setting, player casts ahead of engines); the occupancy margins; undo; the
job log; a server switch for the volume table (x0 turns earthworks off on a public server).

#### 3.1.1 New voxel materials

Today: 20 materials (`VoxelMaterial`, `src/engine/voxel.h:79-81`); ids 0-7 are per-vertex blend weights, later ones ride
a per-chunk palette of up to 256 (#480 (per-chunk material palette), `voxel.h:75-78`). Edited ground stores its material
in the delta chunk's channel byte: 7 bits of id + 1, so 127 ids (`terraindeltas.h:28-33`). No translucent terrain pass
was found; the nearest precedent is lava's glowing crust (#1591 (volcano ash and lava), `voxel.h:81`).

| Material | Look | Made by | Lasts | Digs as |
|---|---|---|---|---|
| Mana field: a per-kind family, one id each, starting with Earth (amber), Frost (pale blue), Still (violet), Aether (white) | Translucent, glowing, a slow moving pattern; colour from `mana.txt` | `conjure` in that kind | Temporary | Nothing; any tool, tier 0 |
| Spell ice | Clear blue-white, slightly translucent, slippery later | `chill` on water (freeze) | Temporary; permanent in polar and alpine biomes (later) | Nothing in v1 |
| Later, as effects need them | Glass from `burn` on sand, a light-giving stone for runes | - | Permanent | Their item |

A family and not one material: the lattice has no per-point colour, so colour must come from the id; ids are cheap
(107 free) and the palette already handles many per chunk. Each family member is one data line (kind, colour, glow).

| Concern | Finding | Consequence |
|---|---|---|
| GPU and CPU bit-exactness | These ids only ever appear in the delta material channel; the generated field (`terrain_density.comp`, the CPU twin) never emits them | None for the density test, as long as the generator's material function never returns them (a unit test asserts it) |
| Code that switches on the material | Names, item, tool softness, map colour, footstep sound (`voxel.cpp:43`, `inventory.cpp:219`, `tools.cpp:51`, `terraintool.cpp:617`, `audioscene.cpp:15`) | Each needs a case; move these to one material table first (S, a code_worker chunk) so a new material is one row |
| Rendering, step 1 | Opaque terrain pass only | Draw fields opaque with emission, a fresnel rim and an animated dither (screen-door) cut-out: reads as translucent, needs no sorting, works with shadows and the existing mesh. Lighting and Graphics, S-M |
| Rendering, step 2 (true translucency) | Needs a second mesh per chunk (faces between field and air, and the opaque mesh must treat field as empty so the ground behind it is drawn), drawn after opaque with the water, sorted by chunk | L, optional; decide after seeing step 1 in a capture |
| Light | Fields should glow | A light-grid source per job (`LightGrid::AddSource`, `lightgrid.h:53`), not per point |
| Save, RGN5 | The channel is already saved run-length coded (`world.cpp:2514`); ids are saved by number | Format unchanged. New ids append before `Count` and never move. Old builds cannot load a save that holds them |
| Net | Clients fold the same `TerrainEdit` with `paint`; late joiners get the region bytes | A protocol number for the enum growth, nothing else |
| Collision, fluids | It is ordinary density: it holds weight and dams water | Expiry is an edit, so fluids are woken and a dam releases |

**Expiry (server only).** Each temporary job is recorded: body, its boxes, material id, owner, expiry tick. At expiry
the server queues a carve of the same boxes with a new mask "only this material" (the same per-point test as the tier
mask), so ground that players placed inside it stays and holes they dug stay holes. It is replicated as an ordinary job;
clients keep no timers. The list is saved (the `spell_runes` section of section 4), so a restart does not orphan
fields, and expiry catches up on load. The oldest field of a caster expires early when the alive-at-once budget is
exceeded. A rune or engine can hold a field open while it is fed. An op command sweeps a material from a region.
Spell ice expires the same way and pours its water back (`Fluid::Pour`, `fluid.h:110`).

### 3.2 Spell automation

**Recommendation: a factory part, the spell engine**, plus the ley-fed rune as the small free cousin.

| Aspect | Design |
|---|---|
| What it is | A machine part (appended at the end of the part list). A scroll goes in its slot: the stored program, compiled once with the caps of the focus tier the engine was built for (engine I, II, III) |
| Aim | Fixed when the scroll is set: the part's facing, plus a range. `self` and `mark` programs are refused; `bore` advances its start by the depth it dug |
| Clock | The factory's deterministic 20 Hz integer sim (`kTicksPerSecond`, `src/engine/factory.h:35`). The machine only counts: charge in permille of mana from essence jars or a ley tap (the magic doc already asks for integer mana algebra in permille), an interval counter, a fire counter. All of it is in `Factory::StateHash` (`factory.h:237-241`) |
| World effect | Not on the factory thread. A fire is an event handed to the main thread in `Factory::Sync`, the way `gFactoryMade` reports made items (`factory.h:302-304`); the spell world (2.1) runs the plan with the engine as caster and its team as owner. Terrain goes through the 3.1 queue |
| Yield | Into the engine's output buffer, then belts. A full buffer stops the engine: the throttle is the factory's own |
| Cost | The program's mana x 1.5 in essence of its kinds (no caster bears strain). Void and Rot nodes x 2 instead of burden. Refunds for empty volume as in 1.4. `place:<filler>` draws the filler from the engine's input buffer |
| Anti-spam | Interval at least 2 s and at least the program's recharge; one cast in flight per engine; 3 casts in a row that changed nothing put it to sleep until its surroundings change or it is poked; 4 engines per plot; only inside its own team's claim; never targets players |
| Far away | Factory plots far from players run a summary sim (`factory.h:259-260`, `architecture.md:56-62`). v1: an engine in a summary plot pauses (decision 15). Later: it keeps counting and pays out the owed volume as one job when someone comes near, at most 10 minutes' worth |
| UI | A `MachineView` panel: the scroll, the trace text of section 5, essence per cast, casts per minute, the reason it sleeps |
| Not a drill | The ore drill (#2071 (ore drill: automated mining of deep deposits)) takes from an abstract deposit; the engine removes real ground with a spell's tier and pays essence. Balance: the drill wins on ore per power, the engine on shaping ground |

**Ley-fed runes** (example 11) are the server-side automaton with no machine: a rune with `pulse` on a line re-fires
its payload every pulse while `lineFlow` (`src/space/manafield.h:71`) feeds it. Same anti-spam (sleep after 3 empty
pulses), the 8-per-caster cap, wand or staff volume only. Good for lanterns, traps, a self-clearing doorway.

Rejected: recasting on a timer inside the spell world for a player who is offline (no owner to charge, no plot to
claim it), and running effects on the factory thread (`densityAt` and edits are main-thread, 2.3).

### 3.3 Physics effects

**What the engine gives.**

| Fact | Where |
|---|---|
| The server steps every remote player from its inputs with the same `Player::update` the client predicts with; no client pose is trusted | `src/space/hostserver.cpp:253-281` |
| The one exception is creative flight (a trusted pose) | `hostserver.cpp:227-237`, #1922 (creative flight rubber-banding) |
| Velocity is replicated relative to the surface under the feet, in body axes | `Player::NetState`, `src/engine/player.h:139-148` |
| A push relative to the ground, applied on the next physics step: it replaces the velocity on the ground and adds in the air | `pendingPush`, `player.h:109-111`, `player.cpp:526-544`; set by knockback at `src/space/combat.cpp:198` |
| Hover: a suit stat sets `canHover` every step; the key toggles it; it needs `hoverPowered`; it switches itself on in a fall faster than 12 m/s; 6 m/s level, 5 m/s climb | `src/space/suit.cpp:197`, `hostserver.cpp:269`, `player.cpp:285, 309-314, 554`, `player.h:45-48` |
| A gravity multiplier reserved for this | `gravityScale`, `player.h:53` (its use in the gravity step was not checked) |
| Fall damage from `landingSpeed`, on the server for remotes; safe below 6 m/s | `hostserver.cpp:278`, `decisions.md:103`, #263 (fall damage) |
| Lock-on is client state returning a creature id | `Animals_LockOn`, `Animals_LockOnWorld`, `src/space/animals.h:43-45`; #1216 (Combat 2: attack phases, arc sweep, soft lock-on); unbound by default (`decisions.md:246-247`) |
| Animals take hits, not impulses | `Animals_HitEvent`, `animals.h:107`; `DamageEvent::knockback` is for players (`combat.h:31`) |

**Parts.**

| Part | On a player | On a creature | On a carrier or loose pile | Numbers (GUESS) |
|---|---|---|---|---|
| `push` / `pull` | `pendingPush` away from, or toward, the delivery point | new `Animals_Impulse(id, dv)`: dv = impulse / mass; bosses and rooted creatures ignore it | velocity change (spell and creature shots once they share the projectile core) | 8 m/s, `power` to 14; `pull` stops 2 m short |
| `leap` | `pendingPush` along the aim; `self` only | - | - | 12 m/s |
| `lift` | hover granted and powered for the duration, no suit power used | held 1 m off the ground, helpless (small creatures only) | - | 8 s |
| `float` | `gravityScale` 0.25: landing speed stays under 6 m/s | same | `flat` already does this for carriers | 4 s |
| `fly` | hover with 1.5 x `hoverSpeed` and free climb, upkeep 1 mana a second and 20% of the pool reserved; ends with 2 s of `float` | - | - | scepter |
| `anchor` | ignores pushes and pulls | same | - | 6 s |
| `mark` (carrier) | Delivers straight to the lock-on target: no flight, no aim | | | 30 m, line of sight |
| `seek` (modifier) | Homes on the lock-on target when there is one, else the nearest hostile | | | |

On an area carrier (`burst`, `orb`, `rune`) a physics effect applies to everything in the area each delivery: an
`orb pull` is a moving sink that also bends other carriers. Worked examples: 14, 15, 16 and 17 in 1.6.

**How it fits.**

- **Frames.** Every push is a speed relative to the ground in body axes, which is what `pendingPush` and
  `NetState.vel` already mean, so the planet's spin never enters. With `RAYLIBGAME_FRAMES=1` the delivery point and
  the target are `FramePos` in the same body's Fixed frame (`src/engine/frames.h:28`); a pull point that follows the
  caster is recomputed each tick. A target on another body, or with no body (deep space), is refused in v1.
- **Server authority.** Buffs live on the server per player (kind, strength, end tick) and are applied right after
  `Suit_ApplyStatsTo` in the remote step (`hostserver.cpp:269`), because that call rewrites `canHover` every step.
  The owning client needs the same buff before its next predicted step or it rubber-bands: the buff list rides in
  `MsgMagicState` (`netproto.h:282`), reliable, stamped with the tick it starts.
- **Anti-cheat on flight.** `fly` is hover physics stepped by the server from inputs. It must never set `flyMode` or
  take the #1922 pose path; then a modified client gains nothing, as with the flight pack. Upkeep is charged on the
  server; at zero mana the buff ends there first.
- **Fall damage.** Nothing special-cased: `float` works because the landing really is slow; `leap` and `push` hurt if
  the landing is fast; `fly` ending high is covered by its free `float`. A push into a wall uses `impactSpeed`
  (`player.h:60`) if that already damages (not checked).
- **`canHover` owners.** The suit and the spell both want the flag: keep one function that combines them (suit OR
  buff) so neither clears the other; `hoverPowered` is true while either pays.
- **Streaming.** Spell flight tops out at 9 m/s, far under creative flight, so the preload ring is not at risk.
- **Targets left out.** Built parts never move. Vehicles: a rocket in flight is its own body (`world.cpp:2093`); no
  rover or vehicle impulse API was found; seated players are refused. Revisit with Plan 13.
- **Lock-on.** The client puts its lock-on id in `CastRequest`; the server checks range, line of sight (a density
  march), that it lives, and the claim and friendly-fire rules. No valid target: refused with no mana spent. Lock-on
  holds creatures only today; `mark` on a player (heal a friend, shove a rival) needs players as lock targets, or
  falls back to the player under the crosshair.
- **PvP.** Push, pull, lift and anchor on another player are hostile acts: the friendly-fire setting governs them, and
  they do nothing inside the target's own claim.

## 4. Data and persistence

- **Part table**: extend `resources/data/spells.txt` (keep `shape`, `effect`, `modifier` lines; add `trigger`, `multi`,
  `control`), each with `code <2-3 letters> | page <tome page> | tier <wand|staff|scepter>` and its numbers (speed,
  lifetime, radius, count). `Spells_Validate` (`spells.h:29`) grows the checks (unique codes, pages exist in `tome.txt`).
  Carrier and effect numbers that are code constants today (`kCastHealAmount`, reach by id, `spellcast.cpp:80-95`) move
  into the table.
- **Part parameters**: a part may carry one value after a colon: `place:stone` (a filler item id, checked with
  `TerrainTool_IsFiller`, `terraintool.h:57`). The editor shows a picker of the fillers the player has seen; the cell
  shows the filler's icon. Colons are legal in item records. The same form can later carry a rune's light colour.
- **Program text**: one string, comma-separated part ids or codes: `bounce,each_bounce,bolt,dig,burst,heal`. It is the
  item record's value, the share code, the test fixture and the capture switch. It replaces `Spell_Parse`'s
  `shape:effects:modifiers` (`spellcast.h:35-37`).
- **The focus item**: three plain items with instance data, as the pass-2 plan's Q6 recommends. The record
  (`InvSlot::data`, `src/engine/inventory.h:79`; rules `src/engine/itemdata.h:4-8`) holds `s0`..`s5` (programs) and `a`
  (active slot). Values may not contain spaces, `;`, `=` or `|`, so commas and short codes: 14 parts x 3 chars x 6 slots is
  under 300 bytes. Items with data never stack; chests carry them, belts and machines refuse them (`decisions.md:143-145`).
  `FocusState` (`foci.h:30-34`) becomes a view parsed from the record.
- **Save format**: programs ride in item records, which are already saved and sent (#1446 (item instance data)): no
  `kSaveVersion` bump. **Runes** are new world state: a `spell_runes` section and a bump (reserve the next number in
  `tools/ci/protocol_reservations.txt:39-44`, a migration step per `architecture.md:103-109`, a new golden save).
  Carriers in flight are not saved. Part ids are saved by name, like the part palette of save 14.
- **v1 spells**: nothing to migrate; v1 spells exist only in an environment variable (`magicsight.cpp:139`).
- **Sharing**: a scroll item holding one program (the magic doc section 5: tradable, copyable at the research table);
  copy and paste of the text in the editor, like `Blueprint_Text` (`src/space/blueprint.h:32`); a team spellbook in the
  team store (`MsgTeamStore`, `netproto.h:237`), team plus personal like blueprints (`decisions.md:386`). A shared program
  with locked parts shows which pages are missing and cannot be inscribed.
- **Tome gating**: `TomePage::unlocks` lists part ids; note that pages gated nothing as of the pass-2 review
  (#1348 (tome pages gate nothing yet)).

## 5. UI and UX

The game window is Dear ImGui with tabbed screens (`src/space/gameui.h:11-13`; a Tome screen exists). Reusable: the
inventory grid and cursor stack, pop-outs beside a screen (the tool assembly window ruling, `decisions.md:248-250`),
tooltips, toasts, the swing cooldown bar under the crosshair (`decisions.md:28-30`), `Focus_FitText` (`foci.h:27`).

| Piece | Minimum viable | Full |
|---|---|---|
| Editor | A pop-out when a focus is held: slot tabs, a text field with the program, and the readout | A strip of capacity cells per slot, a palette of unlocked parts grouped by class, drag or click to insert, reorder, copy and paste |
| Structure view | The parsed tree as indented text under the field | Brackets drawn under the strip: modifier to carrier, trigger to payload, multicast to its groups |
| Readout (live) | Mana (on Aether, on its kind), nodes / cap, depth / cap, wind-up, cast delay, recharge, strain and burden per cast, terrain volume and worst-case yield per cast; the first error with its part highlighted | The same, plus "you can cast this N times from a full pool" |
| Dry run | A generated plain-language trace ("bolt, 20 m; on each bounce: heal burst, 2 m") | A training dummy that shows damage numbers; a ghost arc preview while aiming |
| HUD | Active slot name by the mana bar (`MagicSight_DrawHUD`); a cast-delay bar under the crosshair | Part icons of the next group, deck position pips, recharge sweep, strain mark |
| Keys | Cast (`Act::Cast`), slot keys and cycle (`Focus_Select`, `Focus_Cycle`, `foci.h:42-43`) | A radial slot picker for controllers, once controllers exist (they wait for Steam Input, #1434 (controllers)) |
| Accessibility | Class by cell shape and icon, kind by colour plus a letter (#1432 (colour-vision cues)); the trace doubles as readable text; keyboard-only editing | A reduce-flash setting for bursts; hold-to-cast toggle |

A grid or strip, not a node graph: the grammar is linear, and the bracket view shows the tree without a second editing model.

## 6. Infrastructure changes

| # | Change | Files | Notes |
|---|---|---|---|
| 1 | Part registry with classes | `spells.h/.cpp`, `spells.txt` | Extends #2401 (spells.txt data model) |
| 2 | `SpellProgram`, `Spell_Compile`, plan, cost | new `spellprogram.*` | Pure; replaces `Spell` (`spells.h:32`), `Spell_CostTenths`, `Spell_Parts`, `Spell_Parse` |
| 3 | Focus caps and deck state | `foci.h/.cpp`, `foci.txt` | `FocusType` gains capacity, depth, width, nodes, edits, delay, recharge; `Focus_Fits` becomes the compile error |
| 4 | `Cast_Attempt` on a plan | `spellcast.h/.cpp` | Core kept; inputs become cost, node count, Void/Rot node count; `Cast_ReachMetres` and `Cast_PowerFactor` go |
| 5 | Projectile core | new `projectiles.*` | Shared with #1221 (Combat 7) and #1222 (Combat 8); creature shots (`animals.cpp:833-898`) move onto it later; folds in #2406 (projectile shape for spells) |
| 6 | Spell world: entities, event queue, budgets | new `spellworld.*` | Talks to the world only through an interface (`SpellWorldApi`: density, normal, targets, apply effect) |
| 7 | World-effect adapters | new `spelleffects.*`, `hostserver.cpp` | Section 3 |
| 8 | Messages and handlers | `netproto.h`, `hostserver.cpp`, `netclient.cpp`, `netguard.cpp`, `protocol_reservations.txt` | 3 numbers |
| 9 | Focus in the item record; runes in the save | `inventory` users, save code, `savemigrate.cpp` | One save bump (runes) |
| 10 | Editor, HUD | `gameui.cpp`, new `spelleditor.*` | |
| 11 | Client visuals | new `spellfx.*` | Particles, lights, trails |
| 12 | Terrain edit queue, sliced jobs, undo, job log | `world.h/.cpp`, `hostserver.cpp`, `netclient.cpp` | 3.1; changes the path of every edit, hand strokes included |
| 13 | Tier mask and volume tally in the fold | `voxel.h` (`TerrainEdit`), `terraindeltas.*`, `netproto.h` | 3.1; one protocol number |
| 14 | Player movement buffs, `Animals_Impulse` | `player.h/.cpp`, `hostserver.cpp`, `animals.*`, `MsgMagicState` | 3.3 |
| 15 | Spell engine part | factory part table, `factory.*` (charge and counters only), `MachineView`, the spell world | 3.2; part type appended at the end; a save bump |

**Thrown away**: `RunEffects` and the casting half of `CastUpdate` (`magicsight.cpp:132-200`: local-authoritative, a static
client RNG, direct writes to the local session); the `Spell` struct and its text form; the hard-coded id compares in
`spellcast.cpp:80-95`. Kept: the tables and loaders, the cost arithmetic, `Cast_Attempt`'s outcomes, strain, burden,
the wind-up, foci as data, and all the unit tests' intent.

**Tests**

| Kind | What | Where it runs |
|---|---|---|
| Unit, golden | Program text -> tree dump string; cost; every cap and error | game_tests, hosted CI (pattern: `spellcast.cpp:116-258`) |
| Unit, fuzz | 100k random sequences: compile never crashes, a plan never exceeds caps, cost is never negative | game_tests |
| Unit, headless sim | `SpellWorld` against a fake `SpellWorldApi` (a flat plane, dummy targets): run a program for N ticks, assert the event trace string and the effect list. No GPU, no world | game_tests; this is the main regression net |
| Limit tests | Max nodes x max casters: entity and spawn caps hold, the oldest ends first, nothing is dropped silently | game_tests |
| Scenarios | `SCENARIO("magic/spell-...")` in a sandbox world (`src/space/scenario.h:38, 161`): cast by program text, wait on state, check creature health, player health and `c.hashState("edits")` (`scenario.h:99`) | deweyserver runner |
| Bench | `magic/spell-worst`: scepter maximum from 4 casters; `c.metric` step ms and edits per tick, report-only budget (#1690 (perf budgets)) | Runner counters; ms on this PC in a quiet slot |
| Multiplayer | A join scenario: the client casts, both sides agree on edits and health | Runner (`tools/test_join.sh` pattern) |
| Captures | `RAYLIBGAME_MAGIC_CAST` auto-cast (`magicsight.cpp:171-180`) with the program text switch; the `capture` skill | This PC |

## 7. Phased roadmap

### Revision 3 (2026-11-30): the roadmap after rulings rounds 1-6

The rulings at the end of this report are binding and win over any earlier section. What they overturn:

| Earlier text | Now |
|---|---|
| 1.1-1.2, 5: an ordered strip of parts with draw rules; text copy and paste | A **node graph** (wires form a DAG, cycles are an error); the stored format is the graph; sharing by scroll, library and team spellbook only. The compiled finite tree, costs and runtime are unchanged |
| 1.3: control parts, echo and multicast width locked by focus tier | No class is tier-locked; the node and expanded-node budgets are the limit |
| 1.4: no refunds | Paid up front; payloads that never run refund their share |
| 3.1.1: a mana-field family, dither first | **One** mana-field material tinted by kind; translucency is a general render path (terrain, parts, models), owned by Lighting and Graphics; default life 10 s, `duration` extends |
| 3.2: far engines later; essence only | Engines run only in loaded plots with a per-engine cap; mana infrastructure (batteries, ley extractors) feeds them; automation leaves **world taint** instead of caster burden |
| 3.3: `fly` as a scepter buff; mass immunity flags | Flight is a propel or hover spell, or an enchant on armour that follows the tech pack design; nothing is immune, mass scales every push, creatures carry counter-magic data (resist, reflect, dispel, mass); players are always lockable |
| 1.3 runes | 8 per caster, 5 min, unlimited on a ley line or in a shrine (#2402 (shrine part and the night cure)) |

| Phase | Slice | Size | Depends on |
|---|---|---|---|
| 1 | Spec: `build/spec-spell-phase1.md`. Token registry, graph format, compiler, focus items, server-owned cast for `touch` and `self` (burn, chill, heal, light), timers and on-hit payloads with refunds, deck with cast delay and recharge, minimal node-graph editor, HUD. Spec revision 2 adds: server-owned tome pages (closes #2495 (a joined client's tome tab may not see the team's pages)), programs in server-owned focus books (the item record is only a book id), right click casts with a focus held (user ruling); about 3.5-4 sessions | L | casting v1 (#1253) merged as it is |
| 2 | Spell world and projectile core: `bolt`, `burst`, hits on creatures and players, carrier visuals | L | 1; the core agreed with #1221 (Combat 7) |
| 3 | In-flight triggers (`on_end`, `each_bounce`, `pulse`), flight modifiers, `triple`, more conditions | M | 2 |
| 4 | Editor polish, scroll items, the library, team spellbook, the starter wand quest, focus under the grave rules | L | 1 |
| 5 | Small world effects: `dig` (tier, yield), `place:<filler>`, `conjure` (one tinted material, 10 s), light sources, runes with ley and shrine hosts, blink | L | 3; the translucent path for the final look |
| 6 | Physics: push, pull, leap, float, anchor, the mass model and counter-magic data, `mark`, players lockable; then propel and hover flight and the armour enchant target | L | 3; the tech pack design for the enchant |
| 7 | Mana supply and kinds: pool by focus tier, essence consumables, jar-fed and ley-fed casting, drain, douse, freeze; inverse-kind world interactions | L | 5; a design pass for the interactions |
| 8 | Parity and balance: the scripted tier-by-tier comparison against the component cost model (#1614 (component cost model)), worst-case bench, the full page set | M | 5-7 |
| 9 | Earthworks (3.1) | L | 5 |
| 10 | Automation: engines in loaded plots, mana batteries and extractors, world taint | XL | 9; Progression; a design pass for taint |

Sizes: about 24 sessions (7 x L at 2.5, 2 x M at 1, 1 x XL at 4), plus the translucent render path (Lighting and
Graphics, its own L or more) and three design passes (inverse-kind interactions, world taint, armour-enchant flight).

Protocol numbers: `kNetProtocol` is 75 and `NetMsg` ends at 56 (MagicState, `netproto.h:20, 80`); `NetGuard` holds 64
kinds (`src/space/netguard.h:17`). Phase 1 takes two `kNetProtocol` numbers (focus edit; cast request, result and fx)
and four `NetMsg` values; later phases about six more numbers. Each is reserved in
`tools/ci/protocol_reservations.txt` in the PR that uses it, never from this report.

Still open after the rulings (all else in section 8 is ruled or defaulted): who builds the projectile core (#1221
(Combat 7) or the spells session); whether refunded mana also takes back strain (phase 1 default: no); the cast
button (phase 1 default: primary mouse while a focus is held); the three design passes above; who schedules the
translucent path.

The table below is the pre-ruling roadmap, kept for its slice descriptions only.

| Phase | Slice | Size | Depends on | Playtest at the end | Who |
|---|---|---|---|---|---|
| 0 | Casting v1 as it is (touch, self, foci, wind-up) | in flight | - | Heal and burn by touch | Current session |
| 1 | Grammar core: registry classes, program text, compiler, cost, caps, golden and fuzz tests; a v1 spell is a one-node program; minimum editor (text field + readout) | M | 0 | Type a program at a focus and read its cost, tree and errors | Design review of the grammar first; tests and data lines to code_worker |
| 2 | Server-owned cast and the spell world: `CastRequest`, projectile core, `bolt`, creature and player hits, heal and damage on the server, `SpellFx`, client visuals, fake-world sim tests | L | 1; agree the projectile core with #1221 (Combat 7) | Fire bolts in single and multiplayer | Opus session; design review of authority and messages |
| 3 | Triggers, timers, multicast, `burst`, flight modifiers (bounce, pierce, split, seek, chain), deck cycling with cast delay and recharge | M | 2 | Trigger chains and combat combos (examples 5, 6) | Sonnet with code_worker for each part plus its trace test |
| 4 | Full editor, HUD, scrolls and the team spellbook | L | 1 (can run beside 2-3) | Build, copy and share spells in game | UI session; no design review needed |
| 5 | Small world effects: `dig` with tier and yield, `place:<filler>` with the picker, `conjure` with the mana-field family (opaque glow-and-dither look), the material table, expiry list (wand and staff volumes, sphere strokes on today's edit path), light, runes (save bump), blink; claims | L | 3 | Tunnel, traps, lights (examples 1, 4, 7, 9) | Opus; design review before merge |
| 6 | Physics effects: player buffs on the server and in `MsgMagicState`, `push`, `pull`, `leap`, `lift`, `float`, `anchor`, `Animals_Impulse`, the `mark` carrier and `seek` on lock-on; `fly` last | M | 3 (not 5: can run beside it) | Examples 14, 15, 16; 17 at the scepter | Opus for the controller and prediction part; parts and trace tests to code_worker |
| 7 | Kinds and fluids: drain, douse, freeze; jar-fed and ley-fed casting; inverse dissonance; root | M | 5; Water session for the fluid adapter | Examples 2, 8, 11 | Sonnet after the adapter is pinned |
| 8 | Control parts (`repeat`, `echo`, `if`), the scepter tier, tome pages gating every part, worst-case bench, balance pass | M | 5 | Examples 9, 10; the whole ladder wand to scepter | Design review of limits; data to code_worker |
| 9 | Earthworks (3.1): the edit queue, sliced jobs, tier mask in the fold, yield by volume, `bore` `wall` `floor` `span`, undo, job log, the fold/remesh/save bench and the GPU test case | L | 5; Lighting and Graphics owns the terrain engine: agree the queue with them | Examples 3, 12, 13: a shaft, a bridge, a levelled site, with frame times recorded | Design review of the queue first (on-demand Opus or Fable); Opus builds |
| 10 | Automation (3.2): the spell engine part, integer essence cost, fire events through `Factory::Sync`, output buffer, sleep rules, panel; ley-fed pulse runes | L | 9; Progression owns machines and essence logistics | An engine boring a shaft onto a belt for 10 minutes; a ley trap | Progression session; design review of the determinism boundary |

Total after phase 0: about 18 sessions (5 x L at 2.5, 5 x M at 1 to 1.5): two XL milestones. Phases 1-3 are the
smallest slice that feels like the request (about 4.5 sessions); phases 9 and 10 (5 sessions) are the large-scale and
automation scope and can wait for the phase 5 playtest. #2406 (projectile shape for spells) is absorbed by phase 2 and
#2408 (more spell shapes and effects) by phases 3 and 7.

## 8. Risks and open questions

### Decisions for the user (each with a recommendation)

| # | Question | Recommendation |
|---|---|---|
| 1 | Does this replace the Ars-style grammar the magic doc (section 5) and #1253 describe? | Yes; v1 stays valid as the one-node case. Update the doc and re-scope #2406 and #2408 |
| 2 | Deck cycling per slot, or one group per slot? | Cycling, no shuffle |
| 3 | Mana paid up front for the whole tree, or as payloads fire? | Up front: one readable number, no half-finished spells |
| 4 | Can spells hurt other players, shove them, or dig near them? | Follow the server's friendly-fire setting; never inside another team's claim; spells never damage built parts |
| 5 | Does a dig give the dug material? | **Ruled (user, 2026-11-29): yes**, at a pickaxe-tier strength tied to progression. Open: full yield or a share (recommend full; mana is the price) and whether it earns Mining XP (recommend no) |
| 6 | Does placing cost filler? | **Ruled (user, 2026-11-29):** permanent ground consumes the filler stored in the spell, by volume; temporary ground is a mana-field material for mana alone. Open: the filler rate (recommend the tool's 2 a m3) and whether a `place` short of filler fills what it can (recommend yes) |
| 6a | Mana field: one material or a per-kind family? Which kinds can conjure? | A family, one id per kind; start with Earth, Frost, Still, Aether |
| 6b | Translucency: glow and dither in the opaque pass, or a true translucent terrain pass? | Dither first; decide on the real pass from a capture (it is an L for Lighting and Graphics) |
| 6c | Lifetimes and alive-at-once volume of temporary ground (table in 3.1); can it be made permanent? | Start there; never permanent except while a rune or engine feeds it |
| 6d | Does digging a mana field or spell ice give anything? | No |
| 7 | Fire and Frost in one spell? | Refused on one carrier; allowed on separate nodes on Aether, with extra strain |
| 8 | Does the wand get one trigger? | Yes (depth 1): the grammar shows itself early; the page gates it |
| 9 | Recursion (`echo`) and conditionals at all? | Yes, scepter only, unrolled at compile time |
| 10 | Persistent runes: how many, and saved? | 8 per caster, 5 minutes (unlimited on a ley line), saved |
| 11 | Who builds the projectile core: UI/UX and Adventure (spells) or Lighting and Graphics (combat #1221)? | One module, built in phase 2 by the spells session to a spec both agree; the coordinator routes |
| 12 | The caps table in 1.3 | Start there; tune after the phase 3 playtest |
| 13 | Volume per cast (4 / 60 / 800 m3) and the team queue share (40 m3/s) | Start there; set the top from the phase 9 bench, not from taste |
| 14 | Which tome page sets the dig tier: one `dig` page per tier, or the focus alone? | Pages (dig I-IV) capped by the focus, so research and crafting both matter |
| 15 | Does a spell engine work while its plot is far from every player? | No in v1 (pause); owed volume with a 10-minute cap later |
| 16 | Engine essence price (x 1.5, Void and Rot x 2) and 4 engines a plot | Start there; Progression tunes against the ore drill (#2071) |
| 17 | Undo for big jobs: 60 s, last 3 | Yes; it is nearly free and removes the worst mistake |
| 18 | Spell flight in survival at all? Creative-only flight was a ruling for the fly mode (#531 (Fly only in creative)) | Yes, as hover physics with upkeep at the scepter; it is the flight pack's rules, not fly mode |
| 19 | Can `mark` and `seek` lock onto players? | Friends for heal, rivals under the friendly-fire setting; needs lock-on to accept players |
| 20 | Pushing or lifting creatures: which are immune? | By mass, with bosses and rooted creatures anchored; data in the creature table |

### Performance, griefing and multiplayer risks

| Risk | Why it is real here | Mitigation |
|---|---|---|
| A runaway spell on the server | Triggers that spawn triggers | Impossible by construction: the plan is a finite tree, lifetimes are bounded, spawns are budgeted per tick |
| Terrain edit cost | Batches have cost 150-420 ms before (`world.h:180`); a publish re-requests every reached node | The 3.1 queue: async folds, slices of ~8,000 points, one publish a fold, a bench gate on publish ms and worst frame |
| Fold starvation | A publish fails if any edit landed since the fold began (`world.cpp:2015`) | One queue per body for all edits, hand strokes included |
| Save and late-join growth from automation | An engine can edit hundreds of thousands of m3 | Measured in the phase 9 bench; fully carved chunks should run-length to almost nothing; pause far engines |
| Automation spam | A machine never tires | Essence price, output buffer, sleep after 3 empty casts, 4 per plot, own claim only, team queue share |
| Orphaned temporary ground | A crash or a missed expiry leaves glowing walls for ever | The expiry list is saved and caught up on load; the carve is masked to the material; an op sweep command |
| Temporary ground as a free dam or cage | It is solid and holds water and creatures | Alive-at-once budget, claims, occupancy margin, friendly-fire rule for caging players |
| Prediction of physics buffs | The server rewrites `canHover` each step and the client predicts the same step | Buffs in `MsgMagicState` with a start tick; a join scenario that flies and checks zero corrections |
| Flight exploits | Creative flight trusts the client's pose | Spell flight never uses that path (3.3) |
| Density sampling on a dedicated server | 256 entities x 8 samples a tick of the CPU field (noise, caves, edits); cost not measured | The phase 2 bench measures it before triggers multiply entities; drop sub-steps for slow carriers |
| Cast spam | A client can send requests at any rate | `NetGuard` limit, server cast-delay clock, mana |
| Griefing | Tunnels under builds, floods, shoving, lights in someone's base | Claims on every adapter, no part damage, fluid caps, friendly-fire setting |
| Bandwidth | Up to 256 live carriers; creature fx caps a tick at 128 shots (`animals.cpp:852`) | Clients fly carriers from one spawn message; only spawns, ends and bounces are sent, unreliable |
| Visual desync | The client's bounce differs from the server's by float error | Server bounce and end events snap the visual; effects are never predicted |
| Burden rules | "Symptoms never touch other players" (`burden.h:8-9`) | Unchanged: only the caster gains strain and burden |
| Balance explosion | Multipliers stack (split x pulse x echo) | The node cap and the up-front cost bound it; the fuzz test checks the cost of every random plan |
| Overlap with combat work | #1221 and #1222 are open and need the same projectiles | Decision 11 before phase 2 starts |

### Not verified in this pass

Revision 2 lookups were against staging `afd760ff`. Not verified: fold, remesh and save costs of large edits (no
measurement exists; 3.1 lists the benches); how delta chunks reach the GPU sampler; whether a dedicated server builds
meshes at all; how `gravityScale` and `impactSpeed` are used in `player.cpp`; how knockback reaches a predicting
client today; the animal movement model (for `Animals_Impulse`); rovers or other vehicles; whether the factory's
summary sim can pause a single machine; the exact text of the pickaxe-tier ruling (taken from the coordinator's message).
The plot/part ray query's name; how fluid state
reaches clients; the terrain shader's material palette limits and whether any translucent terrain path exists (none
was found by lookup); filler stack sizes; the item record's length limits in saves and
`InventoryDelta`; body radii (the float precision figures are arithmetic, not measurements); `docs/plans/magic-pass-2.md`
(only its summary in the magic doc was read).

## Rulings (user, 2026-11-30, answering 6a-6d and the flight question)
- ONE mana-field material, tinted by the element family (not a material per kind).
- Translucency is developed fully as a general render path: terrain AND other routes (building parts, models), not just the spell material.
- Temporary terrain lasts 10 s by default; a duration modifier in the spell extends it.
- Magic flight is either (a) a spell that propels you forward / hovers, or (b) a spell cast on armor that grants flight like the planned tech jetpack / hoverpacks (so armor-enchant is a grammar target and flight stays server-stepped, tied to the tech pack design).

## Rulings round 2 (user, 2026-11-30)
- Decision 3: mana is paid UP FRONT for the whole tree, and UNSPENT payloads REFUND their share (a trigger that never fires gives its payload's cost back).
- Decision 7: Fire/Frost refused on one carrier; allowed on separate nodes, paid in Aether with extra strain. PLUS unique interactions when inverse mana kinds meet in the world (usually quite violent; usable by the player or a major threat): needs a design pass (collision events between opposed mana fields/effects).
- Decision 9: recursion and conditionals exist on ANY wand size; small wands just run out of complexity budget quickly, so they are niche there (no tier lock on the part class itself).
- Decision 8: the wand gets one trigger (depth 1), page-gated.

## Rulings round 3 (user, 2026-11-30)
- Editor: NODE GRAPH (not the linear strip). Controller support is not a concern until much later. Consequence: the graph must compile to the finite tree (wires form a DAG; loops only through explicit repeat/echo nodes with a bound; cycles are a compile error shown on the graph); the ImGui node editor is a big UI build (candidate: an imnodes-style library or a custom canvas), and the file format stores the graph (nodes, wires, positions).
- Unlocking: tome pages + studying.
- Death: the focus drops under the world's grave rules; spells live in the focus (a scroll copy protects them).
- Sharing: scroll item, blueprint-style library, team spellbook (NOT copy/paste text for now).

## Rulings round 4 (user, 2026-11-30)
- Decision 10 runes: 8 per caster, 5 min lifetime, UNLIMITED lifetime on a ley line OR in a shrine (shrine part #2402 becomes a rune host).
- Decision 15 engines: run only in loaded plots, capped (a per-engine volume/rate cap; no far-plot background simulation).
- Decision 19: players are always lockable; whether an effect lands is decided by team, friendly-fire and claim rules at cast time.
- Decision 20: nothing is immune by default; physics strength scales with tier, but MASS plays a large part (a mass model per creature in the data); bosses are expected to counteract magic with their own magic or tech (boss counter-abilities: a design hook for the combat/creature sessions, not a hard immunity flag).

## Rulings round 5 (user, 2026-11-30)
- Mana supply: ALL of: pool grows with focus tier + regen; consumable essence (potions, crystals); mana batteries / storage parts; mana flow machines (extractors on ley lines). Magic infrastructure = the equivalent of tech power infrastructure (feeds engines and runes).
- Strain/burden: strain by size, burden from Void/Rot nodes (as recommended) PLUS: AUTOMATION adds its strain/burden to the WORLD AROUND IT as a temporary or permanent effect (a new world-taint mechanic: engines and runes leave a local strain/burden field instead of burdening a caster). Needs a design pass: what it does to creatures, players, terrain and the mana field.
- Parity: calibrate magic outputs to the component cost model (#1614) in gathering-minutes, with a scripted tier-by-tier comparison.
- Onboarding: a starter wand + one pre-made spell + a guided first build quest.

## Rulings round 6 (user, 2026-11-30)
- World taint shows as ALL of: mana field distortion; creature and plant effects; terrain scarring; burden to anyone standing there (cleansable by shrines/rituals); PLUS strain-based temporary effects by the TYPE of magic used (Fire/Ice change local temperature, etc.). EVERY effect has a visual tell. Only Void and Rot taint is PERMANENT; the rest is temporary.
- Cast rate: cast delay + recharge per focus (Noita model); mana is the second limiter.
- Counter-magic: data hooks for now (creature fields: mana resist, reflect, dispel, mass); bosses with magic later; fighting a boss does not require magic but magic makes it easier.

## Defaults taken by the session (revertible; logged on #2479)
Dig yield full (no Mining XP); filler rate 2 per m3 and a place short of filler fills what it can; mana fields and spell ice give nothing when dug; dig-tier pages dig I-IV capped by the focus; volume per cast 4/60/800 m3 and team queue share 40 m3/s as a start (top set from the phase 9 bench); engine essence x1.5 (Void/Rot x2), 4 per plot; undo 60 s, last 3; caps table in 1.3 as the start; #2406 and #2408 re-scoped under #2578.
