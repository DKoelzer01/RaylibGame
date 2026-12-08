# Spell grammar, phase 2: carriers that fly (implementation spec)

For #2578 (Noita-style spell grammar gated by focus tier). Written 2026-11-30 from `build/plan-spell-phases-2-7.md`
(phase 2), the user's answers U1-U16 (`docs/notes/decisions.md:515-520`, which override the plan), `build/spec-spell-phase1.md`
and the merged phase 1 code. Read-only work: nothing here was built or run. Line numbers: staging `50f0334f` (the
lookup index) for shared files, the work tree of `c9ui-2596-cast` for the F1 files. Every gameplay number is a GUESS
to tune; names, ids, codes and structure are not.

## 0. What was verified, and what the plan got wrong

| Fact | Where | Consequence |
|---|---|---|
| Listener 1 is free and named for spells | `ranged.cpp:33-34` (`kListener = 2` "0: creature shots, 1: spells", `kRemoteListener = 3`); listener 0 set at `animals.cpp:936` | `bolt` uses listener 1, no core change |
| `ProjNext { Stop, Continue }`, no `Bounce`; `ProjSpawn` and `ProjHit` have no tag | `projectiles.h:26, 57-69, 71-85` | **No tag is needed:** `Projectiles_Spawn` returns the shot's id (`projectiles.cpp:157-164`) and `ProjHit::id` carries it back; the spell side keeps the map id -> (cast, plan node). `Bounce` is phase 3 |
| Terrain and Part always end a shot; a missing listener answers Stop | `projectiles.cpp:240-242`, `:84-85` | A bolt ends on ground and parts whatever the listener says |
| A server's shots already reach clients: `Animals_FxShot(id, body, pos, vel, kind, owner)` and `Animals_FxEnded(id)` fill `MsgCreatureFx` on a host; the kind is a `projectiles.txt` row index in a `uint8_t`; a client flies a non-authoritative copy and an unknown row falls back to Stone | `animals.h:64-65`, `animals.cpp:951-954, 958-969`, `netproto.h:302-303` | **A bolt replicates with no new message.** Its colour comes from its row (one row a mana kind, 2.3) |
| Player hits test every player, the shooter included: the local one from its feet, remotes from `gAnimalTargets` | `projectiles.cpp:214-228`; `AnimalTarget` `animals.h:145` | A bolt that can hit players would hit its caster at the eye. **The one core change phase 2 needs: `ProjSpawn::skipSession`** (PR C0); until it lands bolts hit creatures only |
| `ProjHit::creature` is an index, `ProjHit::session` 0 = the local player | `projectiles.h:81-82` | Targets are made with `Animals_NetId(index)` (`animals.h:95`) |
| `ProjHit::rest` = the last free point before a hit | `projectiles.h:76` | A payload after a ground hit starts from `rest`, not from inside the rock |
| Damage on a player exists server-side: local `Combat_Damage(LocalSession(), e)`, remote `gAnimalDamageRemote(session, e)` (server copy + `MsgDamage`) | `combat.h:55-57`, `animals.h:149`, `hostserver.cpp:1243-1255` | Spell damage on players needs no new message |
| The friendly-fire setting is `NetServerSettings::pvp`, default false | `netproto.h:150`; "no friendly fire" `ranged.cpp:188` | U2's "under the friendly-fire setting" = `pvp` |
| #1222 (Combat 8: server projectiles) code is on staging: `NetMsg::Fire = 57`, the remote listener, reservation 80 | `netproto.h:81`, `protocol_reservations.txt` | U2's condition for player damage is met in code; whether the issue is closed is unverified |
| `SpellRun` picks touch or self by `reachDm > 0` | `spellrun.cpp:177-183` | Any carrier row with a reach is run as a touch by today's interpreter: **the `bolt` and `burst` rows ship only in the PRs that make them work** (7) |
| `SpellWorldApi` is all pure virtuals | `spellrun.h:30-38` | New methods get default bodies so F1's adapter (being written) compiles in either merge order |
| `SpellGraph_Starter` and `LegacyTouchBurnPower`-style tests call `SpellGraph_FromLegacy` | `spellgraph.cpp:107, 141, 244-272` | Removing it rewrites the starter as a literal parse |
| `kNetProtocol = 85`; `NetMsg` ends `FocusSlot = 61`, 62-63 held for F2 | `netproto.h:20, 84-87` | No number is quoted for phase 2 (5) |
| `SpellTokens_Unlocked(const TomeState&, const std::string& token, bool all)` lives in `tome.h:78` | not in `spelltokens.h` as the phase 1 spec said | - |

Unverified (F1 and F2 are not merged): the world adapter class that implements `SpellWorldApi`, `SpellHost_Request`,
`SpellHost_Step`, `SpellHost_Caster`, what a caster id is, whether `SpellCtx::origin` is world or body-local,
`spellfx.*`, `MsgSpellFx`, `MsgCastResult`, the `damage` / `heal` / `light` handlers, the order of `Projectiles_Step`
and `SpellHost_Step` in a sim tick, `Proj_Integrate`'s position after a stop, whether `Proj_ParseKind` accepts a new
look word, whether a test `SpellTokens.LockedTokensAreOnTomePages` exists. Each is marked where it matters.

## 1. Scope

| In phase 2 | Not in phase 2 (phase) |
|---|---|
| Carriers `bolt` (flies on the projectile core) and `burst` (instant sphere) | `on_end`, `each_bounce`, `pulse`, `bounce`, `pierce`, `flat`, `seek`, `chain`, `split`, `orb`, `beam` (3) |
| Effects `shock`, `bleed`, `poison` (data rows on the `damage` handler) | Real light sources, runes, terrain (5) |
| Control `if_creature` (code `ic`, reserved in phase 1) | Push, pull, `mark`, flight (6) |
| Hits and heals on other players: `touch` and `bolt` find players; damage only with `pvp` on (U2) | Aim preview, dry-run dummy, scrolls (4; U5: consumed) |
| Refunds take back strain (U15) | Pool by tier, kind-fed casting (7; U12, U13) |
| Removal of `SpellGraph_FromLegacy` and the v1 text form | Saving instances or carriers in flight (never) |

**Result.** `Cast -> Bolt -> Burn` on a staff: a coloured bolt leaves the hand, arcs a little, burns the first creature
it meets within 90 m; `on hit -> Burst -> Chill` chills everything 4 m around the hit. A bolt into a wall gives back
what hung on the hit, and the strain of that mana.

## 2. Tokens and data

### 2.1 Rows for `resources/data/spelltokens.txt` (appended; file order is free, codes are forever)

Codes in use: `rt to se bu ch he li pw rg oh af tw rp ec ih`; `ic` reserved. New: `bo br sk bl po ic`.

```
token bolt        | bo | carrier | Bolt        | cost 40 | reach 900 | speed 300 | flies spell_bolt | finds creature player point
token burst       | br | carrier | Burst       | cost 50 | reach 40  | area 8 | finds creature player point
token shock       | sk | effect  | Shock       | kind storm | cost 70 | damage energy 10 | status shock  | targets creature
token bleed       | bl | effect  | Bleed       | kind shard | cost 60 | damage slash 6   | status bleed  | targets creature
token poison      | po | effect  | Poison      | kind rot   | cost 50 | damage pierce 4  | status poison | targets creature
token if_creature | ic | control | If creature | cond creature
```
Changed rows: `on_hit ... | carriers touch bolt`; `touch ... | finds creature player point` (PR P6 only).

| New key | Class | Meaning and load rule |
|---|---|---|
| `flies <row>` | carrier | The `projectiles.txt` row id it flies as (1-31 of `[a-z0-9_]`). Needs `reach > 0` and `speed`; not with `area` |
| `speed <dm/s>` | carrier | 10..1200 (120 m/s is the core's sub-step limit, `projectiles.h:29`). Only with `flies` |
| `area <n>` | carrier | The most targets a burst reaches, 1..16. Needs `reach > 0` (the reach is the radius); not with `flies` |
| `cond creature` | control | The second condition |

`reach` keeps one meaning per shape: touch: its length; bolt: its range (life = range / speed); burst: its radius. So
`Range` (x1.5 reach, x1.3 cost) works on all three and the `NoUse` rule (`spellcompile.cpp:258`) is unchanged.

```cpp
// spelltokens.h (added)
enum class SpellCond : uint8_t { None, Hurt, Creature };
enum class CarrierShape : uint8_t { Self, Touch, Bolt, Burst };
struct SpellToken { ...; std::string flies; int speedDm = 0; int area = 0;
    CarrierShape Shape() const;   // flies set: Bolt; area > 0: Burst; reachDm > 0: Touch; else Self
};
```
Load errors (text after the existing `spelltokens.txt line N: ` prefix): `'flies' needs a reach and a speed`,
`speed is 10 to 1200`, `area is 1 to 16`, `a carrier flies or has an area, not both`, `'area' needs a reach`.
Notes: `poison` is Rot, so it counts in `burdenNodes` (+2 burden a cast, `spellcompile.cpp:311-317`) and cancels Life
(a heal in the same step is a dissonance pair; on one carrier `InverseOnCarrier`). Storm and Shard cancel nothing
(`mana.txt:23, 25`).

### 2.2 Tome pages (`resources/data/tome.txt`, after `reckoning`; costs GUESS in aspects the file uses)

```
page flung_spells | Flung Spells | latin Missilia | branch spellcraft | cost motion 6 air 4 fire 2 | needs shaping | unlocks spell:bolt spell:burst | text A spell that leaves the hand, and one that bursts where it stands.
page afflictions  | Afflictions  | latin Afflictiones | branch spellcraft | cost storm 4 rot 2 life 2 | needs cold_and_light | unlocks spell:shock spell:bleed spell:poison | text Three more ways to hurt.
```
`reckoning`'s unlock list gains `spell:if_creature`. The Spellcraft column now holds ten pages: PR G's capture of the
Tome tab is retaken in P7. A page that names a token the table does not have fails `Tome_Validate`, so each page line
lands with its tokens (7).

### 2.3 Projectile rows (`resources/data/projectiles.txt`, appended after `arrow_iron`; columns of its lines 4-5)

```
spell_bolt       | 0.3 | 0 | 0.1 | 15 | 30 | energy | 0 | 0 | - | 0 | stone | 240,232,255
spell_bolt_fire  | 0.3 | 0 | 0.1 | 15 | 30 | energy | 0 | 0 | - | 0 | stone | 232,100,44
spell_bolt_frost | 0.3 | 0 | 0.1 | 15 | 30 | energy | 0 | 0 | - | 0 | stone | 154,216,255
spell_bolt_life  | 0.3 | 0 | 0.1 | 15 | 30 | energy | 0 | 0 | - | 0 | stone | 88,192,80
spell_bolt_storm | 0.3 | 0 | 0.1 | 15 | 30 | energy | 0 | 0 | - | 0 | stone | 160,128,255
spell_bolt_shard | 0.3 | 0 | 0.1 | 15 | 30 | energy | 0 | 0 | - | 0 | stone | 96,224,208
spell_bolt_rot   | 0.3 | 0 | 0.1 | 15 | 30 | energy | 0 | 0 | - | 0 | stone | 112,128,48
```
Colours are the kinds' in `mana.txt:15-33`. The row for a bolt is `<flies>_<mana id of its first effect>`, else
`<flies>`, else row 0. The row's speed and damage are not used (the spawn sets the velocity; the effect does the
damage); its life (15 s = 900 ticks) is a backstop above `kSpellMaxTicks`: the interpreter ends a bolt on its own
integer tick. Gravity 0.3 is a slight arc, so phase 3's `flat` has something to remove. Look `stone` until C0 adds
`bolt`.

## 3. Compiler changes (`spellcompile.h/.cpp`)

No new `SpellError` value: every new misuse maps to an existing code (`on_hit` on a burst: `TriggerCarrier`; a chain
of bolts over 14 s: `TooSlow`; `Bolt -> Heal` is legal, see 4.3). Changes:

1. `PlanNode` gains `int lifeTicks = 0;`. In `ExpandCarrier` after `pn.reachDm` is final (`spellcompile.cpp:243`):
   `if (t.Shape() == CarrierShape::Bolt) pn.lifeTicks = max(1, pn.reachDm * 60 / t.speedDm);` (integer, floored).
2. `Finish` (`spellcompile.cpp:322-333`): a node's triggers start when its carrier **ends**. `base = tick[parent] +
   plan.nodes[parent].lifeTicks` (+ `param * kSpellTenthTicks` under `after`, as now); `st.lastTick = max(lastTick,
   tick[i] + pn.lifeTicks)`. `TooSlow` and its text are unchanged.
3. `SpellPlan_Dump` appends ` life=<n>` to a node's line only when `lifeTicks > 0` (the phase 1 golden strings stay).
4. `DescribeNode` (`spellcompile.cpp:433`): by shape: "Touch 3.0 m", "Bolt 90 m", "Burst 4.0 m", "Self".
5. `IfId`, pricing, depth, level, `casts`, wind-up: unchanged. A bolt is one plan node like any carrier.

Worked numbers (staff, pool 100; Aether x1.5 as phase 1):

| Program (text) | Plan | Cost, ticks |
|---|---|---|
| `g1/rt,bo,bu/0.0-1,1.0-2` | (40+60) x 1.5 | 150; life 180; lastTick 180 |
| `g1/rt,rg,bo,bu/0.0-1,1.0-2,2.0-3` | 100 x 1.3 = 130, x 1.5; reach 1350 | 195; life 270 |
| `g1/rt,bo,bu,oh,se,he/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5` (kBoltHit) | 150; heal 90 x 1.1 = 99, x 1.5 = 148 | 298; a miss refunds 148; lastTick 180 |
| `g1/rt,bo,bu,af:50,bo,bu/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5` | 150; 100 x 1.1 = 110, x 1.5 = 165 | 315; second node tick 180 + 300 = 480; lastTick 660 |
| `g1/rt,rg,rg,bo,bu,af:50,bo,bu/0.0-1,1.0-2,2.0-3,3.0-4,3.1-5,5.0-6,6.0-7` | reach 2025, life 405; 405 + 300 + 180 = 885 | error `TooSlow` |
| `g1/rt,br,bu/0.0-1,1.0-2` | (50+60) x 1.5 | 165; life 0 |
| `g1/rt,rg,br,bu/0.0-1,1.0-2,2.0-3` | 110 x 1.3 = 143, x 1.5 = 214; reach 60 | 214 |
| `g1/rt,br,bu,oh,se,he/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5` | - | error `TriggerCarrier` |
| `g1/rt,to,sk/0.0-1,1.0-2`; `...,bl`; `...,po` | 90, 80, 70 x 1.5 | 135; 120; 105 (`burdenNodes` 1) |
| `g1/rt,ic,to,bu,se,he/0.0-1,1.0-2,2.0-3,1.1-4,4.0-5` | then 120, else 135 | `costTenths` 135; decided creature: 120 |
| `g1/rt,bo,he/0.0-1,1.0-2` | (40+80) x 1.5 | 180 (legal: bolt finds players) |

## 4. Runtime changes

### 4.1 `spellrun.h`

```cpp
constexpr int kSpellCarriersPerCaster = 16;          // live flying carriers a caster; one more is not launched
enum class CarrierEnd : uint8_t { Creature, Player, Solid, Expire };   // Solid: ground or a part
struct SpellWorldApi {   // added, each WITH a default body (F1's adapter must compile before and after this PR)
    // Starts a flying carrier from `from` (origin, dir). `finds` = the OR of its effects' kFind* bits. Returns its id, 0: none.
    virtual uint32_t Launch(const SpellCtx& from, int carrierToken, int manaKind, uint8_t finds, uint32_t castId) { return 0; }
    virtual DVec3 EndCarrier(uint32_t carrier) { return {}; }   // ends it now, no event; returns where it was
    // The creatures and players within radiusM of from.origin, nearest first (ties: lower id), at most `max`; returns the count.
    virtual int Burst(const SpellCtx& from, float radiusM, int max, std::vector<SpellTarget>& hits, std::vector<DVec3>& at) { return 0; }
    virtual bool Hostile(uint64_t caster, uint64_t player) { return false; }   // may the caster's damage reach that player
};
// The world reports the end of a carrier it launched (from the projectile listener). Queued, applied by the next SpellRun_Step.
void SpellRun_OnCarrier(SpellRun& r, uint32_t carrier, CarrierEnd what, const SpellTarget& target, const DVec3& at, long long tick);
bool SpellRun_IsBig(const SpellRun& r, uint32_t castId);   // the instance's step is big (for the strain refund); false if unknown
```

### 4.2 `spellrun.cpp` rules (pin these exactly)

- **State.** `Inst` gains `std::map<uint32_t, Carrier> carriers` (`Carrier { int node; SpellCtx ctx; long long
  timeoutTick; uint64_t timeoutSeq; }`); `SpellRun` gains `std::map<uint32_t, uint32_t> carrierCast` and the token
  indices needed. `Event::Kind` gains `Timeout` and `Arrive`; an event gains `uint32_t carrier` and `CarrierEnd what`.
- **Which effects reach a target** (one helper used by every shape): Point: effects with `kFindPoint`. Creature:
  `kFindCreature`. Player: `kFindPlayer`; and, when the player is not the caster and `api.Hostile(caster, id)`, also
  `kFindCreature` (a hostile player is hit as a creature is). The caster is never reached by `kFindCreature` effects.
- **Fire, by `Tok(n.carrier).Shape()`** (replaces the `reachDm > 0` test at `spellrun.cpp:177`):
  - Self, Touch: as today, with the reach helper for the effect loop.
  - Burst: `api.Burst(ctx, n.reachDm / 10.0f, tok.area, hits, ats)`. For each hit in order: each effect in wire order
    that reaches it is applied at its point. No hit: the target is `Point` at `ctx.origin` and point effects apply
    there (the touch-miss rule). Triggers are scheduled as today with `origin = ctx.origin`, `target` = the first
    hit or the point. `hit` (for the log) = any hit. Trace: `burst n=%d hits=%d`, then the `apply` lines.
  - Bolt: if the caster's live carriers (over all its instances) are `kSpellCarriersPerCaster`, or `api.Launch`
    returns 0: handle as an arrival now with `Expire` at `ctx.origin` (trace `nocarrier n=%d`). Else record the
    carrier, `carrierCast[id] = in.id`, push a `Timeout` event at `tick + n.lifeTicks` and remember its
    (tick, seq). **No effect is applied and no trigger is scheduled at launch.** Trace: `launch n=%d cid=%u life=%d`.
- **`SpellRun_OnCarrier`**: unknown carrier: ignored. Else push an `Arrive` event at `tick` (with the target, `at`
  and `what`) on that instance.
- **Arrive** (and **Timeout** when the carrier is still live: first `at = api.EndCarrier(id)`, `what = Expire`,
  target `Point`): erase the carrier and `carrierCast[id]`; on Arrive also erase its `Timeout` event from the queue
  and `--pending` (else the instance and its refunds would wait out the bolt's life). Target by `what`: Creature and
  Player as given, Solid and Expire: `Point`. Apply the effects that reach it, in wire order, at `at`. Schedule the
  node's triggers exactly as `Fire` does at `spellrun.cpp:192-199`, with `hit = what is Creature or Player`: `on_hit`
  now, `after` at `tick + param * 6`; `ctx.origin = at`, `ctx.target = target`, `ctx.hint = 0`, `ctx.dir` unchanged.
  Trace: `arrive n=%d what=%d tk=%d tid=%llu`. A Timeout whose carrier is gone does nothing.
- **End** (`spellrun.cpp:146-165`): first `api.EndCarrier` for every carrier still live (no effects), erase them.
  Refund rule unchanged: a bolt that fired and whose `on_hit` never released is a Miss.
- **Budgets.** A launch is a firing (the 64 a tick). Arrive and Timeout events are not (as Release).
- **Determinism.** Order stays (tick, cast, seq). Real flight is float and its arrival tick may differ by machine;
  the golden trace runs on the fake world only, whose arrivals are integer ticks. Scenarios check outcomes.

### 4.3 `if_creature` and what a bolt may carry

`SpellCond::Creature` through `api.Test(ctx, cond)`: in a payload scope true when `ctx.target.kind == Creature`; at
cast scope (`ctx.target.kind == None`) true when `ctx.hint` names a live creature on the caster's body within 30 m
(`kIfCreatureRangeM`, GUESS) of the aim origin. The test fake implements the same two lines.
`Bolt -> Heal` compiles (bolt finds players); a heal bolt that meets a creature or a wall applies nothing and is not
refunded (a touch that finds nothing behaves the same).

### 4.4 The world side: new `src/space/spellcarriers.h/.cpp` (keeps `spellhost.cpp` small; needs F1)

```cpp
void SpellCarriers_Init(SpellRun* run);     // registers listener 1 once; `run` receives SpellRun_OnCarrier
ProjKind SpellCarriers_Row(const std::string& flies, int manaKind);   // 2.3's rule; pure given the tables
uint32_t SpellCarriers_Launch(const SpellCtx& from, const SpellToken& carrier, int manaKind, uint8_t finds, bool pvp, uint32_t skipSession);
DVec3 SpellCarriers_End(uint32_t carrier);  // Projectiles_End + Animals_FxEnded; the last known point
int SpellCarriers_Burst(Scene& world, const SpellCtx& from, float radiusM, int max, uint64_t caster, std::vector<SpellTarget>& hits, std::vector<DVec3>& at);
```

- **Launch.** `ProjSpawn`: `body = from.body`; `pos` = the origin as a body-local point, moved 0.6 m along `dir` when
  the scope is the cast press (`from.target.kind == None`; ranged shots start 0.5 m out, `projectiles.cpp:251-252`);
  `vel = dir x speedDm / 10`; `kind = SpellCarriers_Row(...)`; `owner = from.caster`; `damage = 0`; `listener = 1`;
  `targets = kProjHitsCreatures`, plus `kProjHitsPlayers` when (`finds & kFindPlayer` or `pvp`) **and** C0's
  `skipSession` exists (P6); `authoritative = true`. Then `Projectiles_Spawn` and `Animals_FxShot(id, body, pos, vel,
  kind, owner)` so a host's clients fly it. The module keeps `id -> last pos` (updated from the event) for `End`.
- **Listener 1.** `!h.authoritative`: Stop. Creature: target `{Creature, Animals_NetId(h.creature)}` at `h.pos`.
  Player: `{Player, <the caster-id form of h.session>}` at `h.pos` (the mapping is F1's `SpellHost_Caster` key,
  unverified). Terrain, Part: `Solid` at `h.rest`. Expire: `Expire` at `h.pos`. Then `SpellRun_OnCarrier(run, h.id,
  ..., SimTick)`, `Animals_FxEnded(h.id)`, return `ProjNext::Stop` always (a bolt that meets a teammate it cannot
  hurt still ends there: "your friend blocked it"; passing through is phase 3's `pierce`).
- **Burst.** Creatures: loop `Animals_Count()` / `Animals_Position(i)` (`animals.h:93, 108`) on the caster's body
  within the radius (if no per-index body accessor exists, add `Animals_InRadius(body, local, radius, out)` to
  `animals.h`: ask Lighting and Graphics). Players: the local one and the server's remotes (the same lists `Touch`
  uses in F1), the caster included. Sort by distance, then id; cut to `max`. Terrain does not block (question 3).
- **Adapter overrides** (in F1's `SpellWorldApi` class): `Launch`, `EndCarrier`, `Burst` call the above;
  `Hostile(caster, player)` = `settings.pvp && !sameTeam && !claimProtects(player's position)` (the claim check
  `Touch` already uses, phase 1 spec 4.4); `Test` gains 4.3; `Touch` (P6) also finds the nearest other player whose
  capsule (`kProjPlayerRadius`, `kProjPlayerHeight`) the aim segment crosses within the reach, when no creature hint
  holds.
- **Effects.** `damage` handler (F1): a Player target takes a `DamageEvent` (`amount = damage x power / 1000`, `kind
  = DamageKind::Other`, the token's type and status, `sourceId` = the caster, `hasSource` with the caster's position,
  `parryable = false`) through `Combat_Damage` (local) or `gAnimalDamageRemote` (remote). `heal` on another player:
  the server's copy of that player's health, as for the caster. `shock`, `bleed`, `poison` need no handler code.
- **SimTick order.** Arrivals are queued, so effects land on the first `SpellRun_Step` at or after the hit: the same
  tick or the next, depending on the step order (unverified; pin it in P4 with a comment and one test).

### 4.5 Refunds take back strain (U15; reverses phase 1 spec 3.4 "never taken back")

```cpp
// spellcast.h (added, pure)
// What a refund gives back: pool units = tenths / 10 x costFactor (clamped to poolMax by the caller) and, on a big step,
// kCastStrainPerUnit strain per unit refunded, never below 0. Burden and the dissonance strain are never taken back.
struct CastRefund { float mana = 0.0f, strain = 0.0f; };
CastRefund Cast_RefundOf(int tenths, float costFactor, bool bigStep);
```
The adapter's `Refund` calls it with `SpellRun_IsBig(run, castId)` (the instance is still alive inside `End`,
`spellrun.cpp:161-164`) and lowers the player's strain by `min(strain, r.strain)`. Example: kBoltHit under `Repeat 3`
on a scepter is big; one missed heal of 148 at factor 1.0 returns 14.8 mana and 7.4 strain.

## 5. Net, protocol, save

- **No new message and no changed layout.** Bolts ride `MsgCreatureFx` shots; player damage rides `MsgDamage`;
  `SpellFx` (F2, unverified) gains **kind 2 Burst** (`code` = the first effect's code, `a` = radius in dm, x y z the
  centre) in its existing fields. P4 makes `spellfx.cpp` ignore unknown kinds if F2 does not already.
- **One protocol number**, reserved by **P4** in `tools/ci/protocol_reservations.txt` at PR time (the next free
  number then; the highest line read today is 84 in this work tree and `kNetProtocol` is 85 on staging, so no number
  is quoted): "spell carriers: `spell_bolt*` rows in CreatureFx shots, SpellFx kind 2". Reason: an older client
  would draw stones for the new rows and cannot parse programs with the new codes. P5 and P6 add no number.
- **NetGuard:** no new kind. A client sends nothing new (`CastRequest` is unchanged).
- **Save:** none. No `kSaveVersion` bump. Carriers in flight are not saved (as instances). Programs with the new
  codes are ordinary `fb` lines; a build without the tokens refuses them at parse (`UnknownToken`), as designed.

## 6. UI

| Where | Change | PR |
|---|---|---|
| Spells tab palette | Nothing: it lists the table. Locked tooltips name the two new pages | - |
| Step line and `SpellPlan_Describe` | "Bolt 90 m: Burn. On hit: Burst 4.0 m: Chill." (3, item 4) | P1b |
| Refund toast (phase 1 spec 6.2) | Miss text becomes "Nothing was hit: %.1f mana returned." (a bolt is not "in reach") | P4 |
| Bolt | Row colour now; C0's `bolt` look: an emissive sphere 0.2 m with a local light 4 m in the row colour | C0, P7 |
| Burst | `SpellFx` kind 2: a ring expanding to the radius in 0.3 s in the kind's colour, one sound | P5, P7 |
| Tome tab | Ten Spellcraft pages: retake the capture, shrink the row gap if they do not fit | P7 |

No new key, no HUD change. The aim preview is phase 4.

## 7. PR split

Every PR branches from staging, is green alone and changes no behaviour of shipped spells until its rows land.

| PR | Content | Files | Size | Who | Starts |
|---|---|---|---|---|---|
| C0 | Core: `ProjSpawn::skipSession` (`uint32_t`, default `0xFFFFFFFF`: player hits with that session are skipped at `projectiles.cpp:216, 222`); look `bolt` (`ProjLook::Bolt`, parse word, emissive draw + light). Listed for phase 3, not built now: `ProjNext::Bounce`, the hit normal, "Continue skips that target" | `projectiles.h/.cpp` | S | Lighting and Graphics (U3) | **Now** |
| P1a | `shock`, `bleed`, `poison`, `if_creature` rows; `SpellCond::Creature` + `cond creature`; page `afflictions`, `reckoning` gains `if_creature`; tests | `spelltokens.h/.cpp`, `spelltokens.txt`, `tome.txt`, `spellrun_tests.cpp` (fake `Test`) | S | code_worker, 2 chunks | **Now** |
| P1b | Carrier keys `flies`, `speed`, `area`, `Shape()`; compiler items 1-4 of section 3. **No shipped `bolt` / `burst` row:** tests load the shipped text plus the two rows of 2.1 through `SpellTokens_LoadText` | `spelltokens.h/.cpp`, `spellcompile.h/.cpp` | S | code_worker, 2 chunks, `must_fail_on_base=true`; Opus reviews against section 3 | **Now** (after P1a merges: same files) |
| P2 | `Cast_RefundOf` + tests | `spellcast.h/.cpp` | XS | code_worker | **Now** (F1 deletes v1 code in the same file: append at the end, expect a trivial merge) |
| P3 | Interpreter: 4.1, 4.2, the fake world's carriers, golden trace 2 | `spellrun.h/.cpp`, `spellrun_tests.cpp` | M | code_worker (module + pinned tests, `must_fail_on_base=true`), Opus design review of the diff against 4.2 | **Now**, after P1b |
| P4 | Bolt in the game: `spellcarriers.*`, adapter `Launch` / `EndCarrier` / `Test`, the strain refund wiring, the `bolt` row, `on_hit carriers touch bolt`, the seven projectile rows, page `flung_spells` (unlocking `spell:bolt` only), Miss toast text, protocol number, scenarios `spell-bolt`, `spell-bolt-wall`, `spell-bolt-bench`, `spell-bolt-join` | new files, `spellhost.cpp`, data, `netproto.h` (number + history), `protocol_reservations.txt`, `tests/scenarios/` | M | UI/UX and Adventure session (Opus); `runner-evidence` | After **F1, F2**, P1b, P2, P3 |
| P5 | Burst in the game: `SpellCarriers_Burst`, adapter `Burst`, the `burst` row, `spell:burst` on `flung_spells`, `SpellFx` kind 2 (send + a plain ring), scenario `spell-burst` | `spellcarriers.*`, `spellhost.cpp`, `spellfx.*`, data | S | same session | After P4 (shares the page line and adapter) |
| P6 | Players: `touch finds creature player point`, adapter `Hostile` and the player half of `Touch`, the bolt's player mask with `skipSession`, the `damage` and `heal` handlers on other players; scenarios `spell-heal-other`, `spell-pvp` | `spellhost.cpp`, `spellcarriers.cpp`, `spelltokens.txt`, tests that used `Touch -> Heal` as the `NoTarget` example (switch them to `Self -> Burn`) | M | same session; design review of the authority rules | After P4, **C0**, F2 |
| P7 | Looks and sounds per mana kind (bolt look rows `stone` -> `bolt`, burst ring, cast and hit sounds), captures | data, `spellfx.cpp`, audio | S | Art (U3) with the session; capture evidence | After P5, C0 |
| P8 | Remove `SpellGraph_FromLegacy` (`spellgraph.h:43`, `.cpp:107`) and its tests (`.cpp:244-272`); `SpellGraph_Starter` parses its literal; `RAYLIBGAME_MAGIC_SPELL` takes `g1/...` only | `spellgraph.h/.cpp`, the env reader F1 leaves | XS | code_worker | After **F1** |

**Parallel with F1 / F2 / G now:** C0, P1a, P1b, P2, P3 (none touches `spellhost.*`, `spelldeck.*`, `magicsight.cpp`,
`spellfx.*`, `spelleditor.*`, `hostserver.cpp` or the net files). **Must wait:** P4-P7 for F1 and F2; P6 also for
C0; P8 for F1. G is needed by nothing here (scenarios feed programs through `RAYLIBGAME_MAGIC_SPELL`).

**code_worker chunk specs** (paste the named parts of this file verbatim; each chunk names its test list from 8.1):

| Chunk | Paste | Pin as well |
|---|---|---|
| P1a-1 | 2.1's four non-carrier rows; `SpellCond` line; the parser branch at `spelltokens.cpp:118-121` | Tests `SpellTokens.Phase2EffectsLoad`, `CondCreatureParses`, `SpellCompile.AfflictionCosts`, `IfCreaturePrices` |
| P1a-2 | 2.2's `afflictions` line and the `reckoning` change; 4.3's fake `Test` lines | `Tome_Validate() == ""` on the shipped files; `SpellRunTest.IfCreature*` |
| P1b-1 | 2.1's key table, the struct lines, the five error texts; insertion point: the key chain at `spelltokens.cpp:86-121` and the checks at `:123-127` | `SpellTokens.CarrierKeys*` |
| P1b-2 | Section 3 items 1-4 with the line numbers; the worked-numbers table; the two test rows of 2.1 as the test table | `SpellCompile.Bolt*`, `Burst*`, `LastTickCountsCarrierLife`, `TwoRangedBoltsAreTooSlow`, `DumpShowsLife` |
| P2 | 4.5's block and example | `SpellCast.Refund*` |
| P3-1 | 4.1 whole; 4.2 whole; `spellrun.cpp` is 265 lines: give `Fire` (167-200), `End` (146-165), `SpellRun_Step` (222-251) as the edit sites | The fake of 8.1; all `SpellRunTest.Bolt*`, `Burst*`, `Carrier*`, `Hostile*` |
| P3-2 | The golden trace program list of 8.1 | The worker prints the trace; the reviewer checks it line by line against 4.2 before it is frozen |
| P8 | The three sites; the starter literal `g1/rt@1_4,to@8_4,bu@15_4/0.0-1,1.0-2` | `SpellGraph.StarterIsValidOnAWand` still passes |

P4-P7 stay with a session: a running game, authority rules, captures and a protocol touch.

## 8. Tests

### 8.1 Unit tests (GoogleTest under `RAYLIBGAME_UNIT_TESTS`; hosted CI)

Fake world additions (`spellrun_tests.cpp:13-41`): `struct Land { int ticks; CarrierEnd what; SpellTarget target; }
land{ 30, CarrierEnd::Creature, { SpellTarget::Creature, 7 } }; bool lands = true;` `Launch` returns `++nextCid`,
counts calls, and when `lands` queues (cid, `now + land.ticks`); `Pump(run, t)` (called by the `Cast` helper before
each `SpellRun_Step`) calls `SpellRun_OnCarrier` for those due, `at` = origin + (0, 0, 9); `EndCarrier` records the
id; `Burst` returns `crs` with `dist <= radius` sorted, then `players` (ids, distances) the same way, merged by
distance; `hostile` flag; `applies` strings gain the target id: `"tick token kind id power"` (update the phase 1
expectations in the same PR). Test tables = shipped text + 2.1's `bolt` and `burst` rows until P4 and P5 ship them.

| Suite (PR) | Case: input -> expected |
|---|---|
| `SpellTokens` (P1a, P1b) | `Phase2EffectsLoad`: shock kind storm, damage type energy 10, status shock; bleed slash 6; poison pierce 4. `CondCreatureParses`. `CarrierKeysParse`: bolt reach 900, speed 300, flies `spell_bolt`, `Shape() == Bolt`; burst area 8, `Burst`; touch `Touch`; self `Self`. `CarrierKeysRejected`: `flies` without speed; speed 5; area 0; area 17; both `flies` and `area`; `area` without reach: each fails with its text and line. `EveryCodeIsUniqueAndTwoLetters` stays green |
| `SpellCompile` (P1a, P1b) | `AfflictionCosts`: 135, 120, 105; poison `burdenNodes` 1. `IfCreaturePrices`: 135; decided then 120. `BoltCostAndLife`: 150, `lifeTicks` 180, `lastTick` 180. `RangeLengthensABolt`: 195, life 270. `BoltPayload`: 298; `SpellPlan_Price(step, node 0 scope)` 148. `LastTickCountsCarrierLife`: 660; cost 315. `TwoRangedBoltsAreTooSlow`: `TooSlow`. `BurstCost`: 165, life 0; with Range 214, `reachDm` 60. `OnHitNeverHappensOnABurst`: `TriggerCarrier`. `BoltCarriesAHeal`: 180, no issue. `DumpShowsLife`: ` life=180` on the bolt line, none on a touch line. `DescribeNamesTheShape`: contains "Bolt 90 m" and "Burst 4.0 m". Fuzz: add the new tokens to its alphabet; same assertions |
| `SpellRunTest` (P1a, P3) | `IfCreatureAtCastScopeUsesTheHint`: hint 7 at 1 m: burn applied; no hint: heal. `IfCreatureInAPayloadUsesItsTarget`. `BoltAppliesOnArrivalNotAtLaunch`: `g1/rt,bo,bu`: no apply through tick 29; `"30 burn 1 7 1000"`; `Live` 1 at 29, 0 at 30. `BoltOnHitReleasesAtArrival`: kBoltHit: `"30 burn 1 7 1000"`, `"30 heal 2 1 1000"`, no refund. `BoltIntoGroundRefundsThePayload`: land `{12, Solid}`: no apply; one refund {148, `kRefundMiss`, tick 12}. `BoltExpiresAtItsLife`: `lands = false`: `EndCarrier` once at tick 180; refund {148, Miss, 180}; `Live` 1 at 179. `ArrivalCancelsTheTimeout`: lands at 30: `Live` 0 at 30 and no `EndCarrier`. `BoltLightsWhereItLands`: `g1/rt,bo,li`, Solid at 12: `"12 light 3 0 1000"`. `AfterOnABoltCountsFromItsEnd`: `g1/rt,bo,bu,af:10,se,he`, lands 30: heal at 90. `SeventeenthCarrierIsNotLaunched`: `g1/rt,rp:4,bo,bu` started 5 times at tick 0 for one caster, `lands = false`, stepped to 27: `Launch` called 16 times. `EndedInstanceEndsItsCarriers`: nine casts of `g1/rt,bo,bu`, `lands = false`: `EndCarrier` got the first cast's carrier (1) at the next step. `BurstReachesTheNearestWithinItsRadius`: creatures 1, 2, 3 at 1, 2, 3 m and 4 at 5 m: three burn applies, ids 1, 2, 3 in order. `BurstCapsAtEight`: ten creatures at 1 m: eight applies. `BurstWithNothingLightsItsCentre`: `g1/rt,br,li`: one `"0 light 3 0 1000"`. `BurstAfterReleases`. `HealBoltHealsAnotherPlayer`: `g1/rt,bo,he`, land Player 9: `"30 heal 2 9 1000"`. `DamageSkipsAFriendlyPlayer`: `g1/rt,bo,bu`, Player 9, `hostile = false`: no apply. `DamageReachesAHostilePlayer`: `hostile = true`: `"30 burn 2 9 1000"`. `BurstNeverBurnsItsCaster`: burst with the caster (id 1) in `players`, hostile true: no apply on id 1. `IsBigFollowsTheStep`. `GoldenTrace2`: caster 1 casts kBoltHit (lands 30, creature 7); caster 2 casts `g1/rt,br,ch,af:5,bo,bu` with creatures 7 and 8 in the radius; stepped to tick 240: the committed text, Windows and Linux. `TraceHasNoFloats` covers the new lines |
| `SpellCast` (P2) | `RefundOfASmallStepGivesNoStrain`: (148, 1.0, false) -> mana 14.8, strain 0. `RefundOfABigStepGivesHalfAUnitEach`: (148, 1.0, true) -> 14.8, 7.4. `RefundUsesTheCostFactor`: (148, 1.1, true) -> 16.28, 8.14 (EXPECT_NEAR 1e-3) |
| `SpellCarriers` (P4) | `RowFollowsTheFirstEffectsKind`: fire -> `spell_bolt_fire`; a kind with no row (earth) -> `spell_bolt`. `ShippedFliesRowsExist`: every token with `flies` names a row whose life x 60 >= 900. `ListenerMapsEvents` (a `ProjHit` built by hand: Terrain uses `rest`, Creature uses `Animals_NetId`). `ProjectileRows.SpellBoltRowsParse` |
| `SpellHost` (P4-P6) | `RefundLowersStrainOnABigStep`; `HostileNeedsPvpAndAnotherTeam` (four combinations + a claim); `TouchFindsAPlayerWhenNoCreatureIsHinted`; `BoltSkipsItsCaster` (with C0) |
| `SpellGraph` (P8) | `LegacyTouchBurnPower`, `LegacyProjectileRefused` deleted; `StarterIsValidOnAWand`, `TextRoundTrips` unchanged |

### 8.2 Scenarios (`tests/scenarios/`, `SCENARIO("magic/...")`, `--sandbox`, `RAYLIBGAME_MAGIC=1`, `RAYLIBGAME_MAGIC_ALL=1`; runner)

Checks read the cast result and health on the hit tick or the one after (4.4), never positions. The creature is the
species phase 1's `magic/spell-cast` names (no heat resistance). The camera follows the bolt's target.

| Scenario (PR) | Steps and checks |
|---|---|
| `magic/spell-bolt` (P4) | A staff with `g1/rt,bo,bu`. A creature 15 m ahead on flat ground, aim 1 m above its feet. Cast: `spent` 150; within 60 ticks of the fire tick its health is 12 lower; `Projectiles_Events(ProjEvent::Creature)` rose by 1; no refund. Kill a 10-health creature the same way: the kill is credited to the caster (the count `CreditKill` raises, `hostserver.cpp:1260`) |
| `magic/spell-bolt-wall` (P4) | kBoltHit at a wall 5 m ahead, a creature behind it: creature health unchanged; Refunded Miss 148 within 30 ticks; `Projectiles_Count()` back to its start value. Cast straight up: Refunded Miss at the life end (180 ticks +- 2) |
| `magic/spell-bolt-join` (P4; join pattern, `SLOT_PARALLEL=1`) | A client casts `g1/rt,bo,bu` at a creature 15 m away: host and client agree on its health 1 s later; the client's `Projectiles_Count()` rose then fell (its copy flew and ended); its pool matches `MagicState` within 0.5 s |
| `magic/spell-bolt-bench` (P4; report-only metrics) | 8 made-up casters x 16 bolts launched through `SpellCarriers_Launch` into open air: ms per sim step while 128 fly; then 128 arrivals in one tick. Budget proposed after the first numbers; numbers that count come from an -O3 build in a quiet slot |
| `magic/spell-burst` (P5) | A scepter with `g1/rt,bo,bu,oh,br,ch/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5`; three creatures within 3 m of each other at 12 m, a fourth 10 m further: the first loses 12 then 8 more, the two near it lose 8, the fourth nothing; `spent` 331 (150 + (50+60) x 1.1 x 1.5 = 181) |
| `magic/spell-heal-other` (P6; join) | The client at 40 health stands 2 m in front of the host; the host casts `Touch -> Heal`: the client's health is 65 on both sides within 1 s. `Bolt -> Heal` from 10 m: 90. `pvp` off, `Bolt -> Burn` at the client: no damage, the bolt ends at the player, no refund (nothing hung on it) |
| `magic/spell-pvp` (P6; join; the server started with `pvp` on, players on different teams) | `Bolt -> Burn` at the client: its health is 12 lower on both sides. Same team: no damage. Inside the client's claim: no damage. The caster looking straight down casts a bolt: the caster's health is unchanged |

### 8.3 Captures and checks

`capture` skill on this PC with the slot (P7; an interim sheet in P4): a fire bolt and a frost burst at dusk; a bolt
into a wall; the Tome tab's Spellcraft column. `tools/ci/prereview.sh` on each PR; CRLF on new sources; warnings in
touched files; the reservation line in P4.

## 9. Risks

| Risk | Handling |
|---|---|
| `bolt` row merged before the interpreter knows shapes: it would cast as a 90 m touch | The row ships in P4 only; P1b and P3 test with a test table |
| F1 lands with a different adapter shape than assumed | The new API methods have default bodies; P4 is written after F1 and re-reads it. Update 4.4's names then |
| A bolt hits its own caster | Players are in the mask only with C0's `skipSession` (P6); `magic/spell-pvp` checks the straight-down cast |
| Density sampling for many bolts on a host | `spell-bolt-bench`; the caps: 16 a caster, life at most 840 ticks |
| Arrival tick differs by one between machines | Scenarios allow the next tick; the golden trace is fake-world only |
| A body unloads under a bolt (`projectiles.cpp:190`: gone with no event) | The interpreter's own Timeout ends the carrier and refunds |
| Heal bolts make healing at range cheap (18.0 mana for 25 health at 90 m) | Data only; the phase 8 parity pass |
| Echo on a bolt's `on_hit` relaunches from the hit point and re-hits the same target at once | Same numbers as `touch` + echo today (priced, capped by `maxExpanded`); revisit with `pierce` in phase 3 |
| Ten Spellcraft pages overflow the column | P7's capture; the row gap is one constant in `tometab.cpp` |
| Kill credit | The bolt carries no damage; the `damage` effect handler credits the caster as for `touch` (F1) |

## 10. Questions for the user (work proceeds on the recommendation; each is one row of data or one rule)

| # | Question | Recommendation |
|---|---|---|
| 1 | With `pvp` on, do spells hurt teammates? | No: other teams only, and never inside the target's own claim (`Hostile`, 4.4) |
| 2 | Does a heal reach any player it meets, an enemy included? | Yes: one rule for `targets player`; aim is the player's job |
| 3 | Does a burst pass through walls (4 m radius)? | Yes in phase 2; line of sight comes with phase 3's `area` |
| 4 | A burst cast directly centres on the caster (a nova); the ranged explosion is `Bolt -> on hit -> Burst`. Or should a direct burst land where the caster aims? | The caster: it keeps `burst` instant and makes the combination worth building |
| 5 | A bolt arcs slightly (gravity 0.3) so phase 3's `flat` matters, or flies straight from the start? | Slight arc |
| 6 | `touch` now finds players, so `Touch -> Heal` on a friend is legal (it was the `NoTarget` example in phase 1) | Yes: U2 asks for heals on other players |
| 7 | `poison` is Rot: every cast adds 2 burden, like any Rot effect | Keep: it is the cheapest damage row for that reason |
