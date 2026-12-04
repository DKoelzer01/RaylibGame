---
id: ui-ux.spell-cast-flow
title: A cast from key press to effect - deck, cast host, CastRequest/CastResult, SpellFx
kind: subsystem
area: ui-ux
topics: [magic, spells, multiplayer, server]
sources: [src/space/spellhost.h, src/space/spellcastcore.h, src/space/spelldeck.h, src/space/spellcast.h, src/space/spellworld.h, src/space/spellfx.h, src/space/netclient.h, src/engine/netproto.h:MsgCastRequest, src/engine/netproto.h:MsgCastResult, tests/scenarios/magic_spell_join.cpp, "#2596", "#2597"]
paths: [src/space/spellhost.h, src/space/spellhost.cpp, src/space/spellcastcore.h, src/space/spelldeck.h, src/space/spellcast.h, src/space/spellworld.h, src/space/spellfx.h, src/space/netclient.cpp, src/engine/netproto.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
**Input:** `Act::Cast`, or right click while a focus is held (#2596; an interactable under the cursor still opens instead: the ruling, which no scenario checks yet). `MagicSight_CastPress(hit, down, holdToCast)` decides whether the press counts; `MagicSight_CastSlot()` is the chosen slot (0-5), stepped by `Act::SpellPrev`/`SpellNext`.

**Offline and host:** `SpellHost_Request(world, tick, caster, slot, hint)` asks for a cast; `SpellHost_Step(world, tick, out)` runs once a sim tick where `Net_IsAuthority()` (log line `host: cast ...`). The local caster's id is `kSpellLocalCaster = 1ull << 32`; a remote caster's id is its session id. Tables load on first use (`SpellHost_EnsureTables`).

**Deck** (`spelldeck.h`, pure): `FocusDeck` remembers which step (`pos`) of a slot's plan is next; it belongs to the player, not the item. `Deck_Begin` checks in a fixed order and the first failure is the answer: `DeckReason { None = 0, Dead = 1, NoFocus = 2, EmptySlot = 3, Busy = 4, Invalid = 5 }` (these numbers go on the wire; a refusal changes nothing). On None a wind-up starts: `fireTick = tick + Deck_Ticks(windupMs)`, where `windupMs` is the compiled step's (base 350 ms, set in `spellcompile.cpp`: `ui-ux.spell-pipeline`); a different slot, item or book resets `pos` to 0 first. `Deck_Tick`: a death or a stagger interrupts (nothing spent, retry after `kDeckRetryTicks = 12`, 0.2 s). At the fire tick the step is paid (`Cast_AttemptStep`) and an instance of the plan starts in the interpreter (`spellcastcore.h`); the item leaving the hand at the fire tick cancels. `Deck_Finish`: no mana = retry after 12 ticks, `pos` unchanged; otherwise `pos` advances and the next request waits the focus's `delay`, or its `recharge` when the plan's last step was cast (then `pos = 0`).

**Paying** (`spellcast.h`): `CastOutcome { Cast, Fizzled, NoMana, Refused }`; `kCastStrainPerUnit = 0.5`, `kCastDirectBurden = 2.0`, `kCastDissonanceStrain = 5.0`, `kBigSpellParts = 5`; `Cast_RefundStep` returns mana and takes back its strain. The header says every number is a GUESS.

**Joined client:** it sends `MsgCastRequest { seq, book, slot, hint }`: the focus book, the slot and the aimed creature's NetId; never a program and never an aim direction. The server answers `MsgCastResult { seq, outcome, reason, spentTenths, refundTenths, pos, steps, waitMs, flags }` (wind-up started, cast, refusal, later refunds). The client predicts nothing; `CastGate_*` stops it sending while a wind-up shows (`ui-ux.net-client`). NetGuard allows 6 CastRequests a second, burst 12.

**World side** (`spellworld.h`): `SpellWorld_Caster` resolves a caster id; the aim leaves from the feet plus `kSpellEyeHeightM = 1.6` m; `kIfCreatureRangeM = 30` and `kSpellTouchSlackM = 1.5` are GUESS values. Damage to players only when the server plays pvp and they are not teammates (`ui-ux.decision-spells`).

**What others see:** the server sends one `SpellFx` message per effect (`SpellWorld_SendFx` through `Host_SpellFx`) to the caster's own session and to joined players on the same body within 150 m of the effect (`kRange = 150.0f` in `hostserver.cpp:Host_SpellFx`): kinds `kNetSpellFxDeliver` (particles of the effect code from `resources/data/spellfx.txt`), `kNetSpellFxLight`, `kNetSpellFxBurst`. `spellfx.h` shows them: particles and short point lights only, no world state.

**Evidence:** scenario `magic/spell-join` (wind-up 350 ms, cast spends 12.0 mana, the target loses 12-16 health, 30 raw requests -> at most 12 admitted, slot 6 never parses, leaving drops the deck).

Do not let a client decide an outcome, cost or target; do not send program text in a cast.
