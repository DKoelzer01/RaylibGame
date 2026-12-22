---
id: ui-ux.test-map-magic-scenarios
title: What each magic/* spell and magic-state scenario asserts
kind: test-map
area: ui-ux
topics: [magic, spells, testing, scenarios]
sources: [tests/scenarios/magic_spell_cast.cpp, tests/scenarios/magic_spell_deck.cpp, tests/scenarios/magic_spell_refund.cpp, tests/scenarios/magic_spell_burst.cpp, tests/scenarios/magic_spell_pulse.cpp, tests/scenarios/magic_spell_bolt.cpp, tests/scenarios/magic_spell_bounce.cpp, tests/scenarios/magic_spell_bolt_wall.cpp, tests/scenarios/magic_spell_join.cpp, tests/scenarios/magic_spell_join_gated.cpp, tests/scenarios/magic_spell_bolt_join.cpp, tests/scenarios/magic_spell_heal_other.cpp, tests/scenarios/magic_spell_pvp.cpp, tests/scenarios/magic_focus_inscribe.cpp, tests/scenarios/magic_tome_join.cpp, tests/scenarios/magic_tome_gate.cpp, tests/scenarios/magic_conjure.cpp, tests/scenarios/magic_shrine.cpp, tests/scenarios/magic_burden_shade.cpp, tests/scenarios/magic_spell_players.h]
paths: [tests/scenarios]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
Files `tests/scenarios/magic_<name>.cpp`; Sandbox world. "all" = env `RAYLIBGAME_MAGIC_ALL=1` besides `RAYLIBGAME_MAGIC=1`; "gated" = `RAYLIBGAME_MAGIC=1` only, so tome pages gate tokens. Tags `magic, factory` unless noted. Numbers that recur: a wand's wind-up is 350 ms, the starter Touch Burn costs 12.0 mana and takes 12-16 health from a hornhide, Heal gives +25.

**Offline**
- `magic/spell-cast` (#2596; gated): a request with a creature hint casts the starter; a second request answers Busy until the ready tick; `Act::Cast` casts; right click with the wand selected casts. It does NOT cover "an aimed chest opens instead" or build mode (its header says so).
- `magic/spell-deck` (#2596; all): a staff's steps run 0, 1, 0 with delay 21 ticks and recharge 72 ticks; Repeat 3 heals three times 9 ticks apart; If hurt takes the heal branch only.
- `magic/spell-refund` (#2596; all): a miss refunds 14.8 of 31.6 (`kRefundMiss`); a hit refunds nothing.
- `magic/spell-bolt`, `magic/spell-bolt-wall` (#2767; all): a bolt hits at 15 m within 60 ticks; a bolt into ground refunds within 30 ticks, one into the sky after its 180-tick life.
- `magic/spell-bounce` (#2786, #2899; all): a Bounce bolt bounces off terrain once; its `each_bounce` Self Heal fires once, and the bounce that never came is refunded (`kRefundBranch`).
- Pierce and flat have no `magic/*` scenario: the guards are unit tests in `src/space/spellhost.cpp` (`SpellHost.PierceStrikesAndFliesOn`; also `SpellHost.EachBounceReleasesOncePerBounceAndRefundsTheRest`) and `spellcompile.cpp`. `combat/proj-bounce` (#2786) and `combat/pierce-netid` (#3558) guard the projectile core, not the spell modifiers.
- `magic/spell-burst` (#2808; all), `magic/spell-pulse` (#2898; all): a burst hurts those in its radius and nobody 10 m further; an orb pulses four times.
- `magic/spell-bolt-bench` (128 bolts all end), `magic/spell-bench` (tags `magic, perf`): reports, almost no gates.

**Joined** (the net pattern of `ui-ux.test-map-net-scenarios`: `--host`, `s.realTime`, in-process clients)
- `magic/spell-join` (#2597; all): wind-up 350 ms, 12.0 spent, 12-16 health lost; of 30 raw CastRequests at most 12 reach the spell host, the rest are guard drops, nobody is kicked; slot 6 never parses; leaving drops the deck.
- `magic/spell-join-gated` (#2597; gated): the starter casts without a page; with pages a Heal is inscribed and cast; a Chill edit is refused with a chat line; the inscribed wand survives save, load and rejoin.
- `magic/spell-bolt-join` (#2767; all): a client's bolt costs the plan price; its pool matches the server's; SpellFx `bu` arrives.
- `magic/spell-heal-other` (#2820; all, pvp off): Touch and Bolt Heal give another player +25; Bolt Burn does nothing to a player. `magic/spell-pvp` (`--pvp`): a teammate and an other-team player inside a claim are unhurt; one on open land loses 12-17. Only these two use the rig `magic_spell_players.h`; the other joins have their own helpers.
- `magic/focus-inscribe` (#2595; gated; tags `multiplayer, net`): a locked token is refused; an inscribe makes a book and a wand copy; clearing keeps the item.
- `magic/tome-join` (#2592; gated; `multiplayer, net`; `RAYLIBGAME_HOST_TEAM=bob,dave`): page writes and a refusal; a late teammate sees both pages.

**State**
- `magic/tome-gate` (#1348; tags `magic, alchemy, machines, factory`): the siphon page gates its part and recipes; creative opens it.
- `magic/mana-conjure` (#2789; file `magic_conjure.cpp`; tags `world, terrain, magic`; NO magic env): a 2 m field stands and after 3 s the ground is as before; an oversized one is refused. Host only: the client side is #3010.
- `magic/shrine` (#2402; tags `magic, shrine, build, factory`): the ward covers 14 m, not 20 m; a night lifts 10 burden.
- `magic/burden-shade` (#2496; `magic, creatures, visual`; needs render): at burden 90 a shade comes once a day.

Progression's `magic/*` (not described here): `magic/alchemy`, `mixer`, `mixer-pipes`, `chamber`, `machines`, `transmute`.
