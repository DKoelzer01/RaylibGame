---
id: ui-ux.spell-pipeline
title: The spell grammar pipeline - tokens, graph text, compile, run, effects
kind: subsystem
area: ui-ux
topics: [magic, spells, compiler]
sources: [src/space/spelltokens.h, resources/data/spelltokens.txt, src/space/spellgraph.h, src/space/spellcompile.h, src/space/spellrun.h, src/space/spelleffects.h, src/space/spellcarriers.h, src/space/spellplans.h, src/space/foci.h, resources/data/foci.txt, "#2578"]
paths: [src/space/spelltokens.h, src/space/spellgraph.h, src/space/spellcompile.h, src/space/spellrun.h, src/space/spelleffects.h, src/space/spellcarriers.h, src/space/spellplans.h, resources/data/spelltokens.txt, resources/data/foci.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
A spell is a small graph of tokens, stored as text, compiled once into a finite plan and run by an interpreter on the server (or offline). Issue #2578 (the spell grammar).

1. **Tokens** (`src/space/spelltokens.h`, data `resources/data/spelltokens.txt`): `token <id> | <code> | <class> | <name> | <key value>...`. Classes `TokenClass { Root, Carrier, Effect, Modifier, Trigger, Multi, Control }`. Costs are in tenths of a mana measure, factors in permille. On staging: carriers touch, self, bolt, burst, orb; effects burn, chill, heal, light, shock, bleed, poison, conjure; modifiers power, range, split, speed, area, pierce, flat, duration, bounce, seek, chain; triggers on_hit, after, on_end, pulse, each_bounce; twin, triple (multi); repeat, echo, if_hurt, if_creature, if_ground, if_wet, if_dark, if_ley (control). The `if_ground/wet/dark/ley` controls test the caster's state when the scope starts (#2902; ley = within 40 m, `kSpellLeyRangeM`). `SpellTokens_Load` (call `Mana_Load()` first), `SpellTokens_Find`, `SpellTokens_FindCode`. The later-phase numbers are marked GUESS.

2. **Graph text** (`spellgraph.h`): `g1/<node>,.../<wire>,...`; a node is `<code>[:<param>][@<x>_<y>]`, a wire `<from>.<pin>-<to>`. Limits: `kGraphMaxNodes 32`, `kGraphMaxWires 64`, `kGraphMaxChars 400`, `kGraphMaxPins 8`, `kGraphMaxCell 255`. `SpellGraph_Parse` errors: TooLong, UnknownVersion, BadFormat, UnknownToken. `SpellGraph_Text` gives the canonical form. The starter spell is `g1/rt@1_4,to@8_4,bu@15_4/0.0-1,1.0-2` (Touch -> Burn).

3. **Compile** (`spellcompile.h`, #2593): graph + focus type -> `SpellPlan` or a list of `SpellIssue`. Pure and integer-only; the same code runs in the editor, the server and tests. Repeats and echoes are unrolled against the focus caps, so cost and node count are known before a cast. A trigger level adds 10% cost. Focus caps come from `resources/data/foci.txt` (`FocusType`): wand effects 1, slots 2, nodes 6, expanded 4, depth 1, delay 250 ms, recharge 800 ms; staff 2 / 4 / 10 / 12 / 2 / 350 / 1200; scepter 4 / 6 / 16 / 40 / 3 / 500 / 1800; wind-up permille 1000 / 1150 / 1300. **The wind-up of a step is computed by the compiler, not read from token data:** `windupMs = min(2000, (350 + 80 x (casts - 1)) x windupPermille / 1000)` in `spellcompile.cpp`, then plus the step's longest `after` delay, again capped at 2000 (stored in `PlanStep::windupMs`; `casts` = the parts the step fires, the larger branch of an `if`; 5 or more is a "big" spell, `kBigSpellParts`). A wand's one-part step is 350 ms, a staff's 402 ms, a staff's two-part step 494 ms (unit tests in `spellcompile.cpp`). `spellcast.h` also has `kCastWindupBase = 0.35` s and `kCastWindupPerPart = 0.08` s for the float `Windup_Start`/`Windup_Step` helpers; the deck uses the plan's integer value.

4. **Plan cache** (`spellplans.h`): `SpellPlans_Get(focusType, program, team, all, issues)` compiles once per (focus type, text, the team's tome version, creative); at most `kSpellPlansMax = 256` entries, then the whole cache is dropped. Failures are not cached.

5. **Run** (`spellrun.h`, #2594): a pure interpreter with integer ticks (60 Hz) and one ordered event queue. It knows the world only through `SpellWorldApi` (Alive, Aim, Touch, Test, Apply, Refund...). Refund reasons `kRefundBranch = 1`, `kRefundMiss = 2`, `kRefundEnded = 3`.

6. **Effects** (`spelleffects.h`): hooks by key. `SpellEffects_Register("damage", fn)`; `SpellEffects_Run` calls every handler whose key the token has. A new effect kind adds a key and a handler without touching the compiler or interpreter. `conjure` (#5127) is marked by a valueless `conjure` key on an effect token, which the parser stores as `area = 1` (effect tokens never read `area`); the handler makes a timed mana field of the token's `kind` with `ConjuredField_Conjure`, and refuses land claimed against the caster's team or a nearby player or animal. The field's shell colour comes from `Magic_ShellTint(kind)` (`magic.cpp`, hooked through `ConjuredField_SetShellTint`): reuse it for kind colours.

7. **Carriers that fly** (`spellcarriers.h`): a bolt is a shot of Lighting's projectile core (`projectiles.h`) flown as the `projectiles.txt` row the token names (`flies spell_bolt`; the orb flies `spell_orb` rows, #2901); clients fly a copy through the `CreatureFx` message, so a bolt has no message of its own. A burst hits creatures and players in its radius, nearest first, at most `area` plus `area` modifiers.

**A bolt has two lifetimes; the shorter ends it.** The interpreter queues `Event::Timeout` after the node's `lifeTicks` (compiled from reach and speed in src/space/spellcompile.cpp), and the `projectiles.txt` row's `life` is a backstop, stretched under weak gravity (src/space/projectiles.cpp). A pierce pass leaves the Timeout queued; an arrival that ends the bolt removes it (src/space/spellrun.cpp). Expect a bolt to end at `lifeTicks`, not at the row's life.

Keep compile integer-only, and compile and run free of world access and clocks. How a cast is paid and timed: `ui-ux.spell-cast-flow`.
