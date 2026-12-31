# Spell grammar

State: Building (features.md, 2026-12-08). Area: ui-ux.
Flag: the magic flag, on by default (#3792, user 2026-12-11); RAYLIBGAME_MAGIC=0 turns it off. Tracking: #2578 (Noita-style spell grammar), #2596 (phase 1
PR F1: right-click input), #2916-#2923 (phases 3D and 4), #2782 (spell UI look 4: looks by element).

Sources (condensed here on 2026-12-08; the originals stay where they are):
- Spell UI Look (web page): https://claude.ai/artifact/SWphKXfftHGiy3UezoLz5k
- #2578 (spell grammar) issue body and its 2026-11-30 ruling comments (rounds 1-6); #2596, #2916-#2923 and #2782
  issue bodies; merged PRs found by gh search
- docs/notes/decisions.md, "Spell casting input", "Spell grammar phases 2-7", "Spell grammar phase 2 questions"
- Knowledge cards (area ui-ux): decision-spells, spell-pipeline, spell-cast-flow, spell-editor, focus-books,
  contract-magic-split, state

## What it is
Casting works like Noita: a player wires a small graph of tokens (carriers, effects, modifiers, triggers, multicasts,
controls) into a spell program, so complicated spells can solve new problems and fight. Complexity is gated by the
focus tier (wand, staff, scepter). Programs are compiled at edit time into a finite plan, so cost, strain, burden, node
count and terrain edits are known before the cast; the server runs every cast. This replaces the shape + effects +
modifiers grammar of the Magic Design page (#1001 section 5). Crafting, essence and burden are in magic-crafting.md;
in-world looks in magic-visuals.md. (source: #2578)

## Design
Pipeline (source: kb ui-ux.spell-pipeline, code-verified 2026-12-04)
1. Tokens: `resources/data/spelltokens.txt`, one line `token <id> | <code> | <class> | <name> | <key value>...`.
   Classes Root, Carrier, Effect, Modifier, Trigger, Multi, Control. Costs in tenths of a mana measure, factors in
   permille. On staging: carriers touch, self, bolt, burst, orb; effects burn, chill, heal, light, shock, bleed, poison;
   modifiers power, range, split, speed, area, pierce, flat, duration, bounce, seek, chain; triggers on_hit, after,
   on_end, pulse, each_bounce; multi twin; controls repeat, echo, if_hurt, if_creature. New rows are appended (indices
   are stable). Most numbers in the file are GUESS.
2. Graph text: `g1/<node>,.../<wire>,...`; a node is `<code>[:<param>][@<x>_<y>]`, a wire `<from>.<pin>-<to>`. Limits
   32 nodes, 64 wires, 400 characters, 8 pins, cells 0-255. The starter spell is Touch -> Burn
   (`g1/rt@1_4,to@8_4,bu@15_4/0.0-1,1.0-2`).
3. Compile: graph + focus type -> a plan or a list of issues; pure, integer-only, the same code in editor, server and
   tests. Repeat and echo are unrolled against the focus caps. A trigger level adds 10% cost. Plans are cached per
   (focus type, text, team tome version, creative), at most 256 entries.
4. Run: a pure interpreter at 60 Hz integer ticks with one ordered event queue; it reaches the world only through
   `SpellWorldApi`. Refunds for an untaken branch, a miss or an ended carrier.
5. Effects are registered by key (`SpellEffects_Register`), so another area adds a handler without touching the
   compiler. A bolt is a shot of Lighting's shared projectile core (`projectiles.h`, `projectiles.txt` row
   `spell_bolt`); a burst hits everything in its radius, nearest first.

Focus caps (`resources/data/foci.txt`; GUESS values)
| Focus | Effects | Slots | Nodes | Expanded | Depth | Delay | Recharge | Wind-up |
|---|---|---|---|---|---|---|---|---|
| Wand | 1 | 2 | 6 | 4 | 1 | 250 ms | 800 ms | x1.00 |
| Staff | 2 | 4 | 10 | 12 | 2 | 350 ms | 1200 ms | x1.15 |
| Scepter | 4 | 6 | 16 | 40 | 3 | 500 ms | 1800 ms | x1.30 |
- Wind-up of a step: `min(2000, (350 + 80 x (casts - 1)) x windupPermille / 1000)` ms; 5 or more casts is a "big"
  spell. A plain wand casts the starter spell from slot 0; a plain staff or scepter has empty slots.
- Mana pool by focus tier 100 / 150 / 220 (ruling U13).

Casting (source: kb ui-ux.spell-cast-flow)
- Input: right click (or the Cast action) while a focus is held; slot 0-5 stepped by SpellPrev/SpellNext.
- A focus slot is a deck of steps, cycled in order with no shuffle. Refusals in fixed order: dead, no focus, empty
  slot, busy, invalid. On success a wind-up starts; death or a stagger interrupts it (nothing spent, retry after
  0.2 s). At the fire tick the step is paid and runs; then the next request waits the focus delay, or its recharge
  after the last step.
- Paying: strain 0.5 per mana unit, direct burden 2, dissonance strain 5 (all GUESS). A refund returns mana and takes
  back its strain (0.5 per unit, ruling U15).
- Multiplayer: the client sends only `CastRequest { seq, book, slot, hint }` (never program text or an aim direction);
  the server answers `CastResult` and sends one `SpellFx` message per effect to players on the same body within
  150 m. The client predicts nothing. 6 cast requests a second, burst 12.

Storage (source: kb ui-ux.focus-books)
- A focus item carries only `b=<book id>`; the programs live in a server-owned focus book table saved with the world
  (6 slots a book, 415 characters a program). Edits travel as `FocusEdit` / `FocusSlot` (protocol 84). The server
  refuses an edit that uses a token the team has not unlocked in the tome.
- A sweep at world load drops books no item references for two loads in a row (#2922).

Editor (source: kb ui-ux.spell-editor)
- The Spells tab edits the held focus's graph. A pure model (`spelleditor`) does hit-testing, wire rules (a Flow output
  holds one wire, Deliver and Event outputs any number), delete rules, loop marking (a cycle blocks Inscribe), drafts
  per item, book and slot, and undo (50 drafts). `spelltab.cpp` only draws: no text input on the canvas, no colour or
  size literals outside `spellstyle.h`.
- HUD plate: slot number, the next step's carrier and effect icons, an auto name and a pip per step.

Editor and HUD look (source: Spell UI Look page, Art, 2026-11-30)
- Ink on parchment: nodes are parchment cards (#EFE3C6) with iron-gall ink (#2A1E14); class colours appear only as a
  55% wash on the node's class seal, never under a line. Classes and seal colours: Root R #E8B54A, Carrier C #4FB0F0,
  Effect E #E8582A, Modifier M #3DBE7E, Trigger T #B784F0, Multi X #F27BB8, Control K #9AA8BA, each with a letter as
  the fallback label.
- Every pin shows by its icon what it leads to: an output pin is a parchment seal in its type's outline (Flow circle,
  Deliver square, Event triangle) carrying the target token's icon, or the type's own icon when free (path arrow,
  vial, bell). Wires: Flow single line, Deliver double line, Event dashed, so types read without colour (#1432).
- Icons: a 16-unit grid, a 1.8-unit ink line, at most three strokes and one mass, readable at 13 px; painted into a
  64 px atlas at startup (no image files). Sizes in em: token icon 1.25 on nodes, 1 in the HUD, 2 on tome pages.
- HUD cast bar 7 x 0.3 em, 1.1 em under the crosshair: wind-up fills white, delay drains grey, recharge drains blue
  with a notch per 0.25 s. Errors #D9362B, bad wires #FF5A4F.
- Assets: style header, 7 class + 3 pin + 15 token icons, 6 focus item icons (plain and inscribed), 3 held focus models
  (wand 0.35 m, staff 1.5 m, scepter 0.6 m; 300-600 tris), 8 Spellcraft tome pages. Four points are marked
  "Layout?" for UI/UX to decide (node width, pin size, HUD icons, toast glyphs).

Phases (source: decisions.md U1, U7; #2578)
- Phase 1: tokens, graph, compiler, interpreter, focus books, cast host, wire messages, editor (on staging).
- Phases 2-7 use the research roadmap's revision 3 numbers; phase 4 (authoring and sharing) runs beside 2-3; phase 5
  splits into 5a (lights, runes, blink; a save version bump) and 5b (terrain). Then 8 multiplayer parity, 9 earthworks,
  10 automation. Detail of each phase is in the worktree plan (see Not reached).
- Phase 4 items: editor polish (#2917), dry-run dummy and aim preview (#2918), scroll item (#2919), personal library and
  team spellbook (#2920: 32 / 64 programs, lists of name, text, author, last write wins, 1 protocol number, save
  block), starter wand quest (#2921), focus-book sweep (#2922), hold-to-cast toggle (#2923).
- Phase 3D (#2916): `triple` (three outputs) and the conditions if_ground, if_wet, if_dark (sun below the horizon at the
  caster's feet), if_ley (a ley line within 40 m); GUESS values listed for #2479.

## Decisions
- 2026-11-30 (#2578 body): the Noita grammar replaces the Ars-style grammar of the Magic Design page; casting v1
  (#1253) lands first. A focus slot cycles through its spell groups (deck cycling, no shuffle). The projectile core is
  one module shared with #1221 and #1222. PvP and claims follow the friendly-fire setting, no spell edits inside
  another team's claim, no damage to built parts. A Void dig yields material; dig strength follows progression like
  the pickaxe tier.
- 2026-11-30 (#2578 comments, rounds 1-6, answering the research report): one mana-field material, tinted by element
  family; translucency built as a full general render path (see magic-visuals.md); temporary terrain lasts 10 s,
  longer with a duration modifier; magic flight as a propel or hover spell, or an armour enchant like the tech
  jetpack. Mana is paid up front for the whole tree and unspent payloads refund their share; Fire and Frost are refused
  on one carrier but allowed on separate nodes on Aether with extra strain, and inverse kinds meeting in the world
  react violently (its own design pass); recursion and conditionals on any focus size; a wand gets one trigger level.
  The editor is a node graph (wires form a DAG, loops only through bounded repeat and echo); parts unlock by tome pages
  and studying; on death the focus drops under the grave rules (a scroll copy protects the spells); sharing is the
  scroll item, a blueprint-style library and the team spellbook, no text copy and paste for now. Runes: 8 per caster,
  5 min, unlimited on a ley line or in a shrine; spell engines run only in loaded plots, capped; players are always
  targetable under team, friendly-fire and claim rules; no creature is immune (physics scales with tier and mass).
  Mana supply: pool grows with focus tier plus regen, consumable essence, mana batteries and storage parts, and ley
  extractors; strain by size, burden from Void and Rot; automation puts its strain and burden into the world as taint
  (only Void and Rot taint is permanent; every effect has a visual tell); parity with tech through the #1614 cost
  model in gathering minutes; onboarding is a starter wand, one pre-made spell and a guided first build. Cast rate is
  the focus's delay plus recharge. Counter-magic is data hooks now (mana resist, reflect, dispel, mass), magic bosses
  later. The report's remaining questions took its recommendations (listed on #2479, revertible).
- 2026-11-30 (decisions.md, #2596): right click casts while a focus is held; a chest, machine or other interactable
  under the cursor still opens instead.
- 2026-11-30 (decisions.md, U1-U16): U1 phase numbering as above. U2 heals on other players in phase 2, damage once
  #1222 is merged, under the friendly-fire setting. U3 owners: UI/UX and Adventure builds phases 2-7; Lighting and
  Graphics the projectile core, fold mask, material table and creature impulse; Water the fluid adapter; Progression
  essence items; Art the looks. U4 phase 4 beside 2-3. U5 a scroll is consumed when inscribed from (the #2919 body's
  "keeps the scroll (GUESS)" is replaced by this). U6 libraries 32 personal / 64 team; any member edits the team
  spellbook. U7 phase 5 splits into 5a and 5b. U8 `conjure` ships as an opaque emissive placeholder behind the magic
  flag. U9 `dig` gives full yield and Mining XP. U10 `beam` in phase 3 if #1222 is merged by then. U11 hold-to-cast in
  phase 4, off by default. U12 kind-fed casting picks ley, then jar, then pool. U13 pool by focus tier 100 / 150 / 220.
  U14 the hover spell reuses the flight pack's physics (#163); the armour enchant is what waits. U15 refunded mana takes
  back its strain, 0.5 per unit (reverses the phase 1 spec's default). U16 design passes: inverse-kind interactions
  first, world taint with phase 10, armour enchant last.
- 2026-11-30 (decisions.md, phase 2 questions, all seven recommendations taken): with pvp on, spells hurt other teams
  only, never inside the target's own claim; a heal reaches any player it meets, an enemy included; a 4 m burst passes
  through walls in phase 2 (line of sight with phase 3's `area`); a direct burst centres on the caster (a nova), the
  ranged explosion is Bolt -> on hit -> Burst; a bolt arcs slightly (gravity 0.3); `touch` finds players; `poison` is
  Rot and adds 2 burden a cast.
- 2026-12-04 (decisions.md, card review): `magic/spell-*`, `magic/focus-inscribe` and `magic/tome-join` scenario
  failures route to UI/UX; box select and zoom of #2917 are still wanted.

## Build status and steps
Checked with gh api on 2026-12-08 (task issues stay open because PRs say "Completes"; merged PRs are the evidence).
| Step | State |
|---|---|
| Phase 1 (pipeline, books, host, editor, right-click input #2596) | on staging (kb state card, 2026-12-04) |
| Phases 2-3 tokens (bolt, burst, orb, pulse, split, bounce, seek, chain...) | on staging |
| #2916 phase 3D: triple and four conditions | merged; if_dark means night, not darkness underground |
| #2917 editor polish | undo (#2944), box select (#3026), keyboard navigation (#3031) merged; zoom unknown |
| #2918 dry-run dummy and aim preview | aim preview merged (#2952, #2960, #2962); the dummy unknown |
| #2919 scroll item | open, no PR found |
| #2920 library and team spellbook | open, no PR found; features.md lists "#2920 OK" as waiting on Dewey |
| #2921 starter wand quest | merged (#2953) |
| #2922 focus-book sweep | merged (#3025, #3027) |
| #2923 hold-to-cast toggle | on staging (kb state card) |
| #2782 looks by element | sprite atlas and bolt/burst meshes merged (#2814); issue open (see magic-visuals.md) |
| Phase 5a/5b, 6, 7, 8 parity, 9 earthworks, 10 automation | not started as far as found; phase 8 listed under multiplayer |

## Open questions
- Whether a `place` effect costs filler (#2578, "Still open"; the research report recommends yes), and "the other open
  decisions in the report" (#2578): the report, build/research-spell-grammar.md, was not reached.
- #2920: approved 2026-12-08 (user), protocol and save change included.
- The four "Layout?" points on the Spell UI Look page (node width with a param field, pin size, HUD icons, toast glyphs)
  are for UI/UX to decide; no answer recorded.
- #2916's GUESS values (night = sun below the horizon, ley range 40 m, wet = body's middle in water) go to #2479.

## Not reached
- build/spec-spell-phase1.md, build/spec-spell-phase2.md, build/plan-spell-phases-2-7.md and
  build/research-spell-grammar.md: only in a worktree on Dewey's PC; at risk of loss. code_grep (staging) finds only
  references to them in code comments and decisions.md, and docs_section finds no such file.
