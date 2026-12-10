# Spell grammar, phase 1: implementation spec (revision 2)

For #2578 (Noita-style spell grammar gated by focus tier). Written from `build/research-spell-grammar.md` (the rulings
rounds 1-6 at its end are binding) and the casting v1 branch `c9ui-1253-cast` (#1253 (spell grammar v1: foci, casting
and the pool)). Read-only work: nothing here was built or run. Line numbers: this worktree for the v1 files, staging
`0228ffcc` for the rest. Every gameplay number is a GUESS to tune; structure and names are not.

## Revision 2: what the review changed

Review: `build/review-spell-phase1.md`. Each finding was checked against the code before it was taken.

| # | Finding | Checked | Disposition |
|---|---|---|---|
| 1 | Records longer than the save can read | True: `gamesave.cpp:231-232` and `combat.cpp:659-661` read `%511s`. **Worse than reported:** the net cuts a record at 255 (`netproto.cpp:333, 408` `MsgInventoryDelta`, `:1101` `MsgDropItems`, `:1103` `MsgSetGem`, `:1112`), and a machine line is read into `char line[4096]` (`factory.cpp:3690`) | Fixed, differently: the review's "read into `std::string`" does not cover the net. Programs move to a server-owned side store (focus books, 2.4); the item record is `b=<id>`, at most 9 characters. No save or net limit is touched |
| 2 | A plain wand cannot take a record; the client ignores the reply | True: `inventory.cpp:439`, `netclient.cpp:48-50`; `removeAmount` takes plain stacks only (`inventory.cpp:335, 377`) | Fixed: first edit turns the plain copy into an instance with a book id; the record never changes after that; the acknowledgement is a new `FocusSlot` message. Recipes no longer take a focus as an ingredient. The review's `v=1` key is not needed |
| 3 | The tome is not server-owned | True: `Tome_Unlock` is called only at `tometab.cpp:104`; no `Tome_Team` use in `hostserver.cpp`; local inserts at `magicdiscovery.cpp:93, 130` | Fixed: new PR T before E (server-owned pages, closes #2495 (a joined client's tome tab may not see the team's pages)); scenarios without `RAYLIBGAME_MAGIC_ALL` |
| 4 | `branch spellcraft` is never drawn | True: `tometab.cpp:76` lists four branches | Fixed: `tometab.cpp` in PR E (fifth column, `BranchName`) |
| 5 | An `if` tested per plan node fires both branches | True (heal lifts health, then the else test passes) | Fixed: one decision per `if` and scope, taken at scope start (3.1, 4.2) |
| 6 | `echo` is `TooDeep` on every wand | True, against rulings round 2 | Fixed, not cut: unrolling an echo adds no trigger depth; the `expanded` budget bounds it (wand: Echo 3 fits) |
| 7 | Both `if` branches are paid | True | Fixed: an `if` at cast scope is decided before payment and pays the taken branch exactly; an `if` in a payload is priced at the dearer branch and the difference comes back at its decision. Strain follows what was spent |
| 8 | The starter spell is locked without #1348 (tome pages gate the magic machine recipes) | True | Fixed: `touch`, `self`, `burn` are on no page |
| 9 | Left mouse casting touches unlisted files and a ruling | True: `terraintool.cpp:287`, `animals.cpp:2366, 2368, 2528`, `buildtool.cpp:538`, `belttool.cpp:354, 389`; the ruling is `decisions.md:26` (the review says 25) | **Superseded by a user ruling during this revision: RIGHT click casts while a focus is held** (not left mouse, not a dedicated key). 6.3 lists every right-click reader a held focus pre-empts and the priority rule; `\` stays as a rebindable alias |
| 10 | PR F too large; ordering breaks | True | Fixed: F1 / F2, kill-credit helper first, the tome-page test moved to E, G may start after E |
| 11 | Plan cache key lacks the focus type | True | Fixed: key = (focus type, program text, tome version) |
| 12 | Pairs that cost mana and do nothing | True | Fixed, stricter than asked: `finds` / `targets` keys and an **error** `NoTarget`, not a warning; a touch that finds no creature still delivers point effects |
| 13 | The stagger hook exists | True: `survival.h:73`, used at `animals.cpp:2372` | Fixed: the wind-up records `staggers` and is interrupted when it changes |
| 14 | Aim taken at the press, used at fire | True: `Remote::forwardLocal` (`hostserver.cpp:144, 262`) | Fixed: no aim in `CastRequest`; the server's direction at fire time; the hint is re-checked then |
| 15 | The 900-tick life cuts legal spells | True | Fixed: the compiler computes the last fire tick; over 900 is the error `TooSlow` |
| 16 | `TooCostly` ignores the burden factor | True (`burden.h:21`) | Fixed: the no-mana toast names the surcharge |
| 17 | One refund toast for every refund | True | Fixed: a refund reason in `CastResult`; branch refunds are silent |
| 18 | Tab is the inventory key; canvas input clashes | True: `playerinput.cpp:18` | Fixed: keyboard navigation cut; drag threshold; root sized by its pins |
| 19 | Recipe ids and syntax | True: `wood` and `gold_ingot` are not items; recipes use commas (`magic_items.txt:22`) | Fixed (2.4) |
| 20 | A reconnect replays the roll sequence | True | Fixed: the cast's server tick is in the seed |
| 21 | `SpellFx.token` is a table index | True | Fixed: the 2-letter code |
| 22 | Store canonical text | True | Fixed; positions outside 0..255 fail the parse |
| 23 | Scenario checks that flake | True | Fixed (8.2) |
| 24 | Gaps: death, draft, logging, UI scale, a length error | True | Fixed, one line each (2.4, 4.4, 6.1, 3.3) |
| Nits | 7 | True (the assert is at `playerinput.cpp:53`) | Folded in |
| Cuts | `echo`, `if_creature`, keyboard navigation, step hover, `SpellFx` Fizzle | - | `echo` kept (the coordinator asked for it on a wand); the other four cut. `ic` stays reserved |

Rejected or changed parts of the review: its fix for 1 (insufficient: the 255-character net cap), its `v=1` marker
(2), its `NoUse` warning for 12 (an error is cheaper for the player than a spell that eats mana), and its engine flag
`gPrimaryTaken` for 9 (moot: the user ruled the right button, and the right button already has a filter,
`Interact_FilterRmb`, `buildtool.cpp:972-978`, that 6.3 extends).

## 0. Spikes, run first (PR 0: no merge unless a spike turns into a test worth keeping)

Each is under an hour, in the sandbox or by reading, and each can change a section of this spec. Do them before PR B.

| # | Spike | Decides |
|---|---|---|
| S1 | Sandbox unit test: a save round trip of a player inventory holding `wand` with the record `b=zzzzzzz`, and of a focus-books block with six 400-character lines (2.4), written and read where `team_tome` is (`playerrecord.cpp:173`) | Where the block lives and that its reader has no fixed token width |
| S2 | Sandbox unit test: a grave and a dropped pile holding that wand round trip (`combat.cpp:659-669`), then a 300-character record to pin today's failure as a known limit | That books keep graves safe; the test stays as `Combat.GraveKeepsAFocusRecord` |
| S3 | Sandbox unit test on `Inventory` + `ApplyInventoryDelta`: a plain wand in the hand cell becomes an instance (remove plain, add instance), on a server inventory and a client one. Read how `instanceLog` is sent in `hostserver.cpp` | Whether the item keeps its cell on both sides; if not, PR E adds `Inventory::makeInstance(cell, data)` (convert in place, journal both entries) |
| S4 | A join run with `RAYLIBGAME_MAGIC=1` (runner, `tools/test_join.sh` pattern): the client writes a page; log the host's `Tome_Team` and the client's aspects two seconds later | The real size of PR T (does the page reach the host at all; do the aspects snap back) |
| S5 | Write the `SpellRun` fake-world tests `IfDecidedOnceWhenHealChangesIt`, `PayloadIfRefundsTheDifference`, `EchoThreeOnAWand` and the matching `SpellCompile` cases before the interpreter exists (they fail to link: that is the point) | That 3.1 and 4.2 are complete enough to test |
| S6 | A throwaway canvas in the game window on this PC (machine slot): 10 nodes, drag, one bezier wire, pan, a `DragInt` | Input capture against the game's own keys (`Tab`, `E`, right mouse, `Delete`); the cut list of PR G |

## 1. Goal, non-goals, result

**Goal.** The smallest slice that is the new grammar and is playable: a spell is a node graph owned by a focus item,
compiled to a finite plan with its cost known up front, cast by the server, with timers, on-hit payloads, repeats,
a condition, recursion, refunds, and a deck with cast delay and recharge. The world it touches is what v1 had.

| In phase 1 | Not in phase 1 (phase) |
|---|---|
| Token registry (data), graph format, compiler, all caps and errors | Projectiles, `bolt`, `burst`, anything that flies (2) |
| Carriers `touch`, `self`; effects `burn`, `chill`, `heal`, `light` | `dig`, `place`, `conjure`, runes, terrain, fluids (5, 7) |
| Modifiers `power`, `range`; triggers `on_hit`, `after`; `twin`; `repeat`, `echo`, `if_hurt` | `if_creature` (2: it needs targets that are not creatures), push, pull, flight, `mark`, hits on players (6) |
| Focus items wand, staff, scepter; programs in server-owned focus books | Scrolls, library, team spellbook, the starter quest (4) |
| Server-owned tome pages; server-owned cast: request, result, fx; deck; refunds | Jar-fed and ley-fed casting: phase 1 always pays from the pool on Aether (7) |
| A minimal node-graph editor tab, HUD, hotkeys | Editor polish: box select, zoom, undo, keyboard navigation, dry-run dummy, aim preview (4) |

**Why the editor is a graph now and not a text field first.** The ruling makes the graph the authoring model and the
stored format, and rules out text copy and paste. The editor is a custom ImGui canvas (no node-editor library is in
the repo) and lands as its own PR; tests, scenarios and captures feed program strings through `RAYLIBGAME_MAGIC_SPELL`.

**User-visible result.** With `RAYLIBGAME_MAGIC=1`: craft a wand, hold it, right-click a creature within 3 m:
wind-up, it burns, the pool drops 12.0 (the starter spell, no page needed). Write the Spellcraft page, open the Spells
tab, add `On hit -> Self -> Heal` after writing Bound Moments, press Inscribe: a hit heals you, a miss gives the
heal's mana back.

**Playtest script (10 minutes).** (1) Wand: the starter works; pool, wind-up bar and cast delay show. (2) Editor:
build `Cast -> Power -> Touch -> Burn`, see the cost change live; wire a cycle, see the error on the graph. (3) Staff:
a two-step deck (burn, then heal); steps alternate, then the recharge bar. (4) `Repeat 3 -> Touch -> Chill`: three
hits 0.15 s apart. (5) Miss on purpose: the refund toast. (6) Wand: `Touch -> Burn, on hit -> Echo 3`. (7) Join a
host, write a page as the client, inscribe and cast: the host sees the effects.

## 2. Data model

### 2.1 Token table: `resources/data/spelltokens.txt` (new; replaces `spells.txt` in PR F1)

One line per token: `token <id> | <code> | <class> | <name> | <key values>...`. `<code>` is the 2-letter form stored
in programs: unique, never reused, never renamed. Costs in tenths of a mana measure, factors in permille, as today
(`resources/data/spells.txt:2-5`). The code `ic` is reserved (a comment line) for `if_creature`.

```
token root    | rt | root     | Cast
token touch   | to | carrier  | Touch   | cost 20 | reach 30 | finds creature point
token self    | se | carrier  | Self    | cost 10 | finds player
token burn    | bu | effect   | Burn    | kind fire  | cost 60 | damage heat 12 | status burn | targets creature
token chill   | ch | effect   | Chill   | kind frost | cost 60 | damage cold 8  | status chill | targets creature
token heal    | he | effect   | Heal    | kind life  | cost 80 | heal 25 | targets player
token light   | li | effect   | Light   | kind fire  | cost 30 | light 80 200 | targets creature player point
token power   | pw | modifier | Power   | factor 1400 | power 1500
token range   | rg | modifier | Range   | factor 1300 | reach 1500
token on_hit  | oh | trigger  | On hit  | carriers touch
token after   | af | trigger  | After   | param 1 50 10
token twin    | tw | multi    | Twin    | outs 2
token repeat  | rp | control  | Repeat  | param 2 4 3
token echo    | ec | control  | Echo    | param 1 3 1
token if_hurt | ih | control  | If hurt | cond hurt
```

| Key | Classes | Meaning |
|---|---|---|
| `cost <tenths>` | carrier, effect | Required, above 0 |
| `reach <dm>` | carrier | Reach in decimetres (`touch` 30 = 3 m, as `spellcast.cpp:84`); absent = 0 |
| `finds <kinds>` | carrier | What it can deliver to: `creature`, `player`, `point` (the end of its reach when nothing is hit). Required |
| `targets <kinds>` | effect | What it does something to. Required. A carrier and effect with no kind in common: error `NoTarget` |
| `kind <mana id>` | effect | Required; must exist in `mana.txt` (`Mana_Find`, `src/space/mana.h:32`) |
| `damage <type> <amount>` | effect | A `DamageType` name in lower case (`src/space/damage.h:19`) |
| `status <kind>` | effect | burn, chill, bleed, poison, shock (`damage.h:20`) |
| `heal <amount>` | effect | Health given to a player target (25 = `kCastHealAmount`, `spellcast.h:40`) |
| `light <radius dm> <tenths of s>` | effect | A client light, 8 m for 20 s |
| `factor <permille>` | modifier | Cost multiplier, required |
| `power <permille>` / `reach <permille>` | modifier | Multiplies the next carrier's power or reach (1500 = `kCastPowerFactor`, `spellcast.h:41`) |
| `carriers <id>...` | trigger | Carriers it may hang on; absent = any |
| `param <min> <max> <default>` | trigger, control | `after` tenths of a second, `repeat` count, `echo` re-casts |
| `outs <n>` | multi | Output pins (2-4) |
| `cond hurt` | control | The test of an if node (phase 1 knows only `hurt`) |

Unknown keys, duplicate ids or codes, a missing required key, a code that is not 2 lower-case letters, more than one
`root`, or more than 250 tokens fail the load with the line number; the table is replaced only on success (the
`Spells_LoadText` contract, `src/space/spells.h:18-19`).

```cpp
// src/space/spelltokens.h
enum class TokenClass : uint8_t { Root, Carrier, Effect, Modifier, Trigger, Multi, Control };
enum class SpellCond : uint8_t { None, Hurt };
enum : uint8_t { kFindCreature = 1, kFindPlayer = 2, kFindPoint = 4 };
struct SpellToken {
    std::string id, code, name;
    TokenClass cls = TokenClass::Root;
    int cost = 0, reachDm = 0;     // tenths; carrier reach
    uint8_t finds = 0;             // carrier: kFind* bits; effect: its targets
    int kind = -1;                 // effect: mana kind index
    int damageType = -1, damage = 0, status = 0;   // DamageType / StatusKind as ints (0 = StatusKind::None)
    int heal = 0, lightDm = 0, lightTenths = 0;
    int factor = 1000, powerMul = 1000, reachMul = 1000;   // modifier, permille
    std::vector<int> carriers;     // trigger: allowed carrier tokens (empty = any)
    bool hasParam = false; int paramMin = 0, paramMax = 0, paramDefault = 0;
    int outs = 1;                  // multi
    SpellCond cond = SpellCond::None;
    bool Is(const char* key) const;   // has an effect key ("damage", "heal", "light"): how effect handlers pick tokens
};
bool SpellTokens_LoadText(const std::string& text, std::string& error);
bool SpellTokens_Load(const char* path = "resources/data/spelltokens.txt");
const std::vector<SpellToken>& SpellTokens_All();        // index = token id in memory only (never on the wire or in a save)
int SpellTokens_Find(const std::string& id);             // -1
int SpellTokens_FindCode(const std::string& code);       // -1
int SpellTokens_Root();
std::string SpellTokens_Validate();                      // kinds exist, trigger carriers exist; "" = fine
std::vector<bool> SpellTokens_Unlocked(const struct TomeState& team, bool all);   // a token no page lists is unlocked (6.4)
```

### 2.2 Pins and wires

A node has one input pin (the root has none) and output pins by class. An input may take several wires: a shared
subtree is expanded once per path that reaches it, and pays each time.

| Class | Input type | Output pins |
|---|---|---|
| root | - | 0..7, Flow, one wire each: the deck steps, in pin order (unwired pins are skipped) |
| modifier | Flow | 0: Flow, one wire |
| multi | Flow | 0..outs-1: Flow, one wire each |
| control `repeat` | Flow | 0: Flow, one wire |
| control with `cond` | Flow | 0: Flow (then), 1: Flow (else, may be unwired), one wire each |
| control `echo` | Flow | none |
| carrier | Flow | 0: Deliver, any number of wires, to effects, applied in wire order; 1: Event, any number, to triggers |
| effect | Deliver | none |
| trigger | Event | 0: Flow, one wire: the payload |

### 2.3 The serialised program (one slot)

```
g1/<node>,<node>,.../<wire>,<wire>,...
node := <code>[:<param>][@<x>_<y>]     index = position in the list, node 0 is the root
wire := <from>.<pin>-<to>              indices and pin number in decimal
```

- `g1` is the format version. An unknown version fails to parse; a later `g2` adds a converter in `SpellGraph_Parse`.
- `<x>_<y>` are editor grid cells, 0..255 each; outside that the parse fails. A node without a position is laid out
  by the editor.
- Limits: 32 nodes, 64 wires, 400 characters (over: error `TooLong`, not `BadFormat`). Parameters 0..999.
- Canonical text (what `SpellGraph_Text` writes): nodes in stored order; wires stably sorted by (from, pin).
  `SpellGraph_Parse(SpellGraph_Text(g)) == g`. Only canonical text is ever stored or compared.
- Measured: the 7-node playtest spell is 92 characters:
  `g1/rt@1_4,pw@6_4,to@11_4,bu@16_2,oh@16_6,se@21_6,he@26_6/0.0-1,1.0-2,2.0-3,2.1-4,4.0-5,5.0-6`.
  A full wand slot (7 nodes, 8 wires, params) is about 115; a full scepter slot (17 nodes, 30 wires) about 385.

```cpp
// src/space/spellgraph.h   (pure: no tables needed beyond SpellTokens)
struct GraphNode { int token = -1; int param = 0; int x = -1, y = -1; };       // x < 0: no position
struct GraphWire { int from = 0, pin = 0, to = 0; };
struct SpellGraph { std::vector<GraphNode> nodes; std::vector<GraphWire> wires; };
bool SpellGraph_Parse(const std::string& text, SpellGraph& out, std::string* error = nullptr);
std::string SpellGraph_Text(const SpellGraph& g);        // canonical
bool SpellGraph_FromLegacy(const std::string& text, SpellGraph& out);   // v1 "shape:effect+effect:mod+mod" (spellcast.h:35)
SpellGraph SpellGraph_Starter();                         // g1/rt@1_4,to@8_4,bu@15_4/0.0-1,1.0-2
```

### 2.4 Focus table, focus items and focus books

`resources/data/foci.txt` (columns extended; `parts` goes in PR F1):

```
#   focus <id> | <name> | nodes <graph nodes, the root not counted> | expanded <plan nodes a cast> | depth <trigger depth>
#         | effects <per carrier> | slots <programs> | windup <permille> | delay <ms> | recharge <ms>
focus wand    | Wand    | nodes 6  | expanded 4  | depth 1 | effects 1 | slots 2 | windup 1000 | delay 250 | recharge 800
focus staff   | Staff   | nodes 10 | expanded 12 | depth 2 | effects 2 | slots 4 | windup 1150 | delay 350 | recharge 1200
focus scepter | Scepter | nodes 16 | expanded 40 | depth 3 | effects 4 | slots 6 | windup 1300 | delay 500 | recharge 1800
```

`FocusType` (`src/space/foci.h:12-18`) gains `maxNodes, maxExpanded, maxDepth, delayMs, rechargeMs`. No token class
is locked to a tier (rulings round 2): the budgets are the limit.

Items in `resources/data/magic_items.txt` (format of its line 3: `id | name | kind | r,g,b | text`; kind 1 = a stack
of one), ids equal to the focus ids, and recipes in the comma form of its line 22. No recipe takes a focus (an
inscribed copy has a record, and `removeAmount` never takes those, `inventory.cpp:335`). Ingredients are a GUESS from
ids that exist (`oak_planks`, `quartz` in `items.txt:224, 242`; `resonant_crystal` `magic_items.txt:5`;
`bronze_ingot` as used at `magic_items.txt:22`):

```
wand    | Wand    | 1 | 190,150,230 | A focus for small spells. Hold it and cast.
staff   | Staff   | 1 | 150,200,160 | A focus that holds four spells.
scepter | Scepter | 1 | 230,200,120 | A focus for long workings.
wand 1 = oak_planks 2, resonant_crystal 1
staff 1 = oak_planks 4, resonant_crystal 2, quartz 2
scepter 1 = bronze_ingot 2, resonant_crystal 4, quartz 4
```

**Focus books (the storage redesign).** Programs are not in the item record. Every limit on a record is too small:
511 characters in a save slot and a grave token, 255 in `MsgInventoryDelta`, `MsgDropItems` and the machine slot
messages. So:

- A focus copy is **plain** (no record: crafted, from the Catalog) or **inscribed** (record `b=<id>`, `<id>` a
  book number in base 36, 1-7 characters; the record is at most 9 characters and never changes).
- A plain wand casts `SpellGraph_Starter()` from slot 0 (the pre-made spell of the onboarding ruling); a plain staff
  or scepter has empty slots.
- The server owns a table **book id -> up to six canonical program strings**. A book is created by the first
  inscription of a plain copy (a wand's new book starts with the starter in slot 0). "Clear slot" empties a slot; an
  empty book stays a book.
- Save: one block beside `team_tome` (`playerrecord.cpp:173`; spike S1): `focus_books <next id>`, then one line a
  filled slot `fb <id> <slot> <program>` (at most 415 characters), then `focus_books_end`. Read with a growing line
  reader, no fixed token width. A full scepter is six lines, about 2.4 KB. No `kSaveVersion` bump: a save without the
  block has no books.
- The item moves through inventories, chests, machines, graves and drops with its 9-character record and nothing
  else, so death (the focus goes into the grave with its record) and trade need no new code.
- Clients hold a mirror of the books they need, filled by `FocusSlot` (5.1): at join and whenever an inscribed focus
  enters the player's inventory, the server sends its filled slots.
- Two items with one book id (only a duplicating bug or a creative copy makes that) share their spells. Books of
  destroyed items are kept: about 0.3 KB each; a cleanup pass is phase 4, with the scroll and library copies.

```cpp
// src/space/focusbooks.h (new; server truth, client mirror: the same table type)
uint32_t FocusBooks_New();                                               // the next id; saved
const std::string& FocusBooks_Get(uint32_t book, int slot);              // "" empty
void FocusBooks_Set(uint32_t book, int slot, const std::string& canonical);   // "" clears
std::string FocusBooks_Text();  bool FocusBooks_LoadText(const std::string& text);  void FocusBooks_Clear();
// src/space/foci.h (added; the Spell-based functions at foci.h:25-45 are removed in PR F1)
uint32_t Focus_BookId(const std::string& record);                        // 0: a plain copy
std::string Focus_Record(uint32_t book);                                 // "b=<base 36>"
std::string Focus_Program(const FocusType& f, uint32_t book, int slot);  // the book's slot; a plain wand's slot 0: the starter
```

Not saved: the active slot (client state, starts at 0), the deck position, the editor's drafts.

## 3. Compiler

`src/space/spellcompile.h`, pure, integer only, the same code in the editor, the server and tests.

```cpp
struct PlanTrigger { int token = -1; int param = 0; std::vector<int> children; };   // children: plan node indices
struct PlanCond { int ifId; bool want; };             // index into SpellPlan::ifs
struct PlanIf { SpellCond cond; int scope; int parentIf; bool parentWant; int thenTenths, elseTenths; };
                                                      // scope: the plan node whose trigger releases it, -1 = the cast press
struct PlanNode {
    int carrier = -1;                 // token
    std::vector<int> effects;         // tokens, in wire order
    int powerPermille = 1000, reachDm = 0;
    int delayTicks = 0;               // after its scope starts (repeat spacing), 60 Hz ticks
    std::vector<PlanCond> conds;      // every one must have been decided its way
    std::vector<PlanTrigger> triggers;
    int parent = -1;                  // plan node whose trigger holds it (-1: fired by the cast)
    int depth = 0;                    // trigger nesting in the graph (the focus cap)
    int level = 0;                    // trigger edges above it, echo unrolling included (the cost)
    int costTenths = 0, graphNode = -1;
};
struct PlanStep {
    std::vector<int> fire;            // plan nodes fired by the cast press
    int first = 0, count = 0;         // its nodes are plan.nodes[first .. first+count)
    int costTenths = 0;               // every if at its dearer branch: the most a cast can cost
    int casts = 0;                    // plan nodes on the largest path through the ifs: wind-up, big, misfire size
    int burdenNodes = 0, dissonancePairs = 0, windupMs = 0, lastTick = 0;
    bool big = false;                 // casts >= kBigSpellParts (5, spellcast.h:26)
};
struct SpellPlan { std::vector<PlanNode> nodes; std::vector<PlanIf> ifs; std::vector<PlanStep> steps; };
enum class SpellError : uint8_t { None, /* the codes of 3.3 */ };
struct SpellIssue { SpellError code; int node = -1, wire = -1; bool warning = false; std::string text; };
struct CompileInput { const SpellGraph* graph; const FocusType* focus; const std::vector<bool>* unlocked; int poolMaxTenths = 1000; };
bool Spell_Compile(const CompileInput& in, SpellPlan& out, std::vector<SpellIssue>& issues);
// The price of one scope (-1: the cast press) with its ifs decided as given (-1 undecided: the dearer branch);
// nodes of deeper scopes are included, their ifs at the dearer branch.
int SpellPlan_Price(const SpellPlan& p, int step, int scope, const std::vector<int8_t>& decided);
std::string SpellPlan_Dump(const SpellPlan& p);     // golden-test text, one line a node
std::string SpellPlan_Describe(const SpellPlan& p, int step);   // the editor's sentence (6.1)
```

### 3.1 Algorithm

1. **Structure** (collect all errors, then stop if any). Node 0 is the root and the only root; every token exists and
   is unlocked; parameters in range; every wire's indices and pin exist; the source pin's type equals the target's
   input type (2.2); one-wire pins hold at most one wire; no duplicate wire; the non-root node count is within
   `focus.maxNodes`; no cycle (three-colour depth-first search over all wires; the error names the nodes of the first
   cycle found, lowest index first). Unreachable nodes get the warning `Unreachable` and still count.
2. **Expand** each wired root pin, in pin order, into one `PlanStep`, by `Expand(node, ctx)`. `ctx` = modifiers so
   far, conditions, delay ticks, depth, level, the parent plan node (the **scope**), the echo frame (the graph node
   and ctx of the carrier that owns the innermost trigger, or none), and a per-echo-node use count.
   - modifier: append to `ctx`, expand its wire. No wire: `DanglingModifier`.
   - multi: concatenate the expansion of each wired pin, each with a copy of `ctx`. No wired pin: `EmptyMulti`.
   - repeat (param N): N expansions of its wire; expansion k has `ctx.delay += 9 * k` (0.15 s apart).
   - if: one `PlanIf` per (graph if node, scope): a repeat above an if does not make a second one. Expand pin 0 with
     (id, true), pin 1 (if wired) with (id, false). Pin 0 unwired: `EmptyBranch`.
   - echo (param N): outside a trigger payload: `EchoOutside`. If its use count on this path is N: expands to
     nothing. Else expand the echo frame's carrier with the frame's ctx, parent = the current scope, **the frame's
     depth** (unrolling adds no depth), level + 1, use count + 1.
   - carrier: make a plan node; its modifiers are the ctx's, then cleared. Effects = its pin 0 wires in order: none
     `NoEffect`; more than `focus.maxEffects` `TooManyEffects`; two whose kinds cancel (`Mana_Cancels`,
     `src/space/mana.h:41`) `InverseOnCarrier`; an effect whose `targets` share nothing with the carrier's `finds`
     `NoTarget`. For each trigger on pin 1: not allowed on this carrier `TriggerCarrier`; no payload wire
     `EmptyTrigger`; else expand the payload with a fresh ctx (no modifiers, no conditions, delay 0, depth + 1,
     level + 1, scope = this node, echo frame = this carrier). **A payload that expands to nothing drops its
     trigger from the plan.** A plan node whose `depth` exceeds `focus.maxDepth`: `TooDeep`.
   - The moment a step holds more than `focus.maxExpanded` plan nodes: `TooManyCasts`, stop. This bounds the work.
3. **Cost** per plan node, integers, each step floored (the rule of `Spell_CostTenths`, `spells.h:33-35`):
   `c = carrier.cost + sum(effect.cost)`; for each modifier in order `c = c * factor / 1000`; `level` times
   `c = c * 1100 / 1000`; then `c = c * 1500 / 1000` (the pool is Aether).
   **Price of a scope** = its nodes outside any if, plus for each of its top-level ifs the decided side, or
   `max(then, else)` when undecided; a side = its own nodes + its nested ifs by the same rule + the price of the
   scopes those nodes release. `step.costTenths = SpellPlan_Price(step, -1, all undecided)`. Above `poolMaxTenths`:
   `TooCostly`.
4. **Step numbers.** `casts` = plan nodes with each if counted at its larger side; `burdenNodes` = effects of kind
   Void or Rot (as `HasDirectBurden`, `spellcast.cpp:16-25`) and `dissonancePairs` = distinct cancelling pairs of
   kinds, both over all the step's nodes; `windupMs = min(2000, (350 + 80 * (casts - 1)) * focus.windupPermille /
   1000)` (`spellcast.h:50-51`); `lastTick` = the latest tick any node can fire (delays plus `after` params x 6 down
   each chain). `lastTick > 840`: `TooSlow` (the instance cap is 900 ticks; 60 are slack).
5. No wired root pin: `Empty`.

**When an `if` is sampled.** Once per scope, at scope start, before any node of that scope fires: an `if` at cast
scope at the fire tick (after the wind-up), an `if` in a payload on the tick its trigger releases. A repeat under or
over an `if` does not sample again. Nothing that happens inside the scope can flip it.

### 3.2 Worked numbers (pool 100, focus staff unless said)

| Program | Plan | Cost |
|---|---|---|
| `Cast -> Touch -> Burn` | 1 node: (20 + 60) x 1.5 | 12.0 (v1 on Aether the same) |
| `Cast -> Power -> Touch -> Burn; Touch -on hit-> Self -> Heal` | node 1: 80 x 1.4 = 112, x 1.5 = 168; node 2 (level 1): 90 x 1.1 = 99, x 1.5 = 148 | 31.6; a miss refunds 14.8; not big; wind-up (350 + 80) x 1.15 = 494 ms = 29 ticks |
| `Cast -> Repeat 3 -> Touch -> Chill` | 3 nodes of 120, delays 0, 9, 18 ticks | 36.0 |
| `Cast -> If hurt -> (then) Self -> Heal, (else) Touch -> Burn` | 2 nodes: 135 and 120; `casts` 1 | Hurt: 13.5. Not hurt: 12.0. No refund; `TooCostly` tests 13.5 |
| `Cast -> Touch -> Burn; on hit -> If hurt -> Self -> Heal, else Self -> Light` | 120; heal 99 x 1.5 = 148; light 44 x 1.5 = 66 | 26.8 up front; hit and not hurt: 8.2 back at the hit; miss: 14.8 back |
| Wand: `Cast -> Touch -> Burn; on hit -> Echo 3` | 4 graph nodes; 4 plan nodes, depth 1, levels 0-3: 120, 132, 144, 157 | 55.3; a first miss refunds 43.3; wind-up 590 ms |
| Scepter: `Touch -> Burn + Chill` | one carrier | error `InverseOnCarrier` |
| Scepter: `Cast -> Twin -> (Touch -> Burn), (Touch -> Chill)` | 2 nodes of 120; 1 dissonance pair | 24.0 and +5 strain |
| Scepter: `Cast -> Repeat 3 -> Twin -> (Touch -> Burn), (Self -> Heal)` | 6 nodes: big | 76.5; strain 38.25 |
| Wand: the second row | 6 graph nodes, depth 1, 1 effect a carrier | fits exactly |
| `Self -> Burn`, `Touch -> Heal` | - | error `NoTarget` |

### 3.3 Errors and warnings (shown on the graph and in the list; `%s` = a token name)

| Code | Text |
|---|---|
| `BadFormat` | "This spell can't be read." |
| `TooLong` | "This spell is too large to inscribe." |
| `UnknownToken` | "Unknown part." |
| `Locked` | "%s is not in your tome yet." |
| `BadParam` | "%s: the number must be between %d and %d." |
| `BadWire` | "A wire leads nowhere." |
| `WireType` | "%s can't be wired to %s." |
| `PinFull` | "That pin holds one wire." |
| `Cycle` | "These parts form a loop. Use Repeat or Echo to loop." |
| `TooManyNodes` | "Too many parts for this focus (%d of %d)." |
| `Empty` | "Nothing is wired to Cast." |
| `DanglingModifier` | "%s changes nothing: wire a carrier after it." |
| `EmptyMulti` | "%s has nothing to cast." |
| `EmptyBranch` | "%s needs a part on its first pin." |
| `EchoOutside` | "Echo only works inside a trigger." |
| `NoEffect` | "%s carries no effect." |
| `TooManyEffects` | "%s carries more effects than this focus allows (%d)." |
| `InverseOnCarrier` | "%s and %s cancel each other on one carrier." |
| `NoTarget` | "%s does nothing through %s." |
| `TriggerCarrier` | "%s never happens on %s." |
| `EmptyTrigger` | "%s has nothing to release." |
| `TooDeep` | "Triggers nest deeper than this focus allows (%d)." |
| `TooManyCasts` | "This casts more than this focus can hold (%d)." |
| `TooSlow` | "This spell runs longer than 14 s." |
| `TooCostly` | "This costs more than a full pool (%.1f of %.0f)." |
| warning `Unreachable` | "Not connected to Cast." |
| warning `NoUse` | "%s has no effect on %s." (Range on Self) |

### 3.4 The cast rules (replaces `Cast_Attempt(Spell)`, `spellcast.cpp:28-43`)

```cpp
struct CastResult { CastOutcome outcome; float spent = 0; bool backlash = false; float costFactor = 1; };  // + costFactor
CastResult Cast_AttemptStep(MagicPlayerState& s, const PlanStep& step, int priceTenths, float roll);
```

`priceTenths` = `SpellPlan_Price(step, -1, the cast scope's decisions)`: taken at the fire tick, so a cast-scope `if`
is paid exactly. `cost = priceTenths / 10 * Burden_CostFactor(s.burden)` (`src/space/burden.h:21`), rounded to the
nearest tenth once, here; the HUD, the pool and the messages all use that number. `cost > MagicSight_Available(s)`:
`NoMana`, nothing changes. `misfire = roll < Burden_MisfireChance(s.burden, step.casts)` (`burden.h:22`): `Fizzled`,
spends half, runs nothing, refunds nothing. Else `Cast`, spends `cost`. Then, cast or fizzled: burden
`+= min(5, 2 * step.burdenNodes)`; strain `+= spent * 0.5` if `step.big` (`kCastStrainPerUnit`); strain
`+= 5 * step.dissonancePairs` at any size. `backlash` if either `Strain_Add` says so; the caller empties the pool and
applies `Burden_BacklashHealth` as today (`magicsight.cpp:194-199`).

**Refunds** (each `tenths / 10 * costFactor`, the pool clamped to `poolMax`): (a) when a payload scope starts, the
difference between its paid price (ifs at the dearer side) and its price as decided; (b) when the instance ends,
the paid price of every scope that never started. Strain and burden are never taken back (question 2).

## 4. Runtime

### 4.1 What runs where

| Piece | Offline and Host | Dedicated server | Joined client |
|---|---|---|---|
| Compile | editor and cast | cast and edit validation | editor only |
| Deck, wind-up, `Cast_AttemptStep`, `SpellRun` | yes, in the 60 Hz sim step (`SimTick`, `src/engine/simclock.h:19`) | yes | no |
| Effects on the world; tome pages; focus books | yes | yes | never (mirrors only) |
| Wind-up bar, sounds, toasts, fx | yes | - | yes, from `CastResult` and `SpellFx` |

The client sends the book id, the slot and a target hint; never a program, never an aim. The local player of an
offline game or a host goes through the same `SpellHost` functions by direct call. Everything runs on the main
thread in the sim step.

### 4.2 The interpreter: `src/space/spellrun.h` (pure; talks to the world only through the interface)

```cpp
struct SpellTarget { enum Kind : uint8_t { None, Creature, Player, Point } kind = None; uint64_t id = 0; };
struct SpellCtx { uint64_t caster = 0; uint64_t body = 0; DVec3 origin{}; Vector3 dir{}; SpellTarget target; uint64_t hint = 0; };
struct SpellWorldApi {
    virtual ~SpellWorldApi() = default;
    virtual bool Alive(uint64_t caster) = 0;
    virtual void Aim(uint64_t caster, DVec3& eye, Vector3& dir) = 0;       // the server's own, now
    virtual bool Touch(const SpellCtx& from, float reachM, SpellTarget& hit, DVec3& at) = 0;   // false: no creature; `at` = the end of the reach
    virtual bool Test(const SpellCtx& ctx, SpellCond cond) = 0;
    virtual void Apply(const SpellCtx& ctx, const SpellTarget& target, const DVec3& at, int effectToken, int powerPermille, uint32_t castId) = 0;
    virtual void Refund(uint64_t caster, int tenths, float costFactor, uint32_t castId, int reason) = 0;
};
struct SpellRun;                                   // instances, the event queue, counters
SpellRun* SpellRun_Create(uint64_t seed);  void SpellRun_Destroy(SpellRun*);
// decided: the cast scope's if decisions, taken by the caller at the fire tick (SpellRun_Decide) and paid for.
std::vector<int8_t> SpellRun_Decide(const SpellPlan& plan, int step, int scope, const SpellCtx& ctx, SpellWorldApi& api);
uint32_t SpellRun_Start(SpellRun&, std::shared_ptr<const SpellPlan> plan, int step, const SpellCtx& ctx, const std::vector<int8_t>& decided, float costFactor, long long tick);
void SpellRun_Step(SpellRun&, long long tick, SpellWorldApi& api);
int SpellRun_Live(const SpellRun&, uint64_t caster);
void SpellRun_SetTrace(SpellRun&, bool on);  const std::string& SpellRun_Trace(const SpellRun&);   // one line an event, integers only
```

- **Start** queues every node of `step.fire` whose conditions match `decided` at `tick + node.delayTicks`.
- **Events** sit in one queue ordered by (tick, cast id, sequence number); sequence numbers are handed out in
  queueing order. That order is the whole determinism rule: no hash maps are iterated, no floats decide order.
- **Firing a node.** Caster not alive: the instance ends. `self`: the target is the caster. `touch`: if `ctx.target`
  is a creature (a payload from a hit) still within reach of `ctx.origin`, that target; else `api.Touch`. With a
  creature or player target, each effect whose `targets` include that kind is applied, in wire order. A `touch` that
  found no creature has the target `Point` at the end of its reach: effects with `targets point` (`light`) are
  applied there, the others are not, and `on_hit` does not release.
- **Releasing a trigger.** `after`: at `tick + param * 6`, with the node's ctx. `on_hit`: at this tick, when the
  carrier hit a creature or player, with `origin` = the hit point and `target` = the hit. On release the payload
  scope starts: its ifs are decided (`SpellRun_Decide`), refund (a) of 3.4 is paid with reason Branch, and its
  nodes that match are queued at their `delayTicks`.
- **End.** No queued event: refund (b) of 3.4, reason Miss when an `on_hit` never released, else Ended. A `touch`
  that found nothing did fire: a miss costs its carrier and effects and gives back only what hung on the hit.
- **Budgets.** 64 node firings a tick over all casters, the rest wait in order; 8 live instances a caster (a ninth
  ends the oldest early, reason Ended); an instance lives at most 900 ticks (the compiler keeps plans under 840).
- **Random numbers.** One SplitMix64 stream per cast, seeded `hash(world seed, caster id, the cast's server tick,
  the caster's cast counter)`; tests pass the tick in. Its first draw is the misfire roll (the "server's seeded
  stream" `spellcast.h:32` asks for; it replaces the static client LCG at `magicsight.cpp:185-186`). `GameRng`
  (`src/engine/gamerng.h:17-20`) is not used: its order depends on everything else that rolls.
- **Not saved.** Instances in flight are dropped on shutdown (at most 15 s of spell, no refund).

### 4.3 Effects as hooks: `src/space/spelleffects.h`

```cpp
struct SpellEffectArgs { const SpellToken* token; SpellCtx ctx; SpellTarget target; DVec3 at; int powerPermille; uint32_t castId; struct SpellCaster* caster; class Scene* world; };
using SpellEffectFn = void (*)(SpellEffectArgs&);
void SpellEffects_Register(const char* key, SpellEffectFn fn);   // key: a token key; run for every token that has it
void SpellEffects_Run(SpellEffectArgs& a);                        // in registration order
```

The core never names an effect. Later phases register more handlers and token keys without touching the compiler or
the interpreter.

| Key | Handler |
|---|---|
| `damage` | Creature: a `DamageEvent` with `amount = damage * power / 1000`, `kind = DamageKind::Other`, the token's type and status (as `magicsight.cpp:158-163`), through `Animals_HitNetEvent`, with the kill and drops credited by the shared helper of PR K |
| `heal` | Player: health `+= heal * power / 1000`, capped at 100 (as `magicsight.cpp:152`), on the server's copy; a remote learns through its vitals as today |
| `light` | No world state. Sends `SpellFx` Light; each client's `spellfx.cpp` keeps its own list of live lights and adds each to `Scene::localLights` every frame (that list is refilled each frame, `src/engine/scene.h:61`), in the mana kind's colour |

Every `Apply` also sends one `SpellFx` Deliver for the particles (5.1).

### 4.4 The server side: `src/space/spellhost.h` and the deck

```cpp
struct SpellCaster { uint64_t id; MagicPlayerState* magic; SurvivalState* survival; Inventory* inventory; Player* player; int team; uint32_t conn; };
bool SpellHost_Caster(Scene& world, uint64_t id, SpellCaster& out);   // the local session, or a remote
void SpellHost_Request(Scene& world, uint64_t caster, const MsgCastRequest& m);
void SpellHost_Edit(Scene& world, uint64_t caster, const MsgFocusEdit& m);
void SpellHost_Step(Scene& world);          // once a sim tick on Offline and Host: decks, then SpellRun_Step
```

Per player: `struct FocusDeck { uint32_t book = 0; std::string item; int slot = -1, pos = 0; long long readyTick = 0; bool winding = false; long long fireTick = 0; int staggers = 0; MsgCastRequest req; uint32_t casts = 0; }`.

**A request at tick t**, checks in this order; the first that fails answers `CastResult` Refused with that reason:

| # | Check | Reason |
|---|---|---|
| 1 | The caster exists and is alive | `Dead` |
| 2 | The held item (`HeldItem`, `hostserver.cpp:180`) is a focus, and the inventory holds that copy: `findInstance(item, Focus_Record(book))`, or for `book == 0` a plain one (`RemoteHeldData` answers only for composed items, `hostserver.cpp:1853-1858`) | `NoFocus` |
| 3 | `slot < focus.slots` and `Focus_Program` is not empty | `EmptySlot` |
| 4 | Not winding and `t >= readyTick` | `Busy` |
| 5 | The program parses and compiles for this focus with the team's unlocked tokens. Plans are cached by (focus type, program text, the team's tome version) | `Invalid` |

Then: if the slot, item or book differs from the deck's, `pos = 0`. `winding = true`, `fireTick = t + windupMs * 60 /
1000` (floored) of step `pos`, `staggers = survival.staggers`; answer WindupStarted with the wind-up in ms.

**Each tick while winding:** the caster died, or `survival.staggers` changed (`src/space/survival.h:73`; melee reads
it the same way, `animals.cpp:2372`): `Interrupted`, nothing spent, `readyTick = t + 12`. At `fireTick`: check 2
again (`NoFocus` if the item left the hand); `api.Aim`; `SpellRun_Decide` for the cast scope; the price; draw the
roll; `Cast_AttemptStep`. `Cast`: `SpellRun_Start` with the eye and direction of this tick and the request's hint.
`Cast` or `Fizzled`: `pos += 1`; if `pos` reached the step count: `pos = 0`, `readyTick = t + recharge`; else
`readyTick = t + delay` (ms x 60 / 1000). `NoMana`: `readyTick = t + 12`, `pos` unchanged. Backlash as in 3.4.
`readyTick` belongs to the player, not the item or slot, so swapping foci or slots skips nothing.

`Aim`: the local player's camera, or for a remote its `forwardLocal` turned to world space (`hostserver.cpp:144,
262-263`). `Touch`: the hint is a creature NetId; accept it if `Animals_FindNet` (`src/space/animals.h:153`) finds it
on the caster's body, its rewound distance x the body's scale is within the reach, and no claim blocks it: the
checks of `OnAnimalHit` (`hostserver.cpp:1212-1221`). No hint or a failed check: no creature. Offline uses the same
function with the aimed creature as the hint.

Logging, for runner greps: one `host: cast <player> <item> s<slot> step <pos> <outcome> spent <tenths>` line a cast
and the counters `castsRun`, `castsRefused` beside `animalHitsRefused`.

## 5. Net

`NetMsg` ends at `MagicState = 56` (`src/engine/netproto.h:80`); `NetGuard` holds 64 kinds (`src/space/netguard.h:17`)
and this phase adds seven: 57-63 fill it exactly, so PR T grows the table (one constant) and asserts the head-room.
`kNetProtocol` is 75 (`netproto.h:20`): PRs T, E and F2 each reserve the next number in
`tools/ci/protocol_reservations.txt` and add a history line. No number is quoted here on purpose.

### 5.1 Messages

| Message | PR | Direction | Fields | Bytes | NetGuard (rate, burst) |
|---|---|---|---|---|---|
| `TomeUnlock` | T | client -> server | `string page` (at most 32) | 34 | 1, 3 |
| `TomePages` | T | server -> a team's members | `uint32 version; uint16 n; string page[n]` (the whole set) | under 2 KB | - |
| `FocusEdit` | E | client -> server | `string item; uint32 book; uint8 slot; string program` (at most 400) | under 440 | 2, 6 |
| `FocusSlot` | E | server -> one player | `uint32 book; uint8 slot; string program` | under 410 | - |
| `CastRequest` | F2 | client -> server | `uint32 seq; uint32 book; uint8 slot; uint64 hint` | 17 | 6, 12 |
| `CastResult` | F2 | server -> caster | `uint32 seq; uint8 outcome; uint8 reason; uint16 spentTenths; uint16 refundTenths; uint8 pos; uint8 steps; uint16 waitMs; uint8 flags` | 15 | - |
| `SpellFx` | F2 | server -> players within 150 m, and the caster | `uint32 castId; uint8 kind; char code[2]; uint64 body; double x, y, z; uint64 target; uint16 a, b` | 51 | - |

- `outcome`: 0 WindupStarted, 1 Cast, 2 Fizzled, 3 NoMana, 4 Refused, 5 Interrupted, 6 Refunded. `reason` for
  Refused: 1 Dead, 2 NoFocus, 3 EmptySlot, 4 Busy, 5 Invalid; for Refunded: 1 Miss, 2 Ended, 3 Branch. `waitMs`: the
  wind-up (outcome 0) or the time until the next cast is accepted. `flags` bit 0: backlash; bit 1 (NoMana): the
  spell fits a full pool only without the burden surcharge.
- `SpellFx.kind`: 0 Deliver (`code` = the effect's 2-letter code), 1 Light (`a` radius dm, `b` tenths of s). An
  unknown code is ignored. Reliable; a cast makes a few.
- Malformed (dropped with a guard violation, `NetGuard_Admit`'s `wellFormed`, `netguard.cpp:49`): `slot >= 6`; a
  program over 400 characters or with characters outside `[a-z0-9:@_/,.-]`; an item or page id over 32 characters.
- **`TomeUnlock` on the server:** `Tome_Unlock(Tome_Team(team), the player's server MagicPlayerState, the team's
  research, page)` (`tome.cpp:215`); on success the version goes up and `TomePages` goes to every member. Aspects
  reach the client through `MagicState` as today. `TomePages` also goes to a player at join and on a team change.
- **`FocusEdit` on the server:** the item is a focus; `slot < slots`; not winding; the program is empty (clears) or
  parses and compiles for that focus with the team's unlocked tokens. `book == 0`: the caster must hold a plain
  copy; it becomes an instance with a new book (remove plain, add instance, or `makeInstance` per spike S3; if the
  instance does not fit, the plain copy is put back and the edit is refused). Else the copy
  `findInstance(item, Focus_Record(book))` must be in the inventory. Then `FocusBooks_Set(book, slot,
  SpellGraph_Text(parsed))` and `FocusSlot` to the player: after the inventory deltas of a conversion, so the client
  learns the new record first; **`FocusSlot` is the acknowledgement**. A refusal is a chat line "Inscribing failed:
  <the error text>" (the pattern at `hostserver.cpp:1221`).
- **`FocusSlot` is also sent** for every filled slot of each inscribed focus in a player's inventory at join, and
  when an instance of a focus item is added to it (beside that `MsgInventoryDelta`).
- The pool: `MsgMagicState` is throttled to one a second (`hostserver.cpp:1086-1096`). After a cast, a fizzle, a
  refund or a backlash set that player's `magicSentAt = 0` so the next one goes at once.

### 5.2 Prediction, join, reconnect

- The client predicts nothing that counts. On the cast press it starts the wind-up bar and sound and sends the
  request; WindupStarted corrects the bar's length; Refused or Interrupted cancels it with a toast. Between `Cast`
  and the next `MagicState` the HUD draws the pool less `spentTenths` (display only).
- **The client-side gate:** `NetClient_Cast` does not send while a wind-up is shown or before `waitMs` has passed.
  The server's `Busy` and the NetGuard rate are for clients that skip that gate; tests reach them by calling
  `SpellHost_Request` or the raw send, below the gate.
- Late join: the team's pages and the player's focus slots arrive in the join burst; deck state starts fresh; lights
  from before the join are not replayed (20 s at most).
- Disconnect: the player's instances run out; a refund to a player who is gone is dropped.

## 6. UI

### 6.1 The Spells tab (`GameScreen::Spells`, after `Tome`, `src/space/gameui.h:13`; shown when `Magic_Enabled()`)

Three columns and a bottom strip. Sizes are in font heights (`em` = `ImGui::GetFontSize()`; a cell is 1 em), not
pixels. All edits are to a local draft; only Inscribe sends anything. A draft is kept per (item, book, slot) while
the game runs and that copy is in the inventory; it is dropped, with the toast "Unsaved spell changes dropped.",
when the copy leaves.

| Area | Widgets |
|---|---|
| Left, 12 em | A combo of the focus copies in the inventory (default: the held one; none: "Hold or carry a wand, staff or scepter."). A list of slots as `Selectable` rows: number, auto name, cost of step 1, a `*` when the draft differs. Buttons: **Inscribe** (disabled with errors or no change), **Revert**, **Clear slot**. The budgets: "Parts 5/10, casts 2/12, depth 1/2, delay 0.35 s, recharge 1.2 s" |
| Centre | The canvas: a child window with a 1 em grid, panned by middle-drag, or right-drag past a 4 px threshold. No zoom |
| Right, 14 em | The palette: a `CollapsingHeader` per class, a button per token. Click adds the node at the canvas centre. Locked tokens are greyed; their tooltip names the tome page. The same list as a popup on a right-click (a release under the drag threshold) on empty canvas |
| Bottom | Per deck step one line: "Step 1: 31.6 mana (14.8 back on a miss), 2 casts, wind-up 0.49 s, strain 0, burden 0", then `SpellPlan_Describe`: "Touch 3.0 m, power x1.5: Burn. On hit: Self: Heal." Then the issues, errors first; clicking one centres its node |

Canvas rules (custom, on the window's `ImDrawList`; `InvisibleButton` per node for dragging):

- A node is 9 x 3 cells: a class stripe and class letter on the left (R root, C carrier, E effect, M modifier,
  T trigger, X multi, K control: letter and colour both, #1432 (colour-vision cues)), the token's name, and for
  tokens with `param` a `DragInt` 3 em wide clamped to its range (`After` shows "1.0 s"). The root is as tall as its
  eight pins need (pins 1.25 em apart), so their hit circles (0.6 em) never overlap.
- Pins: the input on the left edge, outputs stacked on the right. Shape by wire type: Flow circle, Deliver square,
  Event triangle. The root's pins are numbered.
- Drag from an output pin to an input pin makes a wire; over a pin of the wrong type the rubber band turns red and
  release does nothing; on a one-wire pin the new wire replaces the old one. Wires are `AddBezierCubic`, coloured
  by type. A click within 0.4 em of a wire (16 samples) selects it; a click on a node selects it; `Delete` removes
  the selection (a node takes its wires; the root cannot be deleted) unless a text field has the keyboard
  (`ImGuiIO::WantTextInput`).
- Dragging a node snaps to cells (0..255). Positions are part of the program and saved with it.
- The graph is compiled after every change. A node or wire named by an error is outlined red with the error as its
  tooltip; unreachable nodes are dimmed.
- A cycle can be drawn (it is how the user learns the rule): its wires turn red and Inscribe is disabled.
- No keyboard navigation in phase 1 (`Tab` is the inventory key, `src/engine/playerinput.cpp:18`); spike S6 checks
  the game's keys against the canvas.

### 6.2 HUD (in `MagicSight_DrawHUD`, `src/space/magicsight.h:53`, while a focus is held)

- Beside the mana bar: the slot number and auto name ("2 Touch Burn" = first carrier and first effect of the next
  step), and one pip per deck step with the next one filled.
- Under the crosshair, in the place of the swing cooldown bar (`decisions.md:28-30`; the tool's bar is hidden while
  a focus is held): wind-up fills white; cast delay drains grey; recharge drains blue.
- Toasts (`GameUI_Toast`): the v1 texts for fizzle and backlash (`magicsight.cpp:190-198`); "Not enough mana." or,
  with flag bit 1, "Not enough mana: your burden adds %d%% to every spell."; Refunded Miss: "Nothing in reach: %.1f
  mana returned."; Refunded Ended: "The spell ended early: %.1f mana returned."; Refunded Branch: no toast; "That
  slot is empty."; `Busy` is not toasted (the bar shows it); `Invalid`: "This spell no longer works with your tome."

### 6.3 Keys

**Ruling (user, during revision 2): right click casts while a focus is the selected hotbar item.**

| Action | Default | Rebinding entry |
|---|---|---|
| `Act::Secondary` (existing, `playerinput.cpp:11`) | Right mouse | Unchanged entry; its help text gains "casts with a focus in hand". Rebinding it moves the cast with it |
| `Act::Cast` (v1, branch diff of `src/engine/playerinput.h`) | `\` | Stays, renamed "Cast spell (second key)" in the magic group of `menus.cpp`. A rebindable alias that casts with a focus held and touches nothing else: accessibility, and what scenarios press. GUESS: keep; deleting it is one enum value and one row |
| `Act::SpellPrev`, `Act::SpellNext` (new, appended after `Cast`) | `[` and `]` | "Previous spell", "Next spell". Both keys are bound to nothing today. They step to the non-empty slots (`Focus_Cycle`'s rule, `foci.h:43`) |

**Priority, top wins.** A cast is a press (`hit`), not a hold; holding does not re-cast in phase 1.

1. No game input (a menu, the game window, the big map, text entry, piloting a ship, dead): no cast. The Spells
   tab and every other UI keep the mouse.
2. Build mode on (`buildTool.active`): right click places as today (`buildtool.cpp:783, 789, 810`). No cast.
3. The press lands on an interactable (`Interact_RmbConsumed()`, `buildtool.cpp:967`: chests, machines, the anvil
   `:1125, 1133`, cranks `:1145, 1151`): the interactable takes it, exactly as it does from a shield, a telescope
   or a rod today. `Act::Use` opens them too (`buildtool.cpp:1060`). GUESS; the stricter reading "a focus always
   wins" would leave `Act::Use` as the only way to open a chest with a wand in hand.
4. **A focus is the selected item: the press is a cast, and the right button is taken from every reader below.**
5. Everything else as today.

Readers a held focus pre-empts (rule 4), and how:

| Reader | Today | With a focus held |
|---|---|---|
| Placing ground from the off hand, tilling (`src/engine/terraintool.cpp:294`; `decisions.md:186` keeps it "even with a tool in the main hand") | RMB held adds ground | Off. The new ruling overrides that line for a focus only; add a line to `decisions.md` |
| Bucket (`terraintool.cpp:285`) | RMB pours or fills | Off (only reachable if the bucket acts from the off hand; check in the PR) |
| Shield block and parry (`combat.cpp:57, 63`; `decisions.md:408`) | A shield in the off hand: tap parries, hold blocks | Off: add the focus to `RmbUsedByHand` (`combat.cpp:57`), so `rmbBlocks` is false. A caster does not block; switch items to block |
| **Server-side block of a remote** (`hostserver.cpp:1198` sets `survival.blocking` from the held Secondary bit) | Any remote holding RMB | Guard it: never blocking while `HeldItem` is a focus, or a remote caster gets a free block on every cast |
| Torch, flare, eating (`hotbar.cpp:245-248`), telescope (`telescope.cpp:31`), fishing (`fishing.cpp:105`, raw mouse read), belt tool (`belttool.cpp:360, 383`) | Act on their own selected item | Cannot coincide (the selected item is the focus); no change, one assert-style test |
| Big map right click (`navigation.cpp:506`) | UI | Rule 1 |

Mechanism: one function beside `Interact_FilterRmb` (`buildtool.cpp:972-978`), `Focus_FilterRmb(in)`, strips the
Secondary bits from the `PlayerInput` handed to the terrain tool, combat and hotbar updates when rule 4 holds; the
cast code reads the unfiltered input. The engine library needs no include of `foci.h` (the filter runs in the game).
`Act::Primary` is untouched: with a wand in hand the left button still digs, swings and breaks parts as for any item
(`decisions.md:26`).

`menus.cpp`'s assert that the magic actions are the last two becomes the last four (branch diff of
`src/space/menus.cpp`). `Act::Count <= 64` is already asserted (`playerinput.cpp:53`).

### 6.4 Tome: server-owned pages (PR T) and the spell gate (PR E)

**PR T.** The team's pages become server state. `TomeState` gains `uint32_t version` (bumped on every change). The
Tome tab's click (`tometab.cpp:104`) calls `Tome_Unlock` directly offline and on a host, and sends `TomeUnlock` on a
joined client, where the page shows as written only when `TomePages` arrives. The local page grants move to the
server side and are followed by `TomePages`: `magicdiscovery.cpp:93, 130` (First Sight) and `cacherewards.cpp:12`
(pages found in caches). The save does not change (`team_tome`, `playerrecord.cpp:173`).

**PR E.** A page's `unlocks` list (`TomePage::unlocks`, `tome.h:25`) takes a new kind `spell:<token id>`;
`Tome_Validate` checks the token exists. `SpellTokens_Unlocked(team, all)`: a token is unlocked when no page lists
it, or the team owns a page that does; `all` is true in creative and with `RAYLIBGAME_MAGIC_ALL=1` (`EnvFlag`).
`root`, `touch`, `self` and `burn` are on no page, so a wand's starter always casts, whether or not `recipe:wand` is
enforced yet (#1348 (tome pages gate the magic machine recipes)). `tometab.cpp:76` gets a fifth branch `spellcraft`
and `BranchName` its name; the capture checks that eight pages fit the column's height. New lines for
`resources/data/tome.txt` (format of its lines 9-19; costs are a GUESS in aspects the file already uses):

```
page spellcraft | Spellcraft | latin Ars Texendi | branch spellcraft | cost order 4 fire 2 life 2 | needs first_sight | unlocks spell:heal recipe:wand | text A spell is parts wired together in a focus.
page cold_and_light | Cold and Light | latin Gelu et Lux | branch spellcraft | cost light 4 water 4 | needs spellcraft | unlocks spell:chill spell:light | text Two more effects.
page shaping | Shaping | latin Formatio | branch spellcraft | cost order 6 motion 4 | needs spellcraft | unlocks spell:power spell:range | text Parts that change the carrier after them.
page bound_moments | Bound Moments | latin Momenta Ligata | branch spellcraft | cost motion 6 crystal 4 | needs shaping | unlocks spell:on_hit spell:after | text A carrier can release a second spell.
page weaving | Weaving | latin Textura | branch spellcraft | cost order 8 air 4 | needs bound_moments | unlocks spell:twin spell:repeat | text Cast twice, or again and again.
page reckoning | Reckoning | latin Ratio | branch spellcraft | cost order 8 crystal 4 void 2 | needs weaving | unlocks spell:if_hurt spell:echo | text A spell that chooses, and one that calls itself.
page staff_making | The Staff | latin Baculum | branch spellcraft | cost earth 6 crystal 6 life 4 | needs shaping | unlocks recipe:staff | text A longer focus.
page scepter_making | The Scepter | latin Sceptrum | branch spellcraft | cost crystal 10 order 8 storm 4 | needs staff_making reckoning | unlocks recipe:scepter | text The largest focus.
```

## 7. Changes, file by file, and the PR order

**Casting v1 is not rewritten in place.** Its branch lands first as it is (PR A). Phase 1 adds new files beside it
and PR F1 switches the cast over and deletes what is replaced. Each PR is green alone and none is stacked: each
branches from staging after the ones it needs have merged. Order: spikes, then A, K, B, T (K, B and T beside each
other), C, D, E, F1, F2; G beside F1 and F2 once E is in (offline, `FocusEdit` is a direct call).

| PR | Content | New or changed | Size | Who |
|---|---|---|---|---|
| 0 | The spikes of section 0 | throwaway branches; S2's test may land with E | XS each | Sonnet subagent in the sandbox (S1-S3, S5); runner (S4); UI session with the slot (S6) |
| A | Casting v1 as on `c9ui-1253-cast` | (the branch) | - | Current session: open the PR |
| K | Kill-credit helper | `hostserver.cpp:1243-1252` moved into one function, no behaviour change; #1221 (Combat 7: projectiles and ranged weapons) and #1222 (Combat 8: server projectiles) will use it too | XS | code_worker |
| B | Tokens and graph | new `spelltokens.h/.cpp`, `spellgraph.h/.cpp` (under `src/space/`), `resources/data/spelltokens.txt`; `CMakeLists` | S | code_worker, two chunks, each with its tests from 8.1 |
| T | Server-owned tome pages | `tome.h/.cpp` (version), `tometab.cpp` (client path), `magicdiscovery.cpp`, `cacherewards.cpp`, `netproto.h/.cpp` (`TomeUnlock`, `TomePages`), `hostserver.cpp`, `netclient.cpp/.h`, `netguard.h/.cpp` (table size), `protocol_reservations.txt`; scenario `magic/tome-join`; closes #2495 | M | Opus; protocol touch; runner evidence |
| C | Compiler | new `spellcompile.h/.cpp`; `foci.h/.cpp` (`FocusType` fields; `Foci_LoadText` accepts the new columns, still accepts `parts`); `foci.txt` | M | code_worker with `must_fail_on_base=true` on the pinned tests, then an Opus **design review** of the diff against section 3 |
| D | Runtime and cast rules | new `spellrun.h/.cpp`, `spelleffects.h/.cpp` (registry only); `spellcast.h/.cpp` (`Cast_AttemptStep`, `CastResult::costFactor`, beside the old functions) | M | code_worker for the pinned tests and module, Opus review |
| E | Focus items, books, pages, inscribing | `magic_items.txt`, `tome.txt`, `tome.cpp` (`spell:` in validate), `tometab.cpp` (fifth branch), new `focusbooks.h/.cpp`, `foci.h/.cpp` (record helpers), `playerrecord.cpp` (the books block), new `spellhost.h/.cpp` (`SpellHost_Caster`, `SpellHost_Edit`), `netproto` (`FocusEdit`, `FocusSlot`), `hostserver.cpp`, `netclient.cpp/.h`, `netguard.cpp`, `inventory.h/.cpp` only if S3 asks for `makeInstance`; the test `SpellTokens.LockedTokensAreOnTomePages` | M | Opus; protocol touch; save note in the PR body |
| F1 | Offline and host cast, v1 deleted | `spellhost.cpp` (`SpellHost_Request`, `SpellHost_Step`, decks, the three effect handlers), `hostserver.cpp` (`SpellHost_Step` in the sim step), `magicsight.cpp` (`CastUpdate` as press, wind-up bar, direct call; `RunEffects`, `BoundSpell` deleted), new `spellfx.h/.cpp` (lights, particles, direct call), `playerinput.h/.cpp`, `menus.cpp`, right-click casting (6.3): `buildtool.h/.cpp` (`Focus_FilterRmb`), its call sites in `main.cpp`, `combat.cpp:57`, `hostserver.cpp:1198`, `decisions.md`; **deleted**: `spells.h/.cpp` with its `Spells.*` tests (#2401 (spell data model)), `spells.txt`, `struct Spell`, `Spell_CostTenths`, `Spell_Parts`, `Spell_Parse`, `Cast_PoolCost`, `Cast_Attempt`, `Cast_ReachMetres`, `Cast_PowerFactor`, `Cast_WindupSeconds`, `Windup_Start(Spell)`, `FocusFit`, `Focus_Fits`, `Focus_FitText`, `FocusState`, `Focus_Make`, `Focus_SetSpell`, `Focus_Active`, `Focus_WindupSeconds`, the `parts` column; v1 tests ported; scenarios `spell-cast`, `spell-refund`, `spell-deck`, `spell-bench` | M | Opus; runner evidence |
| F2 | Net cast | `netproto` (`CastRequest`, `CastResult`, `SpellFx`), `hostserver.cpp` (handlers), `netclient.cpp/.h` (the gate, results, fx), `netguard.cpp`, `protocol_reservations.txt`; scenarios `spell-join`, `spell-join-gated` | M | Opus; **design review** of authority and messages; runner evidence |
| G | Editor and HUD | new `spelleditor.h/.cpp`; `gameui.h/.cpp` (the tab), `magicsight.cpp` (HUD), `main.cpp` (the UI shot list); `docs/notes/architecture.md` and `decisions.md` entries | L | UI/UX session; a capture is the evidence |

Kept from v1 unchanged: `CastOutcome`, `CastResult`, the constants, `CastWindup` and `Windup_Step`
(`spellcast.h:11-26, 45-55`), `Foci_LoadText` / `Foci_Types` / `Foci_Find`, `Focus_Cycle`'s rule, `Act::Cast`,
`BurdenSymptoms_Shoo`, the `RAYLIBGAME_MAGIC_CAST` auto-cast (`magicsight.cpp:171-180`).

Total: about 3.5-4 sessions after PR A (the review's fixes add about one). PRs K, B, C, D need no machine slot.
`prereview.sh` before each `ready` label; T, E and F2 carry protocol notes; T, F1 and F2 add `runner-evidence`.

## 8. Test plan

### 8.1 Unit tests (GoogleTest under `RAYLIBGAME_UNIT_TESTS`, in each .cpp; hosted CI on Windows and Linux)

| Suite (PR) | Cases |
|---|---|
| `SpellTokens` (B; the last one E) | `ShippedTableLoads`, `EveryCodeIsUniqueAndTwoLetters`, `UnknownKeyFails`, `DuplicateIdFails`, `MissingCostFails`, `MissingFindsFails`, `BadKindFails`, `FailedLoadKeepsTable`, `UnlockedWithoutPagesIsOnlyUnlisted`; E: `LockedTokensAreOnTomePages` (every token but `root`, `touch`, `self`, `burn` is on exactly one shipped page) |
| `SpellGraph` (B) | `ParsesTheExample`, `TextRoundTrips`, `CanonicalSortsWires`, `RejectsUnknownVersion`, `RejectsOver32Nodes`, `RejectsOver400Chars`, `RejectsBadCharacters`, `RejectsPositionOver255`, `PositionsAreOptional`, `LegacyTouchBurnPower`, `LegacyProjectileRefused`, `StarterIsValidOnAWand` |
| `SpellCompile` (C) | `OneNodeMatchesV1Cost` (120), `ModifierOrderFloorsEachStep`, `PayloadCostsTenPercentMore` (316), `RepeatExpandsWithDelays`, `IfPricesTheDearerBranch` (135), `PriceWithDecisionIsExact` (120 and 135), `PayloadIfPrice` (268), `RepeatOverIfMakesOneIf`, `TwinTwoGroups`, `ModifierBeforeTwinReachesBoth`, `SharedSubtreePaysTwice`, `EchoUnrollsToParam`, `EchoThreeFitsAWand` (553, depth 1), `EchoFourCastsTooManyOnAWand`, `EmptyPayloadDropsTrigger`, `DissonanceCountsPairsOnce`, `BurdenNodesCountVoidAndRot`, `WindupUsesLargerBranch`, `LastTickOfNestedAfter`, `DumpIsStable` (golden strings for the rows of 3.2), one case per error code of 3.3 named `Error<Code>` (25), `WarningUnreachable`, `WarningNoUse`, `ErrorNamesTheNode` |
| `SpellCompileFuzz` (C) | `RandomGraphsNeverCrash`: 20,000 graphs from seed 0xC0FFEE (100,000 with `RAYLIBGAME_FUZZ_LONG=1`). Asserts: no crash; a success has every step within `maxExpanded`, `maxDepth`, 840 ticks, cost in 1..pool; plan indices in range; parents form a forest; a price with any decisions is at most `costTenths`; compile of the canonical text gives the same dump. `WorstCaseIsBounded`: the fullest scepter graph compiles to at most 40 nodes |
| `SpellRun` (D; a fake `SpellWorldApi`: creatures with distances, a hurt flag that effects can change, recorded applies and refunds) | `SelfHealApplies`, `TouchHitsHintedCreature`, `TouchMissAppliesNothing`, `TouchMissStillLights`, `OnHitFiresPayloadOnTheSameTick`, `OnHitMissRefundsPayload` (148, reason Miss), `AfterFiresAtItsTick`, `RepeatSpacedNineTicks`, `IfDecidedOnceWhenHealChangesIt` (health 40: heal fires, burn does not), `RepeatUnderIfKeepsItsSide`, `PayloadIfRefundsTheDifference` (82 at the release, reason Branch), `EchoThreeOnAWand` (four hits on one tick; a miss at the second refunds 301), `PowerScalesDamage`, `EffectsInWireOrder`, `CasterDeathEndsAndRefunds`, `NinthInstanceEndsTheOldest`, `SixtyFourFiringsATick`, `SameSeedSameTrace`, `TickChangesTheRoll`, `GoldenTrace` (a committed trace: Windows and Linux must both match), `TraceHasNoFloats` |
| `SpellCast` (D; v1 cases ported in F1 from `spellcast.cpp:116-258`) | `CostWithBurdenFactorRoundsOnce`, `NoManaChangesNothing`, `MisfireSpendsHalf`, `BigStepAddsStrain`, `SmallStepAddsNone`, `DissonanceAddsFive`, `VoidNodesAddBurdenCappedAtFive`, `BacklashReported`, the wind-up cases unchanged |
| `Foci`, `FocusBooks` (E; `Foci` ported from `foci.cpp:130-230`) | `ShippedTableInTierOrder`, `BadLinesFail`, `RecordIsNineCharactersAtMost`, `BookIdRoundTrips`, `PlainWandHasStarter`, `PlainStaffIsEmpty`, `CycleSkipsEmptySlots`; `SetGetClear`, `TextRoundTripsSixFullSlots`, `LoadKeepsNextId`, `Combat.GraveKeepsAFocusRecord`, `GameSave.SlotKeepsAFocusRecord` |
| `Tome` (T, E) | `UnlockBumpsVersion`, `SpellUnlockValidates`, `TomeTab.DrawsSpellcraftBranch` |
| `SpellHost` (E, F1; direct calls with a fake caster) | E: `FirstEditOfPlainWandMakesABook` (slot 0 keeps the starter), `EditWritesCanonicalText`, `ClearLastSlotKeepsItem`, `EditRefusedWhenLocked`, `EditRefusedWhileWinding`, `EditOfForeignBookRefused`. F1: `RefusalOrder` (one case a reason), `WindupThenCast`, `WindupFloorsToTicks` (494 ms = 29), `DeckAdvancesAndRecharges`, `SlotSwitchResetsPositionNotReadyTick`, `NoManaDoesNotAdvance`, `StaggerInterruptsAndSpendsNothing`, `ItemGoneAtFireTime`, `AimTakenAtFireTick`, `RemoteHoldingFocusNeverBlocks`, `FocusFilterStripsSecondaryOnlyWithAFocus`, `PlanCacheKeyedByFocusAndTomeVersion`, `MalformedRequestsRejected` |

### 8.2 Scenarios (`tests/scenarios/`, `SCENARIO("magic/...")`, sandbox world, `RAYLIBGAME_MAGIC=1`; deweyserver runner)

`RAYLIBGAME_MAGIC_ALL=1` is set only where the table says so. Checks read `spent` and `refund` from the cast result
and health on the tick of the hit, never the pool or health some time later (the pool regenerates,
`MagicSight_Regen`, `magicsight.h:45`; burn keeps ticking). Creatures are a species with no heat or cold resistance
(pick it from the creature data in the PR and name it).

| Scenario (PR) | Steps and checks |
|---|---|
| `magic/tome-join` (T; `tools/test_join.sh` pattern, `SLOT_PARALLEL=1`) | No `MAGIC_ALL`. The server grants the client aspects; the client clicks a page: the host's `Tome_Team` has it, the client's tab shows it, its aspects dropped on the server. The host writes another page: the client's copy has it within 1 s. A page the client cannot pay for is refused |
| `magic/spell-cast` (F1) | No `MAGIC_ALL`: a plain crafted wand and the starter. Spawn a creature 2 m ahead (`Animals_Spawn`); camera on it. Press `Act::Cast` through `gScenarioInput` (`src/space/scenario.h:180`). Checks: result `Cast`, `spent` 120; the creature's health on the hit tick is 12 lower (`Animals_HealthOf`, `animals.h:157`); a direct `SpellHost_Request` inside the cast delay answers `Busy`; after the delay a second cast lands. Then with `Act::Secondary` and a dirt stack in the off hand: the press casts and places no ground; in build mode it places and does not cast; aimed at a chest it opens the chest and does not cast |
| `magic/spell-refund` (F1; `MAGIC_ALL`) | A staff with row 2 of 3.2, health set to 40. No creature: `spent` 316, then Refunded Miss 148. With a creature: no refund, health 65 on that tick |
| `magic/spell-deck` (F1; `MAGIC_ALL`) | A staff with two steps: outcomes alternate burn, heal; the third request is accepted 72 ticks (1.2 s) after the second cast, not before; wind-up of row 2 is 29 ticks; `repeat 3` lands hits 9 ticks apart; hurt at 40 with row 4: only the heal fires |
| `magic/spell-bench` (F1; `MAGIC_ALL`) | Metrics only (`c.metric`, report-only, #1690 (perf budgets)): microseconds to compile the fullest scepter graph (1,000 runs), and ms per `SpellRun_Step` with 64 instances of a 40-node plan started by `SpellRun_Start` for 8 made-up caster ids (the bench calls below `SpellHost`, so no players are needed). Budgets to propose after the first numbers: compile under 50 us, step under 0.2 ms; ms that count come from an -O3 build on this PC in a quiet slot |
| `magic/spell-join` (F2; join pattern; `MAGIC_ALL`) | A client with a plain wand: its cast burns a creature on the host; both agree on the creature's health on the hit tick; the client's pool matches `MagicState` within 0.5 s; 30 raw `CastRequest` sends in one second (below the client gate): at most 12 admitted, no kick, one cast lands |
| `magic/spell-join-gated` (F2; join pattern) | No `MAGIC_ALL`. The client crafts a wand, casts the starter (works with no page), writes Spellcraft, inscribes `Self -> Heal` into slot 1 (`FocusSlot` arrives; the host's book has the canonical text; the item is now an instance on both sides), casts it. An edit using `chill` is refused with the `Locked` text. After a save and reload of the host the wand still has both spells |

### 8.3 Captures and static checks

- `capture` skill, this PC, with the slot: (1) wand burn on a creature with `RAYLIBGAME_MAGIC_CAST=2`; (2) a staff
  heal and light at dusk; (3) the Spells tab with the playtest graph and with a cycle error; (4) the Tome tab with
  the Spellcraft column. Look at each contact sheet; paths in the PR.
- `tools/ci/prereview.sh`; the protocol reservation check; CRLF on the new sources; warnings in the touched files.

## 9. Migration of v1

| v1 thing | Becomes |
|---|---|
| `RAYLIBGAME_MAGIC_SPELL` (`magicsight.cpp:139`) | Offline and host only. One program overrides slot 0 of the held focus (and counts as holding a wand when nothing is held, so old capture commands still cast); the form `s0=<program>;s1=<program>` sets several slots, so a staff can be playtested before PR G. Takes `g1/...`, or the v1 form through `SpellGraph_FromLegacy` (removed when phase 2 lands); `projectile` is refused with a log line |
| Default bound spell `touch:burn` | A plain wand's starter |
| `RAYLIBGAME_MAGIC_CAST` | Unchanged (`autoPress`) |
| Local cast against `LocalSession()` (`magicsight.cpp:146-166`) | `SpellHost` with the local caster; same numbers for burn and heal |
| The cost of a v1 cast | v1 charged the effect's own kind at x1.0 (`magicsight.cpp:184`). Phase 1 always charges Aether, x1.5: burn 8.0 -> 12.0, heal 9.0 -> 13.5. Question 3 |
| Tests in `spellcast.cpp:116-258`, `foci.cpp:130-230`, `spells.cpp` | Ported or deleted in F1, the PR that deletes their subject; until then they stay and pass |
| `foci.txt` `parts` 3/5/8 | `nodes` 6/10/16, `expanded`, `depth`, `delay`, `recharge` added |
| `spells.txt` | `spelltokens.txt`; `projectile` and `dig` are not carried over (phases 2 and 5) |
| Saves | None hold spells (v1 never saved one). New block `focus_books`; older saves load without it |

## 10. Risks and open questions

| Risk | Why | Handling |
|---|---|---|
| The books block and its reader | The save code reads fixed-width tokens in several places | Spike S1 before PR B; the reader is line-based with no fixed width |
| A converted wand changes cell | `addInstance` picks a free cell (`inventory.cpp:412-417`) | Spike S3; `Inventory::makeInstance` if needed |
| Orphan books | A destroyed item leaves its book | About 0.3 KB each; cleanup in phase 4 |
| Tome authority | Size unknown until S4 | PR T is sized M on the worse answer |
| The custom canvas | The largest UI build of the phase | Spike S6; its own PR; cut next: wire selection by click (delete wires by re-dragging the pin) |
| `NetGuard` table full | Seven new kinds reach 64 | PR T grows it and asserts |
| Heal and light are thin | Heal only on players, light is a client light | Stated in the tooltips; real light sources are phase 5 |
| Balance | `after + echo` on `Self -> Heal` gives 100 health for about 62 mana on a scepter | Tune after the first playtest; data only |
| Drift between this spec and the rulings | More rounds may come | The report's rulings win; note any change in the PR body |

Questions. The cast button is ruled (right click, 6.3). The rest proceed on the recommendation and are revertible
in one place.

| # | Question | Recommendation |
|---|---|---|
| 1 | With a focus in hand, does a right click on a chest, machine or anvil open it (rule 3 of 6.3), or cast? Does a shield in the off hand still block? | Interactables win (the rule every other held item follows); no block while a focus is held. `Focus_FilterRmb` |
| 2 | Does refunded mana also take back its strain? | No: the weave was made. `SpellHost` refund |
| 3 | Phase 1 always pays on Aether (x1.5), so burn and heal cost half again more than in v1's slice | Yes; jar-fed and ley-fed casting bring x1.0 back in phase 7. One constant in `spellcompile.cpp` |
| 4 | Recipe ingredients for the three foci, and no focus as an ingredient of the next | The GUESS lines of 2.4 |
| 5 | Land casting v1 as its own PR first (PR A), or fold it into phase 1 unmerged? | Land it: small, tested, and PRs B-D do not touch it |
| 6 | A plain wand casts the starter with no page; the Spells tab is visible to anyone with magic on | Yes: the onboarding ruling asks for a wand that works out of the box. `tome.txt` |

## Spike results (S1-S3, 2026-11-30, branch c9ui-2589-spikes e3b45c7d; all new tests pass)
- S1: a wand with `b=zzzzzzz` round-trips through `slot_data`. `team_tome` is NOT at playerrecord.cpp:173 (that is `Teams_Save`, world-file extras, no test block). The extras loader reads words with `%63s` (gamesave.cpp:504-519): an unknown `focus_books` block is skipped word by word, so PR F1/E must add `FocusBooks_LoadLine` beside `Teams_LoadLine`. The tome reader joins 511-byte pieces: a 2.6 KB line survives.
- S2: the grave token buffer is 512 bytes; records up to ~505 chars survive, 520 lose the item (pinned as `Combat.GraveLongRecordIsAKnownLimit`). Books design stands (record `b=<id>` is 9 chars).
- S3: a plain item that becomes an instance does NOT keep its cell (`Inventory::addInstance` inventory.cpp:409-428: tool kind to the first free hotbar cell, else the first free grid cell); server and client agree. PR E adds `Inventory::makeInstance(cell, data)` (in place, journal both entries). Note kind 1 is Block (stacks to 256), kind 2 Tool; an instance never stacks.
- `wand` is not in staging item data yet (tests register it with `loadExtraText`).
- Two existing Combat tests fail under the filter `Combat.*:SaveTest.*:NetClientInventory.*` (`DroppedPilesKeepIdsAndOwnersOverASave`, `GraveLoadKeepsOffHandAndOwnLines`): they do not call `EnsureItemDB`; unconfirmed on base.
