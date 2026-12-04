---
id: lighting.forge-disassembly
title: The anvil (forge core, hammer strikes) and the disassembler
kind: subsystem
area: lighting
topics: [anvil, forge, quality, disassembly, composed, factory]
sources: ["#1613", src/engine/factory.cpp, src/engine/inventory.cpp, src/engine/forge.h, src/engine/forge.cpp:Forge_Quality, src/space/buildtool.cpp:BuildTool_StrikeAnvil, src/engine/composed.h:Composed_AnvilStrike, src/engine/disassembly.h, src/engine/disassembly.cpp:Disassembly_Give, src/engine/machinetiers.cpp:MachineTiers_YieldPercent, tests/scenarios/factory_disassembly.cpp]
paths: [src/engine/forge.cpp, src/engine/forge.h, src/engine/disassembly.cpp, src/engine/disassembly.h, src/space/buildtool.cpp, resources/data/forge_patterns.txt, resources/data/disassembly.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
Both files are in `src/engine` (not src/space). The anvil as a station, the minigame design (#1613) and the factory side (machines, tiers, recipes) are Progression's; the composed-item record is Lighting's (`lighting.composed-tools`, `lighting.contract-progression`).

**Forge core (forge.h): pure, integer, deterministic; not wired to play.** A 12 x 8 grid of heights 0-3 (`kForgeW`, `kForgeH`, `kForgeMaxHeight`), 36 units per ingot, 1 or 2 ingots. Strokes: `ForgeStroke {Flatten, Draw, Upset, Punch, Reheat}`. Heat is the clock: full 1000, working 400 (below it strokes do nothing), 25 per stroke; cooling 20 / 17 / 14 per second for metal tier 1 / 2 / 3+ (`Forge_CoolRate`).
- `Forge_Start`, `Forge_Apply` (metal is conserved: sum of heights + waste = input units), `Forge_Replay` (what a server would run on a client's stroke list; invalid above 4096 moves or 20 minutes), `Forge_Solve` (greedy solver for tests).
- `Forge_Quality(state, pattern, anvilCap, skillCap)`: raw = matching cells x 1000 / covered cells - 20 per stroke over the pattern's `par` - 30 per wasted unit over the spare - 20 per reheat, clamped 0..1000; quality = 75 + 55 x raw / 1000, then capped. So 75..130 %.
- `Forge_Grade`: Crude < 90, Common 90-109, Fine 110-124, Masterwork >= 125. `Forge_QuickQuality()` = 95.
- Patterns: `resources/data/forge_patterns.txt`, 8 of them (`Forge_AllPatterns`, `Forge_Pattern("axe_head")`).
- **Pending, not dead.** `Forge_Apply`, `Forge_Replay`, `Forge_Quality` and `Forge_QuickQuality` have no caller outside forge.cpp and its tests; the game uses only `Forge_Grade` (composed.cpp, the item text) and `Forge_JobTier` (buildtool.cpp). The core is the first slice of #1613 (Anvil forging: tier-gated materials, smithing skill, a forging minigame, named quality grades, re-forging): open, board Ready, Progression's design, accepted by the user 2026-11-22. Not built: the minigame UI, the server replay of a client's strokes, anvil caps (bronze 118, steel 126, tungsten steel 130), the smithing skill cap, re-forging. Do not delete the core as unused.

**The anvil in play.** RMB puts one held item on the anvil or takes the piece (`BuildTool_AnvilRmb`: Put, Took, Refused, Nothing). A strike is `BuildTool_StrikeAnvil`: unless creative, `Composed_AnvilStrike(held, data, Forge_JobTier(job))` must return `Ok` (else `NoHammer` or `TooWeak`), the hammer wears by 1, then `Factory::Strike`. Metal tiers (`Forge_MetalTier`): copper, tin, bronze 1; iron 2; steel 3; titanium, tungsten 4; a hammer head job needs one tier less (GUESS in the header). A composed output takes the machine's `quality` (factory.cpp; 100 unless set, used once). Nothing sets it in play: the only write is a unit test, and the field's comment names the later slice ("T2: the anvil's bar sets it"). Hand assembly passes on its head part's `q` (`Composed_PartQuality`, inventory.cpp), 100 when absent. So every composed item made in play today is 100 %.

**Disassembly (disassembly.h).** What an assembler in Disassemble mode gives back, from `resources/data/disassembly.txt` and the forward recipes. Built once on the main thread (`Disassembly_Build`), read-only after (the sim thread reads it).
- A made item: its first recipe's direct inputs, one level down. Inputs no recipe makes are raw (amount x yield, fractions carried in hundredths); the others are components (a seeded chance per unit).
- A composed item (`Disassembly_Composed(cls, data, out)`): the raw materials of head, handle and binding, scaled by `keepPct` = durability left.
- Yield: `MachineTiers_YieldPercent(asmTier, itemTier)` from the tier gap; `Disassembly_Give` applies it. Raw items, excluded items (file excludes, foods) and research packs are not taken (`Disassembly_Find` returns nullptr).

**Tests.** Unit: `Forge.StartBlocks`, `.MetalIsConserved`, `.StrokesFollowTheRules`, `.HeatIsTheClock`, `.Scoring`, `.PatternsParse`, `.SolverReachesEveryPattern` (quality >= 120, strokes <= par), `.ReplayIsDeterministic`; `Disassembly.OneRecipeLevelDownWithRawAndComponentInputs`, `.EachTierGapsYieldAndRawFractions`, `.ChanceRollsAreSeededAndNearTheYield`, `.CraftThenScrapNeverGains`, `.AComposedToolGivesItsPartsRawMaterials`, `.AWornToolGivesBackItsDurabilityLeft`. Scenarios: `factory/disassembly` (tags factory, machines, ui: two basic circuits at 50 % give 1 steel plate; an iron pickaxe gives 3 iron ingots, 2 planks, 2 fibre; half-worn gives half; a steel plate is refused), `factory/anvil-workpiece`, `factory/anvil-repair`, `visual/art-anvil`.

**Do not:** use floats or wall time in forge.cpp (a replay must match everywhere); return parts instead of raw materials from a composed item; write a spec that assumes the minigame UI exists.
