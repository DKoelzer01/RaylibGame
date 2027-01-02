---
id: lighting.forge-disassembly
title: The anvil (forge core, forging sessions) and the disassembler
kind: subsystem
area: lighting
topics: [anvil, forge, quality, disassembly, composed, factory]
sources: ["#1613", "#5602", src/engine/factory.cpp, src/engine/inventory.cpp, src/engine/forge.h, src/engine/forge.cpp:Forge_Quality, src/engine/forge.cpp:Forge_AnvilCap, src/space/forgeplay.cpp:ForgePlay_Update, src/engine/factory.h, src/space/buildtool.cpp:BuildTool_StrikeAnvil, src/engine/composed.h:Composed_AnvilStrike, src/engine/disassembly.h, src/engine/disassembly.cpp:Disassembly_Give, src/engine/machinetiers.cpp:MachineTiers_YieldPercent, tests/scenarios/factory_disassembly.cpp]
paths: [src/engine/forge.cpp, src/engine/forge.h, src/engine/factory.cpp, src/space/forgeplay.cpp, src/engine/disassembly.cpp, src/engine/disassembly.h, src/space/buildtool.cpp, resources/data/forge_patterns.txt, resources/data/disassembly.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
Both files are in `src/engine` (not src/space). The anvil as a station, the minigame design (#1613) and the factory side (machines, tiers, recipes) are Progression's; the composed-item record is Lighting's (`lighting.composed-tools`, `lighting.contract-progression`).

**Forge core (forge.h): pure, integer, deterministic.** A 12 x 8 grid of heights 0-3 (`kForgeW`, `kForgeH`, `kForgeMaxHeight`), 36 units per ingot, 1 or 2 ingots. Strokes: `ForgeStroke {Flatten, Draw, Upset, Punch, Reheat}`. Heat is the clock: full 1000, working 400 (below it strokes do nothing), 25 per stroke; cooling 20 / 17 / 14 per second for metal tier 1 / 2 / 3+ (`Forge_CoolRate`).
- `Forge_Start`, `Forge_Apply` (metal is conserved: sum of heights + waste = input units), `Forge_Replay` (what a server would run on a client's stroke list; invalid above 4096 moves or 20 minutes), `Forge_Solve` (greedy solver: tests, and plain strikes in play).
- `Forge_Quality(state, pattern, anvilCap, skillCap)`: raw = matching cells x 1000 / covered cells - 20 per stroke over the pattern's `par` - 30 per wasted unit over the spare - 20 per reheat, clamped 0..1000; quality = 75 + 55 x raw / 1000, then capped. So 75..130 %.
- `Forge_Grade`: Crude < 90, Common 90-109, Fine 110-124, Masterwork >= 125. `Forge_QuickQuality()` = 95.
- Patterns: `resources/data/forge_patterns.txt`, 8 of them (`Forge_AllPatterns`, `Forge_Pattern("axe_head")`).

**Forging in play (#1613; the issue is still open).** A head recipe at an anvil is a forge session in factory.cpp (`ForgeBegin`, `ForgeStep`). The player's own strokes come from forgeplay.cpp (RMB one stroke at the cursor, End finishes, Insert toggles the Quick forge) through `Factory::ForgeStroke` / `ForgeFinish`; plain strikes (`Factory::Strike`) play the strokes of `Forge_Solve` instead. When done, the quality is `Forge_Quality` capped by `Forge_AnvilCap` (bronze 118, steel 126, tungsten steel 130; the last two GUESS) and `Skills_SmithingCap` (105 below Smithing level 25, 130 from 25). The Quick forge makes 95 (`Forge_QuickQuality`), capped the same way. A joined client's strokes go to the host (hostserver.cpp `OnForgeAction`). Re-forging (anvil mode 1, the copy plus a unit of its head material) keeps the better quality and resets wear. `Forge_Replay` has no caller outside forge.cpp.

**The anvil in play.** RMB puts one held item on the anvil or takes the piece (`BuildTool_AnvilRmb`: Put, Took, Refused, Nothing). A strike is `BuildTool_StrikeAnvil`, a stroke `BuildTool_StrokeAnvil`. Unless creative, and only with a job on the anvil, `Composed_AnvilStrike(held, data, Forge_JobTier(job))` must return `Ok` (else `NoHammer` or `TooWeak`) and the hammer wears: by 1 per strike or stroke, but by `kQuickForgeWear` = 6 (GUESS) per strike with the Quick forge. A strike then calls `Factory::Strike`; a joined client sends it to the host instead (`gForgeRequest` op 5). Metal tiers (`Forge_MetalTier`): copper, tin, bronze 1; iron 2; steel 3; titanium, tungsten 4; a hammer head job needs one tier less (GUESS in the header). A forged head carries its quality as `q`; hand assembly passes it on (lighting.composed-assembly). Output with no forge pattern stays at 100 %.

**Disassembly (disassembly.h).** What an assembler in Disassemble mode gives back, from `resources/data/disassembly.txt` and the forward recipes. Built once on the main thread (`Disassembly_Build`), read-only after (the sim thread reads it).
- A made item: its first recipe's direct inputs, one level down. Inputs no recipe makes are raw (amount x yield, fractions carried in hundredths); the others are components (a seeded chance per unit).
- A composed item (`Disassembly_Composed(cls, data, out)`): the raw materials of head, handle and binding, scaled by `keepPct` = durability left. `heads` lines set the head amount per material and head part.
- A tool or weapon (a class with a row in `assembly_slots.txt`) gives back no more handles than its handle slots, and no wood if its own recipe takes none (titanium tools use a steel rod, so a wood handle assembled on one is not returned either). The default binding gives nothing (the record is the same with the slot left empty); another binding up to the binding slots, none for weapons (#5602). Armour has no row and is not capped.
- Yield: `MachineTiers_YieldPercent(asmTier, itemTier)` from the tier gap; `Disassembly_Give` applies it. Raw items, excluded items (file excludes, foods) and research packs are not taken (`Disassembly_Find` returns nullptr).

**Tests.** Unit: `Forge.StartBlocks`, `.MetalIsConserved`, `.StrokesFollowTheRules`, `.HeatIsTheClock`, `.Scoring`, `.PatternsParse`, `.SolverReachesEveryPattern` (quality >= 120, strokes <= par), `.ReplayIsDeterministic`; `Disassembly.OneRecipeLevelDownWithRawAndComponentInputs`, `.EachTierGapsYieldAndRawFractions`, `.ChanceRollsAreSeededAndNearTheYield`, `.CraftThenScrapNeverGains`, `.AComposedToolGivesItsPartsRawMaterials`, `.AWornToolGivesBackItsDurabilityLeft`; `Factory.DisassemblyNeverReturnsMoreOfAnyItemThanTheToolTook`. Scenarios: `factory/disassembly` (tags factory, machines, ui: two basic circuits at 50 % give 1 steel plate; an iron pickaxe gives 3 iron ingots and 2 planks, nothing for its default binding; half-worn gives half; a steel plate is refused), `factory/anvil-workpiece`, `factory/anvil-repair`, `factory/anvil-minigame`, `net/forge-sync`, `visual/art-anvil`.

**Do not:** use floats or wall time in forge.cpp (a replay must match everywhere); return parts instead of raw materials from a composed item.
