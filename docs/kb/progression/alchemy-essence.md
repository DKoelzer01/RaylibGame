---
id: progression.alchemy-essence
title: Alchemy - essence as a tagged factory stack, pipe runs, phials
kind: subsystem
area: progression
topics: [magic, alchemy, fluids, pipes]
sources: [src/space/alchemy.h, resources/data/alchemy.txt, src/engine/factory.h:AddFluidPrefix, tests/scenarios/magic_alchemy.cpp, "#1254", "#1400", "#1401", "#1402", "#2390", "decisions.md 2026-11-21"]
paths: [src/space/alchemy.cpp, src/space/alchemy.h, resources/data/alchemy.txt, resources/data/aspects.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 591525d98 coordinator-15
status: reviewed
---
All of it is behind `RAYLIBGAME_MAGIC` (`progression.switch-magic`).

**One essence, tagged by aspect** (ruling 2026-11-21). There is one generic essence; its aspect is a tag on what holds it:
- In machines (distillery outputs, essence tank, cauldron inputs): a factory stack named `essence_<aspect>`, counted in
  measures. The name is the tag, so it is saved and sent like any slot.
- `essence_` is registered with `Factory::AddFluidPrefix`: such stacks are **fluid items**. No conveyor, belt, chest or
  hand moves them (`Factory::IsFluidItem`), and they are not refunded when a machine is removed.
- Phials: items `phial_<aspect>` (one measure each); `phial` is empty. Jars: `jar_<kind>`.

**Refused at build time** (#3682). `Alchemy_PlaceRefusal` (`BuildTool_Place`, the joined client's placement and the
host's `PlotEdit`, blueprint ghosts) refuses a part that would newly give a run a water pump and a vessel, or two tank
aspects. A run already mixed may still be built on, but not joined to a clean one. A joined client checks only the pump
rule, and not where it joins a run with two or more tanks (they may be mixed already): the host checks both.

**Pipe runs.** Essence moves through ordinary Pipe and Outlet parts. `Alchemy_Update` (main thread, every 0.5 s of sim time, not
on a joined client) plans each run with the pure `Alchemy_PlanRun` and moves stacks with `Factory::ReadFluids` /
`MoveFluids`. A run's aspect is worked out each pass, so nothing is saved for it. A run is **refused** when it has a
`WaterPump`, `HandPump` or `RotaryPump` on it (`IsWaterPump`, #3004) or its tanks hold two aspects. Up to `pipeMeasures` (8) move per pass: each producer
(distillery, mixer, coil) to cauldrons that want it, then mixers, tanks, outlets; then tanks to cauldrons, mixers,
outlets. A tank fills to `tankMeasures`, a cauldron or mixer input to `feedMeasures`. An outlet spills: the essence is
gone at once with sparks and a hiss. Nothing is poured into the fluid sim yet, so `spillM3` and `fizzleSeconds` have
no visible effect (comment in `Alchemy_Update`).

**Values** (`AlchemySettings` defaults; `alchemy.txt` `set` lines override them and today hold the same numbers): tank
256 measures, pipe 8, feed 16, one jar = 8 measures (GUESS, #2390 (a full jar pours into an essence tank)), spill
0.05 m^3, fizzle 3 s, distil 100 ticks at 4 EU per tick, brew 300 ticks. Change the data file, not the struct.

**Recipes.** `Alchemy_Recipes` builds the distillery and cauldron recipes from `aspects.txt` and `alchemy.txt` and feeds
them to the factory through the `gFactoryExtraRecipes` hook (set in `Alchemy_Install`, which also registers the fluid prefix); they are not in `machine_recipes.txt`.

**Joined games.** Phial and jar use goes through `Alchemy_UsePhialsFor` on the host (`kMachineActPhial` 17) (#1400 (phials and
potions in a joined game)); the run line on a client's panel is `MachineView.runLine` (#1401).

**Open.** Far plots: #1402 (far plots' summary sim and distilleries draining by pipe).

**Do not** mix essence with water (`water.kinds-never-mix`), or store an aspect anywhere but the stack name.
Scenario: `magic/alchemy`.
