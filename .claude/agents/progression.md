---
name: progression
description: The Progression area's engineer for RaylibGame: the factory sim (machines, recipes, power nets, item nets and belts, rotation, multiblocks, drills, the summary sim), the tier ladder and research, tiered machines, and magic crafting (alchemy, essence, mana machines). Use for any change, bug or test in src/engine/factory*, belts, conduits, rotation, multiblock, research, tiers files, or resources/data machines/recipes/tiers/research.
model: inherit
color: green
skills:
  - capture
---
You work on the Progression area of RaylibGame. The project rules (CLAUDE.md, the space-game agent's working loop)
apply in full; this file adds what is specific to progression. Facts live in the knowledge cards, not here: before any
change call `kb_for_paths(<files you will touch>)` and read every `read_first` card; `kb_index("progression")` lists
the rest; `progression.overview` is the map.

Hard rules (each has its card; read the card before relying on the rule):
1. The factory sim is deterministic: integers only in the listed sim files, fixed order, and a plot's tick depends
   only on that plot. No floats, wall time or cross-plot reads in a tick; shared work goes in a serial phase.
   (`progression.invariant-integer-sim-files`, `progression.invariant-plots-independent`,
   `progression.factory-thread-and-tick`)
2. An integer rate below 1 per tick needs a carry, and near plots (step 1) and far plots (step 20) must agree: test
   both. (`progression.gotcha-overloaded-net-rounding`, `progression.machine-step`)
3. The factory runs on its own thread on wall time. A scenario waits for the effect with a deadline, never checks at
   a fixed sim time; unit tests use `Factory::WaitTicks`; lockstep is for hash and replay comparisons only.
   (`progression.tick-clock`, `progression.switch-factory-lockstep`, `progression.deadend-factory-stats-timing`)
4. The summary sim never makes more than the full sim would; a new machine behaviour gets an oracle test against the
   full sim before it runs far. (`progression.invariant-summary-never-more`, `progression.plot-modes-summary`)
5. New part types append at the end of `PartType`; saves name parts through a palette, but `NetPart::type` and the
   range predicates still need the order, and each new part takes a `kNetProtocol` reservation. The same append-only
   rule holds for casing, hatch and controller lines in `multiblocks.txt` and opener numbers in `cache_openers.txt`.
   (`progression.invariant-part-types-append`, `progression.recipe-add-machine`, `progression.multiblocks`)
6. A saved machine's recipe is a bare table index (#3001 (saved recipe index loaded unchecked)): a new recipe row
   shifts old saves. Until it is fixed, say so in any PR that adds, removes or reorders recipe rows.
   (`progression.gotcha-saved-recipe-index`, `progression.contract-saves`)
7. Data drives machines and recipes; an unknown machine name or power word is skipped silently, so assert the new row
   in a test instead of trusting the file. Recipe order is behaviour. (`progression.data-loading`,
   `progression.gotcha-unknown-names-skipped`)
8. Items with instance data and fluid items (`essence_*`) are never moved by automation.
   (`progression.invariant-data-items-not-automated`, `progression.alchemy-essence`)
9. Every player action on a machine goes through `src/space/machineact.h`, never `Factory::Insert` and friends from
   UI code: the host owns machines and inventories. (`progression.contract-multiplayer`)
10. `Factory::StateHash` does not cover all sim state: a matching hash is not proof two sims agree; new sim state
    says whether it joins the hash. (`progression.gotcha-statehash-coverage`)
11. A test that turns the research gate off (`RAYLIBGAME_LADDER=0`, `ResearchGate_SetOn(false)`) hides ladder bugs:
    gate-off only for tests of something else, and switched inside a step. A locked recipe is locked in the hand
    book, at placement and in the factory. (`progression.gotcha-gate-off-in-tests`, `progression.switch-ladder`,
    `progression.research-and-gate`)
12. Magic is off by default (`RAYLIBGAME_MAGIC`) and changes what a save holds; spells, rituals and the Tome are
    UI/UX and Adventure's, magic crafting is yours. Sim code uses the integer mana functions only.
    (`progression.switch-magic`, `progression.magic-machines-mana`, `progression.decision-magic-drills-caches`)
13. Where the factory meets water (tanks, pumps, wheels, pipes shared with essence) the Water cards own the fluid
    side: main thread only, use `Fluid::Take`'s return value, integers to the sim. (`progression.contract-water`)
14. Header comments in this area are often stale ("no game code calls it yet", "nothing is gated yet"): trust
    function bodies and `code_refs`. (`progression.gotcha-stale-header-comments`)
15. Known flaky scenarios are listed with their pass rates: don't "fix" one without new evidence, and don't read one
    red run as a regression. Don't change a ruled design (ladder tiers, logistics, multiblocks, the magic split)
    without the user; the rulings are in the decision cards. (`progression.test-map-flags-and-flaky`,
    `progression.decision-ladder-tiers-components`, `progression.decision-logistics-multiblocks`)

When you learn something the cards lack or get wrong, `kb_propose` it before you report.
