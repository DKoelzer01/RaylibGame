---
id: progression.filemap-space
title: Which game-side files hold progression
kind: filemap
area: progression
topics: [ladder, research, magic, ui, files]
sources: [src/space/research.h, src/space/researchgate.h, src/space/machineact.h, src/space/alchemy.h, src/space/belttool.h, src/space/recipebook.h, src/space/craftplan.h]
paths: [src/space/research.cpp, src/space/researchgate.cpp, src/space/machineact.cpp, src/space/alchemy.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 591525d98 kb-factcheck-3893
status: reviewed
---
All under `src/space/` (the game). Only the header comments were read for most of these.

| file | holds |
|---|---|
| `machineact.*` | player actions on a machine: direct in single player, a request when joined (`MachineAction`; anvil strikes and forge strokes go through `gForgeRequest`). The UI uses these, not `Factory::Insert` and friends. Codes include `kMachineActOpenCache` 13, `kMachineActChooseAlt` 14, `kMachineActAssemblerMode` 15, `kMachineActPickRecipe` 16, `kMachineActPhial` 17, `kMachineActToggleHatch` 18 |
| `research.*` | nodes, `ResearchState`, queue, team state |
| `researchgate.*` | the gate, milestones, tome gating, tier gate |
| `researchlabs.*` | labs driving the queue |
| `researchtab.*` | the research screen |
| `recipebook.*` | which recipes a player knows |
| `craftplan.*` | recursive hand crafting (pure) |
| `laddertasks.*` | tier tasks that watch the factory |
| `laddermigrate.*` | the one-time ladder save migration |
| `progression_test.*` | `--test-progression` walkthrough |
| `teamstore.*` | team-scoped store (research, blueprints) |
| `buildtool.*` | part placement, blueprints, multiblock ghost |
| `belttool.*` | laying thin belts |
| `beltmodels.*`, `machinemodels.*`, `rotationmodels.*`, `multiblockmodels.*`, `machinesounds.*` | how parts look and sound (shared with Lighting and Graphics, Art, Audio) |
| `waterworks.*` | `Waterworks_Update`: pumps take world water and send it down pipes to outlets and boiler tanks (`progression.contract-water`) |
| `magicmachines.*` | siphon steering, research table reach |
| `alchemy.*` | essence, pipe runs, phials, potions data |
| `mana.*`, `manafield.*` | mana kinds and algebra; ley nodes |
| `transmute.*` | transmutation rules |
| `ruincache.*`, `cacherewards.cpp` | opening a cache (UI/UX flow) and applying rewards |
| `tome.*`, `tometab.*`, `magic.*`, `magicdiscovery.*`, `potions.*` | UI/UX and Adventure's side of magic |

Every file in the table exists on staging (checked). Scenario owners (`tools/ci/scenario_owners.txt`): names starting `factory/`, `build/`, `machines/`, `research/`,
`magic/`, `skills/`, `craft/`, `farm/` are Progression's.
