# Structure planning stack (design, #3981 step 1)

This document is part of the structure planning stack design for #3981 step 1: the plan kinds and what
each one carries, the shared site stage that all kinds use, and, per kind, what can be reused from the existing
building code and what has to be written new.

## Preamble: scope and standing of the rulings

The planning stack described here stands under the user's rulings S1-S19 and G1-G7 (#3981, 2026-12-12;
docs/notes/decisions.md). Those rulings are decided: they are settled, and this design does not reopen any of
them. Every choice below is read through them.

An update stands on top: the user's 2026-12-13 ruling on where plans are generated (docs/notes/decisions.md,
"Structure planning stack", bullet "Where plans are generated (user, 2026-12-13 00:00 CST)"). Interactive plan
generation runs on the player's client (PR #4030): the model proposes a declarative plan (schema-checked,
grammar-masked) on the CPU first, on the GPU later if one is free; a deterministic checker rejects bad plans
(schema, support and structure rules, material counts, reachability, permissions); a failed plan is regenerated
or repaired up to a retry limit, then shown as a failure. The accepted plan becomes ordinary build commands the
host re-validates like any player's build, so only validated plans reach the world and the 20 Hz factory sim
stays deterministic. Background planning (an NPC planning offscreen) runs on the host CPU under a tick budget.
This replaces "inference is host-only in multiplayer" for interactive plans; the phase III planner machine calls
the same service. See section 4.

Building generator v2 (PR #3340) is merged on staging, so the code facts cited in this document, originally read
from branch pilot2-3244-buildgen, are on staging unless a citation is marked otherwise.

## 1. PlotPlan: one plain plan per kind

The centre of the design is a new plain struct, PlotPlan. It is one plain plan object per kind, and it is
serialisable and hashable. Hashability means operator== and a hash, in the same shape StructPlan already uses
(structplan.h:43). Five kinds share one site stage, one validation pass and one builder (S1).

- PlanKind {Building, Structure, Linear, MachineGroup, TerrainOrder}; the five kinds of plan.
- SiteMode {Surface, Embedded, Hanging, CaveWall, Underground} (#3980); how a plot sits against the ground.

The header carries what every kind needs before its payload is read. The fields are:

- kind: which of the five PlanKind values this plan is.
- id: a content hash of the plan, so a plan is identified by its contents.
- mode: the SiteMode it is to be built in.
- culture/era/size: the cultural, era and size descriptors for the plan.
- seed: the seed for all randomness in the plan, so building stays deterministic.
- clearAbove: metres cleared above the roof; 0 means off.
- author: player, NPC or machine; the quality order is G1-G7.

### Payload: one active per plan

Each plan has exactly one active payload, one per kind:

- building: a StructPlan as-is (structplan.h:24). The building kind keeps the existing plan struct unchanged.
- structure: SpStructure, carrying the footprint, form, material and decor.
- linear: SpLinear, carrying the path, width, grade, handoff (bridge, tunnel or none) and span class. The
  waypoints are double DVec3.
- machine group: SpMachineGroup, carrying the machines and their placement, belt/pipe routing, and power/water.
- terrain order: SpTerrainOrder, carrying the region box, the op (dig, flatten, strip-mine, tunnel or fill) and
  the depth.

All of the payloads are new except StructPlan, which the building kind already has.

### Text: no new save format

Text handling per kind:

- Building keeps its .sp format, via StructPlan_Write/Parse.
- The other kinds are line text in the one versioned plan format ruled in section 8 (Q2).

### Inputs today

There are three places input comes from today:

- (a) knobs: SiteBrief (structplan.h:72), the per-build input bundle.
- (b) hard-coded per-building room programs: StructPlan_RuleWriteV2 (structplan_rules.cpp:127).
- (c) random: seeded Hash/Unit/SpPick over style weights (structure_facts.txt).

PlotPlan carries all three as data. StructPlan_RuleWriteV2 becomes one planner, not the only one.

### Seam

The seam is StructPlan_BuildV2 (structplan_shell.cpp:692). Today it is RuleWriteV2 followed by a plan-driven
chain: Parse, Mass, LayoutV2, DoorsV2, BuildShellV2, PropsV2, ReliefV2, Wear, SpPad. After Parse, every step of
the chain takes const StructPlan&, so a new entry point

StructPlan_Generate(const StructPlan&, const SiteBrief&, unsigned seed, SpBuilt&, std::vector<SpIssue>&)

can skip RuleWriteV2. The change is XS. The call shape is PlanPlot(seed, site) -> plan -> Generate(plan), and
the same plan plus the same seed gives the same SpBuilt. The building seam is clean. The other four kinds have
no generator: each of them needs a new builder.

## 2. Shared site stage (round 3 first, #3980)

All five kinds go through one site stage. The stage is split in two: a read-only analysis, then edits, returned
as a TerrainEdit list (voxel.h:105 sphere/box carve/fill/unfill).

The interface is:

- Site_Analyze(Planetoid, Plot, SpBuilt, SiteMode) -> SiteReport{groundY, roofY, overheadBlocked (terrain above
  roof within footprint+margin), maxSlope, waterCells, suggested mode};
- Site_Edits(SiteReport, Plot, SiteMode, float clearAbove) -> SiteEdits{TerrainEdits in plot body coords};

The caller queues the edits; the stage never writes.

### The depot-outcrop case (#3980)

The steampunk depot capture (#3980) shows the case: a rocky outcrop intersects a surface building. The building
cuts through the outcrop correctly, but the outcrop's top is left sitting on the roof. In surface site mode the
terrain above the roof is cleared within the clearAbove height, inside the footprint plus a margin, after the
footprint and shell are decided and before parts are placed, so no natural terrain intersects the building.

clearAbove is a per-roof-type flag with a height. The clearAbove header field (section 1) and the Site_Edits
clearAbove float parameter above are two views of one per-roof-type table lookup (roof type -> clearAbove flag
and height). Open question 1 is decided (section 8): clearAbove is a per-style field, and the per-roof-type table holds the defaults, stored in data.

Vaults and factories built into the side of a mountain have clearAbove off: they do not cut a giant box above
their roof. Buildings out in an open area have it on.

| Site mode  | clearAbove | Why |
| ---------- | ---------- | --- |
| surface    | on         | per-roof-type flag and height |
| embedded   | off        | cut in, keep the overburden |
| hanging    | off        | hangs from an overhang |
| cave wall  | off        | cut into a cave wall |
| underground| off        | fully underground ruin |

The suggested mode for the outcrop case is surface.

### Slopes, foundations and ground (user ruling 2026-12-12, #3979)

Slopes and foundations depend on the building's age and size:

- Small, primitive structures avoid slopes: the site check rejects them.
- Larger old builds clear the area and fortify embankments (cut, fill, retaining walls).
- Newer structures use foundation pads, pier and beam and similar.

This replaces the single "pad or fill" question: the hall-crater and short-pillar artifacts of #3979 are fixed per era, not with one rule.

Ground material: the surface (grass, sand, snow, ...) is relaid in all biomes, and buildings get a proper floor inside instead of dirt.

### Wiring

BuildSite (src/space/structures.cpp:1049) already makes the plot parts and one TerrainEdit snapshot (#1778): the
pad cuts floor+0.5..+2 m over footprint+1 m (#164), interior air, doorway cuts and mound fills. The site stage
joins the same snapshot, so saves and replication are unchanged.
- Blueprints (all kinds): plan -> Blueprint_Place ghosts (blueprint.h) -> built from stock. Blueprint_UpdateGhosts:
  one ghost within kGhostReach 8 m per step (~4/s, "later: drones"). Ghosts save with the world.

## 3. Per-kind reuse vs new

The rulings S1-S19 and G1-G7 are decided, so each entry below only says what exists today and what has to be
written new for that kind.

- Building: the v2 chain is reused. New: clearAbove, Generate(plan), text I/O.
- Structure (towers, walls, monuments): a new generator. It reuses the shell parts (Column, Wall), the
  BuildingStyle palette and ValidateParts-style checks.
- Linear (roads, bridges, pipes, rails, power lines): a new path builder. It reuses TerrainEdit grading and
  StructPlan_Wear. Roads are graded (cut/fill, switchbacks, tier surface) and hand off to bridges/tunnels;
  bridges pick a form by span and era; dams hold real water, within the fluid-sim constraints recorded in section 8
  (docs/notes/water-dams-reservoirs.md, staging, PR #3995). World roads:
  worldgen lays them between towns by history, and older ones are worn (S).
- Machine group: new siting, placement and routing. It reuses factory machine-group placement (staging) and the
  belt/conduit rules (belttool.h: Conduit_CheckPlace). Production lines come later (S).
- Terrain order: reuses TerrainTool (terraintool.h: dig yield, TerrainTool_PlaceCost filler 2/m^3). Orders cost
  labour and yield materials: dug material and ores go to colony storage, and fill draws from storage (S). The
  labour is colonists early, then drones, excavators and tunnel borers.

## 4. Who plans (G1-G7)

The G1-G7 rulings decide who is allowed to plan a structure. In phase I, designed plans come only via NPCs: the
model is reached only through them. The ruling #3199 describes the model as a builder NPC that designs a
blueprint from an instruction, chosen best-of-N. On top of that, phase I also carries non-AI marked orders: the
player marks a TerrainOrder directly, for flatten, dig and clear work. Those orders involve no model and no NPC.

Phase II changes the worker, not the planner. Drones build blueprints; they plan nothing.

Phase III introduces a planner machine that plans without NPCs. It is limited by a compute budget, which is the
storage network's compute plus energy. Its layouts are plain ones (S: deliberately simple, preferring player
blueprints; the machine "doesn't replace human ingenuity").

The quality order is fixed: player blueprints beat skilled NPCs, which beat the planner machine. A player
design wins on everything but effort.

Roles are colony job kinds from #3181, not a separate system. Builders design non-tech plans and build every
plan. Engineers design tech and install machines. Artificers design magic structures and works, and enchant
(the user named artificer on 2026-12-12, #3181 comment). Per the corrected Q8 ruling (section 8), artificer magic also does ordinary terrain work orders (dig, flatten, tunnel, raise) as a short ritual paid with mana and charged items instead of colonist labour, yielding less or no material, and makes unique shapes labour cannot: floating platforms, living-stone bridges, self-repairing walls.

The #3181 mapping ties the planning roles to the job kinds: job kind = (plan kind x role). There is no code yet
(backlog), and work priorities come from the picker (#3089). Two interfaces sit on top of the jobs. The planner
interface decides who writes the PlotPlan: an NPC job (I), player marking, or a machine (III). The builder
interface is building ghosts from colony storage (#3198).

Skill and style traits shape the quality within a role. Skill raises the best-of-N count and the repair rate.
Style reweights the features and forms lists (SpPick).

Where plans are generated (user, 2026-12-13, PR #4030): interactive planning runs on the player's client, not
the host; planning with an NPC behaves like dialogue. The checker, the retry limit, the host re-validation of the
accepted plan, the tick-budgeted background planning and the phase III planner machine calling the same service
are as described in the Preamble update.

## 5. Validation, saves, claim-based MP, verification

Validation has three levels. At plan time, StructPlan_CheckPlan and SpLimits (structplan.h:45) check the plan.
Once something is built, StructPlan_Validate and ValidateParts check it against the V5 budget. At the site,
Site_Analyze produces its report, followed by a claim check. The new kinds need per-kind checkers, covering
path continuity, grade and span.

Claims (S) decide who may act. A player's own claim is always yes. Another player's or team's claim needs per-request approval: a request touching another team's claim sends that team a prompt with the ghost preview; any member with build rights approves or declines; it times out to declined; teams can also set standing rules (e.g. allies may build roads through our land, section 8 Q6).
Unclaimed land is open. The host validates the claim and runs the result.

Saves keep the existing formats. The .sp text stays as it is. Ghosts save with the world. Terrain and plot
edits use the existing plot/site edits. The new kinds' plan text uses the versioned format of Q2 (section 8),
which is the one format-level addition (a new save format for plans, not a change to existing saves).

MP is claim-based and authority-only, following the pattern at structures.cpp:1587.

Verification is described here in prose only; no test code belongs in this document. Unit tests would follow
the StructShell.Skeleton style (structplan_shell.cpp:729). A round-trip would use Write->Parse->operator==, and
determinism would be checked by confirming that the same plan plus seed produces an equal SpBuilt. The site
stage would be tested on synthetic terrain: clearAbove removes an outcrop, while Embedded keeps the
overburden. Scripted-backend prompts would use RAYLIBGAME_LLM_SCRIPTED_FILE. Headless scenarios would cover
the wider flows.

## 6. Prompt phase (text -> intent + layout hints)

The prompt phase turns player text into a plan. The flow starts with player text going to the interactive
Llm_Submit, which runs on the player's client (llm.h: async; Llm_Pump runs on the main thread per frame; the result is Ok/Timeout/Failed/Off).
The reply is grammar-constrained JSON, in staging at src/engine/llm/: AiGrammar_Compile, AiJson_Parse and
AiSchema_Load/Validate, with a fallback field, following the Ai_ValidateTradeReply pattern. The model returns
intent plus layout hints: room tags, sizes, form, material and features. Rules then correct every hint against
SpLimits and the style weights, and do the final geometry (S: the model writes intent and hints; rules correct;
the rule writer works without the model). If the call times out, fails or is off, or the JSON is invalid,
the fallback is RuleWriteV2.

Per the user's 2026-12-13 ruling (PR #4030), interactive plan generation runs on the player's client (the model
proposes a declarative plan there, checked by the deterministic checker); background planning and other
non-interactive callers still run on the host CPU. The backends are RAYLIBGAME_LLM_SCRIPTED_FILE
and RAYLIBGAME_LLM_DEV_BACKEND. The prerequisites are the LLM runtime coordinator-3's work (epic 156), and
step 9 (#3126) and #3598 must come first.

## 7. Build order (sizes)

1. Site stage + clearAbove (#3980), M. This comes first in round 3.
2. PlotPlan Building + Generate entry + text I/O, S.
3. TerrainOrder + work-order plumbing (#3181), M.
4. Roads, L; bridges, M; dams, M.
5. Machine groups, M; production lines, L.
6. Structure, M.
7. Phase I NPC planner jobs (#3199), M.
8. Prompt phase, M. This comes after #3126 and #3598.
9. Phase II drone building, S.
10. Phase III planner machine, L; world roads, L.

## 8. Decisions and open items

The user answered the eight open questions on 2026-12-12 (#3981 comments; the Q8 correction replaces the earlier Q8 answer). The rulings:

1. Q1 clearAbove height per roof kind: a per-style field, with per-roof-type defaults stored in data.
2. Q2 plan text: one versioned format for all kinds, with a kind header: `plan v1 <kind> <mode>`. Kind tokens: building, structure, linear, machine-group, terrain-order. Mode tokens: surface, embedded, hanging, cave-wall, underground.
3. Q3 TerrainOrder bulk yield rates and storage caps: GUESS values kept in data files.
4. Q4 bridge form table by span/era: drafted by a delegate; still to be reviewed.
5. Q5 planner-machine compute numbers (storage compute per plan, energy): GUESS values kept in data files.
6. Q6 claim permission: per-request approval. A request touching another team's claim sends that team a prompt with the ghost preview; any member with build rights approves or declines; it times out to declined. Teams can also set standing rules (e.g. allies may build roads through our land).
7. Q7 road surface tiers per era/tier (corrected ruling, 2026-12-12, which replaces the earlier GUESS answer): bridge and road wear and speed values live in a data table by era and tier under resources/data, not flat GUESS values. Proposed table shape, not ruled: one row per (era, tier) with speed and wear columns.
8. Q8 artificer scope (corrected ruling, which replaces the earlier answer): both. Artificer magic works (1) do ordinary terrain work orders (dig, flatten, tunnel, raise) as a short ritual paid with mana and charged items instead of colonist labour, yielding less or no material (the earth is moved, not mined), with bigger works needing a more skilled artificer; and (2) make unique shapes labour can't: floating platforms, living-stone bridges, self-repairing walls.

### Still open

- Reservoir cap value (GUESS): the maximum reservoir volume a dam plan may hold; the cap value goes in data.

The dam facts from docs/notes/water-dams-reservoirs.md (staging, PR #3995) are constraints on the dam plan, not design decisions:

1. A reservoir is capped by what the CPU fluid sim can hold: a 200x200x10 m lake is ~7,500 bricks and must settle off the tick list (about 100 awake bricks fit the 25 ms tick).
2. A dam edit is not instant: a ~1350-brick edit drains at 4 bricks per step (big edits) or 24 (small), so building a dam is staged, and opening a gate mid-fill risks lockstep divergence (no tick stamp on commands).
3. No gate, spillway or turbine part exists: a spillway is a lowest-crest gap, overflow emerges; a turbine can read Fluid::FlowAt later.
4. Site reach is 256 m per fluid site.
