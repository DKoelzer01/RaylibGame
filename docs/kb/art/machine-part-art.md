---
id: art.machine-part-art
title: How a plot part picks and places its .glb (ids, states, mirrors, live details, looks)
kind: subsystem
area: art
topics: [machines, parts, plots, models-txt, factory, multiblock]
sources: [src/space/machinemodels.cpp:Machines_SubmitArt, src/space/machinemodels.cpp:PartArt, src/space/machinemodels.cpp:Machines_PartArtId, src/space/machinemodels.cpp:SpotsOf, src/space/machinemodels.cpp:SpotModel, src/space/machinemodels.cpp:SubmitAdapters, src/space/machinemodels.cpp:LookPose, src/space/machinemodels.cpp:MachineLook_Emissive, src/space/machinemodels.h:MachineLook, resources/data/models.txt, "#2465", "#2558", "#2672", "#2773"]
paths: [src/space/machinemodels.cpp, src/space/machinemodels.h, resources/data/models.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 e4296734 art-verify
status: draft
---
**Which id** (`PartArt(const Part&)`, tried in this order):
1. Shapes (`IsShape`) never have a model.
2. A multiblock part, or a machine with `material > 0` (a tiered variant): `part:<PartItem(p)>`. A multiblock part
   with no such model draws its code model (no shared fallback: each casing material is its own look); a tiered
   variant falls through to its family's base model.
3. State models: a lever with material 1 is `part:lever_pulled`; a locked gate `part:gate_vault`; a portcullis
   `part:gate_portcullis`. A missing state model draws the code model, not the base state's.
4. Else `Machines_PartArtId(type)`: `part:<PartCostItem(type)>`, except world-placed parts named outright:
   `part:meteorite`, `part:ruin_cache`, `part:pressure_plate`, `part:gas_vent`, `part:lever`.
   So the key is the part's **item id**, e.g. `part:electric_furnace` for the furnace.

**Where** (`Machines_SubmitArt`): plots within 500 m of the camera, spots within 96 m. `SpotModel` maps the spot
frame (x east, y up, z north, origin on the footprint's floor centre) to render space. An open hatch or airlock
(`HatchOpen`) is not drawn.
- Machines (`IsMachine`): `placement`, then a yaw from the part's front, then a **z mirror** (the plot frame is
  left-handed). Machines only yaw.
- Other parts: the part's full `Orientation` about its footprint centre, with an **x mirror**. See `art.gotcha-plot-mirror`.

**What stays in code over the model:** moving and glowing bits (`DrawLive`: door glow, embers, drums, drill
strings, screens), turning parts (`src/space/rotationmodels.cpp`), multiblock lamps (`src/space/multiblockmodels.cpp`),
smoke points. See `art.gotcha-code-overlays`.

**Extras drawn here:** `attach` adapters (`SubmitAdapters`: both parts must be drawn by models; one adapter per
rule), the anvil's workpiece (`SubmitWorkpiece`, `workpiece:<shape>`, material "metal" tinted), belt chutes
(`SubmitBeltPorts`, `port:belt`) and shaft bearings (`SubmitShaftPorts`, `port:shaft`); both ports are drawn on
code-drawn machines too. `port:pipe` and `port:cable` have models.txt lines and no draw call (#2559). Test counters:
`Machines_AdaptersDrawn`, `Machines_WorkpiecesDrawn`, `Machines_PortsDrawn`, `Machines_ShaftPortsDrawn`.

**Machine looks (#2773).** For machines, `MachineLook` = Working, else Unpowered, else Blocked (stalled), else Idle
(`MachineLook_Of`). The model plays the clip named `working`, `blocked`, `unpowered` or `idle` if it has one
(or a `clip <look> <name>` line), crossfaded over `kMachineLookBlendS` = 0.3 s. `ArtTint::emissive` = 1.0 working,
0.3 idle, 0 unpowered, 0.3 to 1.0 pulsing at 1.5 Hz blocked (GUESS values, #2479). A material named `mana_glow`
takes the mana kind's colour (`GlowKind`: only the mana siphon has one). A joined client sees Working and Idle only
(stalls are not replicated). `Machines_TestLook(look)` forces a look in tests.
