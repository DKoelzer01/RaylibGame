---
id: water.decision-fluid-rulings
title: "Fluid rulings of 2026-11-27/28: gravity, drying, pressure option A, column flow"
kind: decision
area: water
topics: [fluids, gravity, pressure, evaporation, column-flow]
sources: ["docs/notes/decisions.md Rulings recorded 2026-11-27 (Fluids)", "docs/notes/decisions.md Water: column-pair water flow", "#1942", "#1944", "#1898", "#2291"]
paths: []
confidence: doc-derived
supersedes: [water.decision-gravity-pressure, water.decision-drying, water.decision-column-flow]
verified: 2026-12-22 1d40db8b kb-factcheck-3893
status: reviewed
---
Fluids scale by the body's g (#1942); drying keeps 1 mm per 20 s under 5 cm and pools never dry (#1944); pressure is the option A pass (#1898): docs/notes/decisions.md, "Rulings recorded 2026-11-27", Fluids. Cards: `water.gravity-scale-terra-exact`, `water.fluid-step`, `water.switch-fluid-pressure`. Films also evaporate below a set depth since the 2026-12-12 ruling (#3681; `water.switch-film-evap`).
Column-pair flow is on by default (#2291; user 2026-11-28 per the comment in src/engine/fluidkernel.h): docs/notes/decisions.md "Water: column-pair water flow". Card: `water.switch-fluid-columns`.
