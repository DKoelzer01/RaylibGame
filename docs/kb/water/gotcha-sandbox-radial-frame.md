---
id: water.gotcha-sandbox-radial-frame
title: Sandbox fluid scenarios lay out in the radial frame (up = normalize(feet)), not body-local +y
kind: gotcha
area: water
topics: [fluids, scenarios, sandbox, frames]
sources: [tests/scenarios/fluid_column_records.cpp, tests/scenarios/fluid_pour_pit.cpp, tests/scenarios/water_shore_dig.cpp, "#3502"]
paths: [tests/scenarios/fluid_column_records.cpp, tests/scenarios/fluid_pour_pit.cpp, tests/scenarios/water_shore_dig.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 af46558e kb-cards
status: draft
---
In the sandbox the player stands tens of km from the body centre (about 60 km at seed 42, near body-local (-51872, 28941, -8818)), so body-local +y is not up there: true up is `Vector3Normalize(feet)`, about (-0.86, 0.48, -0.15). A scenario that lays a pit, pour point or probes along body-local +y/-y puts the scene roughly 0.8 m down and 1.4 m sideways instead of straight down (#3502, fluid/pour-pit).

Copy the frame helper from `tests/scenarios/fluid_column_records.cpp`: state fields `feet`, `up`, `out`, `side`, with `up = normalize(feet)`, `out = normalize(cross(up, |up.y| < 0.9 ? {0,1,0} : {1,0,0}))`, `side = cross(up, out)`, and `at(along, depth, aside) = feet + along*out + aside*side - depth*up`.

`water/shore-dig` is a Planet scenario and already builds its radial frame from the surface direction, so it needs no fix.

**Not:** do not place sandbox scenes with body-local axes, and do not trust a pit that only "looks" tilted: check the frame first.
