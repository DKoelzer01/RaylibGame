---
id: water.gotcha-sandbox-radial-frame
title: Sandbox fluid scenarios lay out in the radial frame (up = normalize(feet)), not body-local +y
kind: gotcha
area: water
topics: [fluids, scenarios, sandbox, frames]
sources: [tests/scenarios/fluid_column_records.cpp, tests/scenarios/fluid_pour_pit.cpp, tests/scenarios/water_shore_dig.cpp, "#3502", src/engine/plots.cpp:PlotSet::createAt, src/engine/plots.cpp:Plot::toBody, tests/scenarios/fluid_stream_draw.cpp, tests/scenarios/fluid_flow_meter.cpp]
paths: [tests/scenarios/fluid_column_records.cpp, tests/scenarios/fluid_pour_pit.cpp, tests/scenarios/water_shore_dig.cpp, src/engine/plots.cpp, tests/scenarios/fluid_stream_draw.cpp, tests/scenarios/fluid_flow_meter.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1d40db8b kb-factcheck-water1-3893
status: draft
---
In the sandbox the player stands tens of km from the body centre (about 60 km at seed 42, near body-local (-51872, 28941, -8818)), so body-local +y is not up there: true up is `Vector3Normalize(feet)`, about (-0.86, 0.48, -0.15). A scenario that lays a pit, pour point or probes along body-local +y/-y tilts the scene: a 1.6 m offset along -y is only about 0.8 m down and 1.4 m sideways (#3502, found in fluid/pour-pit, which now uses the radial frame).

Copy the frame helper from `tests/scenarios/fluid_column_records.cpp`: state fields `feet`, `up`, `out`, `side`, with `up = normalize(feet)`, `out = normalize(cross(up, |up.y| < 0.9 ? {0,1,0} : {1,0,0}))`, `side = cross(up, out)`, and `at(along, depth, aside) = feet + along*out + aside*side - depth*up`.

`water/shore-dig` is a Planet scenario and already builds its radial frame from the surface direction, so it needs no fix.

Plot-based scenes need no manual helper: `PlotSet::createAt` (plots.cpp) sets `up = normalize(feet)` (body-local = radial up), with no `facing` given `east = normalize(cross({0,1,0}, up))` ({1,0,0} if that is near zero), `north = cross(up, east)`, and `Plot::toBody(p)` = origin + east*p.x + up*p.y + north*p.z, so a plot's y-axis IS radial up. A scene laid out through plotFor(feet)/cellAt/toBody/place is surface-aligned; the camera up `normalize(toBody({0,1,0}) - toBody({0,0,0}))` is radial up. Precedents: `tests/scenarios/fluid_stream_draw.cpp`, `tests/scenarios/fluid_flow_meter.cpp`. The #3502 tilt does not apply to plot-based scenes; the manual helper above is for scenes placed directly on body-local axes.

**Not:** do not place sandbox scenes with body-local axes, and do not trust a pit that only "looks" tilted: check the frame first.
