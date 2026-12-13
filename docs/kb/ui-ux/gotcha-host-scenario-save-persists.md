---
id: ui-ux.gotcha-host-scenario-save-persists
title: --host scenarios keep their world save in the CWD saves/ folder across runs
kind: gotcha
area: ui-ux
topics: [scenarios, multiplayer]
sources: ["src/space/scenario.cpp:Scenario_Setup", "src/space/main.cpp (--host block)", "src/space/animals.cpp:Animals_Save", "src/space/animals.cpp:Animals_SegmentHit", "#3535"]
paths: [src/space/main.cpp, src/space/scenario.cpp, src/space/animals.cpp]
confidence: doc-derived
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
Symptom: a --host scenario sees animals and player records of the previous run (net/remote-shot failed 6 of 20 runner runs,
#3535). Cause: `Scenario_Setup` points the world save at the run's scratch dir, but the `--host` block in main.cpp runs after
it and overrides the path with the CWD-relative `saves/scenario-<name>.sav`, loading it if present; `Host_SaveOnShutdown`
writes it at exit, and the runner keeps CWD `saves/` between runs. `Animals_Save` keeps every non-cave species, so a spawned
test dummy survives. A stale animal can take a hit meant for the dummy: `Animals_SegmentHit` takes the nearest creature on
the segment (earlier index wins ties, loaded animals first) and `RemoteShotEvent` counts any creature hit.
Do: a scenario that spawns a creature first despawns stale copies of that species (`Animals_SpeciesOf`, `Animals_NetId`,
`Animals_Despawn`, iterating backwards). (Order of the two path assignments was read by a triage delegate, not re-checked.)
