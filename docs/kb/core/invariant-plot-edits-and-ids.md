---
id: core.invariant-plot-edits-and-ids
title: Part edits funnel through Plot::place/remove/retype; automatic plot ids are monotonic per PlotSet
kind: invariant
area: core
topics: [plots, invariants, identity]
sources: ["src/engine/plots.cpp:Plot::place", "src/engine/plots.cpp:Plot::remove", "src/engine/plots.cpp:Plot::retype", "src/engine/plots.cpp:PlotSet::createAt", "src/engine/plots.cpp:PlotSet::load", "src/space/hostserver.cpp:OnPartRequest", "src/engine/plots.cpp:Plot::moveDecor", "#3289"]
paths: [src/engine/plots.cpp, src/engine/plots.h, src/space/buildtool.cpp, src/space/hostserver.cpp, src/space/ruincache.cpp, src/space/laddermigrate.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 b5066816 kb-corecards-3893i review
status: draft
---
**Edits.** Plot::place, Plot::remove and Plot::retype (src/engine/plots.cpp) are the only part mutators, and each bumps Plot::version. A search of src finds no other write to a placed part's type, material, origin or orient in production code: Plot::remove itself sets the slot type to Count; the one other direct write (p.parts[hatch].material in src/space/stationvolumes.cpp) sits in a unit test. Callers include the build tool (Station_ToggleHatch, Dungeon_PullLever, Dungeon_UnlockVault re-place a part with a new material via RematerialPart: remove then place), Cache_Open (ruincache.cpp, remove then place), the ladder migration (retype), structures, traps and the host's part request (OnPartRequest: Remove calls plot->remove, Place goes through BuildTool_ApplyPart). PlotSet::load pushes dead slots straight into parts without bumping the version; live parts load through place. Belt runs bump the version separately (addRun, removeBelt). So a new write path must call these three, or version, the section ring and dirty tracking miss it.

**Ids.** The automatic allocators never reuse an id: plotFor(create) uses nextId, createAt and load raise nextId to id + 1, adopt takes nextId++, release does not lower it. Two limits: createAt accepts any id not currently present (a released id can be re-made), and save skips empty plots, so after a reload an unsaved plot's id can be issued again. Each Planetoid owns its own PlotSet counting from 1, so the same plot id occurs on several planetoids: key by (body, plot id). See progression.gotcha-contraption-plotid-keys.

**Moving furniture changes its index.** `Plot::moveDecor` (#3289) turns or nudges a part inside its cell in place (same index, version bumped). A move to another cell is `remove` then `placeFree`, so the part gets a new index: use the returned index (-1 = refused), never the old one.
