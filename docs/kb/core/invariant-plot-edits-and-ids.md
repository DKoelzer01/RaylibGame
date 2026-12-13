---
id: core.invariant-plot-edits-and-ids
title: Part edits funnel through Plot::place/remove/retype; plot ids are never reused within a PlotSet
kind: invariant
area: core
topics: [plots, invariants, identity]
sources: ["src/engine/plots.cpp:Plot::place", "src/engine/plots.cpp:PlotSet::createAt", "src/space/buildtool.cpp:RematerialPart", "src/space/hostserver.cpp:OnPartRequest"]
paths: [src/engine/plots.cpp, src/space/buildtool.cpp, src/space/hostserver.cpp, src/space/ruincache.cpp, src/space/laddermigrate.cpp, src/engine/factory.cpp, src/space/stationvolumes.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 kb-layout-core-3893i-s2
status: draft
---
**Part edits funnel through place/remove/retype.** Plot::place, Plot::remove and Plot::retype (src/engine/plots.cpp) are the only functions that bump Plot::version for a part change, and every production part mutation goes through them: the build tool (plot.place for builds; RematerialPart does plot.remove + plot.place; Station_ToggleHatch and Dungeon_PullLever call RematerialPart - src/space/buildtool.cpp), Cache_Open (plot.remove + plot.place - src/space/ruincache.cpp), the ladder migration (plot.retype - src/space/laddermigrate.cpp), and the hostserver's MsgPartRequest (src/space/hostserver.cpp OnPartRequest: the Remove branch calls plot->remove; the Place branch calls BuildTool_ApplyPart, which places through the build tool). The only direct production write to a part field is inside Plot::remove itself (parts[idx].type = PartType::Count); the direct write in src/space/stationvolumes.cpp (p.parts[hatch].material = 0) is test-only. Save-load dead-slot pushes in PlotSet::load do not bump the version. Factory::Reset (src/engine/factory.cpp) clears sentVersions/sentFormed. Consequence: a dirty-part list appended by those three functions catches every part edit the factory can observe.

**Plot ids are never reused within a PlotSet.** PlotSet::createAt (src/engine/plots.cpp) refuses an id that already exists and hands out a monotonic nextId (nextId = max(nextId, id + 1)); PlotSet::load raises nextId to max+1 over the saved plots; PlotSet::adopt assigns plot->id = nextId++; PlotSet::release does not recycle ids. A plot's identity (body, plot id) is therefore stable for the life of the world, so caches keyed by (body, plot id) can never be confused by a later plot. Caveat: plot ids DO repeat across different planetoids (each planetoid numbers its plots from its own counter) - the key must always include the body. See progression.gotcha-contraption-plotid-keys.
