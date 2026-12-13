---
id: ui-ux.gotcha-part-removal-paths
title: Breaking a part has two implementations (host and local), and Plot::remove has other callers
kind: gotcha
area: ui-ux
topics: [multiplayer, plots, refunds]
sources: ["src/space/hostserver.cpp:OnPartRequest", "src/space/buildtool.cpp:UpdateBreak", "src/space/buildtool.cpp:gBuildToolNetEdit", "src/engine/plots.cpp:Plot::remove", "#330", "#3289"]
paths: [src/space/hostserver.cpp, src/space/buildtool.cpp, src/space/main.cpp, src/engine/plots.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 e832bc73 kb-review
status: draft
---
The item refund for a broken part exists twice. Joined as a client, `gBuildToolNetEdit` (src/space/buildtool.cpp, assigned
in main.cpp only for the client role and null otherwise) sends the break to the host, whose `OnPartRequest` Remove branch
calls `Plot::remove`, refunds into the Remote's inventory and sends the inventory deltas. In single player and on a
listen host the hook is null, so `UpdateBreak` removes the part (`hitPlot->remove`) and refunds it itself. A change to what
breaking gives back must be made in BOTH places, or one machine silently diverges.

`Plot::remove` is also called by `buildtool.cpp` re-material (remove plus re-place for a recolour) and, per the proposal
(unverified on staging), farming.cpp, dungeontraps.cpp and machinemodels.cpp. A side effect you add inside `Plot::remove`
(a "drops with the part" list, say) therefore also fires on those removals, where no caller refunds or clears it, and
surfaces at the next real break. Enumerate the callers (`code_refs Plot::remove`; the index may undercount, grep
`->remove(` too) and decide per caller.
