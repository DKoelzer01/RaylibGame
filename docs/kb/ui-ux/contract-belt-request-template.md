---
id: ui-ux.contract-belt-request-template
title: The belt request is the template for a client-requested plot edit
kind: contract
area: ui-ux
topics: [multiplayer, plots, netproto]
sources: ["src/space/hostserver.cpp:OnBeltRequest", "src/space/hostserver.cpp:OnPartRequest", "src/space/netclient.cpp:NetClient_ApplyBeltEdit", "src/engine/netproto.cpp:IsBeltOp", "#2054"]
paths: [src/space/hostserver.cpp, src/space/netclient.cpp, src/engine/netproto.cpp, src/engine/netproto.h]
confidence: code-verified
supersedes: []
verified: 2026-12-10 e832bc73 kb-review
status: draft
---
A new client-requested plot operation (the proposal's example: free objects, #3289) mirrors four places the belt flow
(#2054) uses, and there is no other host-side belt logic:
1. **Wire:** `IsBeltOp` / `WriteBelt` / `ReadBelt` in src/engine/netproto.cpp; the plot id first, and a read refuses
   plot 0 for a belt op.
2. **Host handler:** `OnBeltRequest` (src/space/hostserver.cpp), dispatched from `OnPartRequest`, which returns after it.
   It is the one place that checks a request, and every refusal goes through `RefusePart(conn, seq, NetPartRefusal::X)`:
   NoPlot, NoPart, Reach (`InBuildReach`), Claim (`ClaimBlocks`), Blocked, Cost. Inventory changes are captured
   in a `before` map; the tail broadcasts the edit, spends a part token and sends `SendInventoryDeltas`.
3. **Client apply:** `NetClient_ApplyBeltEdit` (src/space/netclient.cpp), which refuses an edit with belt id 0.
4. **Protocol:** a new op changes the wire format: bump `kNetProtocol` (`core.recipe-new-part-type` step 5).
