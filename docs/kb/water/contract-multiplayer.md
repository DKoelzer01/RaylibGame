---
id: water.contract-multiplayer
title: Water and multiplayer: fluids are not replicated
kind: contract
area: water
areas: [water, ui-ux]
topics: [multiplayer, netcode, fluids, server]
sources: [src/engine/fluid.cpp:Fluid::Update, src/engine/fluid.cpp:GpuInit, "#333", "#654", "#968", "docs/notes/architecture.md Fluids"]
paths: [src/engine/fluid.cpp, src/space/net.cpp, src/space/hostserver.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 fa7f157d water-session
status: reviewed
---
**Today (staging):** no file under `src/space/net*` or `src/space/hostserver*` uses `Fluid::` or `WaterField::`
(code_grep, 2026-12-04). Each process runs its own fluid simulation from its own terrain edits and inputs. A pour, a
take or a dam on one machine is not sent as fluid state. Multiplayer fluid is #333 (multiplayer fluid simulation on the
server), open, Backlog.

**What exists for it:**
- The CPU kernel (#654) so a headless server (no compute shaders) can step water: `Fluid::Update` falls back to it when
  `GpuInit()` fails.
- The parity requirement (`water.cpu-gpu-parity`), so a GPU client and a CPU server could agree; not exact yet (#968).
- Terrain edits are replicated by the netcode, and each side's `ApplyTerrainEdits` calls `Fluid::OnTerrainEdit`.

**What each side can rely on:**
- Netcode: `Fluid::` calls are local and main-thread; none blocks on the network.
- Water: nothing in the protocol depends on fluid state, so a fluid change needs no `kNetProtocol` bump today. A change
  that starts sending fluid state does (reserve the number in `tools/ci/protocol_reservations.txt`).

**Direction, not yet a plan:** #333's title gives it: the simulation runs on the server and active water is streamed
to clients. The owner's recommendation (2026-12-04, not ruled by the user): the server is authoritative and runs the
CPU kernel; `Take`, `Pour` and `AddSource` become requests the server answers (the amount gained comes from the
server); clients draw streamed bricks and do not step them. Not decided: the wire format (bricks or deltas), the
streaming radius, and how buckets, pumps and swimming read water between updates. A spec in this area starts with a
plan comment on #333 and the user's OK.

Do not: write a spec that assumes two clients see the same simulated water.
