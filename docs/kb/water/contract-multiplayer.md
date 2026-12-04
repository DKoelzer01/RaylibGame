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
verified: 2026-12-04 6d75b96e water-verify
status: draft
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

**Not decided (ask the Water and UI/UX sessions):** what would replicate (commands, bricks or snapshots), who is
authoritative for `Take`, and how gameplay that reads water (buckets, pumps, swimming) stays consistent across clients.

Do not: write a spec that assumes two clients see the same simulated water.
