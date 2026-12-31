---
id: water.contract-multiplayer
title: "Water and multiplayer: lockstep is ruled, not yet wired"
kind: contract
area: water
areas: [water, ui-ux]
topics: [multiplayer, netcode, fluids, server]
sources: ["docs/notes/decisions.md:1466", src/engine/fluid.cpp:Fluid::NoteStamp, src/engine/fluid.cpp:Fluid::StepToTick, src/engine/netproto.h, src/space/hostserver.cpp:HostFluidFoci, "#333"]
paths: [src/engine/fluid.cpp, src/engine/fluid.h, src/engine/netproto.h, src/space/netclient.cpp, src/space/hostserver.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 kbpilot fact-check
status: draft
---
**Today (staging):** clients do not share water. `netclient.cpp` and `hostserver.cpp` send and handle no fluid
message; each process steps its own water. Terrain edits are replicated, and `ApplyTerrainEdits` calls
`Fluid::OnTerrainEdit`. A pour or take on one machine is not sent.

**Built, not wired:** `Fluid::StateHash`; the stamp clock (`LockstepTick`, `StepToTick`, `NoteStamp`); `Capture` /
`Restore`; messages FluidStamp, FluidMismatch, FluidResyncWant, FluidState, FluidAction and `MsgTerrainEdit.fluidTick`
(netproto only). The host's focus source (`HostFluidFoci`) is live, for far-skip. The lockstep tick grid runs only with
`RAYLIBGAME_FLUID_LOCKSTEP`.

**Ruled (user 2026-12-12; decisions.md:1466-1473), the unwired part not built:**
- deterministic lockstep, not host streaming: every machine runs the same water from the same tick-stamped actions
  (Take, Pour, sources, pumps); input delay 4 ticks (100 ms); state hash every 40 ticks; resync from a host snapshot;
- a machine that can't keep up is resynced up to 3 times a minute, then removed; no lite-water mode;
- far-skip and quiet bricks stay on, with the same choices on every machine;
- the factory stays host-run; wheel and pump effects reach water as host actions;
- between stamps a joined client runs on its own clock and does not stall (decisions.md:1597).

decisions.md:683 and the #333 title (server-authoritative, streamed bricks) are older and replaced.

**Protocol:** a change to a fluid message, or to what `StateHash` returns, needs a protocol file,
`src/engine/protocol/<issue>-<slug>.txt` (`core.versioned-numbers`).

Do not: design host-streamed water, or assume two clients see the same water today.
