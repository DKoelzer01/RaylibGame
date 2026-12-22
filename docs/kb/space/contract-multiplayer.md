---
id: space.contract-multiplayer
title: "Rockets and stations in multiplayer: what is and is not networked"
kind: contract
area: space
areas: [space, ui-ux]
topics: [multiplayer, network, rocket, station, hatch]
sources: [src/space/hostserver.cpp, src/engine/netproto.h:kNetProtocol, tools/ci/protocol_reservations.txt, src/engine/netid.h:NetKind, src/engine/world.cpp:advanceBodies, src/space/buildtool.cpp:Station_ToggleHatch, "#336", "#2358", "#2790"]
paths: [src/space/hostserver.cpp, src/engine/netproto.h, src/space/rocket.cpp, src/space/station.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 coordinator-15 fact-check
status: reviewed
---
**State on staging:** rocket flight and stations are not networked. hostserver.cpp calls nothing from `Rocket_*` and
only `Station_ToggleHatch` from the station code; netproto.h has no rocket or station message. A flying rocket and a
deployed station exist only in the process that flies them. Open: #336 (MP: vehicles, rockets and stations with
several players) and #2358 (MP phase 3 leftovers, networked rockets among them).

**What does cross the wire:**
- Bodies: the resolved system definition goes to joining players (`worldprofile.h`), and a client's world clock
  slews toward the server's in `advanceBodies` (#339), so orbits and spins agree.
- Ids: bodies and ring rocks have ids every peer computes alike; `NetKind::Vehicle` and `NetKind::Station` ids are
  allocated and reserved for when rockets are sent.
- Parts: rocket and station parts on a pad are ordinary plot parts and sync as part edits.
- Hatches: a joined player's toggle is machine action `kMachineActToggleHatch` = 18 (machineact.h); the host runs `Station_ToggleHatch(plot, part, &edits)`,
  broadcasts the edits, and refuses an interlocked airlock with "Interlocked: the other door of the lock is open".

**Rules from the network side (UI/UX and Adventure):** The current `kNetProtocol` is the `constexpr` in
`src/engine/netproto.h` and the highest reserved number is the last line of `tools/ci/protocol_reservations.txt` (the
hatch took 88, #1275; the number moves, so never trust one quoted in a card). A change to any
message reserves the next number in `tools/ci/protocol_reservations.txt` and adds a line to netproto.h's history
comment; a static check enforces the reservation. A protocol change is a manual-edit case, not a code_worker chunk.

**Space promises:** new part types are appended (`space.invariant-append-only-kinds`); anything a client must agree
on is derived from the world clock or sent, never from local frame time.

Time warp is whole-world today. Multiplayer ruling (user, 2026-12-11, #336): per vehicle only: a rocket in flight
warps its own trip along its orbit and the world stays at 1x (#309). Not built.

Do not: assume a client sees the host's rocket; call `Rocket_*` from server code (the state is the local player's,
`space.invariant-one-rocket`).
