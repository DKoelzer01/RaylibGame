---
id: ui-ux.contract-vitals-authority
title: A joined client's survival numbers are the host's: periodic MsgVitals overwrite them
kind: contract
area: ui-ux
topics: ["multiplayer", "survival", "netproto"]
sources: ["src/space/hostserver.cpp:SendVitals", "src/space/hostserver.cpp:kVitalsEvery", "src/space/netclient.cpp:OnMessage", "#4021", "#3910"]
paths: ["src/space/hostserver.cpp", "src/space/netclient.cpp"]
confidence: code-verified
supersedes: []
verified: 2026-12-13 8d1bcd14 UI/UX
status: draft
---

**The host is the only survival timer for a joined player.** The host steps each remote's SurvivalState
from its inputs, and `SendVitals` (src/space/hostserver.cpp) fills a `MsgVitals` from each joined remote's
`survival` and sends it to that peer every `kVitalsEvery` sim steps (hostserver.cpp).

**The client overwrites, it does not predict.** `OnMessage`'s `NetMsg::Vitals` case (src/space/netclient.cpp):
after the `State::Joined` guard it records the mirror (`c.vitals`, `++c.vitalsMsgs` — these run for
in-process test clients too, ui-ux.gotcha-inprocess-clients), then behind `gNetRole == NetRole::Client`
overwrites `LocalSession().survival` (health, food, oxygen, power, temperature, the flag bits, deaths)
with the server's values.

**Consequence:** any health change a joined client computes itself (a status DoT stepped in its local
combat code, say) is invisible once the next MsgVitals lands — the client-side part of a hit is only the
feel: `sv.lastHitAt`/`lastHitStrength`, `NetClient_ApplyHitStatus` (#4021), damage numbers and hit fx.
Damage-over-time parity for joined players must be computed on the host's authoritative copy.

**Scenario assertion:** wait on the client mirror — `S.bob.vitalsMsgs > 0` and `S.bob.vitals.health`
below the starting health — never on the remote's Player on the host (#3910). The hit itself rides
MsgDamage: ui-ux.contract-msg-damage.
