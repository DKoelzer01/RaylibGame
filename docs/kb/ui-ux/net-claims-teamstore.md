---
id: ui-ux.net-claims-teamstore
title: Teams' land claims and the team store (team-scoped progression)
kind: subsystem
area: ui-ux
topics: [multiplayer, teams, claims, progression, saves]
sources: [src/space/claims.h, src/space/teamstore.h, src/space/netclient.cpp:OnMessage, tests/scenarios/net_team_store.cpp, "#343", "#604", "#1886", "#338"]
paths: [src/space/claims.h, src/space/claims.cpp, src/space/teamstore.h, src/space/teamstore.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
**Claims (`claims.h`, #343, #604)** belong to teams. A team claims land by placing a claim banner (four tiers: 100, 200, 400, 800 m across); breaking the banner unclaims. Ops keep `/claim` commands (radius `kClaimRadius = 50` m). A claim is an upright cylinder: a radius around a body-local centre, `kClaimHalfHeight = 128` m up and down.

- Budget: `Claims_Budget` = 1 + 2 for each body the team has reached.
- Decay: a claim lapses after `kClaimDecaySeconds` (14 days) with no member online. `lastSeen` is wall time, so `Claims_LoadDone` measures the downtime at load (now minus the newest saved `lastSeen`) and `Claims_Update` shifts the loaded claims by it, so hours not hosted do not count (#3553). Graves (`ownerSeen`, `combat.cpp:Combat_UpdateGraveOwners`) use wall time with no such shift.
- Inside another team's claim the server refuses terrain edits, placing or removing parts, opening chests and machines, felling, farmland, beds and animal actions. Allies (`Claims_SetAlly`) and ops are let through: `hostserver.cpp:ClaimBlocks` (`Claims_Allows` covers team and allies).
- Lookup `Claims_At(body, local)`; `Claims_Make`; save lines through `Claims_Save` / `Claims_LoadLine`; `Claims_Version`.
- Clients get a mirror (`ClaimView`) in the `Claims` message (`NetMsg` 41): `Claims_SetMirror`, `Claims_Mirror`, drawn by `Claims_DrawBorder`.
- Self test `game.exe --test-claims` (`Claims_SelfTest`), also `--test-net-claims`.

A new world-changing request must ask `ClaimBlocks` on the server like the existing ones; spells do (`Host_SpellClaimBlocks`).

**Team store (`teamstore.h`, #1886)** holds the progression a late joiner needs, one store per team: research, the explored map, the blueprint library, shared map pins and alternate recipes.

- Server: `TeamStore_Text(team)` is `section <name>` ... `section_end` blocks; empty sections are left out.
- Client: `TeamStore_ApplyFromHost(team, text)` / `TeamStore_SetText`. A known section that is absent is cleared; the map is only ever added to; unknown sections are skipped. `TeamStore_LocalTeam()` is 0 offline, on a host, or before joining.
- Save: `team_<section> <id>` ... `team_<section>_end` beside the team record (`TeamStore_SaveTeam`, called from the teams' save; `TeamStore_LoadLine`). Map tiles stay in the quest block (`team_tiles`, #338).
- Tests: unit tests in `teamstore.cpp`, scenario `net/team-store`.
- Milestone latches travel in the `research` section: `ResearchState::Text` writes one `milestone <tier> <line> [fields]` line per latched `milestoneDone` entry and `FromText` reads them back, so a host-side latch reaches clients and late joiners with no new message.
- Send cadence: `StepTeamQuests` sends a changed store at most every `kTeamStoreEvery` (5 s); a member's change (map pin, research queue) goes at the next tick (`SendUrgentTeamStores`). An unchanged store is not resent.
- The client applies the store only when `gNetRole == NetRole::Client`, replacing its research. So do not change team research or milestone state on a client: the host's next changed store overwrites it (#3770).

New team-scoped state: add a section to the store (it then saves and reaches late joiners) instead of a new message and save block. Rulings: `ui-ux.decision-multiplayer`.
