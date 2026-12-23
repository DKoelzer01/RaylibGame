---
id: ui-ux.test-map-net-scenarios
title: "What selected net/* scenarios and the saves/* scenarios assert"
kind: test-map
area: ui-ux
topics: [multiplayer, saves, testing, scenarios]
sources: [tests/scenarios/net_team_store.cpp, tests/scenarios/net_join_late_spawn.cpp, tests/scenarios/net_late_join_lag.cpp, tests/scenarios/net_creative_fly.cpp, tests/scenarios/net_magic_state.cpp, tests/scenarios/net_remote_shot.cpp, tests/scenarios/net_belts.cpp, tests/scenarios/net_belt_edit.cpp, tests/scenarios/net_cache_power.cpp, tests/scenarios/net_alt_recipe.cpp, tests/scenarios/net_alchemy_phial.cpp, tests/scenarios/net_ruin_cache.cpp, tests/scenarios/net_skill_slot.cpp, tests/scenarios/saves_roundtrip.cpp, tests/scenarios/saves_golden.cpp, tests/scenarios/saves_migrate.cpp, tests/scenarios/saves_frame_jump.cpp, tests/scenarios/saves_server_player.cpp, tests/scenarios/frames_net_correction.cpp]
paths: [tests/scenarios]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
**The net pattern (most `net/*` scenarios):** `s.args = --host saves/scenario-<name>.sav --port <279xx>`, `s.realTime = true`, tags `multiplayer, net` (plus area tags on some). File-static `NetClient` objects (bob, carol, dave) connect to `127.0.0.1:<port>` in the game's own process. Steps wait for `WorldIdle()` and `Host_Listening()`. Without GNS the scenario makes ONE passing check `SKIP: not listening (a build without GameNetworkingSockets)` and every later step returns true: the test is `!Host_Listening()`. Use `Scenario_NotListening` (it fails on a GNS build); a few older files still pass there. Many end with `Net_SendFailures == 0`.

- `net/team-store` (#1886): each client holds only its team's store; research, map pins and the research queue reach teammates and a late joiner, not the other team; a hidden node is refused; `/team invite` + accept swaps the store within 2 s.
- `net/join-late-spawn` (#2256; `--time-scale 30`): after 20 s without input on a turning planet the server's and the client's player are within 1 m of the body-local spawn; again after a rejoin.
- `net/late-join-lag` (#347): two late joiners get every sync entry of a world with 3000 dig strokes, with 0 bad hashes; a dig made mid-sync is held then applied; prediction error under 0.5 m.
- `net/creative-fly`, `net/creative-fly-lag` (#1922): a creative flyer goes over 70 m; server within 0.05 m of the client's last step; error under 0.25 m.
- `net/magic-state` (#2400): sight, pool 62.5 and 3 studies reach bob within 3 s, are not resent, and come back after a rejoin.
- `net/remote-shot` (#1222): one `Fire` pays one arrow and hurts the hornhide; a shot in cooldown or at 10 m reach is refused and pays nothing.
- `net/belts` (#1735), `net/belt-edit` (#2054): the client's belt replica needs 0 resyncs and a drifted one asks for exactly 1 snapshot; BeltAdd/BeltRemove charge and refund conveyors; a run through a chest is refused.
- `net/cache-power` (#2181), `net/ruin-cache` (#2072): cache charge and lock views match the host; a crowbar vault opens only with a crowbar, once, and only the opener hears the result.
- `net/alt-recipe` (#2072): a team that has not found a recipe is refused (MachineAction 14). `net/alchemy-phial` (#2807): phials fill from and pour into an essence tank; mixing aspects is refused.
- `net/skill-slot` (#3377): a keystone slot with no station near is refused; beside a campfire the host slots it, the stat effect counts and bob hears it; a passive and an unlearnt keystone are refused; unslotting removes the effect.
- `net/skill-events` (#3907): walking pays a joined player Athletics XP (#5648); their death takes XP toward the next level and they hear it; a soft landing pays Athletics XP, a hard one or a second within 10 s does not.

**Saves** (none needs GNS):
- `saves/roundtrip` (#1881; tags `saves, world`): save, load, save: every file equal except player motion lines and `last_seen`.
- `saves/golden-load` (#1693; `saves`): every `tests/saves/v*/` loads with its facts (player spot, terrain strokes, chest items); no folder is a failure. `saves/golden-write` (`saves, local`) only produces one.
- `saves/migrate` (#1272; `factory, saves`): the ladder migration runs once; a second run changes nothing.
- `saves/frame-jump` (#2074; `saves, frames`; Planet): position and velocity survive a save in mid-jump to 1e-6.
- `saves/server-player` (#2157; `saves, net`; `--host`, no client): a `--host` server's own player, saved near the core, is back at the world's start after a load.

`frames/net-correction` (#1855; tags `frames, physics, planet, multiplayer`) is single-player: it applies a corrected state on the frame path, with no socket and no `NetClient`.
