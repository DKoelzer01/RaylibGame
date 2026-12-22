---
id: tools-and-ci.recipe-new-net-scenario
title: "Recipe: add a multiplayer scenario (one file, tests/scenarios/net_<topic>.cpp)"
kind: recipe
area: tools-and-ci
topics: [scenarios, netcode, testing]
sources: ["tests/scenarios/net_remote_shot.cpp", "tests/scenarios/net_torch_methane.cpp", "src/space/scenario.cpp:Scenario_NotListening", ".github/workflows/selfhosted.yml", "kb proposal 1965"]
paths: [tests/scenarios, tools/ci/scenario_owners.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1fd2e919 kb-tools-5
status: draft
---
A multiplayer scenario is one .cpp directly under tests/scenarios (there is no net/ subfolder). CMake globs it, so no build edit. Start from net_remote_shot.cpp:

1. `SCENARIO("net/<topic>")`; `s.tags = { "multiplayer", "net" }` (tag:net is in the self-hosted part 2 list); `s.world = ScenarioWorld::Sandbox`.
2. `s.args = { "--host", "saves/scenario-net-<topic>.sav", "--port", std::to_string(kPort), "--day" }`. Pick an unused kPort: tools-and-ci.gotcha-net-scenario-port. The save outlives the run, so a rerun finds the client's old record: assert counts as differences from a value read before giving items.
3. `s.realTime = true` (step deadlines then count the lesser of sim and wall time), and pace client polling with the file's own `RealTime()` helper (one frame per 1/60 s wall): a client polled thousands of times a second floods the host.
4. Join: `NetClient_Connect(S.bob, "127.0.0.1:<port>", "bob")`, then `NetClient_Update(S.bob)` every step. Drive the client with `NetClient_SetLoadout` / `NetClient_Fire`; assert on the host with `Host_TestGive`, `Host_ItemCount`, `Host_HeldItem`, `Host_FiresMade`, `Host_FireRefusal`.
5. In the first step, `if (!Host_Listening()) { Scenario_NotListening(c); S.skip = true; return true; }` and open each later step with `if (S.skip) return true;`. Scenario_NotListening fails the run when the build has GameNetworkingSockets and records a skip when it does not. A build without it therefore passes without testing anything: tools-and-ci.gotcha-net-skip-fast-pass.

Owner: the `net/` prefix already has a rule in tools/ci/scenario_owners.txt (UI/UX).

Run one with `$GAME --scenario net/<topic> --scenario-no-record`.
