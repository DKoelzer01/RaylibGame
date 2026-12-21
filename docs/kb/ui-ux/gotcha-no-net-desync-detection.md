---
id: ui-ux.gotcha-no-net-desync-detection
title: No net-level desync detection: the state hashes are test-only, never sent or checked on a client
kind: gotcha
area: ui-ux
topics: ["multiplayer", "testing", "netcode"]
sources: ["src/engine/factory.cpp:StateHash", "src/engine/fluid.cpp:StateHash", "tests/scenarios/water_hash_trace.cpp"]
paths: ["src/engine/factory.cpp", "src/engine/fluid.cpp", "tests/scenarios/water_hash_trace.cpp"]
confidence: code-verified
supersedes: []
verified: 2026-12-13 8d1bcd14 UI/UX
status: draft
---

**There is no desync detection at the net level:** the host never compares host and client world state on
the wire, and no message reports divergence. The comparison primitives exist but are test-only:
`Factory::StateHash()` (src/engine/factory.cpp; what it covers: progression.gotcha-statehash-coverage)
and `Fluid::StateHash()` (src/engine/fluid.cpp, the lockstep primitive water.contract-state-hash-lockstep)
are used by unit tests and scenarios — tests/scenarios/water_hash_trace.cpp prints Fluid::StateHash
periodically so two runs can be diffed line by line — never sent to a client or checked there.

**Consequence:** a host/client divergence shows up as wrong behaviour in a scenario or a stuck mirror
field, never as a protocol error. Net scenarios must assert their own expectations (NetClient mirror
fields, counters), and a "the client disagrees" bug is investigated by re-running both sides, not by
reading a desync log line.
