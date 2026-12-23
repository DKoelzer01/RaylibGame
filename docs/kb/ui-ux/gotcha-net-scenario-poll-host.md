---
id: ui-ux.gotcha-net-scenario-poll-host
title: "Net scenarios: poll the state, never check after a fixed wait"
kind: gotcha
area: ui-ux
topics: [multiplayer, scenarios, flaky]
sources: ["tests/scenarios/net_skill_slot.cpp", "tests/scenarios/magic_spell_bolt_join.cpp", "#3535", "#3596"]
paths: [tests/scenarios/net_skill_slot.cpp, tests/scenarios/magic_spell_bolt_join.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 714cae09 coordinator-19
status: draft
---
**Symptom:** a net or joined-spell scenario fails on a loaded runner and passes on a re-run: the answer (a refusal counter, lost health) arrived after the fixed window in which the step expected it.

**Do:** send the request once, then each frame read the real state (a `Host_*` counter, the creature's health); while it has not changed, call `c.waitingFor(what)` and return false. Give the wait a generous limit and check only after the state is reached or the limit passed (`net/skill-slot`, `magic/spell-bolt-join`). For which clock bounds a window after a sim-timed effect, see the comment in magic_spell_bolt_join.cpp: it uses `c.t`.
