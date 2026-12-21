---
id: tools-and-ci.switch-bake-must-hit
title: RAYLIBGAME_BAKE_MUST_HIT - a cold erosion bake fails the scenario
kind: switch
area: tools-and-ci
topics: [scenarios, env, erosion-bake, runner]
sources: [src/space/scenario.cpp:Finish, .github/workflows/selfhosted.yml, docs/notes/incidents.md, "#2434", "#2294", "#2300"]
paths: [src/space/scenario.cpp, .github/workflows/selfhosted.yml]
confidence: code-verified
supersedes: []
verified: 2026-12-15 bc21a8c7 kb-bake-must-hit-fix-3893
status: reviewed
---
Read with `EnvFlag("RAYLIBGAME_BAKE_MUST_HIT")` in `scenario.cpp:Finish`. **Default: off.**

When on, a scenario that would PASS is turned into FAIL "unexpected cold bake: ..." if its start-up bake phase
reported a cache MISS. A scenario with the tag `bakes` is exempt (it changes world generation on purpose).

Who sets it: job-level `1` in the linux-gpu, linux-cpu and perf jobs of selfhosted.yml; linux-cpu and perf add a warm-up step first
(`0`, one planet scenario, `world/stones-per-biome`); linux-gpu has no warm-up, its drawing step sets `0`.

Why (#2434): a cache that silently stops matching makes every planet scenario bake again, about 25 minutes lost per
part, and looks like slow scenarios. The stale shared bake cache (#2300) is the incident behind it.

For a spec: a change that makes a scenario alter world-generation inputs needs the `bakes` tag, or it fails on the
runner only. A change to the bake itself bumps `kErosionBakeVersion` (`tools-and-ci.contract-version-reservations`).
