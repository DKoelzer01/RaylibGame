---
id: core.gotcha-red-test-is-the-test
title: A red test is often the test, not the game; but new tests do find real bugs
kind: gotcha
area: core
topics: [tests, debugging, runner, incidents]
sources: ["docs/notes/incidents.md Recurring patterns 1 and 2", tools/ci/known_failures.txt, "#1176", "#1406", "#1421", "#1428", "#1512", "#2242"]
paths: [docs/notes/incidents.md, tools/ci/known_failures.txt]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
Symptom: a scenario or bench fails, mostly on the runner, and the game is blamed.

Cause, most often (incidents.md pattern 1): the runner is ~35x slower in fluid steps and its clients load for 40-70 s,
so timing windows, "act at once after placing" and scripted aims break there first.

Before filing a game bug, check:
- Is it a known failure (`tools/ci/known_failures.txt`; `ci_summary` tags known or NEW)? Then do not re-diagnose.
- Does the test wait for the thing it checks? Is its aim stable, the camera in open air, the player alive?
- Does the test check the real case? `--test-flow-sea` "passed" for months on a river mouth (#1512).

But read the failure (pattern 2): new tests found real bugs (a 7x fluid cost, `count()` vs `held()`). Fix the test in
the test, the game in the game; never loosen a check to get green.
