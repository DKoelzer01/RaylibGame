---
id: tools-and-ci.gotcha-scenario-owner-prefix
title: scenario_owners.txt lines are prefix regexes - most new scenarios need no edit
kind: gotcha
area: tools-and-ci
topics: [scenarios, static-checks]
sources: ["tools/ci/scenario_owners.txt", "core.recipe-scenario", "#2127"]
paths: [tools/ci/scenario_owners.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-10 e832bc73 kb-review
status: draft
---
`tools/ci/scenario_owners.txt` holds lines `<extended regex on the scenario name> | <owner>`; the first matching line wins.
Static check 9 fails only when a scenario on the branch matches NO line. A new scenario whose name starts with a covered
area prefix (e.g. `world/`, `ui/`, `fluid/`) needs no edit; add a line only for an uncovered prefix or when the scenario
needs a different owner than its area's line, and put an exact name ABOVE its area's prefix line. This corrects the reading
of `core.recipe-scenario` that every new scenario needs its own owner line.
