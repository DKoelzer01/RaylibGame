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
verified: 2026-12-13 8d1bcd14 Tools and CI
status: draft
---
`tools/ci/scenario_owners.txt` holds lines `<extended regex on the scenario name> | <owner>`; the first matching line wins.
Static check 9 fails only when a scenario on the branch matches NO line. A new scenario whose name starts with a covered
area prefix (e.g. `world/`, `ui/`, `fluid/`) needs no edit; add a line only for an uncovered prefix or when the scenario
needs a different owner than its area's line, and put an exact name ABOVE its area's prefix line. This corrects the reading
of `core.recipe-scenario` that every new scenario needs its own owner line.

The owner line splits on the LAST " | " (the regex is the text before it, the owner the first word after it, surrounding
whitespace trimmed - so column alignment in the owners file is cosmetic), in the awk block of
tools/ci/scenario_owners.sh. The script is standalone bash (no $GAME/$TESTS, exit 1 only on an error), so it is a
valid plain-KIND code_worker test_cmd for a chunk that touches the owners file or tests/scenarios.
