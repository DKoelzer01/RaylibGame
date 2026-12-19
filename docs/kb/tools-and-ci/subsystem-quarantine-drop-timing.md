---
id: tools-and-ci.subsystem-quarantine-drop-timing
title: "Dropping a quarantine line from nightly_scenarios.txt: restore its timing to the Over 100 s section when the scenario is still slow"
kind: subsystem
area: tools-and-ci
topics: [ci, scenarios, quarantine, tiers]
sources: [tools/ci/nightly_scenarios.txt, "#2724", "#2725", "#2328", "#2121"]
paths: [tools/ci/nightly_scenarios.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-15 aec6d8d3 kb-ci-gotchas-3893-y
status: draft
---
The quarantine section of tools/ci/nightly_scenarios.txt has a header rule with two halves: take a quarantined line out once the fix is in and the scenario passed 5 runs in a row, and put its timing back into the Over 100 s section when the scenario is over about 100 s. The existing card tools-and-ci.known-failures-and-quarantine records only the first half.

Dropping a slow scenario's line without restoring its timing returns it to the batch and affected tiers, which read this file through the scenario skip-file switch (tools-and-ci.switch-scenario-skip-file): the scenario re-enters tag and all selections, putting its load back on the batch step, the time cap a past run hit.

The Over 100 s section has two placement gotchas: it is not sorted by seconds (numeric lines and prose-note camera-site lines are grouped), and one comment block inside it states how many lines and seconds that group took. That count must match the lines following it exactly: insert a new timing line outside that block, or the stated count goes wrong.

When dropping a quarantine line: check the scenario's wall time in the runner history; if it is still over about 100 s, add a `<scenario>   # <seconds>` line to the Over 100 s section as well. The file's top header repeats the rule: it comes out of that section when it gets fast or must guard every PR (then map it by name).
