---
id: tools-and-ci.gotcha-drawing-step-list-from-tag-var
title: "The drawing step's scenario list is generated from a tag variable, not written out"
kind: gotcha
area: tools-and-ci
topics: [scenarios, ci, runner, drawing]
sources: [.github/workflows/selfhosted.yml, tools/ci/static_checks.sh, tools/ci/scenario_map.txt, tools/ci/ci_plan.sh, src/space/scenario.cpp, "#4089", "#3893"]
paths: [.github/workflows/selfhosted.yml, tools/ci/static_checks.sh, tools/ci/scenario_map.txt, src/space/scenario.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 4bb154e6 kb-ci-gotchas-3893-m
status: draft
---
The "Drawing scenarios on the server GPU" step in .github/workflows/selfhosted.yml computes its selection; no list is written. The affected tier uses the plan's $AFFECTED list (tools/ci/ci_plan.sh maps changed files through scenario_map.txt); other runs use a src variable holding the linux-cpu job's parts 1 and 2 tag lists as one comma-separated string, passed to `game --scenario-list "$src"`, filtered by world. A comment requires src to stay in step with the Headless scenarios step's literal `--scenario tag:` lists. Static check 5 (tools/ci/static_checks.sh) reads only those four lists: a bare name in src passes unnoticed but breaks the keep-in-step invariant. Matching (src/space/scenario.cpp) accepts names mixed with `tag:` entries and `all`, so mixed insertion is mechanically possible. Run it in the drawing step by changing its tags (one runner list, same PR) or mapping it in tools/ci/scenario_map.txt - not src.
