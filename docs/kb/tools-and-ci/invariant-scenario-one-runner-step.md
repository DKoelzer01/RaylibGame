---
id: tools-and-ci.invariant-scenario-one-runner-step
title: Every scenario matches exactly one runner step, or carries a local-only tag
kind: invariant
area: tools-and-ci
topics: [scenarios, tags, static-checks, runner]
sources: [tools/ci/static_checks.sh, .github/workflows/selfhosted.yml, "#1871"]
paths: [tools/ci/static_checks.sh, .github/workflows/selfhosted.yml, tests/scenarios/]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 tools-and-ci-verify
status: draft
---
Static check 5 reads the four `--scenario tag:...` lists out of `.github/workflows/selfhosted.yml` (in file order:
part 1, part 2, pose twins, world generation) and, per file under `tests/scenarios/`, the first `SCENARIO("...")` and
the first `s.tags = {...}`. Each scenario must match exactly one list, or carry a local-only tag: `perf`, `visual`,
`fx`, `light`, `local` (`LOCAL_ONLY_TAGS` in `tools/ci/static_checks.sh`).

If broken: a scenario in no list never runs on the runner and nobody notices; one in two lists runs twice.

Consequences for edits:
- The lists today: `fluid,frames,factory`; `craft,skills,world,caves,combat,creatures,audio,net`; `pose`;
  `worldgen` (the check fails unless the fourth is exactly that).
- A new tag needs a place in one list, in the same PR.
- The check finds the lists by their order: a fifth `--scenario tag:` step, or a reorder, needs the check changed.
- It sees one scenario per file: a second `SCENARIO(` in a file is not checked.
