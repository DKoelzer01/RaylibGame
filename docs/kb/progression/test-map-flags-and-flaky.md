---
id: progression.test-map-flags-and-flaky
title: Command-line progression tests, and how flaky progression scenarios are tracked
kind: test-map
area: progression
topics: [tests, flaky, runner, flags]
sources: [src/space/main.cpp, src/space/progression_test.cpp, tools/ci/known_failures.txt, tools/ci/nightly_scenarios.txt, "docs/notes/testing.md", "#2422", "#2497", "#2508", "#2375", "#1999", "#372", "#1826", "#2869"]
paths: [tools/ci/known_failures.txt, tools/ci/nightly_scenarios.txt, src/space/progression_test.cpp, src/space/main.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dbbcdab67 kbp3-g2
status: reviewed
---
**Flags** (`src/space/main.cpp`; comments read, not the code behind them):
- `--test-progression`: bare hands to a working LV machine; needs the planet. `--test-progression full`: on through MV
  and HV to titanium alloy. `--test-progression ev`: tiers 9-10. Code: `src/space/progression_test.cpp`. Long: 392 s
  for the basic run in the sandbox, per #1826 `(unverified)`.
- `--test-machines`: fuel slot, crafts, the boiler `(detail unverified)`.
- `--test-factory N`: N working machines with the tick under 5 ms.
- New tests are scenarios, not flags (CLAUDE.md).

**Known failures** (`tools/ci/known_failures.txt`; do not re-diagnose, read the issue):
- `factory/rotation` (#2422), `factory/summary-ingame` (#2497) and `factory/large-boiler` (#2508) are closed
  (2026-12-10) and not listed.
- `build/multiblock-lamps` and `build/multiblock-ghost` set `needsRender` (#2375).
- Quarantined in `tools/ci/nightly_scenarios.txt` (full tier only, failure not red): `build/tile-walk-planet`, #1999
  (passes its 20 s sim deadline in ~20% of runs; closed, line still present).
- `--test-progression` has failed at steps before: #372 (electrolysis step, closed), #1826 (tier 3 milestone hand-in,
  closed) and #2869 (kiln step: any_stone 3/16, open); see `progression.gotcha-gate-off-in-tests`.

Each line has an "until" date at most 7 days ahead; the owner renews, fixes or drops it. Read the file for the current
set, not this card.

**A common cause.** The factory runs on its own thread on wall time. A check made once at a fixed sim time fails on a
loaded runner. Wait for the effect with a deadline and mark the wait `c.waitingForWall("what")` (testing.md); do not
loosen the check.

**History tools:** `scenario_history(name)`, `ci_summary(run)`.
