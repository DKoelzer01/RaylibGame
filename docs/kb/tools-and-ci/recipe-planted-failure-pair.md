---
id: tools-and-ci.recipe-planted-failure-pair
title: Add a planted fault that proves a scenario can fail (#3715)
kind: recipe
area: tools-and-ci
topics: [scenarios, tests, ci]
sources: [tools/ci/planted_failures.sh, tools/ci/test_planted_failures.sh, src/engine/plantedfault.h, src/engine/deposits.cpp, .github/workflows/selfhosted.yml, "#3715", "#3435"]
paths: [tools/ci/planted_failures.sh, tools/ci/test_planted_failures.sh, src/engine/plantedfault.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1c36ae1f kb-tools-batch3
status: draft
---
A scenario that passes with its subject broken guards nothing (#3435). To guard one:

1. Add one `if (PlantedFault("<fault>")) ...` branch at a cold call site of the code the scenario tests, never in a hot
   loop. `src/engine/plantedfault.h` reads `RAYLIBGAME_PLANT` (substring match, so no fault name may contain another).
   It is compiled into every build.
2. Add the pair `"<fault> <scenario>"` to the loop in `tools/ci/planted_failures.sh`, its line in the header comment,
   and update the run and fault counts in that file's messages (two runs per pair: planted must FAIL, clean must PASS).
3. Unit-test the branch in the source file's `RAYLIBGAME_UNIT_TESTS` block, setting and restoring the variable
   (`_putenv_s` under `_WIN32`): see `TEST(Deposits, PlantedFaultHidesTheMinerDrill)` in `src/engine/deposits.cpp`.
4. `bash tools/ci/test_planted_failures.sh` checks the script with stub games that answer any scenario; no workflow or
   static check runs it, so run it by hand.

CI runs the pairs in the "Planted-failure check" step of `selfhosted.yml`: full tier, on the Thursday weekly schedule or
a dispatch with `planted=1`.

The script wants exactly FAIL (planted) and PASS (clean): a TIMEOUT, ERROR or missing verdict counts as wrong and it
exits 1, so a loaded runner can turn the step red with every guard sound. The step waits behind `wait_load.sh`, has a
20 min backstop and no `continue-on-error`. On a red one, read the verdict in `planted.log` before blaming a guard.
