---
id: tools-and-ci.gotcha-game-tests-timeout-no-duration-record
title: "A timeout in the package job's game_tests step leaves no duration record anywhere"
kind: gotcha
area: tools-and-ci
topics: [ci, selfhosted, game_tests, timeouts, ci_summary]
sources: [.github/workflows/selfhosted.yml, docs/notes/testing.md, "#1690", "ci_summary runs 49964294277 49974240459 49748799571"]
paths: [.github/workflows/selfhosted.yml, docs/notes/testing.md]
confidence: code-verified
supersedes: []
verified: 2026-12-17 d1cae81e lw23-kb-card-1690
status: draft
---
The 'Unit tests (game_tests)' step of the package job (.github/workflows/selfhosted.yml) runs "$OUT/bin/game_tests" --gtest_brief=1 under timeout-minutes: 10 and leaves no duration record after a timeout. ci_summary's saved summaries cover only the scenario jobs (cpu, gpu, regression): a green run's summary holds no package-job step times, and a run that failed before any job saved a summary gets none - ci_summary returns "no saved summary". --gtest_brief=1 suppresses per-test output on success, so a killed run names no slow test, and a step killed by timeout-minutes loses its log: the package job uploads only the server package. The nvidia-smi sampler writing $RUN/gpu-samples.csv runs in the gpu, cpu and perf jobs, not the package job. The only written baseline is docs/notes/testing.md ('the suite stays under 30 s', dev machine, debug build); whether a timeout means a grown suite or a loaded box is answerable only from the live run.
