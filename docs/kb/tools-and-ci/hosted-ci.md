---
id: tools-and-ci.hosted-ci
title: Hosted CI (pr-checks.yml) - the jobs behind "CI ok"
kind: subsystem
area: tools-and-ci
topics: [ci, hosted, github-actions]
sources: [.github/workflows/pr-checks.yml, .github/CI.md#PR checks (hosted), tools/ci/fetch_deps.sh, "#1016", "#1960", "#2123", "#2131"]
paths: [.github/workflows/pr-checks.yml, .github/CI.md]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Tools and CI
status: reviewed
---
`pr-checks.yml` runs on GitHub's runners only, needs no secret, and runs for every PR into `staging`, `develop` or
`main` (forks too), every push to `staging` or `develop`, nightly at 04:17 UTC on `staging` (static and Windows only,
check name `CI ok (nightly)`), and by hand (`CI ok (manual)`, #5559). `concurrency` cancels a PR's older run when it is pushed again.

Jobs, in order:
- **Static checks** (`static`, ubuntu-24.04, 5 min): finds the base commit (`HEAD^1` for a PR, the previous tip for a
  push), decides `code=true|false`, then runs `bash tools/ci/static_checks.sh "$BASE"`. `code=false` only on a pull
  request whose every changed file is Markdown, under `docs/`, a root-level png/jpg/gif, under `.claude/` or `LICENSE`:
  the builds are skipped. Every push builds, since a docs-only push run may have replaced queued runs for code merges.
- **Windows build + unit tests (w64devkit)** (`windows`, windows-2025, 100 min): w64devkit 2.0.0 (SHA-256 pinned in
  the workflow's `env`), builds `game` and `game_tests`, uploads `game_tests.exe` (`game-tests-exe-windows`, 3 days) and
  runs a crash-entry check of `log.txt`; no unit tests here despite the name. Skipped on pull requests into `staging`;
  a PR that touches platform code gets a manual run before `ready`: `gh workflow run pr-checks.yml -r <branch>`.
- **Windows unit tests 1/5 .. 5/5** (`windows-tests`, windows-2025, 30 min each; the unit test step 25 min; #5961, #6660):
  needs a successful `windows`; each part runs on its own VM with that job's `game_tests.exe`
  (`tools/ci/windows_unit_tests.sh`: four suite lists and their complement, with a check that the listed counts add up).
  `fail-fast: false`. XML artifacts `game-tests-xml-windows-1` / `-2` / `-3` / `-4` / `-5` (3 days).
- **Linux build (headless server, GNS)** (`linux`, ubuntu-24.04, 60 min): builds, smoke-tests and stages the game
  (no unit tests). Plus a dedicated server smoke test and a sandbox-world join test on the null GL. The join test
  step is `continue-on-error`: it only reports until #2708 is fixed. It stages the game binary for the shards.
- **Linux unit tests 1/4 .. 4/4** (`linux-tests`, ubuntu-24.04, 30 min each; the unit test step 25 min; #6126):
  needs a successful `linux`; each part runs on its own VM with that job's `game_tests`
  (`tools/ci/windows_unit_tests.sh`: three suite lists and their complement, with a check that the listed counts add
  up). `fail-fast: false`. XML artifacts `game-tests-xml-linux-1` / `-2` / `-3` / `-4` (3 days). Part 4 also runs the
  known-failure tests (report only).
- **Null-GL scenarios 1/8 .. 8/8** (`nogl-scenarios`, 20 min each): see `tools-and-ci.nogl-shards`.
- **CI ok** (`ok`, `if: always()`): passes when every job above ended `success`, or `skipped` where a skip is expected
  (docs-only PR; `windows` and `windows-tests` on a PR into `staging`; Linux and the shards on the nightly). It is the one required check and
  the only one the merge bot merges on; it also holds on a red `CI ok (manual)` (`tools-and-ci.merge-bot`).

Caches: ccache is restored for every run but saved only on a push (#2131: PR saves filled the repository cache);
the toolchain, the raylib and googletest sources and the GameNetworkingSockets install have their own caches.

A second workflow, `pr-body-guard.yml` (job "No closing keywords"), checks the PR title and body; it is not part of
`CI ok` (`tools-and-ci.gotcha-closing-keywords`).

Rules for any workflow change (`.github/CI.md` "Rules for workflow changes"): pin every action by full commit SHA with
the version in a comment; keep `permissions` minimal; lint with actionlint (`.github/actionlint.yaml`); `.github/` is
in `.github/CODEOWNERS`, so the owner reviews it.

Do not: add a job without adding it to `ok`'s `needs`; rerun unit tests locally to check a PR (CLAUDE.md).
