---
id: tools-and-ci.static-checks
title: "static_checks.sh - what each numbered check enforces"
kind: subsystem
area: tools-and-ci
topics: [ci, static-checks, protocol, scenarios]
sources: [tools/ci/static_checks.sh, tools/ci/reservation_clash.sh, tools/ci/scenario_owners.sh, tools/ci/wall_clock_check.sh, tools/ci/asset_budgets.sh, tools/ci/engine_boundary.sh, tools/ci/shader_lint.sh, tools/ci/check_rule_numbers.sh, tools/ci/test_bundle_llm_pack.sh, tools/ci/test_fetch_weights.sh, tools/ci/test_static_checks.sh, .github/CI.md#PR checks (hosted), "#1681", "#3213", "#3335", "#4510", "#3893"]
paths: [tools/ci/static_checks.sh, tools/ci/reservation_clash.sh, tools/ci/scenario_owners.sh, tools/ci/wall_clock_check.sh, tools/ci/asset_budgets.sh, tools/ci/engine_boundary.sh, tools/ci/shader_lint.sh, tools/ci/check_rule_numbers.sh, tools/ci/test_bundle_llm_pack.sh, tools/ci/test_fetch_weights.sh, tools/ci/test_static_checks.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-17 32fa46e2 lw23-kb-card-1681-r2
status: draft
---
`bash tools/ci/static_checks.sh [BASE]` runs in seconds on hosted CI (no build) and inside
`tools/ci/prereview.sh`. Errors exit 1; warnings never fail. Without `BASE` only history-free checks run.

The numbers are not stable: the header lists the clash as 8 (twice), has no 13 or 16; the body's comments
call the clash and the integer check both 7; the clash's output says "check 8". Always name the check, not just its
number. Every row marked error fails the run.

| # | Check | Result |
|---|---|---|
| 1 | NetMsg ids in `src/engine/netproto.h` unique, 1..255, parseable | error; so is a NetMsg change with no added `src/engine/protocol/*.txt` (a revert removes one; a removed file is a warning) |
| 2 | erosion bake code changed, `kErosionBakeVersion` not | warning |
| 3 | a new `gh project` command in `tools/` | error |
| 4 | `renderOrigin` used more than `tools/ci/render_origin_baseline.txt` records | warning |
| 5 | each scenario file's tags match exactly one of the workflow's four scenario lists, or a local-only tag | error |
| 6 | protocol files well named, no hand-written protocol number (literal or ledger line); `kSaveVersion` and a changed `kErosionBakeVersion` are reserved in `protocol_reservations.txt` | error |
| 7 or 8 | save / bake reservation clash with `origin/staging`, `origin/ladder` or an open PR (`reservation_clash.sh`) | error |
| 7 | the files in `tools/ci/sim_integer_files.txt` use no float, double or libm | error |
| 8 | every `known_failures.txt` line has `[<owner>, until <date>]`, at most 7 days ahead | error; expired is a warning |
| 9 | every scenario has an owner in `tools/ci/scenario_owners.txt` (`scenario_owners.sh`) | error for a scenario added against BASE, else warning |
| 10 | every quarantine line has owner, date (at most 14 days ahead) and issue | error; expired is a warning |
| 11 | no unexplained wall-clock read in `tests/scenarios` (needs a `wall-clock: <why>` comment) | error on an added line, else warning |
| 12 | art assets: every `.glb` an LFS pointer within `asset_budgets.txt`, a `LICENSE.txt` per model pack, no `.blend` | error |
| 13 | the self-tests of `mark_failures.sh` (`mark_failures.tests.sh`) | error |
| 14 | nothing under `src/engine` includes `src/space`, `src/editor` or `src/fantasy` (`engine_boundary.sh`) | error |
| 15 | shader rules (`shader_lint.sh`, #3335): no plain `sampler2D` shadow map, missing-file `#include`, `#version` above 430, ungated `#extension`, fastmath pragma or legacy GLSL names | error on an added line, else warning |
| 16 | the run-summary script's own tests (`tools/ci/save_summary.tests.sh`, #4058) | error |
| 17 | the slot tool's own tests (`tools/slot.tests.sh`, #4012) | error |
| 18 | docs/kb front matter of cards changed against BASE (#3893): closing `---`, required fields, `title:`/`id:` values containing `": "` quoted; README.md, INDEX.md skipped | error |
| 19 | workflow numbers agree with `docs/rules/limits.json` (`check_rule_numbers.sh`, #4510); protocol.md, sessions.md, the requester checklist, the allowlist and CLAUDE.md state them | mismatch is an error; a sentence the check no longer finds is a warning |
| 20 | weights-pack self-tests (#3213): `test_bundle_llm_pack.sh` (cmake validation of `RAYLIBGAME_BUNDLE_LLM_PACK`) and `test_fetch_weights.sh`; gated like 13-16 | error; each `^FAIL` line becomes an error annotation |
| 22 | the generated network protocol's own tests (`tools/ci/net_protocol.tests.sh`, #5619); gated like 13-16 | error |

Switches: `RESERVATION_CLASH=0` skips the clash check; `STATIC_SKIP_SELFTESTS=1` skips the slow self-tests
(prereview sets it when the diff leaves `tools/ci` alone; hosted CI always runs them; 17's slot tests and 19 always run);
`KNOWN_TODAY=<date>` overrides today for checks 8 and 10;
`--render-origin-baseline` rewrites the check 4 baseline.

Related cards: `tools-and-ci.contract-version-reservations` (6, 7), `tools-and-ci.invariant-scenario-one-runner-step`
(5), `tools-and-ci.known-failures-and-quarantine` (8, 10).

Do not: add a check without updating the header list and `.github/CI.md`; make a check need a build; rename check 20's
scripts without updating `tools/ci/test_static_checks.sh` (it asserts both run).
