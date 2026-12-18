# code_worker rules (#2971)

One file for the rules every code_worker job runs under, outside any single spec: what the local model is told, what
the harness checks, and how a session writes a spec. `worker.sh` reads it from `origin/staging` for every job, so a
merged change applies to the next job without a redeploy. A rule the model is held to belongs in section 1 **and** has
its check in section 2; a check with no rule here (or a rule with no check) is a gap: fix it in the same PR.

## 1. Rules for the model

`worker.sh` appends the text between the markers to every spec, as written. Keep it short and plain: a 9B model reads it.

<!-- model-rules:start -->
Rules for every job (the harness checks each one; a change that breaks one is rejected):
- Done means: the change the spec asks for is made, the tests the spec asks for are in your change, and they pass.
  The existing tests passing is not enough. If the spec names tests (TEST(Suite, Name), SCENARIO("area/name")), write
  each of them; if it asks for tests without naming them, add at least one that checks the new behaviour.
- If a named test cannot be written, call done and say which.
- A test must check what the change does: it should fail without your change. Never weaken, skip or delete a test
  to make it pass, and don't edit tests the spec says to leave alone.
- Edit only the files the job lists. Make the smallest change that does what the spec says; no unrelated changes.
- Use the spec's exact names, values, conditions and inputs. If the spec looks wrong, implement it as written and say
  so in the done summary; never invent a different behaviour.
- If you can't make it work, call done and say what blocks you. A clear "blocked by X" helps; a half change that
  passes by accident does not.
- Project invariants: planet-scale positions stay double (DVec3, toLocalD/toWorldD, the body's localModel); render-space
  floats are relative to world.renderOrigin. GL calls only on the main thread. The factory sim stays deterministic
  (integer math, fixed order). No save-format or network-protocol changes and no new public headers unless the spec
  lists them.
- Style: match the surrounding code; comments say why, numbers carry units. No debug prints, no commented-out code.
<!-- model-rules:end -->

## 2. How each rule is checked

| Rule | Check | Where | Job status when it fails |
|---|---|---|---|
| The spec's tests are in the change | `missing_tests()`: every named TEST/SCENARIO not already in the base is added; a spec asking for unnamed tests needs one added test. The agent's `test` tool reports FAIL and `done` is refused (3 times) while tests are missing | `bin/mini_agent.py` (`STRICT_TESTS`) | `tests_missing` |
| The tests pass | the job's `test_cmd` after the agent finishes | `run.sh` → `bin/testcmd.sh final` | `tests_fail` / `build_fail` |
| A test fails without the change | the test hunks alone on the base must fail (when the job sets `must_fail_on_base`); set `must_fail_on_base=false` when the tests call symbols the chunk adds | `bin/mustfail.sh` | `test_passes_on_base` |
| Only the listed files | files changed outside `files` | `worker.sh` scope check | `out_of_scope` |
| Small change | over `MAX_LINES` (300) changed lines | `worker.sh` | `too_large` |
| Something changed | an empty diff | `worker.sh` | `no_change` |
| No new warnings, debug output, CRLF damage | counted per job (`new_warnings`, `debug_lines`, `crlf_bad_lines`) | `run.sh` | reported, not rejected: the reviewer decides |
| The whole suite still passes | `game_tests` after the change (`hidden_pass`) | `run.sh` | reported |
| The spec rules (section 3) | `spec_lint` (#2988): size, files, cited symbols, named tests, test_cmd selects them, must_fail for fixes, vague wording, protocol/save files; saved as `lint.json` in the job folder | deweyserver MCP `rgspec.py`, on submit | reported with the job (warnings), not rejected |
| Invariants, style, exact spec values | none automatic | the session's review of every diff | — |

## 3. Rules for the sessions that write specs

Read this before calling `code_worker`. The model can only meet a spec it can check itself against.
- Run the deweyserver MCP `spec_lint(spec, files, test_cmd, must_fail_on_base)` first (#2988): it checks the rules below
  that a script can check, and lists the knowledge cards (docs/kb) for the files. code_worker runs it too and returns
  its warnings with the job.
- Name every test the chunk adds (`TEST(Suite, Name)`, `SCENARIO("area/name")`) with what each asserts. A chunk that
  adds behaviour and asks for no test has nothing to fail on.
- Every chunk names its tests and `test_cmd` selects only those (`--gtest_filter=Suite.Name*`). Set
  `must_fail_on_base=true` only when the tests use existing symbols (a bug fix); `false` when they call symbols
  the chunk adds, and say so in the chunk (docs/delegates/protocol.md rule 1).
- Make `test_cmd` select the new tests (`--gtest_filter=Suite.NewName*`), not a whole suite that already passes.
- Pin every value, name and input; give the function, its line range and the insertion point in files over ~1,000 lines.
- One behaviour per chunk; a spec is at most 2,500 characters, a diff of about 100 lines
  (docs/delegates/protocol.md rule 7); split larger work into a batch.
- Read every diff before applying it: a passing job is not a correct change (bake-off #2970: 3 of 5 "passes" of the 9B
  retry skipped the tests their specs asked for).
- Limits: docs/delegates/protocol.md rules 3 and 7 are the only place the numbers live.
