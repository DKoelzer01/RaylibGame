---
id: tools-and-ci.gotcha-ci-script-root-and-path
title: "CI shell scripts and their tests: derive the repo root safely under a relative $0 and a stripped PATH"
kind: gotcha
area: tools-and-ci
topics: [ci, shell, static-checks, testing]
sources: ["tools/ci/static_checks.sh", "tools/ci/reservation_clash.sh", "tools/ci/shader_lint.sh", "#4793", "kb proposals 1928, 1950, 1953"]
paths: [tools/ci]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1fd2e919 kb-tools-5
status: draft
---
static_checks.sh runs its sub-scripts as `"$BASH" tools/ci/<script>.sh` from the repo root, so their `$0` is RELATIVE. The repo convention for the root is

    root="$(cd "$(dirname "$0")/../.." && pwd)"

(reservation_clash.sh, shader_lint.sh, known_list.sh, static_checks.sh).

Do not derive it by stripping a suffix from `$0`. With `$0 = tools/ci/x.sh`, `d="${0%/*}"; root="${d%/tools/ci}"` leaves `tools/ci` (nothing matches `/tools/ci` with its leading slash), paths built on it double, and a script with a "file missing: exit 0" guard then silently does nothing in CI while a test that calls it by absolute path passes. Give each such test one case that runs the script by relative path from the tree root.

**Hiding a tool in a test** (a missing `gh`, say):

- `PATH=/nonexistent bash script` fails with 127 before the script starts: bash itself is looked up through that PATH. Run `env PATH="$emptydir" "$BASH" script`.
- With an empty PATH, `dirname` (an external command) is gone too. A script tested that way must use builtins only:

      d="${0%/*}"; [ "$d" = "$0" ] && d=.
      root="$(cd "$d/../.." && pwd)"

  The second test on the first line matters: with no slash in `$0`, `${0%/*}` returns `$0` unchanged, not an empty string.

To fake a tool that is present but broken, prepend a directory holding a failing stub instead (test_kb_frontmatter.sh does this for python3).
