---
id: infrastructure.gotcha-spec-lint-feature-branch
title: spec_lint reads staging only - a feature-branch base draws false fails and warns
kind: gotcha
area: infrastructure
topics: [code_worker, specs, delegates]
sources: ["tools/llm-bench/worker-rules.md", "infrastructure.spec-lint", "#2988"]
paths: [tools/llm-bench/worker-rules.md]
confidence: session-claim
supersedes: []
verified: 2026-12-10 e832bc73 kb-review
status: draft
---
spec_lint resolves files and symbols against the indexed branches (staging, ladder, develop) only. On a delegate base that
is a feature branch, or when an earlier chunk of the same batch creates a file, it reports "X is not on staging" as fail or
warn although the spec is right. The verdict is advisory (code_worker returns it as warnings and does not refuse).

What to do: verify cited symbols against the delegate's read-only repo/ copy (which may lack resources/ entirely: check data
file names with `code_grep` on staging); phrase new things so the rules pass without lying: "create <path>" for a file the
previous chunk of the batch makes, "Add `X` as a new definition" for a new symbol (the word "add" next to the name; other
phrasings were not always accepted). CamelCase non-staging names are flagged, raylib helpers too (write the formula
instead of `Vector3Subtract`). A chunk that adds a scenario always warns "test_cmd does not select" and "must_fail": scenarios
are compiled only into the game exe, never game_tests, so code_worker cannot run them; keep `must_fail_on_base` false and
let the reviewer run the scenario. Size: over ~2,500 characters warns, but keep pinned values and trim prose. The branch
argument accepts staging or develop only (unverified).

Do not "fix" a correct spec by claiming create for a file that exists on the base.

Other observed behaviour (session-claims): hand-counted spec lengths run 15-30% below spec_lint's count, and code_worker
refuses specs over 6,000 characters, so re-lint and trim structurally (prose in place of pinned code bodies) to under ~5,800.
Declarations introduced as "New file <path> ..." draw no symbol warnings. `spec_file="<task>/<chunk>"` reads
`out/chunks/<chunk>.md` of the delegate's run folder: iterate the inline text until the verdict is ok, save that exact text
there, and re-lint by name before queueing. A "copy the sweep of TEST(X, Y)" spec draws a false test_cmd warning.

Every `TEST(Suite, Name)` or `SCENARIO("a/b")` mention in a spec counts as a named test test_cmd must select, even when the
spec only cites an existing one as an insertion point ("insert after TEST(StructShell, Skeleton)" drew "test_cmd does not
select"): cite existing tests without the `TEST(` prefix ("after the Skeleton test") and name only the tests the chunk adds.

Two more false positives (session-claims, 2026-12-21): a bare dotted name (`Suite.Name`) in prose or a comment also counts
as a test test_cmd must select, so describe it instead ("the existing animal save test"); and the symbol check knows only
indexed top-level symbols, so a function-local static or a libc name such as `fprintf` draws "not on staging". Refer to a
local static descriptively ("the double-timer static"); the worker reads the file and finds it.

**Confirmed (2026-12-11):** `spec_lint` with a feature branch as `branch` fails at once with "branch: staging or develop". For a delegate on a feature-branch base its "X is not on staging" file fails are therefore unavoidable false positives: verify the files another way (a no-edit probe job, see `infrastructure.recipe-probe-job`, or the envelope's Known section) and queue anyway; code_worker returns the lint as warnings and does not refuse.

**Confirmed (2026-12-12):** `spec_file="<task>/<chunk>"` resolves across runs: the server reads `out/chunks/<chunk>.md` of any delegate task folder, not only the caller's - a spec_lint call naming another task's saved chunk returned a verdict, while a name that matches no task errors "no out/chunks/<chunk>.md in delegate task <task>". So a redo delegate can pass an earlier run's spec through by name, but cannot read or amend its text: the protocol lets a delegate read only its own run folder (docs/protocol.md), so to fix one it rewrites it from another source (the kb_proposals full text of the facts behind the cards worked).
