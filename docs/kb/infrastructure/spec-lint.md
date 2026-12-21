---
id: infrastructure.spec-lint
title: spec_lint - check a code_worker spec before queueing it
kind: recipe
area: infrastructure
topics: [code_worker, specs, delegates]
sources: [tools/llm-bench/worker-rules.md, "deweyserver ~/mcp-stack/rgspec.py", "#2988"]
paths: [tools/llm-bench/worker-rules.md]
confidence: code-verified
verified: 2026-12-04 6d75b96e Deweyserver Infrastructure
supersedes: []
status: draft
---
Call the MCP `spec_lint(spec, files, test_cmd, must_fail_on_base)` before `code_worker`. It runs in about a second,
uses no model, and returns `verdict` (ok, warn, fail), `problems` (each with its rule) and `read_first` (the knowledge
cards for the files: check the spec against each with `kb_get`).

Rules it checks: size (over 2,500 characters or 3 files: warn; over 6,000: fail); files (not on staging and not said
to be created: fail); large-file (over 1,000 lines with no function of that file named); symbols (a `Scope::name` or
backticked identifier not on staging and not said to be added); tests (none asked for); test_cmd (no
`--gtest_filter`, or one that does not select the new TEST/SCENARIO); must_fail (a fix with a new test needs
`must_fail_on_base=true`); unpinned (etc, as needed, appropriate, TBD...); protocol-save (protocol or save files with
no word on what changes).

On 273 past jobs, specs it rates ok passed 80%, warn 60%, fail 43%; size was the strongest signal (flagged specs
passed 42% vs 81%). code_worker runs the same lint on submit, returns the problems as warnings and saves `lint.json`
in the job folder. It does not refuse jobs (yet).

Do not: treat "ok" as correct. It checks form, not whether the change is right; read every diff.

**More lint behaviour (session-claims, 2026-12-11).** `spec_lint` and code_worker refuse a spec over 6000 characters (a size warn above about 2500). The files rule fires for a file not on the checked branch unless the spec has the literal phrase "create <basename>" ("create plotfar.h"); "Create TWO new files: src/engine/plotfar.h" does not match, and a chunk that edits a file an earlier chunk of the same batch creates still warns (advisory: say the file was created earlier in the batch). `TEST(Suite, Name)` syntax anywhere in the spec, even in an insertion anchor, counts as a test the chunk must add; if it already exists the verdict drops to warn, so name anchors bare ("after the KeystoneBlockCost test").

**Files-rule phrasing and new files (verified 2026-12-13 with spec_lint probes, kb-llm-followup-cards-3893h).** For a file not on the checked branch, the files rule accepts either literal phrase: "create <basename>" ("create plotfar.h") or "new <full path>" ("new resources/ai/schemas/x.txt"). A phrasing that matches neither - for example "Create exactly two new files: src/engine/llm/a.h and src/engine/llm/a.cpp" - fails the rule for every path it lists, and the fail detail says to say 'create <basename>'. Also read_first and kb_for_paths return nothing for an entirely new file (no card cites a path that does not exist yet; the note reads "no knowledge cards for these files yet"), so the lint gives no card guidance for new files: apply the files phrase rule while writing the spec, not after a fail.

The symbols rule credits a symbol as "said to be new" only with the literal `add <full::Symbol::name>` immediately before each full name (enum values and every `Scope::name` spelled out; "the new helper X" and "new symbol: X" do not count), or when a fenced code block defines it. The ~2500-char size warn is acceptable under a 4500-char envelope; warn-only specs queue.
