---
id: infrastructure.spec-lint
title: spec_lint - check a code_worker spec before queueing it
kind: recipe
area: infrastructure
topics: [code_worker, specs, delegates]
sources: [tools/llm-bench/worker-rules.md, "deweyserver ~/mcp-stack/rgspec.py", "deweyserver ~/mcp-stack/server.py:code_worker", "#2988"]
paths: [tools/llm-bench/worker-rules.md]
confidence: code-verified
verified: 2026-12-22 83a98d1e kb-review-coordinator-6
supersedes: []
status: draft
---
Call the MCP `spec_lint(spec, files, test_cmd, must_fail_on_base)` before `code_worker`. It runs in about a second, uses no model, and returns `verdict` (ok, warn, fail), `problems` (each with its rule) and `read_first` (the knowledge cards for the files: check the spec against each with `kb_get`). Only staging and develop are indexed; another branch is linted against staging.

Rules: size (over 2,500 characters or over 3 files: warn; over 6,000: fail); files (not on the branch and not said to be new: fail); large-file (over 1,000 lines with no function of that file named: warn); symbols; tests (none asked for); test_cmd (empty: fail; does not select the new tests: warn); must_fail (a spec worded as a fix, with a new test, needs `must_fail_on_base=true`); unpinned (etc, as needed, appropriate, maybe, reasonable, properly, TBD...; matched anywhere in the spec, also inside a quoted test value, so pick another value); protocol-save (protocol or save files with no word on what changes).

**Files rule.** Write "create <basename>", "new <path>" or "<basename> (new)", with the name right after the word. "Create TWO new files: src/engine/plotfar.h" fails. The lint knows nothing about batches: see tools-and-ci.gotcha-spec-lint-batch-created-file.

**Symbols rule** (rgspec.py). It runs only when `files` holds a code or shader file (.cpp, .h, .hpp, .cc, .inl, .glsl, .vs, .fs): a docs-only or script-only job is never symbol-checked. It reads `Scope::name` anywhere, and, from a backticked snippet, a name (after an optional type) that is the whole snippet or is followed by `(`, when it has `::`, a capital or that call paren. An unknown name is excused when the sentence holding its FIRST such occurrence has a "new" word (add, adds, added, adding, new, create, creates, introduce, define, declare, named, called, rename to, write): a bare `add WidgetTag` is enough. Sentences split at newlines and after `. ; : ! ?`; a later "add" does not count.

**Tests.** A TEST(Suite, Name) already in one of the job's files is ignored, so it can serve as an insertion anchor.

The tool's description reports that on past jobs specs rated ok passed 80%, warn 60%, fail 43%. code_worker runs the same lint on submit (not in plan mode), returns the problems as warnings and saves `lint.json`; it does not refuse on them. It does refuse a spec over 6,000 characters (20,000 in plan mode).

Do not treat "ok" as correct: it checks form, not whether the change is right; read every diff.
