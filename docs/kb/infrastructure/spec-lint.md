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
