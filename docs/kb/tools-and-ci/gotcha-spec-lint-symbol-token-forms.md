---
id: tools-and-ci.gotcha-spec-lint-symbol-token-forms
title: "spec_lint marks symbols per exact token form: the qualified and bare names each need their own 'add new' phrase"
kind: gotcha
area: tools-and-ci
topics: [code_worker, specs, spec_lint]
sources: ["spec_lint probe run 2026-12-15 (staging)", "tools/llm-bench/worker-rules.md", "#2988", "proposal #1048"]
paths: [tools/llm-bench/worker-rules.md]
confidence: session-claim
supersedes: []
verified: 2026-12-15 8e82daee kb-tools-triage-3893d
status: draft
---
The symbol rule of spec_lint checks each exact token string separately. The qualified form and the bare form of the same new function are two tokens, and each needs its own adjacent "add new" mark (the backticked token right after the words add new): marking one form does not clear the other. A live spec_lint probe on staging (2026-12-15) confirmed it: a spec citing both forms of a not-yet-existing function while marking only the qualified form was flagged "not on staging and not said to be new" for the bare form alone. A token can also lose its marking when intervening text separates the phrase from the token. Rule for spec writers: every form of a new symbol appears inside its own add-new phrase. The rule's code (rgspec.py) lives on deweyserver, not in the repository, so this fact is verified by live probe rather than by a file read.
