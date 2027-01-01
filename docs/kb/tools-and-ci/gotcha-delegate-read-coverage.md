---
id: tools-and-ci.gotcha-delegate-read-coverage
title: "Files under .claude/ are not in a delegate's repo/ copy or lookup tools"
kind: gotcha
area: tools-and-ci
topics: [delegates, specs, read-tools]
sources: ["deweyserver ~/deweyserver/delegate-runner/run-one.sh", "#3740", "#3716", job 20261212-104041408-7bd0]
paths: []
confidence: code-verified
supersedes: []
status: draft
verified: 2026-12-12 staging kb-extra-proposals-inv
---
A delegate normally cannot read files under .claude/ (agents, hooks, settings, skills): its repo/ copy of the base holds only src, tests, docs, tools, cmake, the two CMake files and text files under resources (deweyserver delegate-runner/run-one.sh; a `kind: direct` run also copies its Owns files to work/). code_grep indexes only src, tests, tools, resources, docs and workflows, code_find/code_body/code_outline index code symbols only, and docs_section covers docs/notes/*.md, CLAUDE.md, plans, tools/ and .github READMEs only. The files are tracked in git (spec_lint accepts .claude/skills/capture/SKILL.md as a real branch file), and a code_worker job CAN edit them from its own work tree; what fails is the delegate's reading. For a spec on a .claude/ file: instruct the worker to Read the file in its own work tree, pin the changes semantically (topic list plus the exact sentences to insert, "change no existing text"), use a plain grep test_cmd on an inserted sentence (the exit code is the verdict), and note in the report that the delegate could not verify the current text. Alternatives: paste the file content into the envelope, or queue a probe job writing the content under docs/ (infrastructure.recipe-probe-job).
