---
id: tools-and-ci.gotcha-workflow-run-colon
title: "A one-line run: value containing a colon and space breaks the whole workflow file"
kind: gotcha
area: tools-and-ci
topics: [ci, github-actions, yaml]
sources: [".github/workflows/selfhosted.yml", "#4799", "kb proposal 1923"]
paths: [.github/workflows/selfhosted.yml, .github/workflows/pr-checks.yml]
confidence: session-claim
supersedes: []
verified: 2026-12-22 1fd2e919 kb-tools-5
status: draft
---
`run: echo "text: value" >> "$GITHUB_STEP_SUMMARY"` is a plain YAML scalar: the shell quotes mean nothing to the YAML parser, and a colon followed by a space inside it is a syntax error ("mapping values are not allowed here", a ScannerError). The file does not parse, so no job of that workflow runs. Reported from a code_worker batch that added five such summary steps to selfhosted.yml (#4799).

Use the block form whenever the command contains a colon and space:

    run: |
      echo "text: value" >> "$GITHUB_STEP_SUMMARY"

A colon inside a trailing ` #` comment is harmless (pr-checks.yml has such lines).

A grep for the new text does not catch this. Parse each edited workflow file, for example with Python's `yaml.safe_load`, before pushing. tools/ci/static_checks.sh parses YAML only for KB card front matter (check 18), not for workflows.
