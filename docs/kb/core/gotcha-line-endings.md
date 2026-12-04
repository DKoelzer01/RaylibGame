---
id: core.gotcha-line-endings
title: Source files are CRLF, shell scripts LF: multi-line sed and perl edits fail silently
kind: gotcha
area: core
topics: [editing, line-endings, shell]
sources: [.gitattributes, tools/ci/prereview.sh, "CLAUDE.md Build and run", "docs/notes/testing.md Context cost tools", "#1877"]
paths: [.gitattributes, tools/ci/prereview.sh]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
Symptom: a multi-line `perl -0` or `sed` replacement on a source file reports success and changes nothing; or a `.sh`
script fails on the runner with `$'\r': command not found`.

Cause: C++ source files are checked in with CRLF line ends (CLAUDE.md), so a pattern containing `\n` does not match
`\r\n`. Shell scripts must be LF: `.gitattributes` has `*.sh text eol=lf`; `tests/saves/**` is `-text` (bytes kept as
they are); `*.glb` is Git LFS.

What to do:
- Use the Edit tool (or code_worker) for multi-line edits of source; never a multi-line `perl -0` or `sed`.
- Keep a file's existing line ends; do not convert a file in a feature diff.
- `tools/ci/prereview.sh` reports CR in `.sh` files as a **blocker** and mixed line endings elsewhere as a warning: run
  it before asking for review.
- No python on this PC: do not plan a script in it.
