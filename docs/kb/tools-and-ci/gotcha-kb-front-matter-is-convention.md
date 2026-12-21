---
id: tools-and-ci.gotcha-kb-front-matter-is-convention
title: "docs/kb front matter is convention: many corpus titles hold an unquoted colon-space pair and older cards lack template fields"
kind: gotcha
area: tools-and-ci
topics: [kb, cards, static-checks]
sources: [docs/kb/README.md, docs/kb/INDEX.md, tools/ci/static_checks.sh, docs/kb/art/contract-artdraw.md, docs/kb/infrastructure/fit-before-queue.md, docs/kb/infrastructure/benches.md, "#3893"]
paths: [docs/kb, tools/ci/static_checks.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-15 aec6d8d3 kb-ci-gotchas-3893-y
status: draft
---
The docs/kb corpus itself is not strict YAML, and the template in docs/kb/README.md is convention, not contract. Many card titles hold an unquoted colon-space pair (for example the art area's ArtDraw contract card); a strict YAML parser rejects such a line, but the deweyserver MCP card parser accepts it and the kb lookups show the title fine. Field order varies between cards, and cards written before the template gained supersedes, verified and topics omit them, so a corpus-wide check requiring every template field fails on a large part of the corpus. What to do: keep front matter checks diff-scoped, as the docs/kb front matter check in tools/ci/static_checks.sh is (cards added or changed against BASE only), and make a leading-`---` rule skip docs/kb/INDEX.md (no front matter) and docs/kb/README.md (the template inside a fenced code block), or a grep-based check false-positives on the README template.
