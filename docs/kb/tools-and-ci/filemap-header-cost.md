---
id: tools-and-ci.filemap-header-cost
title: tools/header_cost.py already ranks headers by churn x transitive includers
kind: filemap
area: tools-and-ci
topics: [headers, refactor, tooling]
sources: [tools/header_cost.py, tools/header_cost_test.py, "#5362"]
paths: [tools/header_cost.py, tools/header_cost_test.py]
confidence: code-verified
supersedes: []
verified: 2026-12-27 028d0a58 coordinator-24
status: draft
---
`tools/header_cost.py` ranks `src/` headers by git-log commit count (default `--days 14`, `--ref HEAD`) times the number of `.cpp` files under `src/` and `tests/` that include the header directly or transitively via quoted `#include` lines, printing all headers sorted by the product. `tools/header_cost_test.py` covers include parsing, transitive and cyclic includes, rank ordering and include resolution. Do not add a second ranking script (e.g. `header_rebuild_rank.py`); extend `header_cost.py` instead, e.g. with `--top N`, a src-only `.cpp` scope, or a different default period.
