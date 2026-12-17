---
id: tools-and-ci.gotcha-renderorigin-stale-baseline
title: A "renderOrigin uses rose" warning can be a stale baseline, not the PR's doing
kind: gotcha
area: tools-and-ci
topics: [static-checks, renderOrigin, triage]
sources: ["tools/ci/static_checks.sh:ro_counts", "tools/ci/render_origin_baseline.txt", "src/space/main.cpp", "#2833", "kb proposal #1628", "core.render-origin-drawing-only"]
paths: [tools/ci/static_checks.sh, tools/ci/render_origin_baseline.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-17 32fa46e2 lw23-kb-card-1628
status: draft
---
Static check 4 in tools/ci/static_checks.sh (ro_counts) counts LINES containing the whole word `renderOrigin` per file with `grep -rcw renderOrigin src --include=*.cpp --include=*.h` (a line with two uses counts once), and warns `renderOrigin uses rose <old> -> <new>` when a file's count exceeds its entry in tools/ci/render_origin_baseline.txt or a new file uses the word. The baseline is rewritten only by `bash tools/ci/static_checks.sh --render-origin-baseline`, so it can lag src/: a warning naming a file the PR barely touched may already fire on the merge-base. Before blaming the PR, compare `grep -rcw renderOrigin <file>` on the merge-base and the branch: equal counts mean the warning is baseline staleness (refresh the baseline in a separate tools/ change); a rise means the PR's added lines carry the uses. Example: #2833 warned `160 -> 162 src/space/main.cpp` while staging 94eddf2c already had 162.
