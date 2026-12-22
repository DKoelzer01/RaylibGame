---
id: tools-and-ci.gotcha-awk-nr-fnr-empty-first-file
title: awk's two-file idiom NR == FNR swallows the second file when the first is empty
kind: gotcha
area: tools-and-ci
topics: [awk, shell, summaries]
sources: [tools/ci/save_summary.sh, tools/ci/save_summary.tests.sh, "#4058"]
paths: [tools/ci/save_summary.sh, tools/ci/save_summary.tests.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-13 0d28a383 Tools and CI
status: draft
---
`awk 'NR == FNR { seen[$0] = 1; next } ...' names other` reads names from the first file and filters the second. With an EMPTY first file the second file's records also have NR == FNR, so every one of them is taken as a name and the filter prints nothing. save_summary.sh hit this in #4058 (a step-timeout cascade with nothing grouped yet): the per-scenario `still RUNNING` lines vanished.

Match the file by name instead: `awk -v gf="$names" 'FILENAME == gf { seen[$0] = 1; next } ...' "$names" "$other"`. It works in gawk, busybox awk and the MinGW awk. tools/ci/save_summary.tests.sh covers the empty-first-file case.
