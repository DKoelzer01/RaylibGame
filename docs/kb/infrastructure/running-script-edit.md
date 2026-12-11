---
id: infrastructure.running-script-edit
title: Do not edit a running bash script
kind: gotcha
area: infrastructure
topics: [scripts]
sources: ["user rule 2026-12-03"]
paths: []
confidence: doc-derived
verified: 2026-12-04 dbee6a5e Deweyserver Infrastructure
status: draft
---
bash reads a script as it runs, so an edit to a running (even sleeping) script can make it execute half-old, half-new lines. Write a new copy (`-2`, `-3` in the name), stop the old one while it sleeps (check its child is `sleep`), start the copy as a tracked task.
