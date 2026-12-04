---
id: infrastructure.ssh-quoting
title: Single quotes inside an ssh command string are lost
kind: gotcha
area: infrastructure
topics: [deweyserver, scripts]
sources: ["#2984", "light-retry-2984 log"]
paths: []
confidence: code-verified
verified: 2026-12-04 dbee6a5e Deweyserver Infrastructure
status: draft
---
In `ssh host '<command>'`, a single quote inside the outer single-quoted string ends it, so the remote shell got sampling JSON without its quotes and the retry failed at mkagent (2026-12-04). Write the script locally, `scp` it to the server and run the file. Do not build multi-line scripts inside an ssh argument.
