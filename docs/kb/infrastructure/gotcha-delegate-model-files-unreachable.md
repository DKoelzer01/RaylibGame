---
id: infrastructure.gotcha-delegate-model-files-unreachable
title: Delegate sessions cannot reach model GGUFs or the media share
kind: gotcha
area: infrastructure
topics: [llm, delegate]
sources: ["#3893"]
paths: []
confidence: session-claim
supersedes: []
verified: 2026-12-13 8d1bcd14 kbcards-llm-3893-b3
status: draft
---
A delegate session (tools/delegate.sh) has no shell or ssh tool: it reads only its own run folder, so it cannot open a model GGUF, run llmrun or check mounts. The Claude media share (Z: on the user's PC) is not mounted there either. The companion card infrastructure.gotcha-tokenizer-files-unreachable covers the code_worker sandbox. Real model work runs where the files are: deweyserver or the PC.
