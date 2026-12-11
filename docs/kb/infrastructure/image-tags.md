---
id: infrastructure.image-tags
title: llama.cpp image tags: build tags may not exist, and server-cuda moves
kind: gotcha
area: infrastructure
topics: [llama.cpp, docker]
sources: ["#2985", "dl-2985 log"]
paths: []
confidence: code-verified
verified: 2026-12-04 dbee6a5e Deweyserver Infrastructure
status: draft
---
`ghcr.io/ggml-org/llama.cpp:server-cuda-b<build>` is not published for every build (b12987 failed, 2026-12-04). Pulling plain `server-cuda` updates the image every script using that tag runs, so later bench runs are on a new build: tag the pulled image (e.g. `llama.cpp:server-cuda-q4`) and say which image a comparison used.
