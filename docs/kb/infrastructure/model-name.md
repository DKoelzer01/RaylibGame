---
id: infrastructure.model-name
title: Claude Code against a local model needs a Claude model name
kind: gotcha
area: infrastructure
topics: [claude-local, ops bench, delegates]
sources: ["#2984", "ops-2985.sh header"]
paths: []
confidence: code-verified
verified: 2026-12-04 dbee6a5e Deweyserver Infrastructure
status: draft
---
With `ANTHROPIC_MODEL=local` Claude Code treats the model as unknown and sends extra system text: Bonsai answered with a synthetic reply and Qwen3.6's chat template refused the second system message (HTTP 500), so every ops task ended at once (2026-12-03). Set ANTHROPIC_MODEL and the DEFAULT_HAIKU/SONNET/OPUS variables to `claude-sonnet-4-5`; the llama-server ignores the name.
