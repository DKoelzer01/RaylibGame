---
id: space.gotcha-llm-dev-backend-request
title: "The dev backend drops message roles, and request body file names are not predictable"
kind: gotcha
area: space
topics: [llm, testing]
sources: ["src/space/llm.cpp", "src/space/trader.cpp"]
paths: [src/space/llm.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-factcheck
status: draft
---
Roles: `Llm_Submit`'s dev backend joins every `LlmMessage::content` with "\n" into one user message and sends only the
persona as system, so earlier assistant turns arrive as user text. The engine backend keeps roles (`EngineChatMessages`).
Prompt structure that must survive the dev path goes in the persona or in the text itself.

Request bodies: `<id>` in `llm_body_<id>.json` is a process-global counter, so a test cannot hardcode the name. Have the LLM
command append `llm_body_*.json` to a dump file before echoing the reply (POSIX `cat llm_body_*.json >> dump.txt; printf ...`,
Windows `type llm_body_*.json>>dump.txt & echo ...`); truncate the dump first. Example:
`TraderConverse.UsesConversationHistory`. The seams: `space.switch-llm-test-seams`.
