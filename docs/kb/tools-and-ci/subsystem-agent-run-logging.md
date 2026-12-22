---
id: tools-and-ci.subsystem-agent-run-logging
title: What a code_worker agent run logs (transcript.jsonl, agent.json, per-attempt files)
kind: subsystem
area: tools-and-ci
topics: [code_worker, logging, training-data]
sources: [tools/llm-bench/bin/mini_agent.py, tools/llm-bench/worker.sh, "#4061"]
paths: [tools/llm-bench/bin/mini_agent.py, tools/llm-bench/worker.sh]
confidence: session-claim
supersedes: []
verified:
status: draft
---
A run logs what the model saw (#4061, LoRA training data; the data stays on the server).
- transcript.jsonl (mini_agent.py) holds one JSON line per event: assistant replies, "kind": "call" records and tool records. The first call record of a run carries the full exact messages array in "delta"; later ones carry a per-step delta (changed indices with the whole message, so trim()'s in-place edits are captured), plus messages_sha256 and tools_schema (a hash of TOOLS in mini_agent.py). Tool records carry the full output with out_len and out_sha256; the cut constants TOOL_CUT, LOG_DELTA_CAP and TOOL_LOG_CAP live in mini_agent.py, and a cut record says truncated with the full length and sha256. The model always receives full tool output: cuts are transcript-only.
- agent.json: the stats plus "meta": prompt_version (sha256 of the mini_agent.py file, sha256 of the model-rules invariants block in the spec, base commit), model, quant (best effort, inferred from the model name), host (the API URL), sampling (temperature, max_tokens, no_think), caps (max_steps, max_tests, ctx_chars) and tools_schema.
- worker.sh: every attempt's spec.md and task.json are copied to ~/llm/jobs/<id>/attempts/<n>/ before the task dir is recreated; result.json gains commit (the job's commit sha) and landed (a batch chunk that entered the batch result), and batches/<name>/landed gains one "<id> <sha>" line per landed chunk.
What is not known: quant is only inferred from the model name, and the deployed mini_agent.py is not in a git repo, so prompt_version hashes file contents, not a git sha.

No exporter from a job folder to the wire2 JSONL that `llmrun train` reads ({system, history, d, target}) is in the repo: the scripts under tools/ that name `~/llm/jobs` run, plan, wait on or upload jobs, and `tools/llm-bench/bin/lf_upload.py` sends run transcripts to Langfuse (checked 2026-12-22 f2a87f10).
