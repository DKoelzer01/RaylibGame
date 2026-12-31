---
id: infrastructure.gotcha-tokenizer-files-unreachable
title: Model and tokenizer files are unreachable from the code_worker sandbox
kind: gotcha
area: infrastructure
topics: [llm, tokenizer, sandbox]
sources: ["tools/llm-bench/tokdiff.py", "tools/llm-bench/server/router-presets.ini", "tools/llm-bench/run.sh", "tools/llm/gen_tokenizer_golden.py", "#3721"]
paths: [tools/llm-bench/tokdiff.py]
confidence: code-verified
supersedes: []
verified: 2026-12-13 59939ba6 kbcards-llm-3893-v2
status: draft
---
The model .gguf files are not mounted in the code_worker sandbox: the deweyserver chat models live under /models (paths listed in tools/llm-bench/server/router-presets.ini) and the big local model lives on the user's PC (infrastructure.local-models). So a job cannot run a comparison against the GGUF tokenizer: tools/llm-bench/tokdiff.py detects a missing tokenizer file and exits with a message naming the path and where the file lives, and guards the Python tokenizers import with a clear message. Unit tests that need tokenization use a stub tokenizer; the GGUF encode path needs a built llmrun binary (infrastructure.contract-llmrun-tokenize-cli); run real comparisons on deweyserver.

This is about the .gguf files. A job's container has outbound network (tools/llm-bench/run.sh sets no --network), so a script can download a public Hugging Face tokenizer.json and encode with the Python tokenizers package, as tools/llm/gen_tokenizer_golden.py does for Qwen3-0.6B. That the image ships the package comes from one probe job (unverified since); a script must still fail loudly without it.
