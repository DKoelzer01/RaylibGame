---
id: tools-and-ci.gotcha-manifest-lines-via-jq-arg
title: "manifest.jsonl lines must be built with jq -nc --arg, never printf: manifest.sh only verifies"
kind: gotcha
area: tools-and-ci
topics: [shell, jq, replay-scripts]
sources: ["tools/llm-bench/replay/manifest.sh", "tools/llm-bench/replay/corpus_build.sh", "#4220", "#3893"]
paths: [tools/llm-bench/replay/manifest.sh, tools/llm-bench/replay/corpus_build.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-15 28ab14a9 kb-bash-gotchas-rsi-1523b
status: draft
---
**Symptom:** a manifest line fails verification when a prompt name contains a quote or a backslash. **Cause:** tools/llm-bench/replay/manifest.sh is verify-only - it has no generate mode - and jq-checks every line's id, class, prompt_file and sha256 fields (class one of G, T or Q; sha256 64 hex digits) before comparing each prompt file's digest. A line assembled with printf cannot escape those characters, so the JSON is invalid and verification reports a bad field. **Fix:** build every line with `jq -nc --arg` bindings as tools/llm-bench/replay/corpus_build.sh does (its comment says jq -nc, never printf), and duplicate manifest.sh's digest helper in the builder (sha256sum, else shasum -a 256, first awk field) because manifest.sh only verifies.
