---
id: infrastructure.contract-tokenizer-golden-json
title: "The golden tokenizer JSON that GoldenParseBody accepts"
kind: contract
area: infrastructure
topics: [llm, tokenizer, tests]
sources: ["src/engine/llm/llm_tokenizer.cpp:GoldenParseBody", "src/engine/llm/llm_tokenizer.cpp:GoldenParseString", "src/engine/llm/llm_tokenizer.cpp:GoldenLoad", tools/llm/gen_tokenizer_golden.py, "#3721"]
paths: [src/engine/llm/llm_tokenizer.cpp, tools/llm/gen_tokenizer_golden.py, tools/llm/tokgolden_corpus.py]
confidence: code-verified
supersedes: []
verified: 2026-12-22 83a98d1e kb-review-coordinator-6
status: draft
---
tests/golden/tokenizer_qwen3.json is read by a hand-written parser, GoldenParseBody (src/engine/llm/llm_tokenizer.cpp). Top level is one object. "model" and "pre" are strings ("pre" is not validated by the parser); other string keys such as "note" are discarded. "entries" is an array of objects, each needing a "text" string AND an "ids" int array (may be empty); unknown inner keys are skipped. Optional "tokens" and "merges" (string arrays) and "types" (int array) are read too. GoldenParseString passes bytes >= 0x80 through unchanged and handles the standard JSON escapes including \uXXXX surrogate pairs (a lone surrogate becomes U+FFFD), so Python's json.dumps(..., ensure_ascii=False) output is safe.

GoldenLoad reads the path relative to the cwd. A missing file makes the TokGolden file tests skip (green); a parse failure fails them with a byte offset.

The generator, tools/llm/gen_tokenizer_golden.py, exits non-zero on any missing dependency; its corpus (tools/llm/tokgolden_corpus.py) asserts at least 900 unique strings. Keep both: no smaller fallback corpus.
