---
id: infrastructure.contract-llmrun-tokenize-cli
title: llmrun tokenize is the lines-file CLI contract for encoding text with a GGUF-only model
kind: contract
area: infrastructure
topics: [llm, tokenizer, cli]
sources: ["tools/llm/llmrun.cpp:Tokenize", "tools/llm-bench/tokdiff.py:escape_llmrun_line", "tools/llm/tokcompare.sh", "#3721"]
paths: [tools/llm/llmrun.cpp, tools/llm-bench/tokdiff.py]
confidence: code-verified
supersedes: []
verified: 2026-12-13 59939ba6 kbcards-llm-3893-v2
status: draft
---
`llmrun tokenize <model.rbm|model.gguf> <lines.txt> [special]` (Tokenize in tools/llm/llmrun.cpp) is the only way to encode text with a GGUF-only model (no tokenizer.json): tokdiff.py's .gguf backend shells out to it, up to 1000 strings per temp lines file, binary from --llmrun or $LLMRUN. Input: one case per line; the C++ side unescapes only \n and \t, strips one trailing \r, caps a line at 1 MiB and the file at 64 MiB (kMaxLine/kMaxFile in Tokenize); a final newline does not start another empty line. A string containing a backslash or a CR has no line form: tokdiff.py (escape_llmrun_line) and tools/llm/tokcompare.sh skip such cases and count them. Output: one line per input line, space-separated decimal ids; an empty string produces an empty line. The optional 4th argument special parses special tokens.
