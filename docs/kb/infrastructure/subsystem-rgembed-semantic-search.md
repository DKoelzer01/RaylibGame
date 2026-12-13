---
id: infrastructure.subsystem-rgembed-semantic-search
title: rgembed semantic search: three embedded collections; docs/kb cards are in none of them
kind: subsystem
area: infrastructure
topics: [semantic-search, embedder, mcp]
sources: ["tools/llm-bench/server/mcp-patches/rgembed.py", "#2890", "#2895"]
paths: [tools/llm-bench/server/mcp-patches/rgembed.py]
confidence: code-verified
supersedes: []
verified: 2026-12-13 59939ba6 kbcards-llm-3893-v2
status: draft
---
The repo's semantic search is tools/llm-bench/server/mcp-patches/rgembed.py. Three collections: code (ctags index entries for function/struct/class/union/enum), issues (rg_issues.db rows) and notes (CLAUDE.md, docs/notes/*.md, the share's notes under RG_NOTES_ROOT). docs/kb cards are in no collection, so notes_search cannot find them. The embedder is Qwen3-Embedding-0.6B over llama.cpp, the reranker Qwen3-Reranker-0.6B; host, ports, CANDIDATES, RERANK_CHARS and the cache path are constants at the top of rgembed.py (env: RG_LLM_HOST, RG_EMBED_CACHE). Chunks are embedded to float16 normalised vectors in CODE_ROOT/<name>.emb.npy with heads and texts in <name>.emb.json, keyed by a freshness key (commit sha, issue updates, notes mtimes); vectors cache by text sha1 in a sqlite cache. search() takes the CANDIDATES closest chunks, reranks RERANK_CHARS per doc, falls back to embedding order when the reranker is down, and prefixes queries with "Instruct: ...". triage() (#2895) maps NEW runner failures to issues.
