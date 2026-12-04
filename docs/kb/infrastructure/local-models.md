---
id: infrastructure.local-models
title: Which local model does what, and how well (benches to 2026-12-04)
kind: state
area: infrastructure
confidence: doc-derived
sources: ["#2974", "#2975", "#2984", "#2985", "Z:/claude-media/notes/llm/2026-12-04-overnight-bench.md", "deweyserver ~/llm/bench/bake2-2970.log"]
paths: [tools/llm-bench/README.md]
verified: 2026-12-04 dbee6a5e Deweyserver Infrastructure
status: draft
---
Coder bench = 9 real code_worker tasks (tools/llm-bench), pass = the task's test passes.

| Model | Where | Coder | Speed | Role |
|---|---|---|---|---|
| Qwen4-35B-A3B UD-Q4_K_XL | PC 5070 + RAM (--fit) | 9/9 | 53-60 tok/s | candidate delegate (specs, design) |
| Qwen3.6-35B-A3B IQ4_XS | both server cards | 9/9 | 28 tok/s single | llm-router default (local mode) |
| Bonsai 2.5 27B Q2 + MTP | 5060 Ti beside embed/rerank, 4 x 48K q4 | 8/9 | 178 tok/s for 4 | proposed llm-small (code_worker) |
| gpt-oss-120b | PC | 8/9 | | too big for the server |
| Qwen3.5-9B Q4/Q8 | 5060 Ti | 7/9 | 38 tok/s | llm-small today |

- **Ops bench** (Claude Code driven by the local model, 6 tasks): Bonsai passed the short fixes (t2, t3) and failed
  all four long-reading tasks (runaway replies over 16K tokens; context full and compaction returned nothing). Qwen4
  passed t1-t3; t4-t6 pending (2026-12-04).
- **Cache per 128K session** (computed from the model files, q8): Qwen4 ~1.5 GB (1 layer in 4 has full attention,
  2 KV heads), Bonsai ~4.6 GB. Qwen4 suits many parallel sessions.
- **Sampling**: Qwen4 thinking: temperature 1.0, top_p 0.95, top_k 20; Qwen3.6: 0.6/0.95/20. Qwen4 has
  `reasoning_effort` off/low/high/xhigh in its template (`chat_template_kwargs`), default high. An effort A/B is
  running (2026-12-04).
- **MTP** (built into the unsloth quants, `--spec-type draft-mtp`): Bonsai 22 -> 29 tok/s.
- Qwen4 needs llama.cpp with qwen4_moe (image `llama.cpp:server-cuda-q4`, build 12977; PC b12987).

Do not: call a model through Claude Code with the model name `local` (unknown names add extra system text; use
`claude-sonnet-4-5`, #2984). Judge a model by one run: reps differ (the diagnoser bench runs 3).
