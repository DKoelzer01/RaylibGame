# In-game model stack and runtime

State: Designed (features.md, 2026-12-08). Area: research (owner of most steps: core). Pillar 9 in vision.md.
Flag: - (planned: `RAYLIBGAME_LLM_DEV_BACKEND`, dev only). Tracking: #3104 (bespoke in-engine inference runtime),
#3103 (research: small in-game model stack), #3105 (text safety layer), #3087 (fine-tuned small game model),
#3114-#3129 (runtime steps 0-12), #3140 (step 7d, responsiveness).

Sources (condensed here on 2026-12-08; the originals stay where they are):
- #3104 (bespoke in-engine inference runtime) issue body and comments (U1-U4 answers, shipping clarification)
- #3114-#3129 (runtime steps) issue titles, states and bodies; #3115 (interference probe) first numbers
- #3140 (step 7d, responsiveness) issue body
- #3087 (fine-tune a small game-specific model) issue body and comment
- docs/project/vision.md, pillar 9
- docs/notes/decisions.md, "Rulings 2026-11-23 (user)", in-game model stack, inference runtime and shipping entries
- kb_search "inference runtime": no card covers it yet (gap)

## What it is
Ringbound runs its own small language model inside the engine for NPC dialogue, planning, lore and tools: one shared
base model of about 2 B parameters with LoRA adapters, on a bespoke inference runtime in `src/engine` modelled on
llama.cpp and Basalt but with no dependency on either (#3104, user request 2026-12-07). The CPU path is the default;
a GL 4.3 compute path is opt-in and may be dropped. Every model the game uses ships in the install. All player text is
sanitised before it reaches the model (#3105). This is the base that voice and NPC dialogue (voice-and-npc-dialogue.md)
and the LLM layer of creature minds (creature-minds.md) build on.

## Design
(source: #3104 body; step issues; decisions.md)

Model:
- One model family; one ~2 B transformer base (the #3103 pick) with LoRA adapters (dialogue, planner, lore, tools),
  switched per request. Weights at Q6/Q8.
- Own file format `.rbm` (Q8_0 / Q6_K in ggml's block layouts) and adapter format `.rba`. Converted offline from
  llama.cpp-quantised GGUF by `rbmconvert` (with a `--synthetic` mode for tiny test models). The file is read into
  memory, not memory-mapped (a mapped-file fault cannot be caught under MinGW).
- Tokenizer: pre-tokeniser, BPE merges, chat template; Unicode tables ported from ggml/llama.cpp with MIT attribution.

CPU path (default):
- AVX2 kernels (matmul, attention, RMSNorm, RoPE), AVX-512/VNNI where present, CPUID dispatch, a scalar exact twin as
  fallback and reference. ggml's int8 dot loops ported with MIT attribution.
- A dedicated 2-thread pool pulls row chunks from a shared counter, with a core cap so the job system and the frame
  are never starved. Thread priority follows the request kind (not lowest, which would starve behind job workers).
- Checks that `-mavx2` code does not leak into shared inline functions; the w64devkit AVX alignment workaround.

GPU path (opt-in, droppable): GL 4.3 compute dispatched between frames inside a per-frame GPU budget, the same
pattern as the terrain density batches (#1924); about 1.5-3 s a reply (guess). GL 4.4-4.6 features behind runtime
checks. No second graphics API.

Serving:
- One scheduler thread; priorities (dialogue over background lore); chunked prompt reads (a fresh prompt read has a
  large fixed cost, Basalt's lesson); per-request deadlines, cancellation, a heartbeat watchdog. A stuck request may
  never hang or crash the game; memory caps.
- KV cache: a shared persona-prefix KV plus a per-NPC KV, both Q8, with DeltaNet state snapshots if the family is
  hybrid.
- Batching of several NPCs per forward step, mixed adapters (adapters as a low-rank add per row; 5-10% decode
  overhead, guess).
- Grammar-constrained sampling: a GBNF-like action-schema grammar compiled to per-token masks; seeded temperature,
  top-k/top-p. Every NPC reply must match a schema.
  Trader reply wire format (user ruling 2026-12-09, #3327; not JSON, about 3x fewer tokens): three text lines and a
  final newline. Line 1 `<act> <mood>`; line 2 one to three speech clauses joined by `|`, each matching
  `^[A-Za-z'][A-Za-z ,.;!?'-]{1,69}$`; line 3 `-` or `<sell|buy> <item> <qty> <price>` matching
  `^(sell|buy) ([a-z][a-z0-9_]{1,31}) ([1-9][0-9]{0,2}) ([1-9][0-9]{0,4})$`. The acts offer, counter and accept need
  the deal line, every other act needs `-`. The limits are the datagen validator's (deweyserver datagen/trader);
  the game accepts exactly what it accepts. Code: `Ai_ParseTradeText` / `Ai_RenderTradeText` / `Ai_ValidateTradeReply`
  (src/engine/llm/aivalidate_trade.cpp) and `AiGrammar_TradeText` (aigrammar.cpp); the reply travels as an `AiJson` Str,
  the object `{act, mood, deal, say}` is what parse returns. `llmrun check trade_reply <file.jsonl>` validates and
  also runs the compiled grammar over each line's `out`.

Game API: `llm.h`, async with callbacks on the main thread; a settings stub (off, CPU, GPU); weights detection; a
scripted fallback for "off" and failures, so NPC features can start before the runtime exists. A dev-only backend
calls a local llama.cpp server through the #3101 curl transport behind `RAYLIBGAME_LLM_DEV_BACKEND`; it is never shipped
or on by default.

Gates and stop points:
- Step 0 / 0b: if the frame cost cannot meet the pass line, report and fall back to the 0.8 B default or no live model.
- Step 4: must match llama.cpp per layer within two spec rounds, or the work stops.
- Step 5: the bespoke CPU path's tokens/s is compared with llama.cpp's on the same model, quant and threads as a
  baseline only. The earlier "0.8x or stop" gate was lifted by the user on 2026-12-09 (see Decisions): the game must
  never need a separate program beside it, so the runtime goes ahead whatever the ratio.

Tests: per-layer golden against llama.cpp reference logits (tolerance bands; synthetic model in CI, a real 0.8 B
golden on the runner); tokenizer golden; adapter golden against `llama.cpp --lora`; CPU/GPU parity like the terrain
twin; perf scenes for tokens/s and frame cost on the user's PC (Ryzen 7 9800X3D, RTX 5070).

Training data and fine-tuning (#3087): a LoRA on an Apache-licensed base in the game's voice and fixed action format
(dialogues, trades, faction and settlement decisions, worker orders). Anthropic's usage terms bar training such models
on Claude outputs without written permission, so Qwen4 (Apache-2.0, on the user's PC) writes the training data; Claude
may write and judge the eval sets. Needs a dataset generator, an eval set (format validity, staying in character,
refusing out-of-rules requests such as prompt injection), versioned model files and a licence check.

## Decisions
- 2026-12-07 (user, #3104): the in-game model runs in a bespoke in-engine runtime, not a `llama-server` child process
  (replaces the #3103 report's recommendation). llama.cpp/ggml and Basalt are reference designs.
- 2026-12-07 22:37 (user, #3103 U1-U8): Qwen4 writes training data wherever Anthropic's terms bar Claude outputs;
  Claude may write and judge eval sets; one shared ~2 B base with LoRA adapters at Q6/Q8; training may run on the
  user's PC at any time until the user says otherwise (slot rules apply); all text input is sanitised against prompt
  injection (#3105).
- 2026-12-07 22:40 (user): local model integration in-engine and its training work are a fairly high priority; the
  user's PC is open for it. Runs hold the machine slot (`tools/slot.sh`), start hidden or unfocused and log what they
  ran; two sessions must not both load a model on the 5070 (12 GB holds one). The deweyserver 5060 Ti stays with
  code_worker except in posted Basalt windows (#3089 comment).
- 2026-12-07 23:58 (user, #3104 U1-U3): one model family; own runtime, llama.cpp used offline only, ggml's int8 loops
  and Unicode tables ported with MIT attribution; the GL path may be dropped.
- 2026-12-08 00:05 (user): everything the game uses ships in the install (base model, all adapters, policy nets,
  speech models if adopted); only extras (source files and assets, documentation) are separate downloads. The scripted
  fallback stays for "off" and failures. This replaces U4 (23:58), the plan's "optional pack the player places" and
  #3089 Q6 "weights an optional download". Note: the #3116 body still carries the older "others may be accessory
  downloads" wording; the 00:05 ruling wins.
- 2026-12-09 10:35 (user, #3120): the llama.cpp tokens/s comparison is a baseline for comparison, not a stop point. The
  shipped game never requires a separate program beside it, so the bespoke runtime continues whatever the ratio.
- 2026-12-08 01:08 (user, #3136): responsiveness features become step 7d (#3140); see voice-and-npc-dialogue.md.

## Build status and steps
All step issues open on 2026-12-08. code_grep on staging 770d59b8 finds no `llm.h`, probe or runtime code yet.

| Step | What | Issue | Owner, size | Depends on | State |
|---|---|---|---|---|---|
| 0 | Measure llama.cpp on 2 low-priority threads beside the walk bench (the #3074 numbers) | #3114 | Tools and CI, S | #3101, #3099 | open |
| 0b | Interference probe: 2 threads stream 1.6 GB through an int8 dot loop during the walk bench | #3115 | core, XS | - | In progress; first numbers below |
| 1 | `llm.h` API, dev llama.cpp backend, settings stub, weights detection, scripted fallback | #3116 | UI/UX with core, S | 0, #3101 | open |
| 2 | `.rbm` format, GGUF reader, rbmconvert, llmrun skeleton | #3117 | core, M | 0 | open |
| 3 | Tokenizer | #3118 | core, M | 2 | open |
| 4 | f32 reference and scalar twin forward pass, greedy decode | #3119 | core, M | 2, 3 | Forward pass landed (PR #3243); both goldens landed (see "Step 4 status") |
| 5 | AVX2 and AVX-512/VNNI kernels, row-chunk pool; llama.cpp comparison (baseline, not a gate) | #3120 | core, M | 4 | kernels, dispatch, pool, `llmrun bench` in review (see "Step 5 status") |
| 6 | Grammar compiler and constrained sampler | #3121 | core, M | 4 | Landed; compiler, masks and sampler (PR #3326), masked decode loop (PR #3370), DFA mask (PR #3390) (see "Step 6 status") |
| 7a | Scheduler, queue, deadlines, cancellation, heartbeat | #3122 | core, S | 5 | Landed; llm_sched.cpp, tests LlmSchedTest.* (priority order, chunked prompts, cancel, deadlines, heartbeat, KV budget) |
| 7b | Two-segment KV with shared persona prefixes (Q8) | #3123 | core, S | 7a | Landed; llm_prefix_cache.cpp (LlmPrefixCache.*) and shared prefixes in llm_sched.cpp (LlmSchedTest.SharedPrefixCountedOnce, SharedPrefixMatchesFresh) |
| 8 | LoRA adapters, `.rba` format | #3124 | core, S | 5 | Landed; .rba format and adapters in llm_adapter.cpp / llm_lora.cpp (LlmLora.RbaRoundTrip, LlmLora.AddMatchesManual, LlmLora.AbsentAdapterLeavesYUnchanged); golden vs llama.cpp on a synthetic adapter (LlmLoraGolden.Qwen3MatchesLlamaCpp, see "Step 4 status") |
| 7c | Batching across sequences and adapters | #3125 | core, S | 7b, 8 | open |
| 7d | Responsiveness (live prefill, prewarm, clause streaming, talk-over cancel, addressee gate) | #3140 | core with UI/UX, M | 7a, 7b, 1 | open |
| 9 | Bespoke backend behind `llm.h`; one trader NPC behind a flag, with #3105 | #3126 | UI/UX with core, M | 1, 6, 7b, 8, #3105 | open |
| 10 | Perf scenes `perf/llm-walk-cpu`; tune threads, priorities, job-pool trim | #3127 | core with Tools and CI, S | 9 | open |
| 11 | (droppable) GL 4.3 compute path, `--test-llm-gpu`, self-test | #3128 | Lighting and Graphics with core, L | 7c | open |
| 12 | Pruned head, speculative decoding, chunked DeltaNet prompt form | #3129 | core, S each | 10 | open |

#3115 first numbers (2026-12-08, -O3, quiet slot, one 20 s `--bench-walk` each, seed 42): probe off 154 FPS /
6.48 ms; on 107 FPS / 9.33 ms (+44%, 28 GB/s); on with NTA prefetch 137 FPS / 7.30 ms (+13%); on with a 20 ms pause per
pass 115 FPS / 8.73 ms. NTA prefetch removes about 70% of the cost. Single runs, no p99 yet; repeats, p99, NTA plus duty
cycling and a token-rate-matched pass rate come next.

## Step 5 status (#3120)
Code (src/engine/llm/): `llm_kernels.h` (dispatch API), `llm_k_avx2.cpp` and `llm_k_avx512.cpp` (Q8_0, Q6_K, Q4_K dot
kernels; ggml's sign/abs + maddubs technique, MIT, with a VNNI `vpdpbusd` form), `llm_dispatch.cpp` (CPUID via
`__builtin_cpu_supports`; `RAYLIBGAME_LLM_ISA=scalar|avx2|avx512` caps it), `llm_pool.*` (`LlmPool`: the caller plus
threads-1 workers pull row chunks from an atomic counter; priority per request kind, below normal or lowest;
`Llm_MatVecPool`), `llm_ktest.h` (shared test helper). Kernels use per-function `target` attributes, not per-file
`-mavx2`, so no AVX code can leak into a shared inline function, and only unaligned loads, so the MinGW stack-alignment
problem does not arise (no workaround flag was needed). Every kernel is bit-exact against the scalar twin `Llm_DotRowQ`
(integer sums are exact; the float step is the twin's); `LlmKernelAvx2.*`, `LlmKernelAvx512.*` and `LlmDispatch.*` pass
on this PC's Zen 5 (MinGW, -O3) and the AVX2 ones in the Linux sandbox. `Llm_MatVec` (twin path) already uses the
dispatch. `llmrun bench <q8|q6k|q4k> <threads> [tokens]` streams the weights of a Qwen3-1.7B-class model (28 layers,
7 matrices each, plus the 151936-row head; matvecs only, no attention) once per token.

Numbers (2026-12-09, this PC, -O3, quiet slot, 3 timed tokens after a warm-up, tokens/s of the matvecs):
| quant | threads | scalar | AVX2 | AVX-512 VNNI |
|---|---|---|---|---|
| Q8_0 (1.74 GB) | 1 | 8.9 | 16.2 | 17.1 |
| Q8_0 | 2 | 13.8 | 17.4 | 19.8 |
| Q6_K (1.35 GB) | 1 | 0.97 | 15.5 | 21.0 |
| Q6_K | 2 | 1.84 | 19.0 | 21.1 |
Two threads scale poorly (about 30 GB/s reached); the Q8_0 kernel does one horizontal integer sum per block and is the
next thing to tune.

llama.cpp baseline (2026-12-09, user OK 12:12; same PC, quiet slot, release b13104 `bin-win-cpu-x64`, its zen4 CPU
backend, `llama-bench -p 0 -n 64 -r 3`, tg64 tokens/s of the whole decode). Models: Qwen3-1.7B Q8_0 from
Qwen/Qwen3-1.7B-GGUF, Qwen3-1.7B Q6_K from unsloth/Qwen3-1.7B-GGUF, kept in `build/llm-baseline/models/`
(SHA256 Q8_0 `061b54da...cb1a`, Q6_K `6a9cadec...207a`). Ours is the AVX-512 matvec-only bench above, so the ratio is an
upper bound on our relative speed (attention at a short context is small, but our real forward pass is not measured; the
step 4 loader was not tried on this GGUF):
| quant | threads | llama.cpp tg64 | ours (matvec) | ratio |
|---|---|---|---|---|
| Q8_0 | 1 | 22.9 | 17.1 | 0.75 |
| Q8_0 | 2 | 24.9 | 19.8 | 0.80 |
| Q6_K | 1 | 25.5 | 21.0 | 0.82 |
| Q6_K | 2 | 30.1 | 21.1 | 0.70 |
llama.cpp itself saturates at 4 threads: Q8_0 27.0 (4) and 26.8 (8); Q6_K 31.4 (4) and 29.1 (8). This is a baseline, not
a gate (ruling 2026-12-09): the bespoke runtime continues whatever the ratio.

## Step 6 status (#3121, #3327)
Code (src/engine/llm/): `llm_grammar.*` (GBNF-like text to a byte NFA), `llm_gmask.*` (token trie, `GMask_Compute`,
`GMask_Advance`), `llm_sampler.*` (seeded greedy/top-k/top-p over the allowed tokens), `aigrammar.*` (the trade and goal
grammars built from a ctx), and now `Llm_GenerateMasked` (`llm_forward.cpp`): per step it computes the mask for the current
NFA set, `Samp_Pick`s among the allowed ids, advances the set by the token's bytes, and stops on eos (which the mask only
allows when the grammar accepts) or at maxNew. The grammar is a per-request argument (`llmrun gen <model.rbm> "<prompt>"
[maxNew] [ref|twin] --grammar <schemaId> [--ctx <json>]`). Tests: `LlmForward.MaskedGreedyStaysInGrammar`,
`MaskedSampledStaysInGrammar`, `MaskedMaxNewStopsUnfinished` (synthetic model and fixture vocab: the output matches the
grammar and the decode ends on eos). `llmrun check` already runs the compiled grammar on each trade reply (PR #3338).

Mask cost (`llmrun maskbench <model.gguf> trade_reply 200`, 2026-12-09, this PC, -O3, quiet slot, real Qwen3 vocab of
151,936 ids and 333,010 trie nodes, trade grammar with a two-item table, a 56-step walk of the grammar): trie build 34-36
ms once; `GMask_Compute` mean 20.0-21.8 ms per token (three Q8_0 runs; Q6_K 20.3), p50 26-30 ms, p95 42-45 ms, max 46 ms.
That was far over the 2 ms/token line and about a third of a token's matvec time (17-21 tokens/s): tracked in #3369
(grammar mask costs ~21 ms per token on the real vocab).

Mask cost after #3369 (2026-12-09, same machine, -O3, quiet slot, three runs of `llmrun maskbench <model.gguf> trade_reply 56`,
`--impl dfa`): the mask is now a lazy byte DFA (`llm_gdfa.*`: `GDfa`, `GDfa_Mask`, `GDfa_Advance`) walking a flat CSR copy of
the trie (`GFlatTrie`, flatten 14 ms once), with a per-state mask memo (LRU, cap 64) and a state cap (20000) that falls back
to the NFA path (`Llm_GenerateMaskedDfa`, `*fellBack`). Cold (fresh DFA, lazy fill included) mean 0.70-0.78 ms, p95
1.4-1.6 ms; warm (DFA kept, memo off) mean 0.64-0.69 ms, p95 1.2-1.4 ms; memo hit under 0.001 ms. The trade grammar
reaches about 295 DFA states and 30,000 filled transitions. The NFA oracle (`GMask_Compute`) stays and the new masks match
it byte for byte, eos included (`llmrun maskbench --verify --evals resources/ai/evals/trader-v1.jsonl`: 10 cases, 2204
steps, 0 mismatches on the real vocab; unit tests cover all 200 cases on the fixture vocab, cold, warm and memo cap 2).
The mask is no longer a cost worth tuning; the top-k lazy pick (design note option 3) was not needed.

Real decode and game cost (#3567, 2026-12-10, `llmrun decbench`, this PC (Ryzen 7 9800X3D), -O3, quiet slot, 1 thread, 300-token prompt, greedy, 3 runs, medians;
full table `notes/ai/2026-12-10-llm-runtime-measure-3567.md`). The forward pass has no thread pool (only `llmrun bench` uses it), and prefill is token by
token. Qwen3-1.7B Q8_0: decode 10.3 tok/s with the DFA mask (92 ms/token p50, 117 p95), 9.6 tok/s unmasked (101, 129); prefill 10-12 tok/s, so a 300-token prompt takes
26-29 s before the first token (8-token prompt: 0.9-1.1 s). Qwen3-0.6B Q8_0: decode 22.6 / 21.8 tok/s (43.5 / 45.2 ms), prefill 26 tok/s (11.4 s for 300 tokens; 8 tokens: 0.4 s).
The warm mask is 0.22 ms (0.2-0.5% of a token), 1.8-1.9 ms for the first mask of a grammar. Matvec-only `llmrun bench q8`: 14.5 / 15.8 / 22.3 tok/s at 1 / 2 / 4
threads, so the whole forward pass is about 1.5x the matvec time and the pool would give at most ~1.5x at 4 threads. Beside `perf/planet-view` (1 runtime thread, 1-2 runs
a row): game frame p50 4.9 ms alone vs 4.8-5.4, p95 5.6-5.8 vs 5.9-7.3, p99 6.7-6.9 vs 6.6-9.0 with the runtime busy; the runtime itself loses 15-25% of its idle speed.
Against the 0.3 s p50 / 1 s p95 first-token targets the current path misses by an order of magnitude on any prompt over ~10 tokens; the levers are batched prefill, the
shared prefix cache (#3123), the pool in the forward pass and the 0.6B tier.

## Step 4 status (#3119)
Forward step 4 is implemented, PR #3243. Code in src/engine/llm/llm_forward.cpp: `Llm_ForwardToken`,
`Llm_ForwardPrefill`, `Llm_ForwardSeqNoCache`, `Llm_ForwardRows`/`Llm_ForwardRowsRef`, greedy `Llm_Generate`;
tests `LlmForward.*` (shapes both paths, determinism, `TwinCloseToRef`, generate determinism and stop id,
no-cache equals cache). Both goldens vs llama.cpp have landed (ruling 2026-12-21): the golden model is Qwen3-0.6B (replaces the 0.8 B in the issue) and the per-layer comparison was dropped on purpose; the tests compare last-token logits. Base model, two prompts: LlmLlamaCppGolden.Qwen3TwinLogitsMatch (4 tokens) and Qwen3TwinLongPromptLogitsMatch (266 tokens, fixtures in tests/golden/llamacpp/long/), both in src/engine/llm/llm_llamacpp_golden_test.cpp (PRs #5171, #5203), against fixtures in tests/golden/llamacpp/ (PRs #5138, #5180). Adapter: LlmLoraGolden.Qwen3MatchesLlamaCpp (llm_lora_golden_test.cpp, PR #5169) against tests/golden/llamacpp_lora/ (PR #5140), whose adapter is SYNTHETIC. All three tests SKIP without the weights (RAYLIBGAME_QWEN3_GGUF, or ~/models/Qwen3-0.6B-Q8_0.gguf), so hosted CI does not run them; `.github/workflows/llm-golden.yml` runs them nightly (not on Thursdays, when the weekly regression needs the cpu runners) on a self-hosted runner (`tools/ci/llm_golden.sh`: pinned weights, red on missing or wrong weights or a skip).

## Open questions
- #3087 / #3103 U1: whether to ask Anthropic for written permission to train on Claude outputs. Listed as open in the
  #3087 comment; the #3103 U1 ruling (Qwen4 writes the data) applies meanwhile.
- The model family and size (2 B on the CPU go/no-go) wait on step 0 (#3114).
- The frame-cost pass line for steps 0/0b is defined in the plan, not in the sources read here.

## Not reached
Share notes are not readable from here:
- `Z:\claude-media\notes\research\2026-12-07-in-engine-inference-runtime-plan.md` (the runtime plan; section 8 steps)
- `Z:\claude-media\notes\research\2026-12-07-in-game-model-stack-research.md` (the #3103 report)
- `Z:\claude-media\notes\ai\2026-12-08-3115-probe-results.md` (probe note; numbers taken from the #3115 comment)

## World generation text content
Issue #3081 requests generating text content at world generation or idle time and storing it in the save file. This includes:
- Place, settlement, faction and named-bandit names
- Faction and settlement histories
- Ruin journals and notes for the two eras (#1465, #1468)
- Bounty and quest board text (#171)
- Rumours that point to POIs (#1692)

This will be implemented as a background task during world generation, with the generated text cached in the save file. The generation will use game facts (ruin era, faction events, bounty target) to ensure text matches the world. A fallback template system will ensure the world can generate without a model. Multiplayer clients will receive the host's generated text.

This feature will be implemented as part of the LLM runtime, using the same model stack but with dedicated adapters for world generation content. It will not impact runtime performance as all text is pre-generated and cached.
