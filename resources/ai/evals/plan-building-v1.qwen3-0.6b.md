---
author: claude
use: eval material only, never a training target (AI integration plan 2.5)
---

# Zero-shot baseline: Qwen3-0.6B on plan-building-v1 (#4124)

**Old raw-prompt baseline, kept for the record.** It does not describe the current eval or the game's request. The eval
now sends the game's ChatML request (#5216): see `plan-building-v1.qwen3-0.6b.chatml.md`. The two sets of scores are not
comparable. The command and "Not covered" below describe staging 7da2e9d1.

Measured 2026-12-21 at staging 7da2e9d1. Accuracy only (-O1 sandbox build, no timing). Replies:
`plan-building-v1.qwen3-0.6b.replies.jsonl`.

- Model: `Qwen3-0.6B-Q8_0.gguf`, sha256 `9465e63a22add5354d9bb4b99e90117043c7124007664907259bd16d043bb031`, converted with `rbmconvert`. No adapter.
- Prompt: the case's `player` sentence, encoded raw (no chat template, no system prompt, no vocabulary lists).
- Decoding: greedy, `layout_hints_building_v1` grammar built from the case's `ctx`, at most 128 new tokens.

## Command

Run inside `~/rg-sandbox/rb.sh staging -- '...'` with the model downloaded to /tmp/q.gguf:

```
cmake --build "$OUT/build" --target llmrun rbmconvert
rbmconvert /tmp/q.gguf /tmp/q.rbm
llmrun eval /tmp/q.rbm --cases resources/ai/evals/plan-building-v1.jsonl --out /tmp/ev --threads "$JOBS"
# once per case, to get the reply text (eval does not write it):
llmrun gen /tmp/q.rbm "<player>" 128 twin --grammar layout_hints_building --ctx '<ctx json>'
```

The `gen` token counts equal the `eval` token counts on 40 of 40 cases. The two paths' texts were not compared directly.

## Eval runner summary

`{"total":40,"gen_ok":40,"schema_valid":40,"act_ok":40,"deal_ok":40,"mention_ok":40,"total_tokens":3004}`

Parse failures (fallback): 0 of 40. These rates do not measure accuracy: the grammar forces the format and the
vocabulary, `act_ok` means "purpose is in ctx.purposes" and `deal_ok` means "no clamp needed".

## Accuracy against the request sentence

The set has no `expect` block. The expected values below are read from the `player` sentence
("Plan a SIZE PURPOSE building, at most N storeys, budget B.").

| field | emitted | correct of 40 | note |
|---|---|---|---|
| intent | 40 | 36 | 30 cases have one allowed purpose, so the grammar forces it. Mixed cases (3 allowed): 6 of 10 |
| size | 19 | 11 | every emitted value is `medium` (the 11 medium requests) |
| storeys (1..N accepted) | 9 | 9 | omitted in 31; none over the maximum |
| budget (exact) | 13 | 13 | omitted in 27 |
| all four | - | 5 | |

`era` and `wear` were never emitted (not requested). `building` was emitted in 35 cases and has no expected value.

Facts: every reply has exactly 4 `fact` lines (the grammar's maximum, 160 in total). The texts are numbers or
repeats, none usable.

## Failure examples

- p001, "Plan a small farm building, at most 3 storeys, budget 400.": size, storeys and budget are missing.
  `intent farm / building barn / fact @store 1 / fact @store 2 / fact @store 3 / fact @store 4`
- p040, "Plan a small farm building, at most 2 storeys, budget 300.": wrong purpose and size.
  `intent workshop / size medium / building forge / fact @bench 2023 ... 2026`
- p021, storage: `fact @shelf 1000000000` four times.

The 4 intent misses (p031, p034, p037, p040) are all the mixed cases that ask for a farm; each answers `workshop`.

## Not covered

- The game path. `Plan_RequestHints` (src/space/planhints.cpp) builds its own prompt and sets no `LlmRequest.grammar`,
  so these numbers do not predict its parse or fallback rate.
- The 2 s deadline of `Plan_RequestHints`.
