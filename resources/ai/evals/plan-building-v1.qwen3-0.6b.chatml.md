---
author: claude
use: eval material only, never a training target (AI integration plan 2.5)
---

# Qwen3-0.6B on plan-building-v1 with the game's ChatML request (#5216)

Measured 2026-12-21 at 0317f878. Accuracy only (-O1 sandbox build, no timing). Replies:
`plan-building-v1.qwen3-0.6b.chatml.replies.jsonl`.

These scores are NOT comparable with the raw-prompt baseline in `plan-building-v1.qwen3-0.6b.md` (#5210): the prompt and
the forward path changed. The eval's grammar did not (both runs build `layout_hints_building_v1` from the case's `ctx`;
it is the game that gained the grammar). A difference between the two is not a gain or loss of the model.

- Model: `Qwen3-0.6B-Q8_0.gguf`, sha256 `9465e63a22add5354d9bb4b99e90117043c7124007664907259bd16d043bb031`, converted with `rbmconvert`. No adapter.
- Prompt: the case's `player` sentence as one ChatML user turn with the assistant generation prompt, as the game's
  engine backend sends `Plan_BuildRequest`'s request (`TEST(PlanRequest, EvalPromptIdsEqualGame)`).
- Decoding: greedy, serial path (`kLlmPathRef`, the game's default), `layout_hints_building` grammar built from the
  case's `ctx`, at most 128 new tokens.

## Command

Run inside `~/rg-sandbox/rb.sh <branch> -- '...'` with the model downloaded to /tmp/q.gguf:

```
cmake --build "$OUT/build" --target llmrun rbmconvert
rbmconvert /tmp/q.gguf /tmp/q.rbm
llmrun eval /tmp/q.rbm --cases resources/ai/evals/plan-building-v1.jsonl --out /tmp/ev --threads 4
```

The eval runner now writes each reply (`reply` in `eval_results.jsonl`). The 40 cases were run 4 per `llmrun eval`
call (each call on a 4-line slice of the cases file) over several sandbox runs, because one run did not fit the time
limit on a loaded host. The rows of those calls, concatenated unchanged, are
`plan-building-v1.qwen3-0.6b.chatml.eval_results.jsonl`. The replies file is derived from them, one line per row:
`id` = `id`, `tokens` = `gen_tokens`, `text` = `reply`.

## Eval runner summary

40 cases: gen_ok 40, schema_valid 40, act_ok 40, deal_ok 40, mention_ok 40, 2990 generated tokens.

These rates do not measure accuracy: the grammar forces the format and the vocabulary.

## Accuracy against the request sentence

Expected values are read from the `player` sentence ("Plan a SIZE PURPOSE building, at most N storeys, budget B.").
The main score is all four fields right.

| field | emitted | correct of 40 | note |
|---|---|---|---|
| intent | 40 | 36 | 30 cases have one allowed purpose, so the grammar forces it. Mixed cases (3 allowed): 6 of 10 |
| size | 0 | 0 | never emitted |
| storeys (1..N accepted) | 0 | 0 | never emitted |
| budget (exact) | 39 | 39 | omitted in 1 |
| all four | - | 0 | |

`building` was emitted in 40 cases and has no expected value. `era` and `wear` were never emitted (not requested).

Facts: every reply has exactly 4 `fact` lines (the grammar's maximum, 160 in total), each a slot name and a number.

## Failure examples

- p001, "Plan a small farm building, at most 3 storeys, budget 400.": size and storeys are missing.
  `intent farm / budget 400 / building barn / fact @store 1 / fact @store 2 / fact @store 3 / fact @store 4`
- p031, "Plan a small farm building, at most 1 storeys, budget 1800.": wrong purpose.
  `intent workshop / budget 1800 / building forge / fact @bench 1800` (four times)

The 4 intent misses (p031, p034, p037, p040) are all the mixed cases that ask for a farm; each answers `workshop`.

## Not covered

- Only the prompt ids are tested equal to the game's. The eval has its own generation loop; its replies were not
  compared with replies from the game's engine backend.
- The opt-in engine pool (`RAYLIBGAME_LLM_ENGINE_POOL=1`), which runs `kLlmPathTwin`.
- The 2 s deadline of `Plan_RequestHints`.
