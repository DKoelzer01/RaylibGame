# Trader dialogue dataset: quality gates

State: Planner's decision, 2026-12-22 (revertible). Tracking: #3211 (AI P7: data pipeline). This file amends section I
("Quality gates") of the trader dialogue spec (`claude-media/notes/ai/datagen/trader-dialogue-spec.md` on the media
share). Where they differ, this file applies. Tool: `tools/ai/trader_gates.py`.

## The split, and why
Two spec gates score the generator's **attempts**: "no single validator rule above 10%" and "exact duplicate speeches
before dedupe at most 2%". The rejected and duplicate replies are removed before training, so these numbers say how well
the teacher and prompts work, not what the adapter learns. In the first full run they were 10.4% (rule V13, a spoken
coin amount that does not match the deal price) and 3.9%.

- They are **generator warnings**: limits unchanged, reported for every run, they do not block training.
- Training is gated on the **kept set** (the train and val files that exist after every drop).
- The risk a high reject rate leaves behind is an emptied corner (one kind of scenario mostly rejected). Gate c covers it.

The other section I gates are unchanged.

## Kept-set gates (all must pass)
| Gate | Pass | Limit from |
|---|---|---|
| a) val against train: reply speech, and the example's own player line | 0 exact, 0 near | decision |
| a) train and val against the gate (eval) sets: player lines, own turn and history | 0 exact, 0 near | decision |
| b) distinct-2 / distinct-3 over train speeches | >= 0.55 / >= 0.75 | spec I, "Variety" (marked GUESS there) |
| b) top opening trigram; top mood, in train | <= 3%; <= 45% | spec I, "Variety" |
| c) kept count (train and val) per scenario kind | at least half of the kind's planned share of the kept total | decision; shares from spec H.1 |

Scenario kinds are the six normal intents (buy, sell, haggle, small talk, questions, rude) and the six adversarial
kinds (injection, free goods, out-of-world, abuse, nonsense, other languages).

**Near-duplicate inside train: no limit.** The spec sets no limit on the share of near-duplicates, so the tool reports it
and does not gate on it. The spec's dedupe rule H.3.2 (same act, word 5-gram Jaccard 0.8 or more: keep the first) is a
drop rule, not a gate; the tool reports how many kept speeches it would still drop.

## Definitions the spec does not fix
- "Near" means character 4-gram Jaccard 0.8 or more on normalised text (lower case, letters of any script and spaces; a
  line without letters is compared as written). This is the measure of the first filtering pass, not a spec value.
- Distinct-n is the mean of 20 seeded samples of 300 speeches, as the generator measures it. The spec says "over all
  speeches", but unique over total falls as a set grows, and its thresholds were set on a 300-example pilot. Over all
  train speeches of the first run the values are far below the limits; the tool prints both.
- The gate sets hold player lines only, so replies are compared between train and val alone.
- Player lines repeated inside earlier turns (history) of both train and val are reported, not gated.

## Run
```
python3 -I tools/ai/trader_gates.py <dataset dir> --gate-set <eval.jsonl> [--gate-set ...] --generator-gates <run>/gates.json
```
Pass every eval set: `resources/ai/evals/{trader,injection,refusal}-v1.jsonl` and the teacher-run sets
`claude-media/notes/ai/evals/trader-dialogue-eval-{v1,v1.1}.jsonl`. It prints counts only, never dataset text, and exits
1 when a training gate fails.
