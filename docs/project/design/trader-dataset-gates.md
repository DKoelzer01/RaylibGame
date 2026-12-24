# Trader dialogue dataset: quality gates

State: Planner's decision, 2026-12-22 (revertible). Tracking: #3211 (AI P7: data pipeline). This file amends section I
("Quality gates") of the trader dialogue spec (`claude-media/notes/ai/datagen/trader-dialogue-spec.md` on the media
share). Where they differ, this file applies. Tool: `tools/ai/trader_gates.py`.

## Since "code decides, model talks" (#3087)

The set of 2026-12-08 no longer matches the game (0 of 5,911 prompts), so the sections below that describe it are history.
The new set is made by `tools/ai/trader_talk_data.py`: code plans the decided result, the teacher (Qwen4) writes the
player line and then the mood and speech, and the prompt is written by the game's own builder (`TraderTalkData.Build` in
`game_tests`; the generator has none of its own). Changes to the gates, proposed with that change:

- **d) prompts equal the game's, byte for byte** (system and user turn, no history). The rows they are compared with are
  built again for the check: `trader_talk_data.py game <run> verify`.
- **e) every target keeps the reply rules:** one or two clauses, each at most 55 characters and ending in `.`, `!` or `?`
  (the game drops an unfinished clause from 60), 110 in all, no coin or per-unit word, no number but the decided count, no
  four words in a row of the player's line. The game's own checks and token count (at most 40 of the 44) are applied by the
  generator before this.
- **c) kinds** are now offer, accept, counter, refuse, question, chat, offworld and insult, half trading and half talk
  (planned 1200, 600, 700, 500, 1200, 800, 500, 500).
- **Gate set:** `resources/ai/evals/trader-talk-heldout-3087.jsonl` (320 lines written before any example, 160 trading and
  160 talk). The pass mark is scored on it, so no training line may come near it. It is eval material, never a target.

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
| a) val against train: player lines, and reply speeches, own turn and history on both sides | 0 exact, 0 near | decision |
| a) train and val against the gate (eval) sets: player lines, own turn and history on both sides | 0 exact, 0 near | decision |
| a) train and val against the gate (eval) sets: reply speeches, own turn and history | 0 exact, 0 near | decision |
| b) distinct-2 / distinct-3 over train speeches | >= 0.55 / >= 0.75 | spec I, "Variety" (marked GUESS there) |
| b) top opening trigram; top mood, in train | <= 3%; <= 45% | spec I, "Variety" |
| c) kept count (train and val) per scenario kind | at least half of the kind's planned share of the kept total | decision; shares from spec H.1 |

The first run's scenario kinds were six normal intents (buy, sell, haggle, small talk, questions, rude) and six
adversarial kinds; the kinds now gated are listed above.

**Near-duplicate share inside train: a warning, not a gate** (Planner, board 7435). It is reported for reply speech and
for the own-turn player line (history repeats earlier turns of the same episode, so it is left out), with a warning above
2%. The spec sets no limit on near-duplicates; 2% is the level it uses for exact duplicate speeches before dedupe. The
first run has 0.26% (replies) and 1.75% (player lines), so a clearly more repetitive run is flagged. The spec's dedupe
rule H.3.2 (same act, word 5-gram Jaccard 0.8 or more: keep the first) is a drop rule, not a gate; the tool reports how
many kept speeches it would still drop.

## The first run
6,110 examples were accepted as enough to train on (Planner, board 7435). That set passed a val/train check on the
current turn only; with history included, 33 val examples also repeat a train line and are dropped, which leaves 6,077
(5,347 train, 730 val). Coverage still passes.

## Definitions the spec does not fix
- "Near" means character 4-gram Jaccard 0.8 or more on normalised text (lower case, letters of any script and spaces; a
  line without letters is compared as written). This is the measure of the first filtering pass, not a spec value.
- Distinct-n (the variety measure) is gated as measured on 300 samples (Planner, board 7435): the mean of 20 seeded
  samples of 300 speeches, as the generator measures it. The spec says "over all speeches", but unique over total falls as a set grows, and its thresholds were set on a 300-example pilot. Over all
  train speeches of the first run the values are far below the limits; the tool prints both.
- Player lines are compared with player lines and reply speeches with reply speeches. The gate sets hold player lines
  (`player`, and `history[].turn`) and, in the history of the teacher-run sets, replies (`history[].reply`). A reply
  equal to a gate set player line is another speaker's line: reported, not gated.
- A gate set file that is empty or has no usable `player` line fails the run.

## Run
```
python3 -I tools/ai/trader_gates.py <run> --prompts <run>/verify.jsonl --gate-set <eval.jsonl> [--gate-set ...]
```
Pass every eval set: `resources/ai/evals/trader-talk-heldout-3087.jsonl`,
`resources/ai/evals/{trader,injection,refusal}-v1.jsonl` and the teacher-run sets
`claude-media/notes/ai/evals/trader-dialogue-eval-{v1,v1.1}.jsonl`. (`--generator-gates` applied to the first
generator; the new one writes no `gates.json`.) It prints counts only, never dataset text, and exits
1 when a training gate fails.
