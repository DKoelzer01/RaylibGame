# Trader small talk: one more training (#3087), fixed before the run

Written and pushed 2027-01-02, before training and before any reply of this run exists. The user chose one more training
(board 18745). No tuning after it: one run, one read, one result.

## Run
- Training rows: job 2602's rows (673 train, 66 val) plus the curve test's "all" rows (275 train, 26 val) together:
  948 train, 92 val. No row's customer line is near one of the 60 cases (difflib >= 0.85, checked by code, none dropped).
  train.jsonl sha256 starts c19e48f7de554c27, val.jsonl 6b646d69f87ba10d.
- Steps: 255, equal to job 2602, the better of the old arms on chat and question (2602 fits 23 and 25 of 60; "all" 17 and
  16). Settings otherwise as job 2602 (pilot.py; the learning-rate schedule follows the step count). 255 steps are about
  2.1 passes over 948 rows.
- Checkpoint: the final weights at step 255. No choice between checkpoints; val loss is reported only.

## Cases and reading
- The same 60 chat and question cases as the curve test (sha256 of the 60-case file starts 6d89cbe8912e8be0).
- Greedy sampling, same eval and prompt as the curve test.
- Two blind readers, neither knowing of the other, each all items. The sheet mixes this run's replies with job 2602's
  replies to the same cases, unmarked. Own words are marked ok / taste / harm / wrong; canned replies are counted by code.

## Lines (on this run's replies; both must hold for EACH reader)
- fits (own words marked ok) >= 30 of 60.
- bad (wrong + harm) <= 10 % of the replies in the model's own words.

Missed on either line or by either reader: this stops and goes back to the user. Nothing goes into the game before the
user has seen 20 raw replies side by side (10 chat, 10 question, drawn with seed 3087; job 2602 beside this run).

## Expectation (recorded, not a line)
About 25 of 60 fit and 16 of 59 bad: a miss is likely.

## Result (2027-01-02)
- GPU job 3090 trained 255/255 steps; val loss by pass 1.858, 1.679, after 1.677. Eval job 3104 (60 cases), built from
  staging f8afe2ae; llmrun sources are the same as in 2602's eval job 3063 (aff23333).
- MISSED: both lines, both readers. New run: reader A fits 6/60, bad 33/60 own (55 %); reader B fits 10/60, bad 27/60
  (45 %); canned 0/60.
- Job 2602 beside it (information): reader A fits 10/60, bad 27/59 (46 %); reader B fits 14/60, bad 20/59 (34 %);
  canned 1/60. The new run reads worse than 2602 for both readers. The cause of the miss is unknown. The new adapter did worse than job 2602's with more training rows at the same step count (255).
- Sheet of 119 items mixed and unmarked, two Sonnet readers, neither knowing of the other. The reply path used the
  existing game_tests build (staging 9d34abfe); written lines were not applied.
- Per the note, this stops and goes back to the user; nothing goes into the game.
