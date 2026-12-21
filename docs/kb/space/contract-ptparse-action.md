---
id: space.contract-ptparse-action
title: PtParse_Action splits an AI-playtester line into verb, a, b, n
kind: contract
area: space
topics: [playtester, parsing]
sources: ["src/space/ptparse.cpp:PtParse_Action", "#3097"]
paths: [src/space/ptparse.cpp, src/space/ptparse.h, src/space/ptaction.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
`PtParse_Action(line, PtAction& out, err)` (src/space/ptparse.cpp) trims, strips a leading "ACT:", lowercases (except a `note`), checks the verb is known
(goto, gather, mine, craft, equip, place, insert, take, use, eat, wait, read, note) and splits the rest into `a`, `b`, `n`:
- `wait`: a leading all-digit token is `n` (clamped 1..300) and `a` is the next token; "wait" alone is n=60.
- other verbs: a trailing all-digit token (needs >= 2 tokens) is `n` (clamped 1..999, default 1); `a` = first remaining token; `b` = the rest joined by single spaces.
- `note <text>`: `a` = the whole rest, trimmed, capped at 200 chars.
- goto/gather/mine/craft/equip/place/eat/take/read need `a`; insert/use need `a` and `b`. Errors: unknown_verb, missing_arg, empty.

Consequences: "insert campfire any_log fuel 2" gives b="any_log fuel" (the consumer strips a trailing "fuel" itself); "use anvil pick X" gives
b="pick X" (first word the action, rest the item). (Rules from the proposals, checked against the function name, not re-read line by line: unverified.)
