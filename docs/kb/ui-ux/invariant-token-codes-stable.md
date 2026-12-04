---
id: ui-ux.invariant-token-codes-stable
title: A spell token's 2-letter code is never reused or renamed
kind: invariant
area: ui-ux
topics: [magic, spells, saves, protocol]
sources: [src/space/spelltokens.h, resources/data/spelltokens.txt, src/space/spellgraph.h, src/space/focusbooks.h, "#2591"]
paths: [resources/data/spelltokens.txt, src/space/spelltokens.h, src/space/spellgraph.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
Each row of `resources/data/spelltokens.txt` is `token <id> | <code> | <class> | <name> | <key value>...`. The `code` (2 lower-case letters, for example `rt`, `to`, `bu`, `bo`) is what a program text stores (`g1/rt@1_4,to@8_4,bu@15_4/0.0-1,1.0-2`), and program texts are saved in focus books and sent in `FocusEdit`/`FocusSlot` messages.

So: a code is unique, never reused for another token and never renamed. A token's index in `SpellTokens_All()` is in-memory only and never goes on the wire or in a save. Removing a token from the file makes saved programs that use it fail to parse (`SpellGraph_Parse` error `UnknownToken`).

New tokens: append a row with an unused code. Changing a token's numbers (cost, damage) is a balance change and safe; changing its `code` or deleting it is save-breaking.

**If broken:** players' inscribed spells turn into other spells or stop parsing after an update.
