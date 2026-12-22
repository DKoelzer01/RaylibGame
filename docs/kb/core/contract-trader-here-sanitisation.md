---
id: core.contract-trader-here-sanitisation
title: Strings spliced into the trader prompt's [here] block must be guillemet-free and control-free
kind: contract
area: core
topics: [llm, trader, prompt]
sources: ["src/space/trader_prompt.cpp:Trader_BuildSystem", "src/space/trader_prompt.cpp:Trader_BuildTurn", "src/space/trader_here.cpp:CleanPart", "#3104", "job 20261214-190759716-957f", "src/space/trader.cpp:Trader_SanitizePlayerLine"]
paths: [src/space/trader_prompt.cpp, src/space/trader_here.cpp, src/space/trader.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-14 a99f38b3 Core
status: draft
---
Trader_BuildSystem (src/space/trader_prompt.cpp) builds the trusted system prompt; its [here] block holds the `place:`, `time:` and `them:` lines, assembled from world data (biome and weather names) and the player's utterance. Trader_BuildTurn wraps the player line in UTF-8 guillemets - the byte pairs \xc2\xab and \xc2\xbb - so those pairs are the delimiter around the one untrusted part of the prompt. A world-derived string spliced into the trusted part must therefore contain no \xc2\xab / \xc2\xbb pair and no control byte: TraderHere_PlaceText / TraderHere_TimeText (src/space/trader_here.cpp) sanitise every part with CleanPart - each control byte becomes exactly one space (never deleted: deleting joins bytes that were not adjacent into a pair), then each guillemet pair becomes a space, runs collapse, ASCII is lowercased, and each part is capped at 40 bytes with the cut backed up to a UTF-8 character boundary.

Gotcha (the first #3104 job): a single-pass cleaner that DELETES control bytes left \xc2 and \xab adjacent in the output - the input \xc2\x01\xab bypassed it - and a plain resize(40) cap can cut a two-byte character in half.

The player line: `TextSafe_Sanitize` keeps guillemets, so `Trader_SanitizePlayerLine` (src/space/trader.cpp) strips the
pairs AFTER sanitizing. Never byte-pair strip raw input: `C2 C2 AB AB` loses the middle pair and leaves a new one.
Sanitizer output is valid UTF-8, where a pair scan matches only real guillemets; then collapse spaces and trim again.
