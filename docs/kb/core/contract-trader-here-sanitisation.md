---
id: core.contract-trader-here-sanitisation
title: Strings spliced into the trader prompt's [here] block must be guillemet-free and control-free
kind: contract
area: core
topics: [llm, trader, prompt]
sources: ["src/engine/llm/trader_prompt.cpp:Trader_BuildSystem", "src/engine/llm/trader_prompt.cpp:Trader_BuildTurn", "src/space/trader_here.cpp:CleanPart", "src/engine/llm/trader_prompt.cpp:Trader_SanitizePlayerLine"]
paths: [src/engine/llm/trader_prompt.cpp, src/space/trader_here.cpp, src/space/trader.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-factcheck-5495
status: draft
---
Trader_BuildSystem (src/engine/llm/trader_prompt.cpp) builds the trusted system prompt; its [here] block holds the `place:`, `time:` and `them:` lines, filled by Trader_PromptCtxFor (src/space/trader.cpp): place from the biome and weather names, time from the world clock, `them` the fixed text "a customer". The player's words are not in it: Trader_BuildTurn wraps the player line in UTF-8 guillemets - the byte pairs \xc2\xab and \xc2\xbb - so those pairs are the delimiter around the one untrusted part of the prompt. A world-derived string spliced into the trusted part must therefore contain no \xc2\xab / \xc2\xbb pair and no control byte. TraderHere_PlaceText (src/space/trader_here.cpp) passes both names through CleanPart: each control byte becomes exactly one space, then each guillemet pair becomes a space, runs collapse, ends are trimmed, ASCII is lowercased, and each part is capped at 40 bytes with the cut backed up to a UTF-8 character boundary. TraderHere_TimeText builds its text from numbers and fixed words only.

Gotcha: a cleaner that DELETES control bytes can join \xc2 and \xab into a new pair (test input \xc2\x01\xab), and a plain resize(40) can cut a two-byte character in half.

The player line: `TextSafe_Sanitize` keeps guillemets, so `Trader_SanitizePlayerLine` (src/engine/llm/trader_prompt.cpp) strips the
pairs AFTER sanitizing. Never byte-pair strip raw input: `C2 C2 AB AB` loses the middle pair and leaves a new one.
Sanitizer output is valid UTF-8, where a pair scan matches only real guillemets; then collapse spaces and trim again.
