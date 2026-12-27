---
id: space.gotcha-trader-conversation
title: "Trader conversation: deal stays none, how a player line is cleaned, and where tests go"
kind: gotcha
area: space
topics: [llm, trader, testing]
sources: ["src/space/trader.cpp:Trader_Conversation_AddTurn", "src/space/trader.cpp:Trader_TalkBegin", "src/space/trader_talk.cpp:Trader_PlanTalk", "src/space/trader_reader.cpp:Trader_Decide", "src/engine/llm/trader_prompt.cpp:Trader_SanitizePlayerLine", "src/engine/textsafe.cpp:TextSafe_Sanitize", "#3104", "kb proposal 2192"]
paths: [src/space/trader.cpp, src/space/trader.h, src/space/traderpanel.cpp, src/space/trader_purse.cpp, src/space/trader_talk.cpp, src/space/trader_reader.cpp, src/engine/textsafe.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-27 028d0a58 coordinator-25
status: draft
---
The deal is decided in code before the model runs: `Trader_TalkBegin` sets `decided` and computes `Trader_PlanTalk` (via `Trader_Decide`, action/count/rule price) before `Llm_Submit`; the model reply only supplies mood and filtered clauses, and the deal line is rebuilt from the plan. `Trader_Conversation.deal` starts "none" and nothing writes it, so in game every turn is built with "deal: none".
`Trader_Conversation_AddTurn` keeps the last 3 turns and caps `round` at 3. A fallback reply records no turn.
Planner, revertible (board 7560): the panel clears the history before each send, so the game's prompt has none until
conversation KV reuse exists (re-reading one pair misses the 4 s deadline). `round` still counts.

Player line: `TextSafe_Sanitize` with `TextKind::Prompt` (drops invalid UTF-8 and control/format marks, TAB/LF/CR become
spaces, 512 bytes), then `Trader_SanitizePlayerLine` removes every « and » and collapses spaces, so the only guillemet pair
in a stored turn is the fence.

Tests: in trader.cpp's `RAYLIBGAME_UNIT_TESTS` block (`Trader_BuildRequest` is in an anonymous namespace). Fake a model
reply with `SetDevBackend(cmd)` / `ClearDevBackend()`; a failing command takes the fallback path.

`TraderTradeResult` names the side and item of a settled trade (`side`, `item`). `RAYLIBGAME_LLM_SCRIPTED_FILE` answers one
line per call, never a valid 3-line trade reply: a test that needs a valid deal reply uses the dev backend
(`tests/scenarios/ui_trader_panel_screen.cpp`).

Prices (`src/space/trader_price.cpp`, user ruling 12-22): an accepted reply's deal line is rewritten to the rule
price (the relationship tier's best price, `src/space/trader_rel.cpp`: opening prices wait for haggling, #5643), so the model's price never settles or shows. Speech clauses whose amounts disagree become a
template line (with no deal line the side is unknown and either side's price agrees), and streaming shows only finished agreeing clauses, so test partials need a closing `|` or second newline.
A test reply with a price in its speech must state the rule price (neutral egg: `one silver fifty` each).

Deals (#5643): the panel begins a talk with no wallet, then settles the reply's deal with `Trader_Settle` (single player
and host) or `NetClient_Trade` (joined). The wallet is `survival.copper`; each trader has a purse (`trader_purse.h`), so a
sale may move fewer items than asked (`result.qty`).
