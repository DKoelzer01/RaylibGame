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
verified: 2026-12-28 701cb44bc coordinator-24
status: draft
---
The deal is decided in code before the model runs: `Trader_TalkBegin` sets `decided` and computes `Trader_PlanTalk` (via `Trader_Decide`, action/count/rule price) before `Llm_Submit`; the model reply only supplies mood and filtered clauses, and the deal line is rebuilt from the plan. `Trader_Conversation.deal` starts "none" and nothing writes it, so in game every turn is built with "deal: none".
`Trader_Conversation_AddTurn` keeps the last 3 turns and caps `round` at 3. A fallback reply records no turn.
The panel passes its conversation to `Trader_TalkBegin`, and `Trader_TalkRequest` sends `conv->history` (last 3 turns)
only when `RAYLIBGAME_TRADER_HISTORY` is on (`Trader_HistoryEnabled`); otherwise the prompt gets no history.
`round` still counts either way.

Player line: `TextSafe_Sanitize` with `TextKind::Prompt` (drops invalid UTF-8 and control/format marks, TAB/LF/CR become
spaces, 512 bytes), then `Trader_SanitizePlayerLine` removes every « and » and collapses spaces, so the only guillemet pair
in a stored turn is the fence.

Tests: request-building tests for `Trader_BuildTalkRequest` are in trader_talk.cpp's `RAYLIBGAME_UNIT_TESTS` block (`Trader_BuildTalkRequest` is declared in trader_talk.h). Conversation and talk tests that fake a model reply with `SetDevBackend(cmd)` / `ClearDevBackend()` are in trader.cpp's `RAYLIBGAME_UNIT_TESTS` block; trader_talk.cpp has neither helper. A failing command takes the fallback path.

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
