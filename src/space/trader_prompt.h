#pragma once
#include <string>
#include <vector>
// wire2 trader prompt builder (#3104): reproduces exactly the system string and the user turn the
// trader adapter was trained on. Pure string functions; no GL, no LLM. The fixed system text is
// resources/ai/prompts/trader_system.txt; trader_prompt.cpp holds a byte-identical inline literal
// fallback for an unreadable resources/ tree (same pattern as kTraderReplyFallback in trader.cpp).
struct TraderPromptItem {
    std::string item;  // item id
    int qty = 0;       // units
    int lo = 0;        // price band lo, copper
    int hi = 0;        // price band hi, copper
};
struct TraderPromptCtx {
    std::string name, trade, temper, honesty, haggle, speech, of;
    std::vector<std::string> memory;   // empty renders as the single line "none"
    std::string place, time, them;     // [here] block values, rendered as-is
    std::vector<TraderPromptItem> stock, wants;
    std::vector<std::string> news;     // empty renders as the "[news]" header only
    int round = 0;
    int maxRounds = 3;
    std::string deal = "none";
};
// Fixed text (from the resource file, or the literal fallback when it cannot be read) with exactly
// one trailing newline stripped, then the [you] [memory] [here] [stock] [wants] [news] blocks,
// all lines "\n"-joined, no trailing newline.
std::string Trader_BuildSystem(const TraderPromptCtx& ctx);
// Three "\n"-joined lines, no trailing newline: "round: <round>/<maxRounds>", "deal: <deal>",
// then "them: " + the player line wrapped in the guillemets U+00AB and U+00BB.
std::string Trader_BuildTurn(const TraderPromptCtx& ctx, const std::string& playerLine);
