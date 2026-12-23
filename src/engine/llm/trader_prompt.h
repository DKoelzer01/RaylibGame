#pragma once
#include <string>
#include <vector>
// Serving-prompt builder (#3104): the fixed system text lives in resources/ai/prompts/trader_system.txt
// (read cwd-relative in binary, every '\r' erased); kTraderSystemFixed in trader_prompt.cpp is the
// inline fallback when the file cannot be read.
struct TraderPromptItem { std::string item; int qty; int lo; int hi; };
struct TraderPromptCtx { std::string name, trade, temper, honesty, haggle, speech, of; std::vector<std::string> memory; std::string place, time, them; std::vector<TraderPromptItem> stock, wants; std::vector<std::string> news; int round = 0; int maxRounds = 3; std::string deal = "none"; };
std::string Trader_BuildSystem(const TraderPromptCtx& ctx);
std::string Trader_BuildTurn(const TraderPromptCtx& ctx, const std::string& playerLine);
// The player line as the game puts it into Trader_BuildTurn: text-safe, guillemet-free, spaces collapsed (#3105).
std::string Trader_SanitizePlayerLine(const std::string& line);
std::string Trader_SharedPrefixText(); // #3598: the trader's fixed system text (the prompt file, else the inline fallback), identical for every trader and call; the leading sharedPrefix of every trader request
