#pragma once
#include <string>
#include <utility>
#include <vector>
// Plan-hints reply (#4124): strict newline-terminated ASCII text, sibling of the trader reply (aivalidate_trade.cpp).
// Hints never carry culture, biome, builder, kind, position, orientation, seeds or terrain.
struct PlanHints {
    std::string purpose, size, era, building;  // empty = unset
    int storeys = 0;   // 0 = unset
    int wear10 = -1;   // -1 = unset
    int budget = 0;    // 0 = unset
    std::vector<std::pair<std::string, std::string>> facts;  // {slot without @, text}, at most 4
};
struct PlanCtx {
    std::vector<std::string> purposes, sizes, eras, buildings, slots;
    int maxStoreys = 0;
    int sizeBudget = 0;
};
bool Ai_ParsePlanText(const std::string& text, PlanHints* out, std::string* reason);
void Ai_ClampPlanHints(PlanHints* hints, const PlanCtx& ctx);  // defined in a later chunk of this batch: do NOT define it here
