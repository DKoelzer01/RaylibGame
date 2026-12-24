#pragma once
#include <string>
#include <utility>
#include <vector>
// Plan-hints reply (#4124): strict newline-terminated ASCII text, sibling of the trader reply (aivalidate_trade.cpp).
// Hints never carry culture, biome, builder, kind, position, orientation, seeds or terrain.
struct PlanHints {
    std::string purpose, size, era, building;  // empty = unset
    std::string roof, windows, decor;  // empty = unset
    int storeys = 0;   // 0 = unset
    int wear10 = -1;   // -1 = unset
    int budget = 0;    // 0 = unset
    std::vector<std::pair<std::string, std::string>> facts;  // {slot without @, text}, at most 4
};
struct PlanCtx {
    std::vector<std::string> purposes, sizes, eras, buildings, slots;
    std::vector<std::string> roofs, windows, decor;
    int maxStoreys = 0;
    int sizeBudget = 0;
};
// The plan-hints request sentence, in the wording of the `player` lines of resources/ai/evals/plan-building-v1.jsonl.
// Plan_RequestHints sends it; TEST(PlanRequest, EvalCasesGetEvalPromptAndGrammar) holds it equal to every case.
std::string Ai_PlanPrompt(const std::string& size, const std::string& purpose, int maxStoreys, int sizeBudget);
// The parser's id rules. The grammar builder and Plan_BuildRequest use them too, so no offered id fails to parse.
bool Ai_PlanWordOk(const std::string& s);  // purpose, size, building
bool Ai_PlanSlotOk(const std::string& s);  // a fact slot with its '@'
const std::vector<std::string>& Ai_PlanV2Allowed(const char* field);  // field "roof", "windows" or "decor"; empty for any other field.
bool Ai_ParsePlanText(const std::string& text, PlanHints* out, std::string* reason);
void Ai_ClampPlanHints(PlanHints* hints, const PlanCtx& ctx);
