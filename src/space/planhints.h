#pragma once
#include <string>
#include "llm/aivalidate_plan.h"
struct SiteBrief;
// Plan-hints LLM call (#4124): building hints through Llm_Submit, the trader pattern (Trader_RequestTrade).
// Hints never carry culture, biome, builder, kind, position, orientation, seeds or terrain: PlanHints has no such fields.
bool Plan_LlmEnabled();  // true when env flag RAYLIBGAME_PLAN_LLM is set (EnvFlagOr, default false)

struct PlanHintsReply {
    PlanHints hints;         // empty (no fields set) on fallback; through Ai_ClampPlanHints on success
    bool usedFallback = true;
    std::string reason;      // Ai_ParsePlanText reason on parse failure; empty on gate-off or transport failure
};
// One request: persona "plan hints builder", one user message (Plan_BuildPrompt in planhints.cpp), maxTokens 128,
// deadlineSec = now (steady_clock seconds) + 2.0; Llm_Submit, then Llm_Pump loop (1 ms sleep) until the callback
// fires or 2.0 s elapse, then Llm_Cancel(id) if not done, as Trader_RequestTrade. Fallback (empty hints,
// usedFallback true) when: flag off; !done or status != LlmStatus::Ok; Ai_ParsePlanText fails. On success:
// Ai_ParsePlanText, then Ai_ClampPlanHints(&hints, ctx), store the hints, usedFallback false.
PlanHintsReply Plan_RequestHints(const PlanCtx& ctx);

// Seam (#4124 slice 1): map validated hints onto existing SiteBrief fields only.
// Unset hints (empty, 0 storeys, -1 wear10, 0 budget) leave the brief unchanged.
void Plan_ApplyHintsToBrief(SiteBrief& brief, const PlanHints& hints);
