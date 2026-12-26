#pragma once
#include <string>
#include "llm/aivalidate_plan.h"
struct SiteBrief;
struct LlmRequest;
// Plan-hints LLM call (#4124): building hints through Llm_Submit, the trader pattern (Trader_RequestTrade).
// Hints never carry culture, biome, builder, kind, position, orientation, seeds or terrain: PlanHints has no such fields.
bool Plan_LlmEnabled();  // true when env flag RAYLIBGAME_PLAN_LLM is set (EnvFlagOr, default false)

struct PlanHintsReply {
    PlanHints hints;         // seeded picks from ctx on fallback (Plan_FallbackHints); through Ai_ClampPlanHints on success
    bool usedFallback = true;
    std::string reason;      // request-build or Ai_ParsePlanText reason; empty on gate-off or transport failure
};
// The request as the plan-building eval (#5216) poses it: one user message Ai_PlanPrompt(size, purpose, ctx caps), no
// persona, unfenced (prefenced: size and purpose are checked first), maxTokens 128, and the grammar of the
// layout_hints_building schema built from ctx's vocabularies. No deadline: Plan_RequestHints sets it.
// false + *err (may be null): size or purpose not in ctx.sizes / ctx.purposes or not [A-Za-z0-9_-]+, or the schema or
// grammar is unavailable.
// The engine backend wraps the message in ChatML; the eval does the same for these cases (AiEval_PromptIds).
bool Plan_BuildRequest(const PlanCtx& ctx, const std::string& size, const std::string& purpose,
                       LlmRequest* out, std::string* err);
// Seeded fallback hints: high-bit LCG picks, clamped; requested size/purpose win when in vocab.
PlanHints Plan_FallbackHints(const PlanCtx& ctx, unsigned seed, const std::string& size = "", const std::string& purpose = "");
// Submits Plan_BuildRequest's request with deadlineSec = now (steady_clock seconds) + 2.0, then an Llm_Pump loop
// (1 ms sleep) until the callback fires or 2.0 s elapse, then Llm_Cancel(id) if not done, as Trader_RequestTrade.
// Fallback (seeded hints from ctx, usedFallback true) when: flag off; Plan_BuildRequest fails; !done or
// status != LlmStatus::Ok; Ai_ParsePlanText fails. On success: Ai_ParsePlanText, then Ai_ClampPlanHints(&hints, ctx),
// usedFallback false.
PlanHintsReply Plan_RequestHints(const PlanCtx& ctx, const std::string& size, const std::string& purpose, unsigned seed = 0);

// Seam (#4124 slice 1): map validated hints onto existing SiteBrief fields only.
// Unset hints (empty, 0 storeys, -1 wear10, 0 budget) leave the brief unchanged.
void Plan_ApplyHintsToBrief(SiteBrief& brief, const PlanHints& hints);
