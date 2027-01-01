#pragma once
#include <memory>
#include <string>
#include "llm/aivalidate_plan.h"
struct SiteBrief;
struct LlmRequest;
// Plan-hints LLM call (#4124): building hints through Llm_Submit, the trader talk pattern.
// Hints never carry culture, biome, builder, kind, position, orientation, seeds or terrain: PlanHints has no such fields.
bool Plan_LlmEnabled();  // true when env flag RAYLIBGAME_PLAN_LLM is set (EnvFlagOr, default false)

struct PlanHintsReply {
    PlanHints hints;         // seeded picks from ctx on fallback (Plan_FallbackHints); through Ai_ClampPlanHints on success
    bool usedFallback = true;
    std::string reason;      // request-build or Ai_ParsePlanText reason; empty on gate-off or transport failure
};
// The request as the plan-building eval (#5216) poses it: one user message Ai_PlanPrompt(size, purpose, ctx caps), no
// persona, unfenced (prefenced: size and purpose are checked first), maxTokens 128, and the grammar of the
// layout_hints_building schema built from ctx's vocabularies. No deadline: Plan_HintsStart sets it.
// false + *err (may be null): size or purpose not in ctx.sizes / ctx.purposes or not [A-Za-z0-9_-]+, or the schema or
// grammar is unavailable.
// The engine backend wraps the message in ChatML; the eval does the same for these cases (AiEval_PromptIds).
bool Plan_BuildRequest(const PlanCtx& ctx, const std::string& size, const std::string& purpose,
                       LlmRequest* out, std::string* err);
// Seeded fallback hints: high-bit LCG picks, clamped; requested size/purpose win when in vocab.
PlanHints Plan_FallbackHints(const PlanCtx& ctx, unsigned seed, const std::string& size = "", const std::string& purpose = "");
enum class PlanHintsState { Idle, Waiting, Done };
// Heap state the submit callback captures by value, so a moved or destroyed job cannot dangle it.
struct PlanHintsJobState {
    bool cancelled = false, done = false, ok = false;
    std::string text;
};
struct PlanHintsJob {
    PlanHintsState state = PlanHintsState::Idle;
    unsigned id = 0;              // LlmRequestId
    double deadlineSec = 0.0;     // submit anchor only: absolute steady_clock seconds, start + budget (duration = deadlineSec - submit); not a Poll cutoff
    PlanCtx ctx; std::string size, purpose; unsigned seed = 0;
    PlanHintsReply reply;         // seeded fallback preloaded by Start; replaced on success
    std::shared_ptr<PlanHintsJobState> shared;  // callback result; null when never started
    PlanHintsJob() = default;
    ~PlanHintsJob();
    PlanHintsJob(PlanHintsJob&&) noexcept;
    PlanHintsJob& operator=(PlanHintsJob&&) noexcept;
    PlanHintsJob(const PlanHintsJob&) = delete;
    PlanHintsJob& operator=(const PlanHintsJob&) = delete;
};
enum class PlanHintsPoll { NotReady, Ready, Failed };
// Start: false if already Waiting, or if it settled at once (flag off / Plan_BuildRequest fails:
// state Done, reply is the seeded fallback, reason set only for build failure). True: state Waiting,
// returns at once after Llm_Submit. Start sets request.deadlineSec = now + budget; the pump recomputes
// it from run start for priority 0.
bool Plan_HintsStart(PlanHintsJob& job, const PlanCtx& ctx, const std::string& size,
                     const std::string& purpose, unsigned seed = 0);
// Poll: calls Llm_Pump() when Waiting. Ready = callback Ok and Ai_ParsePlanText + Ai_ClampPlanHints
// succeeded (reply.usedFallback false). Failed only when the callback settles not-Ok or parse/clamp
// fails; reply stays the seeded fallback. Done: Ready if !usedFallback else Failed. Idle: NotReady.
// Poll on a settled job does not pump.
PlanHintsPoll Plan_HintsPoll(PlanHintsJob& job);
// Test-only: override the budget (seconds) Start anchors request.deadlineSec with.
void Plan_HintsDeadlineSecForTests(double sec);
// Cancel: Llm_Cancel(id) if Waiting, then reset job to Idle (late replies then find no callback).
void Plan_HintsCancel(PlanHintsJob& job);
// Blocking form kept only for eval/tests, renamed: Start then poll with 1 ms sleeps until Ready/Failed
// or g_planHintsDeadlineSec elapse, then Cancel and return the seeded fallback reply.
PlanHintsReply Plan_RequestHintsBlocking(const PlanCtx& ctx, const std::string& size,
                                         const std::string& purpose, unsigned seed = 0);

// Seam (#4124): the single merge for real replies and fallbacks: fill only empty
// roof/windows/decor, and only valid values; every other brief field is untouched.
void Plan_ApplyHintsToBrief(SiteBrief& brief, const PlanHints& hints);
// Production ctx from a brief: fixed sizes/eras/buildings, culture roofs (or the v2 roof
// vocabulary when the culture has none), and the brief's purpose/budget/storeys cap.
PlanCtx Plan_ProductionCtx(const SiteBrief& brief);
// Deterministic site seed: FNV-1a over the 8 little-endian bytes of each int64 coordinate.
unsigned Plan_SeedFromSite(long long x, long long y);
// Start hints for a brief: false (brief untouched) when already Waiting or the flag is
// off; on a build failure the seeded fallback is merged and false is returned. True: Waiting.
bool Plan_StartHintsForBrief(PlanHintsJob& job, SiteBrief& brief, unsigned siteSeed = 0);
// Poll hints for a brief, never blocking: Ready/Failed merge job.reply.hints and return true.
bool Plan_PollHintsForBrief(PlanHintsJob& job, SiteBrief& brief);
