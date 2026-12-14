#include "planhints.h"
#include <chrono>
#include <thread>
#include "llm.h"
#include "envflag.h"

bool Plan_LlmEnabled() {
    return EnvFlagOr("RAYLIBGAME_PLAN_LLM", false);
}

namespace {
// The user turn: ctx vocabularies as comma lists, the caps as integers, then the reply contract.
std::string Plan_BuildPrompt(const PlanCtx& ctx) {
    auto join = [](const std::vector<std::string>& v) {
        std::string s;
        for (size_t i = 0; i < v.size(); ++i) { if (i) s += ","; s += v[i]; }
        return s;
    };
    std::string p;
    p += "purposes: " + join(ctx.purposes) + "\n";
    p += "sizes: " + join(ctx.sizes) + "\n";
    p += "eras: " + join(ctx.eras) + "\n";
    p += "buildings: " + join(ctx.buildings) + "\n";
    p += "slots: " + join(ctx.slots) + "\n";
    p += "maxStoreys: " + std::to_string(ctx.maxStoreys) + "\n";
    p += "sizeBudget: " + std::to_string(ctx.sizeBudget) + "\n";
    p += "Reply with plan v1 building surface text only.\n";
    return p;
}
}  // namespace

PlanHintsReply Plan_RequestHints(const PlanCtx& ctx) {
    PlanHintsReply reply;  // empty hints, usedFallback true
    if (!Plan_LlmEnabled()) return reply;

    LlmRequest request;
    request.persona = "plan hints builder";
    request.messages.push_back({"user", Plan_BuildPrompt(ctx)});
    request.maxTokens = 128;
    // Llm reads deadlineSec as an absolute steady_clock-seconds mark, so the 2 s budget is added to now.
    const auto t0 = std::chrono::steady_clock::now();
    request.deadlineSec = std::chrono::duration<double>(t0.time_since_epoch()).count() + 2.0;

    bool done = false;
    LlmStatus status = LlmStatus::Failed;
    std::string text;
    const LlmRequestId id = Llm_Submit(request, [&](const LlmResult& result) {
        done = true;
        status = result.status;
        text = result.text;
    });
    // The scripted backend delivers on the pump; 1 ms keeps the main loop responsive while waiting.
    const auto deadline = t0 + std::chrono::duration<double>(2.0);
    while (!done && std::chrono::steady_clock::now() < deadline) {
        Llm_Pump();
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }
    if (!done) Llm_Cancel(id);

    if (!done || status != LlmStatus::Ok) return reply;

    PlanHints hints;
    std::string reason;
    if (!Ai_ParsePlanText(text, &hints, &reason)) {
        reply.reason = reason;
        return reply;
    }
    Ai_ClampPlanHints(&hints, ctx);
    reply.hints = hints;
    reply.usedFallback = false;
    return reply;
}
