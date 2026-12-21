#include "planhints.h"
#include <chrono>
#include <thread>
#include "llm.h"
#include "envflag.h"
#include "structplan.h"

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

void Plan_ApplyHintsToBrief(SiteBrief& brief, const PlanHints& hints) {
    if (!hints.purpose.empty()) brief.purpose = hints.purpose;
    if (!hints.size.empty()) brief.size = hints.size;
    if (!hints.era.empty()) brief.era = hints.era;
    if (!hints.building.empty()) brief.building = hints.building;
    if (hints.storeys != 0) brief.storeys = hints.storeys;
    if (hints.wear10 >= 0) brief.wear = static_cast<float>(hints.wear10) / 10.f;  // 0..9 -> 0.0..0.9
    if (hints.budget != 0 && hints.budget < brief.partBudget) brief.partBudget = hints.budget;  // budget only lowers
    for (const auto& f : hints.facts) {
        const std::string key = "@" + f.first;  // hint slot has no @, SiteBrief fact slot has it
        bool replaced = false;
        for (auto& e : brief.facts) if (e.first == key) { e.second = f.second; replaced = true; break; }
        if (!replaced) brief.facts.emplace_back(key, f.second);
    }
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "unit_helpers.h"
#include <fstream>
#include <stdlib.h>
#ifndef _WIN32
#include <unistd.h>
#endif

namespace {
void SetEnvVar(const std::string& name, const std::string& value) {
#ifdef _WIN32
    _putenv_s(name.c_str(), value.c_str());
#else
    setenv(name.c_str(), value.c_str(), 1);
#endif
}
void UnsetEnvVar(const std::string& name) {
#ifdef _WIN32
    _putenv((name + "=").c_str());
#else
    unsetenv(name.c_str());
#endif
}
PlanCtx MakeCtx() {
    PlanCtx ctx;
    ctx.purposes = {"farm", "mill"};
    ctx.sizes = {"small", "large"};
    ctx.eras = {"A", "B", "C"};
    ctx.buildings = {"mill", "hut"};
    ctx.slots = {"pit", "store"};
    ctx.maxStoreys = 3;
    ctx.sizeBudget = 500;
    return ctx;
}
bool HintsEmpty(const PlanHints& h) {
    return h.purpose.empty() && h.size.empty() && h.era.empty() && h.building.empty() &&
           h.storeys == 0 && h.wear10 == -1 && h.budget == 0 && h.facts.empty();
}
void SetDevBackend(const std::string& cmd) {
    SetEnvVar("RAYLIBGAME_PLAN_LLM", "1");
    SetEnvVar("RAYLIBGAME_LLM_DEV_BACKEND", "http://127.0.0.1:1/v1/chat/completions");
    SetEnvVar("RAYLIBGAME_PLAYTEST_LLM_CMD", cmd);
}
void ClearDevBackend() {
    UnsetEnvVar("RAYLIBGAME_PLAN_LLM");
    UnsetEnvVar("RAYLIBGAME_LLM_DEV_BACKEND");
    UnsetEnvVar("RAYLIBGAME_PLAYTEST_LLM_CMD");
}
}  // namespace

TEST(PlanRequest, DisabledByDefault) {
    UnsetEnvVar("RAYLIBGAME_LLM_SCRIPTED_FILE");
    UnsetEnvVar("RAYLIBGAME_PLAN_LLM");
    ASSERT_FALSE(Plan_LlmEnabled());
    const PlanHintsReply reply = Plan_RequestHints(MakeCtx());
    EXPECT_TRUE(reply.usedFallback);
    EXPECT_TRUE(HintsEmpty(reply.hints));
    EXPECT_TRUE(reply.reason.empty());
}

TEST(PlanRequest, ValidReplyClamped) {
#ifdef _WIN32
    const std::string cmd = "echo {\"content\":\"plan v1 building surface\\nintent farm\\nsize huge\\nstoreys 9\\nera A\\nwear 5\\nbudget 900\\nbuilding mill\\nfact @pit dig here\\nfact @den x\\n\"}";
#else
    const std::string cmd = "printf '%s' '{\"content\":\"plan v1 building surface\\nintent farm\\nsize huge\\nstoreys 9\\nera A\\nwear 5\\nbudget 900\\nbuilding mill\\nfact @pit dig here\\nfact @den x\\n\"}'";
#endif
    SetDevBackend(cmd);
    const PlanHintsReply reply = Plan_RequestHints(MakeCtx());
    ClearDevBackend();
    EXPECT_FALSE(reply.usedFallback) << reply.reason;
    EXPECT_EQ(reply.hints.purpose, "farm");
    EXPECT_EQ(reply.hints.size, "");     // "huge" is not in ctx.sizes, so clamping drops it
    EXPECT_EQ(reply.hints.storeys, 3);   // clamped to ctx.maxStoreys
    EXPECT_EQ(reply.hints.era, "A");
    EXPECT_EQ(reply.hints.wear10, 5);
    EXPECT_EQ(reply.hints.budget, 500);  // lowered to ctx.sizeBudget
    EXPECT_EQ(reply.hints.building, "mill");
    ASSERT_EQ(reply.hints.facts.size(), 1u);  // "den" is not a ctx slot, so it is dropped
    EXPECT_EQ(reply.hints.facts[0].first, "pit");
    EXPECT_EQ(reply.hints.facts[0].second, "dig here");
}

TEST(PlanRequest, GarbageTextFallsBack) {
    UnsetEnvVar("RAYLIBGAME_PLAN_LLM");
    const std::string path = UnitTest::ScratchDir() + "/plan_scripted.txt";
    { std::ofstream f(path); ASSERT_TRUE(f.good()); f << "hello there\n"; }
    SetEnvVar("RAYLIBGAME_PLAN_LLM", "1");
    SetEnvVar("RAYLIBGAME_LLM_SCRIPTED_FILE", path);
    const PlanHintsReply reply = Plan_RequestHints(MakeCtx());
    UnsetEnvVar("RAYLIBGAME_PLAN_LLM");
    UnsetEnvVar("RAYLIBGAME_LLM_SCRIPTED_FILE");
    EXPECT_TRUE(reply.usedFallback);
    EXPECT_TRUE(HintsEmpty(reply.hints));
    EXPECT_FALSE(reply.reason.empty());  // "no final newline": the scripted reply is one line
}
#endif  // RAYLIBGAME_UNIT_TESTS
