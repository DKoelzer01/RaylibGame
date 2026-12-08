#include "ptpolicyllm.h"
#include "ptllm.h"
#include "ptjson.h"
#include "ptobserve.h"
#include "ptaction.h"
#include <algorithm>
#include <chrono>
#include <filesystem>
#include <thread>

const std::string& PtPolicy_SystemPrompt() {
    static const std::string s =
        "You are a new player of Ringbound, a survival and crafting game on a small planet. Each turn you read what you see and choose ONE action.\n"
        "Verbs, one example each:\n"
        "goto tree - walk to the nearest tree (also bush, stone, home, a machine, spot, water or clay)\n"
        "gather tree 4 - chop or pick that plant kind until you gained 4 items\n"
        "mine any_stone 8 - dig that block kind with your tool until you gained 8\n"
        "craft stone_pickaxe - craft an item from your inventory\n"
        "equip stone_pickaxe - hold a tool\n"
        "eat berries - eat food\n"
        "place campfire - place a machine at home\n"
        "insert campfire oak_log 2 - put items into a machine\n"
        "take campfire - take a machine's output\n"
        "use <machine> <action> - operate a machine (read about it first)\n"
        "wait 60 campfire - wait 60 seconds, or until the machine's output changes\n"
        "read recipes - list every recipe you know, with its inputs\n"
        "read recipe stone_pickaxe - the inputs of one recipe\n"
        "read quests - the task list\n"
        "read help - list the game's guide topics; read <topic> or read <item> - read that guide page or item page\n"
        "note campfire needs fuel - write one line into your handbook\n"
        "Reply with up to two lines starting THINK:, then exactly one line starting ACT: with the verb and its arguments.\n"
        "Rules: one action per reply; no coordinates; use read recipes when unsure what to craft; use note for what you learned.";
    return s;
}

PtPolicy_Llm::PtPolicy_Llm(PtLlmConfig c) : cfg(std::move(c)) {}

const char* PtPolicy_Llm::StopReason() const {
    return down ? "llm_down" : "policy_done";
}

bool PtPolicy_Llm::Call(const std::string& user, std::string& content) {
    promptTokens = completionTokens = 0; // a turn whose call fails must not repeat the last turn's usage
    for (;;) {
        const std::string dir = cfg.outDir.empty() ? std::filesystem::temp_directory_path().string() : cfg.outDir;
        const std::string path = dir + "/req.json";
        PtLlm_WriteFile(path, PtJson_ChatRequest(cfg.model, PtPolicy_SystemPrompt(), user, cfg.maxTokens));
        ++calls;
        PtLlmReply r = PtLlm_Call(cfg.url, path, cfg.timeoutS);
        modelMs += r.ms;
        if (r.ok && PtJson_Content(r.body, content)) {
            fails = 0;
            PtJson_Usage(r.body, promptTokens, completionTokens);
            return true;
        }
        if (++fails >= cfg.maxFails) {
            down = true;
            return false;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(cfg.retryWaitMs));
    }
}

bool PtPolicy_Llm::Next(const PtObs& obs, PtAction& out) {
    modelMs = 0;
    parsed = true;
    reply.clear();

    // Track recent turns: push obs.last if non-empty and different from the last entry
    if (!obs.last.empty() && (recent.empty() || recent.back() != obs.last)) {
        recent.push_back(obs.last);
        if (recent.size() > 8) recent.erase(recent.begin());
    }

    // Build handbook string
    std::string handbook;
    const auto& hb = PtAct_Handbook();
    for (size_t i = 0; i < hb.size(); ++i) {
        if (i > 0) handbook += "\n";
        handbook += hb[i];
    }

    std::string user = PtPrompt_Build(handbook, recent, PtObs_Text(obs));

    // Up to 2 attempts
    std::string content;
    for (int attempt = 0; attempt < 2; ++attempt) {
        if (!Call(user, content)) return false;
        reply = content;
        std::string err;
        if (PtPolicy_ReplyAction(content, out, err)) return true;
        // 2nd attempt: append retry hint
        if (attempt == 0) {
            user += "\n\nReply with one line: ACT: <verb> <args>";
        }
    }
    // After 2nd attempt also fails to parse
    parsed = false;
    out = PtAction{};
    out.verb = "wait";
    out.n = 1;
    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(PtPolicyLlm, SystemPrompt) {
    const std::string& p = PtPolicy_SystemPrompt();
    EXPECT_NE(p.find("ACT:"), std::string::npos);
    EXPECT_NE(p.find("goto "), std::string::npos);
    EXPECT_NE(p.find("gather "), std::string::npos);
    EXPECT_NE(p.find("mine "), std::string::npos);
    EXPECT_NE(p.find("craft "), std::string::npos);
    EXPECT_NE(p.find("equip "), std::string::npos);
    EXPECT_NE(p.find("eat "), std::string::npos);
    EXPECT_NE(p.find("place "), std::string::npos);
    EXPECT_NE(p.find("insert "), std::string::npos);
    EXPECT_NE(p.find("take "), std::string::npos);
    EXPECT_NE(p.find("use "), std::string::npos);
    EXPECT_NE(p.find("wait "), std::string::npos);
    EXPECT_NE(p.find("read "), std::string::npos);
    EXPECT_NE(p.find("note "), std::string::npos);
}

TEST(PtPolicyLlm, Defaults) {
    PtPolicy_Llm p({});
    EXPECT_EQ(p.Name(), std::string("llm"));
    EXPECT_STREQ(p.StopReason(), "policy_done");
    EXPECT_TRUE(p.LastParsed());
    EXPECT_EQ(p.cfg.maxFails, 5);
}
#endif
