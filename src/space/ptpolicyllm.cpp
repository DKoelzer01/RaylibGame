#include "ptpolicyllm.h"
#include "ptllm.h"
#include "ptjson.h"
#include "ptobserve.h"
#include "ptaction.h"
#include <algorithm>
#include <cctype>
#include <chrono>
#include <filesystem>
#include <thread>

const std::string& PtPolicy_SystemPrompt(bool look) {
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
        "Rules: one action per reply; no coordinates; goto stone means a loose stone to pick up - use mine any_stone to dig rock; use read recipes when unsure what to craft; use note for what you learned.";
    // (#3218) The look verb is offered only when a frame grab is wired up: it costs no game time, but it is a real
    // reply the policy has to follow with an action.
    static const std::string sLook =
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
        "look - see the game screen as an image (costs no game time; your next reply must be a real action). Use it when you are unsure what is around you, after a failed action, and about once every 8 turns\n"
        "note campfire needs fuel - write one line into your handbook\n"
        "Reply with up to two lines starting THINK:, then exactly one line starting ACT: with the verb and its arguments.\n"
        "Rules: one action per reply; no coordinates; goto stone means a loose stone to pick up - use mine any_stone to dig rock; use read recipes when unsure what to craft; use note for what you learned.";
    return look ? sLook : s;
}

bool PtPolicy_IsLook(const std::string& reply) {
    // (#3218) The last ACT: line wins, as in PtPolicy_ReplyAction: scan backward for the first line whose trimmed
    // start begins with "act:". A look is that verb alone - no arguments - so "look around" is not one.
    std::vector<std::string> lines;
    size_t start = 0;
    while (start <= reply.size()) {
        const size_t nl = reply.find('\n', start);
        std::string line = reply.substr(start, nl == std::string::npos ? std::string::npos : nl - start);
        if (!line.empty() && line.back() == '\r') line.pop_back(); // CRLF replies
        lines.push_back(line);
        if (nl == std::string::npos) break;
        start = nl + 1;
    }
    for (size_t i = lines.size(); i > 0; --i) {
        const std::string& line = lines[i - 1];
        size_t p = 0;
        while (p < line.size() && (line[p] == ' ' || line[p] == '\t')) ++p;
        const std::string head = line.substr(p, 4);
        std::string lower = head;
        for (auto& c : lower) c = (char)std::tolower((unsigned char)c);
        if (lower != "act:") continue;
        p += 4;
        while (p < line.size() && (line[p] == ' ' || line[p] == '\t')) ++p;
        const std::string rest = line.substr(p);
        size_t q = 0;
        while (q < rest.size() && rest[q] != ' ' && rest[q] != '\t') ++q;
        std::string word = rest.substr(0, q);
        for (auto& c : word) c = (char)std::tolower((unsigned char)c);
        if (word != "look") return false;
        while (q < rest.size() && (rest[q] == ' ' || rest[q] == '\t')) ++q;
        return q == rest.size(); // nothing but spaces may follow the verb
    }
    return false;
}

bool PtLlm_LookThisTurn(int turn, int every) {
    // (#3218) The auto-look rule: the every-th turn, counted from 1; every <= 0 means off.
    return every > 0 && turn > 0 && turn % every == 0;
}

PtPolicy_Llm::PtPolicy_Llm(PtLlmConfig c) : cfg(std::move(c)) {}

const char* PtPolicy_Llm::StopReason() const {
    return down ? "llm_down" : "policy_done";
}

bool PtPolicy_Llm::Call(const std::string& user, std::string& content, const std::string& imageB64) {
    for (;;) {
        const std::string dir = cfg.outDir.empty() ? std::filesystem::temp_directory_path().string() : cfg.outDir;
        const std::string path = dir + "/req.json";
        PtLlm_WriteFile(path, PtJson_ChatRequest(cfg.model, PtPolicy_SystemPrompt(cfg.frameGrab != nullptr), user, cfg.maxTokens, imageB64));
        ++calls;
        PtLlmReply r = PtLlm_Call(cfg.url, path, cfg.timeoutS);
        modelMs += r.ms;
        if (r.ok && PtJson_Content(r.body, content)) {
            fails = 0;
            int p = 0, c = 0;
            PtJson_Usage(r.body, p, c);
            promptTokens += p;
            completionTokens += c;
            totalPromptTokens += p;
            totalCompletionTokens += c;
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
    ++turns; // (#3218) this call is model turn number turns
    parsed = true;
    reply.clear();
    promptTokens = completionTokens = 0; // a turn whose call fails must not repeat the last turn's usage
    bool looked = false; // (#3218) one look per turn: the second ACT: look is not answered with another frame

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
    std::string image; // (#3218) base64 PNG sent with the retry after a look; "" while no frame is attached

    // (#3218) Auto-look: every cfg.lookEvery-th turn the prompt carries the frame on its own. The capture runs
    // here on the main thread, as the look verb's does; an empty grab attaches nothing.
    if (cfg.frameGrab && PtLlm_LookThisTurn(turns, cfg.lookEvery)) {
        ++looks;
        const std::string img = cfg.frameGrab(looks);
        if (!img.empty()) {
            image = img;
            user += "\n\n(a view of the scene is attached)";
        }
    }

    for (int attempt = 0; attempt < 2; ++attempt) {
        if (!Call(user, content, image)) return false;
        reply = content;
        // (#3218) A look costs no game time: grab the screen and ask again with the frame attached.
        if (cfg.frameGrab && !looked && PtPolicy_IsLook(content)) {
            looked = true;
            ++looks;
            const std::string img = cfg.frameGrab(looks);
            if (img.empty()) {
                ++looksEmpty;
                user += "\n\nlook failed: no frame is available. Reply with ACT: and a real action.";
            } else {
                user += "\n\nYou looked: the attached image is the game screen right now. Reply with THINK: and then ACT: and a real action (not look).";
                image = img;
            }
            if (!Call(user, content, image)) return false;
            reply = content;
        }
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

TEST(PtPolicyLlm, IsLook) {
    EXPECT_TRUE(PtPolicy_IsLook("THINK: x\nACT: look"));
    EXPECT_TRUE(PtPolicy_IsLook("ACT: LOOK  "));
    EXPECT_FALSE(PtPolicy_IsLook("ACT: look around"));
    EXPECT_FALSE(PtPolicy_IsLook("ACT: gather tree 2"));
    EXPECT_FALSE(PtPolicy_IsLook("no act"));
    EXPECT_FALSE(PtPolicy_IsLook("ACT: look\nACT: wait 1"));
}

TEST(PtPolicyLlm, LookThisTurn) {
    // (#3218) N = 3: turns 3, 6, 9 attach; 1, 2, 4, 5 do not. N = 0 (off): never.
    EXPECT_TRUE(PtLlm_LookThisTurn(3, 3));
    EXPECT_TRUE(PtLlm_LookThisTurn(6, 3));
    EXPECT_TRUE(PtLlm_LookThisTurn(9, 3));
    EXPECT_FALSE(PtLlm_LookThisTurn(1, 3));
    EXPECT_FALSE(PtLlm_LookThisTurn(2, 3));
    EXPECT_FALSE(PtLlm_LookThisTurn(4, 3));
    EXPECT_FALSE(PtLlm_LookThisTurn(5, 3));
    EXPECT_FALSE(PtLlm_LookThisTurn(3, 0));
    EXPECT_FALSE(PtLlm_LookThisTurn(9, 0));
    EXPECT_FALSE(PtLlm_LookThisTurn(1, -1));
}

TEST(PtPolicyLlm, SystemPromptLook) {
    const std::string& p = PtPolicy_SystemPrompt(true);
    EXPECT_NE(p.find("look - "), std::string::npos);
    EXPECT_EQ(PtPolicy_SystemPrompt(false).find("look - "), std::string::npos);
    EXPECT_NE(PtPolicy_SystemPrompt(true).find("about once every 8 turns"), std::string::npos);
    const std::string& base = PtPolicy_SystemPrompt(false);
    EXPECT_NE(base.find("ACT:"), std::string::npos);
    EXPECT_NE(base.find("goto "), std::string::npos);
    EXPECT_NE(base.find("gather "), std::string::npos);
    EXPECT_NE(base.find("mine "), std::string::npos);
    EXPECT_NE(base.find("craft "), std::string::npos);
    EXPECT_NE(base.find("equip "), std::string::npos);
    EXPECT_NE(base.find("eat "), std::string::npos);
    EXPECT_NE(base.find("place "), std::string::npos);
    EXPECT_NE(base.find("insert "), std::string::npos);
    EXPECT_NE(base.find("take "), std::string::npos);
    EXPECT_NE(base.find("use "), std::string::npos);
    EXPECT_NE(base.find("wait "), std::string::npos);
    EXPECT_NE(base.find("read "), std::string::npos);
    EXPECT_NE(base.find("note "), std::string::npos);
}

TEST(PtPolicyLlm, PromptGotoStoneRules) {
    EXPECT_NE(PtPolicy_SystemPrompt().find("goto stone means a loose stone"), std::string::npos);
    EXPECT_NE(PtPolicy_SystemPrompt(true).find("goto stone means a loose stone"), std::string::npos);
    EXPECT_NE(PtPolicy_SystemPrompt(true).find("spot, water or clay"), std::string::npos);
}
#endif
