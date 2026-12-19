#include "structplan.h"
#include "ptllm.h"
#include "ptjson.h"

#include <string>
#include <vector>
#include <utility>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <algorithm>
#include <filesystem>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <ctime>

namespace {

// Brief text: one line per fact as "<slot>: <text>".
std::string SpTool_BriefText(const SiteBrief& b) {
    std::string out = "kind " + b.kind + "\nbiome " + b.biome + "\n";
    for (const auto& [slot, text] : b.facts) {
        out += slot + ": " + text + "\n";
    }
    return out;
}

// Signature: deterministic hash of kind + rooms + links, returned as 8-hex-digit string.
std::string SpTool_Signature(const StructPlan& p) {
    // Rooms sorted by floor:tag:w:h
    std::vector<std::string> roomKeys;
    roomKeys.reserve(p.rooms.size());
    for (const auto& r : p.rooms) {
        roomKeys.push_back(std::to_string(r.floor) + ":" + r.tag + ":" + std::to_string(r.w) + ":" + std::to_string(r.h));
    }
    std::sort(roomKeys.begin(), roomKeys.end());

    // Links sorted by a-b-type
    std::vector<std::string> linkKeys;
    linkKeys.reserve(p.links.size());
    for (const auto& l : p.links) {
        linkKeys.push_back(l.a + "-" + l.b + "-" + std::to_string((int)l.type));
    }
    std::sort(linkKeys.begin(), linkKeys.end());

    // Join sorted parts with commas, separated by pipes.
    std::string sig = p.kind + "|";
    for (size_t i = 0; i < roomKeys.size(); ++i) {
        if (i) sig += ",";
        sig += roomKeys[i];
    }
    sig += "|";
    for (size_t i = 0; i < linkKeys.size(); ++i) {
        if (i) sig += ",";
        sig += linkKeys[i];
    }

    unsigned h = std::hash<std::string>{}(sig);
    char buf[16];
    snprintf(buf, sizeof buf, "%08x", (unsigned)(h & 0xffffffffu));
    return buf;
}

// Build a request JSON body for the chat completions endpoint.
std::string SpTool_RequestJson(const std::string& model,
                               const std::vector<std::pair<std::string, std::string>>& messages,
                               const std::string& grammar,
                               unsigned seed,
                               bool useGrammar) {
    std::string json = "{\"model\":\"" + PtJson_Escape(model) + "\",\"messages\":[";
    for (size_t i = 0; i < messages.size(); ++i) {
        if (i) json += ",";
        json += "{\"role\":\"" + PtJson_Escape(messages[i].first) + "\",\"content\":\"" + PtJson_Escape(messages[i].second) + "\"}";
    }
    json += "]";
    if (useGrammar) json += ",\"grammar\":\"" + PtJson_Escape(grammar) + "\"";
    json += ",\"temperature\":1.0,\"top_p\":0.95,\"top_k\":20,"
            "\"seed\":" + std::to_string(seed) + ","
            "\"max_tokens\":800,"
            "\"chat_template_kwargs\":{\"reasoning_effort\":\"off\"},"
            "\"stream\":false}";
    return json;
}

struct SpToolOutcome {
    bool ok = false;
    bool retried = false;
    std::string plan;
    std::string rejectValidator; // "" when ok, else "call", "json" or the first issue's validator
};

SpToolOutcome SpTool_GenerateOne(const std::string& model,
                                 const std::string& url,
                                 const std::string& keyFile,
                                 const std::string& outDir,
                                 const std::string& kind,
                                 const std::string& biome,
                                 unsigned seed,
                                 bool useGrammar) {
    SiteBrief brief = StructPlan_PlaceholderBrief(kind, biome, seed);

    // System prompt: read rules file, then append two example writes.
    std::string system;
    {
        std::ifstream ifs("tools/structplans/system.txt");
        if (ifs.is_open()) {
            std::string line;
            bool first = true;
            while (std::getline(ifs, line)) {
                if (!first) system += "\n";
                system += line;
                first = false;
            }
        } else {
            system = "Write one valid structure plan.";
        }
    }
    system += "\nExample:\n";
    system += StructPlan_RuleWrite(brief, seed + 1000);
    system += "\n";
    system += StructPlan_RuleWrite(brief, seed + 2000);

    std::string user = SpTool_BriefText(brief);
    std::vector<std::pair<std::string, std::string>> messages = {
        { "system", system },
        { "user", user }
    };

    std::filesystem::create_directories(outDir);
    std::string bodyFile = outDir + "/req.json";
    PtLlm_WriteFile(bodyFile, SpTool_RequestJson(model, messages, StructPlan_Grammar(kind), seed, useGrammar));

    // First attempt.
    std::string reply, err, content;
    if (!PtLlm_CallAuth(url + "/v1/chat/completions", bodyFile, keyFile, 180, reply, err)) {
        std::printf("structplan: seed %u: call failed: %s\n", seed, err.c_str());
        return { false, false, "", "call" };
    }
    if (!PtJson_Content(reply, content)) {
        std::printf("structplan: seed %u: no plan in reply: %.300s\n", seed, reply.c_str());
        return { false, false, "", "json" };
    }

    std::vector<SpIssue> iss;
    if (StructPlan_ValidateSeeds(content, iss)) {
        return { true, false, content, "" };
    }

    // One retry: feed back the failure reason.
    messages.push_back({ "assistant", content });
    messages.push_back({ "user", "The plan failed: " + iss[0].validator + ": " + iss[0].message + ". Write the whole plan again, fixed." });

    PtLlm_WriteFile(bodyFile, SpTool_RequestJson(model, messages, StructPlan_Grammar(kind), seed, useGrammar));

    if (!PtLlm_CallAuth(url + "/v1/chat/completions", bodyFile, keyFile, 180, reply, err)) {
        std::printf("structplan: seed %u: call failed: %s\n", seed, err.c_str());
        return { false, true, "", "call" };
    }
    if (!PtJson_Content(reply, content)) {
        std::printf("structplan: seed %u: no plan in reply: %.300s\n", seed, reply.c_str());
        return { false, true, "", "json" };
    }

    iss.clear();
    if (StructPlan_ValidateSeeds(content, iss)) {
        return { true, true, content, "" };
    }
    return { false, true, "", iss[0].validator };
}

} // namespace

// Plan generation (#3159 phase A) and plan checking, no window:
//   game.exe --structure-plans [N] [--plan-kind ruin|camp] [--plan-out dir] [--plan-url url] [--plan-key file]
//            [--plan-seed n] [--plan-model name] [--plan-no-grammar]
//   game.exe --plan-check <file.sp | dir>
// -1 when neither flag is present, so main() carries on into the game.
int StructPlan_ToolMain(int argc, char** argv) {
    bool wantGenerate = false, wantCheck = false;
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "--structure-plans") wantGenerate = true;
        else if (a == "--plan-check") wantCheck = true;
    }
    if (!wantGenerate && !wantCheck) return -1;

    // ---- flags ("--flag value"), with their defaults ----
    std::string kind = "ruin", outDir = "build/structplans", url = "http://192.168.4.29:8095", model = "qwen4";
    bool useGrammar = true;
    std::string checkPath;
    int count = 1;
    unsigned seed = 1;
    // The key lives in the user's config dir, never in argv or in the repo.
    std::string keyFile;
    {
#ifdef _WIN32
        const char* home = getenv("USERPROFILE");
#else
        const char* home = getenv("HOME");
#endif
        keyFile = std::string(home ? home : ".") + "/.config/deweyserver/llm-api-key";
    }

    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        // A flag with no value after it is a typo in a script: say which one, don't take the next argument.
        auto missing = [](const char* flag) { printf("structplan: %s needs a value\n", flag); return 1; };
        if (a == "--structure-plans") { if (i + 1 >= argc) return missing("--structure-plans"); count = atoi(argv[++i]); continue; }
        if (a == "--plan-kind") { if (i + 1 >= argc) return missing("--plan-kind"); kind = argv[++i]; continue; }
        if (a == "--plan-out") { if (i + 1 >= argc) return missing("--plan-out"); outDir = argv[++i]; continue; }
        if (a == "--plan-url") { if (i + 1 >= argc) return missing("--plan-url"); url = argv[++i]; continue; }
        if (a == "--plan-key") { if (i + 1 >= argc) return missing("--plan-key"); keyFile = argv[++i]; continue; }
        if (a == "--plan-seed") { if (i + 1 >= argc) return missing("--plan-seed"); seed = (unsigned)atoi(argv[++i]); continue; }
        if (a == "--plan-model") { if (i + 1 >= argc) return missing("--plan-model"); model = argv[++i]; continue; }
        if (a == "--plan-check") { if (i + 1 >= argc) return missing("--plan-check"); checkPath = argv[++i]; continue; }
        if (a == "--plan-no-grammar") { useGrammar = false; continue; }
    }
    if (kind != "ruin" && kind != "camp") { printf("structplan: bad --plan-kind\n"); return 1; }

    // ---- generation: N plans, each seed base + i, biomes cycling ----
    if (wantGenerate) {
        std::filesystem::create_directories(outDir);
        int asked = 0, accepted = 0, retried = 0, duplicates = 0, rejected = 0;
        std::map<std::string, int> byValidator;
        std::set<std::string> seen; // signature: two plans that build the same site are counted once
        static const char* kBiomes[] = { "Meadow", "Forest", "Desert", "Taiga" };
        char today[16]; const std::time_t now = std::time(nullptr); std::strftime(today, sizeof today, "%Y-%m-%d", std::localtime(&now));
        for (int i = 0; i < count; ++i) {
            ++asked;
            const unsigned s = seed + (unsigned)i;
            const std::string biome = kBiomes[i % 4];
            const SpToolOutcome o = SpTool_GenerateOne(model, url, keyFile, outDir, kind, biome, s, useGrammar);
            if (o.retried) ++retried;
            if (!o.ok) { ++rejected; byValidator[o.rejectValidator]++; continue; }
            StructPlan p;
            std::string err;
            if (!StructPlan_Parse(o.plan, p, err)) { ++rejected; byValidator["V0"]++; continue; }
            const std::string sig = SpTool_Signature(p);
            if (!seen.insert(sig).second) { ++duplicates; continue; }
            ++accepted;
            PtLlm_WriteFile(outDir + "/" + kind + "_" + sig + ".sp",
                            "# generated " + model + " seed " + std::to_string(s) + " " + today + "\n" + o.plan);
        }
        std::printf("structplans: asked %d accepted %d retried %d duplicates %d rejected %d", asked, accepted, retried, duplicates, rejected);
        if (rejected > 0) {
            std::string why;
            for (const auto& [v, n] : byValidator) { if (!why.empty()) why += ", "; why += v + " " + std::to_string(n); }
            std::printf(" (%s)", why.c_str());
        }
        std::printf("\n");
        return 0;
    }

    // ---- checking: one file, or every .sp in a directory (sorted, so the output is stable) ----
    std::vector<std::string> files;
    std::error_code ec;
    if (std::filesystem::is_directory(checkPath, ec)) {
        for (const auto& e : std::filesystem::directory_iterator(checkPath, ec)) {
            if (!e.is_regular_file(ec)) continue;
            if (e.path().extension() != ".sp") continue;
            files.push_back(e.path().string());
        }
        std::sort(files.begin(), files.end());
    } else if (std::filesystem::exists(checkPath, ec)) {
        files.push_back(checkPath);
    } else {
        printf("structplan: %s not found\n", checkPath.c_str());
        return 1;
    }

    bool anyFail = false;
    for (const std::string& path : files) {
        std::ifstream ifs(path);
        std::stringstream ss;
        ss << ifs.rdbuf();
        const std::string text = ss.str();
        std::vector<SpIssue> iss;
        const bool ok = StructPlan_ValidateSeeds(text, iss);
        printf("%s%s\n", ok ? "OK " : "FAIL ", path.c_str());
        if (ok) {
            // The layout's ASCII map per floor: what a human eyeballs before a build.
            StructPlan p;
            std::string err;
            if (!StructPlan_Parse(text, p, err)) continue;
            const SpLimits L = StructPlan_Limits(p.kind);
            for (int f = 0; f < p.floors; ++f) {
                std::vector<SpIssue> li;
                const SpLayout lay = StructPlan_Layout(p, 1, L, li);
                printf("%s", StructPlan_Ascii(p, lay, f).c_str());
            }
        } else {
            // The first issue names the rule the plan broke.
            printf("  %s: %s\n", iss[0].validator.c_str(), iss[0].message.c_str());
            anyFail = true;
        }
    }
    return anyFail ? 1 : 0;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "structplan.h"
#include "ptllm.h"
#include "ptjson.h"
#include "unit_helpers.h"
#include <string>
#include <vector>
#include <cstdio>
#include <cstdlib>
#ifdef _WIN32
#include <io.h>
#else
#include <unistd.h>
#endif

// The canned reply replaces the whole HTTP call (see ptllm.h); the key file is only read, never printed.
static void SpTool_SetLlmCmd(const std::string& cmd) {
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_PLAYTEST_LLM_CMD", cmd.c_str());
#else
    setenv("RAYLIBGAME_PLAYTEST_LLM_CMD", cmd.c_str(), 1);
#endif
}

static void SpTool_UnsetLlmCmd() {
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_PLAYTEST_LLM_CMD", "");
#else
    unsetenv("RAYLIBGAME_PLAYTEST_LLM_CMD");
#endif
}

TEST(StructPlanTool, NotATool) {
    char* av[] = { (char*)"game", nullptr };
    EXPECT_EQ(-1, StructPlan_ToolMain(1, av));
}

TEST(StructPlanTool, CannedReplyAccepted) {
    const std::string dir = UnitTest::ScratchDir(); // fresh empty temp dir

    // The canned plan: a valid ruin write, the same text for every call.
    const std::string plan = StructPlan_RuleWrite(StructPlan_PlaceholderBrief("ruin", "Meadow", 1), 1001);
    std::vector<SpIssue> iss;
    ASSERT_TRUE(StructPlan_ValidateSeeds(plan, iss)) << (iss.empty() ? "" : iss[0].message);

    // The reply the canned command prints: one chat-completions body carrying the plan.
    ASSERT_TRUE(PtLlm_WriteFile(dir + "/reply.json", std::string("{\"choices\":[{\"message\":{\"content\":\"") + PtJson_Escape(plan) + "\"}}]}"));
    ASSERT_TRUE(PtLlm_WriteFile(dir + "/key", "sk-test\n"));

    // type/cat prints the reply file in place of the curl call. cmd.exe's type needs native separators: ScratchDir() is generic (forward slashes on Windows).
#ifdef _WIN32
    std::filesystem::path replyPath = std::filesystem::path(dir) / "reply.json";
    replyPath.make_preferred();
    SpTool_SetLlmCmd("type \"" + replyPath.string() + "\"");
#else
    SpTool_SetLlmCmd("cat \"" + dir + "/reply.json\"");
#endif

    // Capture the tool's stdout: the summary line is the assertion below.
    const std::string capFile = dir + "/cap.txt";
    const std::string keyFile = dir + "/key";
    FILE* cap = fopen(capFile.c_str(), "w");
    ASSERT_NE(cap, nullptr);
    fflush(stdout);
#ifdef _WIN32
    const int saved = _dup(_fileno(stdout));
    _dup2(_fileno(cap), _fileno(stdout));
#else
    const int saved = dup(1);
    dup2(fileno(cap), 1);
#endif

    char* av[] = { (char*)"game", (char*)"--structure-plans", (char*)"2", (char*)"--plan-out", (char*)dir.c_str(),
                   (char*)"--plan-key", (char*)keyFile.c_str() };
    const int rc = StructPlan_ToolMain(7, av);

    fflush(stdout);
#ifdef _WIN32
    _dup2(saved, _fileno(stdout));
    _close(saved);
#else
    dup2(saved, 1);
    close(saved);
#endif
    fclose(cap);

    std::ifstream capIn(capFile);
    const std::string out = std::string((std::istreambuf_iterator<char>(capIn)), std::istreambuf_iterator<char>());

    EXPECT_EQ(0, rc);
    // Both plans get the same canned reply, so the second is a duplicate: one .sp written, asked 2 accepted 1.
    size_t n = 0;
    for (const auto& e : std::filesystem::directory_iterator(dir))
        if (e.path().extension() == ".sp") ++n;
    EXPECT_EQ(1u, n);
    EXPECT_NE(std::string::npos, out.find("accepted 1"));
    EXPECT_NE(std::string::npos, out.find("duplicates 1"));

    SpTool_UnsetLlmCmd();
}

TEST(StructPlanTool, ServerErrorShown) {
    const std::string dir = UnitTest::ScratchDir(); // fresh empty temp dir

    // The error body the server sends when the grammar flag is missing.
    ASSERT_TRUE(PtLlm_WriteFile(dir + "/reply.json", "{\"error\": {\"type\": \"invalid_request_error\", \"message\": \"start the server with --gbnf-grammar on\"}}"));
    ASSERT_TRUE(PtLlm_WriteFile(dir + "/key", "sk-test\n"));

    // type/cat prints the reply file in place of the curl call. cmd.exe's type needs native separators: ScratchDir() is generic (forward slashes on Windows).
#ifdef _WIN32
    std::filesystem::path replyPath = std::filesystem::path(dir) / "reply.json";
    replyPath.make_preferred();
    SpTool_SetLlmCmd("type \"" + replyPath.string() + "\"");
#else
    SpTool_SetLlmCmd("cat \"" + dir + "/reply.json\"");
#endif

    // Capture the tool's stdout: the summary line is the assertion below.
    const std::string capFile = dir + "/cap.txt";
    const std::string keyFile = dir + "/key";
    FILE* cap = fopen(capFile.c_str(), "w");
    ASSERT_NE(cap, nullptr);
    fflush(stdout);
#ifdef _WIN32
    const int saved = _dup(_fileno(stdout));
    _dup2(_fileno(cap), _fileno(stdout));
#else
    const int saved = dup(1);
    dup2(fileno(cap), 1);
#endif

    char* av[] = { (char*)"game", (char*)"--structure-plans", (char*)"1", (char*)"--plan-out", (char*)dir.c_str(),
                   (char*)"--plan-key", (char*)keyFile.c_str(), (char*)"--plan-no-grammar" };
    const int rc = StructPlan_ToolMain(8, av);

    fflush(stdout);
#ifdef _WIN32
    _dup2(saved, _fileno(stdout));
    _close(saved);
#else
    dup2(saved, 1);
    close(saved);
#endif
    fclose(cap);

    std::ifstream capIn(capFile);
    const std::string out = std::string((std::istreambuf_iterator<char>(capIn)), std::istreambuf_iterator<char>());

    EXPECT_EQ(0, rc);
    EXPECT_NE(std::string::npos, out.find("no plan in reply"));
    EXPECT_NE(std::string::npos, out.find("gbnf-grammar"));
    EXPECT_NE(std::string::npos, out.find("rejected 1"));
    size_t n = 0;
    for (const auto& e : std::filesystem::directory_iterator(dir))
        if (e.path().extension() == ".sp") ++n;
    EXPECT_EQ(0u, n);

    SpTool_UnsetLlmCmd();
}
#endif
