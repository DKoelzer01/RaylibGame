// trader/talk-engine-synthetic: the engine backend answers a trader talk on a synthetic weights pack, so the scenario
// proves the engine path (model load + sample) is live without shipping any weights.
#include "scenario.h"
#include "trader.h"
#include "ptllm.h"
#include "llm.h"
#include "llm/llm_convert.h"
#include "llm/llm_adapter.h"
#include "llm/llm_sha256.h"
#include <string>
#include <map>
#include <vector>
#include <cstdint>
#include <cstring>
#include <cstdio>
#include <fstream>
#include <filesystem>
#include <cstdlib>  // getenv, _putenv_s (Windows)
#ifdef _WIN32
// nothing: std::filesystem replaces <direct.h>/<windows.h>, which clash with raylib's headers
#else
#include <unistd.h>  // POSIX setenv/unsetenv for the env restore
#endif

static bool g_modelsCreated = false;
static const char* const kEnvNames[4] = { "RAYLIBGAME_LLM_ENGINE_BACKEND", "RAYLIBGAME_TRADER_LLM", "RAYLIBGAME_LLM_DEV_BACKEND", "RAYLIBGAME_LLM_SCRIPTED_FILE" };

// The fixture: models/trader_synth_engine.rbm out of Synth_Gguf(1), the context_length raised to 2048 tokens (the
// synthetic 128 is too small for the fenced trader turn plus generated tokens), then converted to .rbm.
// Only a clean checkout runs: another .rbm under models/ would be the pack the engine loads instead.
static bool WriteEngineFixture(std::string* err) {
    namespace fs = std::filesystem;
    std::error_code ec;
    if (!fs::exists("models", ec)) {
        fs::create_directories("models", ec); // portable (MinGW mkdir takes one argument)
        g_modelsCreated = true;
    }
    std::vector<std::string> names;  // every "*.rbm" under "models", scanned like LlmEngineLoad
    for (const auto& e : fs::directory_iterator("models", ec)) { // missing/failed dir: ec set, loop skipped
        const std::string n = e.path().filename().string();
        if (n.size() >= 4 && n.compare(n.size() - 4, 4, ".rbm") == 0) names.push_back(n);
    }
    for (const std::string& n : names) {
        if (n != "trader_synth_engine.rbm") {
            *err = "clean checkout required: another .rbm in models/; refusing to run";
            return false;
        }
    }
    {
        std::ifstream mf("models/manifest.txt");
        if (mf) {
            *err = "clean checkout required: models/manifest.txt present; refusing to run";
            return false;
        }
    }
    std::remove("models/trader_synth_engine.rbm"); // our own leftover from an earlier run: rebuild it
    std::vector<uint8_t> gguf = Synth_Gguf(1);
    const std::string key = "qwen3.context_length";
    size_t pos = std::string::npos;
    for (size_t i = 0; i + key.size() <= gguf.size(); ++i) {
        if (std::memcmp(gguf.data() + i, key.data(), key.size()) == 0) { pos = i; break; }
    }
    if (pos == std::string::npos) { *err = "qwen3.context_length kv not found in the synthetic GGUF"; return false; }
    uint8_t* v = gguf.data() + pos + key.size();
    auto rd32 = [](const uint8_t* p) {
        return (uint32_t)p[0] | ((uint32_t)p[1] << 8) | ((uint32_t)p[2] << 16) | ((uint32_t)p[3] << 24);
    };
    if (rd32(v) != 4 || rd32(v + 4) != 128) { *err = "qwen3.context_length kv is not the expected u32 128"; return false; }
    const uint32_t kEngineFixtureContextLength = 2048; // tokens
    for (int i = 0; i < 4; ++i) v[4 + i] = static_cast<uint8_t>((kEngineFixtureContextLength >> (8 * i)) & 0xFF);
    std::vector<uint8_t> bytes;
    if (!Rbm_ConvertGguf(gguf.data(), gguf.size(), &bytes, err)) return false;
    if (!PtLlm_WriteFile("models/trader_synth_engine.rbm", std::string((const char*)bytes.data(), bytes.size()))) {
        *err = "cannot write models/trader_synth_engine.rbm";
        return false;
    }
    return true;
}

// Adapter-phase fixture (#3104): swaps the patched ctx-2048 base for the unpatched Synth_Rbm(1)
// (Synth_Rba's base_hash pins that file), writes models/trader.rba and a manifest "adapter" line,
// then resets the engine cache. kind 0: real sha256; 1: wrong sha (64 '0'); 2: no rba file.
static bool WriteAdapterFixture(int kind, std::string* err) {
    std::vector<uint8_t> rbm;
    if (!Synth_Rbm(1, &rbm, err)) return false;
    std::remove("models/trader_synth_engine.rbm");
    if (!PtLlm_WriteFile("models/trader_synth_engine.rbm", std::string((const char*)rbm.data(), rbm.size()))) { *err = "cannot write unpatched base"; return false; }
    std::string line;
    if (kind != 2) {
        std::vector<uint8_t> rba;
        if (!Synth_Rba(1, 2, &rba, err)) return false;
        if (!PtLlm_WriteFile("models/trader.rba", std::string((const char*)rba.data(), rba.size()))) { *err = "cannot write models/trader.rba"; return false; }
        line = "adapter trader.rba " + (kind == 0 ? Llm_Sha256Hex(rba.data(), rba.size()) : std::string(64, '0'));
    } else {
        std::remove("models/trader.rba");
        line = "adapter trader.rba " + std::string(64, '0');
    }
    if (!PtLlm_WriteFile("models/manifest.txt", line)) { *err = "cannot write models/manifest.txt"; return false; }
    LlmEngineResetForTests();
    return true;
}

struct AdapterPhaseState {
    TraderRecord rec; int64_t copper = 5000;
    std::map<std::string, int64_t> items = {{"egg", 2}};
    TraderTalk talk; Trader_Conversation conv;
};

// wantAdapter: LlmEngineAdapterStateForTests("trader") after the talk, 1 = adapter loaded, 0 = base only (#5567).
static void AdapterSettleChecks(ScenarioCtx& c, const char* tag, int wantAdapter, AdapterPhaseState& p) {
    const std::string t = tag, eng = Llm_LastEngineError();
    const int adapter = LlmEngineAdapterStateForTests("trader");
    c.check(t + " adapter state", adapter == wantAdapter, "state=" + std::to_string(adapter) + " want=" + std::to_string(wantAdapter));
    const int st = (int)p.talk.state;
    c.check(t + " settled", st == (int)TraderTalkState::Done || st == (int)TraderTalkState::Failed, "state=" + std::to_string(st) + " reason=\"" + p.talk.reply.reason + "\" engine=\"" + eng + "\"");
    if (st == (int)TraderTalkState::Failed) {
        c.check(t + " engine error set", !eng.empty());
        c.check(t + " reason names engine error", p.talk.reply.reason.find("(engine: " + eng + ")") != std::string::npos);
        const TraderStockEntry* egg = p.rec.Find("egg");
        c.check(t + " state unchanged", p.copper == 5000 && p.items["egg"] == 2 && egg && egg->stock == 32 && p.conv.history.empty() && p.conv.round == 0);
    } else c.check(t + " no fallback", !p.talk.reply.usedFallback);
}

SCENARIO("trader/talk-engine-synthetic") {
    s.tags = { "trader", "trader-llm" }; // trader-llm: the trader-LLM runner lane, like trader/talk-seam (#3104).
    s.needsWorld = false;
    s.realTime = true;

    // Values from the SellTrade unit test and its MakeRecord (src/space/trader.cpp:524-586).
    // static: the SCENARIO build function returns before the steps run, so shared state must outlive it.
    static TraderRecord rec;
    rec.name = "Otto";
    rec.stock = { { "egg", 120, 32 }, { "shears", 180, 4 } };
    static int64_t copper = 5000;
    static std::map<std::string, int64_t> items = { { "egg", 2 } };
    static TraderTalk t;
    static Trader_Conversation conv;
    static std::vector<std::string> partials;
    static std::string envSaved[4];
    static bool envHad[4] = { false, false, false, false };

    s.step("engine setup", 60.0, [&](ScenarioCtx& c) {
        for (int i = 0; i < 4; ++i) {
            const char* v = getenv(kEnvNames[i]);
            envHad[i] = v != nullptr;
            envSaved[i] = v ? v : "";
        }
        std::string err;
        if (!WriteEngineFixture(&err)) c.fail(err);
        c.check("weights present", Llm_WeightsPresent());
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_LLM_ENGINE_BACKEND", "1");
        _putenv_s("RAYLIBGAME_TRADER_LLM", "1");
        _putenv_s("RAYLIBGAME_LLM_DEV_BACKEND", "");
        _putenv_s("RAYLIBGAME_LLM_SCRIPTED_FILE", "");
#else
        setenv("RAYLIBGAME_LLM_ENGINE_BACKEND", "1", 1);
        setenv("RAYLIBGAME_TRADER_LLM", "1", 1);
        unsetenv("RAYLIBGAME_LLM_DEV_BACKEND");
        unsetenv("RAYLIBGAME_LLM_SCRIPTED_FILE");
#endif
        Trader_TalkSetDeadlineForTests(60.0); // slow frames outlive 4.0 s; step limit 60 s
        Trader_TalkBegin(t, rec, "Hello", &conv, &copper, &items);
        c.check("engine -> Waiting", (int)t.state == (int)TraderTalkState::Waiting);
        c.check("engine -> busy", Trader_TalkBusy(t));
        return true;
    });

    s.step("engine pump", 90.0, [&](ScenarioCtx& c) {
        static int guard = 0;
        c.waitingForWall("engine llm pump");
        Trader_TalkPump(t);
        if (!t.partial.empty() && (partials.empty() || partials.back() != t.partial))
            partials.push_back(t.partial);
        if (++guard > 500) c.fail("engine talk never settled");
        if (Trader_TalkBusy(t)) return false;
        return true;
    });

    s.step("engine settled", 30.0, [&](ScenarioCtx& c) {
        const bool failed = (int)t.state == (int)TraderTalkState::Failed;
        const bool done = (int)t.state == (int)TraderTalkState::Done;
        c.check("settled -> Done or Failed", done || failed, "state=" + std::to_string((int)t.state));
        const std::string eng = Llm_LastEngineError();
        if (failed) {
            c.check("failed -> engine error set", !eng.empty(), "engine error empty");
            c.check("failed -> reason names engine error", t.reply.reason.find("(engine: " + eng + ")") != std::string::npos, "reason=\"" + t.reply.reason + "\" engine=\"" + eng + "\"");
            c.check("failed -> copper 5000", copper == 5000, "copper=" + std::to_string(copper));
            c.check("failed -> egg 2", items["egg"] == 2, "egg=" + std::to_string(items["egg"]));
            c.check("failed -> egg stock 32", rec.Find("egg") && rec.Find("egg")->stock == 32, rec.Find("egg") ? "stock=" + std::to_string(rec.Find("egg")->stock) : "no egg entry");
            c.check("failed -> history empty", conv.history.empty(), "history=" + std::to_string(conv.history.size()));
            c.check("failed -> round 0", conv.round == 0, "round=" + std::to_string(conv.round));
        }
        if (done) {
            c.check("done -> engine error empty", eng.empty(), "engine=\"" + eng + "\"");
            c.check("done -> no fallback", !t.reply.usedFallback, "usedFallback=true");
            c.check("done -> history size 1", conv.history.size() == 1, "history=" + std::to_string(conv.history.size()));
            c.check("done -> round 1", conv.round == 1, "round=" + std::to_string(conv.round));
        }
        for (size_t i = 1; i < partials.size(); ++i)
            c.check("partial chain extends", partials[i].size() >= partials[i - 1].size() && partials[i].compare(0, partials[i - 1].size(), partials[i - 1]) == 0, "i=" + std::to_string(i) + " prev=" + std::to_string(partials[i - 1].size()) + " cur=" + std::to_string(partials[i].size()));
        c.check("partials observed", true, "partials=" + std::to_string(partials.size()) + (partials.size() < 2 ? "; chain check had nothing to compare" : "; chain check compared " + std::to_string(partials.size() - 1) + " pair(s)"));
        return true;
    });

    static AdapterPhaseState paLoaded, paSha, paMissing;

    s.step("adapter loaded fixture", 60.0, [&](ScenarioCtx& c) {
        std::string err;
        if (!WriteAdapterFixture(0, &err)) c.fail(err);
        paLoaded.rec.name = "Otto";
        paLoaded.rec.stock = { { "egg", 120, 32 }, { "shears", 180, 4 } };
        Trader_TalkBegin(paLoaded.talk, paLoaded.rec, "Hello", &paLoaded.conv, &paLoaded.copper, &paLoaded.items);
        c.check("adapter loaded -> busy", Trader_TalkBusy(paLoaded.talk));
        return true;
    });
    s.step("adapter loaded pump", 90.0, [&](ScenarioCtx& c) {
        c.waitingForWall("adapter loaded pump");
        Trader_TalkPump(paLoaded.talk);
        return !Trader_TalkBusy(paLoaded.talk);
    });
    s.step("adapter loaded settled", 30.0, [&](ScenarioCtx& c) { AdapterSettleChecks(c, "adapter loaded", 1, paLoaded); return true; });

    s.step("adapter sha wrong fixture", 60.0, [&](ScenarioCtx& c) {
        std::string err;
        if (!WriteAdapterFixture(1, &err)) c.fail(err);
        paSha.rec.name = "Otto";
        paSha.rec.stock = { { "egg", 120, 32 }, { "shears", 180, 4 } };
        Trader_TalkBegin(paSha.talk, paSha.rec, "Hello", &paSha.conv, &paSha.copper, &paSha.items);
        c.check("adapter sha wrong -> busy", Trader_TalkBusy(paSha.talk));
        return true;
    });
    s.step("adapter sha wrong pump", 90.0, [&](ScenarioCtx& c) {
        c.waitingForWall("adapter sha wrong pump");
        Trader_TalkPump(paSha.talk);
        return !Trader_TalkBusy(paSha.talk);
    });
    s.step("adapter sha wrong settled", 30.0, [&](ScenarioCtx& c) { AdapterSettleChecks(c, "adapter sha wrong", 0, paSha); return true; });

    s.step("adapter missing fixture", 60.0, [&](ScenarioCtx& c) {
        std::string err;
        if (!WriteAdapterFixture(2, &err)) c.fail(err);
        paMissing.rec.name = "Otto";
        paMissing.rec.stock = { { "egg", 120, 32 }, { "shears", 180, 4 } };
        Trader_TalkBegin(paMissing.talk, paMissing.rec, "Hello", &paMissing.conv, &paMissing.copper, &paMissing.items);
        c.check("adapter missing -> busy", Trader_TalkBusy(paMissing.talk));
        return true;
    });
    s.step("adapter missing pump", 90.0, [&](ScenarioCtx& c) {
        c.waitingForWall("adapter missing pump");
        Trader_TalkPump(paMissing.talk);
        return !Trader_TalkBusy(paMissing.talk);
    });
    s.step("adapter missing settled", 30.0, [&](ScenarioCtx& c) { AdapterSettleChecks(c, "adapter missing", 0, paMissing); return true; });

    s.step("model off", 30.0, [&](ScenarioCtx& c) {
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_TRADER_LLM", "");
#else
        unsetenv("RAYLIBGAME_TRADER_LLM");
#endif
        static TraderRecord rec2;
        rec2.name = "Otto";
        rec2.stock = { { "egg", 120, 32 }, { "shears", 180, 4 } };
        static int64_t copper2 = 5000;
        static std::map<std::string, int64_t> items2 = { { "egg", 2 } };
        static TraderTalk t2;
        Trader_TalkBegin(t2, rec2, "Hello", nullptr, &copper2, &items2);
        c.check("model off -> immediate Done", (int)t2.state == (int)TraderTalkState::Done, "state=" + std::to_string((int)t2.state));
        c.check("model off -> usedFallback", t2.reply.usedFallback, "usedFallback=false");
        c.check("model off -> non-empty text", !t2.reply.text.empty(), "text=\"" + t2.reply.text + "\"");
        c.check("model off -> copper unchanged", copper2 == 5000, "copper=" + std::to_string(copper2));
        c.check("model off -> items unchanged", items2["egg"] == 2, "egg=" + std::to_string(items2["egg"]));
        const TraderStockEntry* egg2 = rec2.Find("egg");
        c.check("model off -> stock unchanged", egg2 && egg2->stock == 32, egg2 ? "stock=" + std::to_string(egg2->stock) : "no egg entry");
        return true;
    });

    s.step("cleanup", 30.0, [&](ScenarioCtx& c) {
        for (int i = 0; i < 4; ++i) {
#ifdef _WIN32
            if (envHad[i]) _putenv_s(kEnvNames[i], envSaved[i].c_str());
            else _putenv_s(kEnvNames[i], "");
#else
            if (envHad[i]) setenv(kEnvNames[i], envSaved[i].c_str(), 1);
            else unsetenv(kEnvNames[i]);
#endif
        }
        Trader_TalkSetDeadlineForTests(4.0);
        std::remove("models/manifest.txt");
        std::remove("models/trader.rba");
        std::remove("models/trader_synth_engine.rbm");
        if (g_modelsCreated) {
            std::error_code rmEc; // error_code overload: never throws (Windows w64devkit build)
            std::filesystem::remove("models", rmEc); // only the folder we created
        }
        return true;
    });
}
