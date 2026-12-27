// perf/llm-reply-frame (#3123): the engine backend answers trader talks while the camera circles the base 70 m up,
// so the timed window shows the frame cost of live LLM replies. 20 s of warm-up not measured, then 20 s timed:
// frame mean/p50/p95/p99/max, finished and non-fallback replies, and whether any reply streamed a partial.
#include "perf_budget.h"
#include "scenario.h"
#include "trader.h"
#include "ptllm.h"
#include "llm.h"
#include "llm/llm_convert.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <map>
#include <string>
#include <vector>
#ifdef _WIN32
#else
#include <unistd.h>
#endif

namespace {
bool g_modelsCreated = false;
bool g_fixtureBuilt = false;
bool g_envWeights = false;
bool g_talksOff = false;
std::string g_envWeightsPath;
std::string g_linkedDest;
std::string g_envSaved[4];
bool g_envHad[4] = { false, false, false, false };
bool g_cleanupDone = false;
const char* const kEnvNames[4] = { "RAYLIBGAME_LLM_ENGINE_BACKEND", "RAYLIBGAME_TRADER_LLM", "RAYLIBGAME_LLM_DEV_BACKEND", "RAYLIBGAME_LLM_SCRIPTED_FILE" };

// The synthetic fixture, as in trader/talk-engine-synthetic: models/trader_synth_engine.rbm out of Synth_Gguf(1),
// the context_length raised to 2048 tokens, then converted to .rbm. Only a clean checkout runs.
bool WriteEngineFixture(std::string* err) {
    namespace fs = std::filesystem;
    std::error_code ec;
    if (!fs::exists("models", ec)) {
        fs::create_directories("models", ec);
        g_modelsCreated = true;
    }
    std::vector<std::string> names;
    for (const auto& e : fs::directory_iterator("models", ec)) {
        const std::string n = e.path().filename().string();
        if (n.size() >= 4 && n.compare(n.size() - 4, 4, ".rbm") == 0) names.push_back(n);
    }
    for (const std::string& n : names) {
        if (n != "trader_synth_engine.rbm") { *err = "clean checkout required: another .rbm in models/; refusing to run"; return false; }
    }
    { std::ifstream mf("models/manifest.txt"); if (mf) { *err = "clean checkout required: models/manifest.txt present; refusing to run"; return false; } }
    std::remove("models/trader_synth_engine.rbm");
    std::vector<uint8_t> gguf = Synth_Gguf(1);
    const std::string key = "qwen3.context_length";
    size_t pos = std::string::npos;
    for (size_t i = 0; i + key.size() <= gguf.size(); ++i) if (std::memcmp(gguf.data() + i, key.data(), key.size()) == 0) { pos = i; break; }
    if (pos == std::string::npos) { *err = "qwen3.context_length kv not found in the synthetic GGUF"; return false; }
    uint8_t* v = gguf.data() + pos + key.size();
    auto rd32 = [](const uint8_t* p) { return (uint32_t)p[0] | ((uint32_t)p[1] << 8) | ((uint32_t)p[2] << 16) | ((uint32_t)p[3] << 24); };
    if (rd32(v) != 4 || rd32(v + 4) != 128) { *err = "qwen3.context_length kv is not the expected u32 128"; return false; }
    const uint32_t kContextLength = 2048; // tokens
    for (int i = 0; i < 4; ++i) v[4 + i] = static_cast<uint8_t>((kContextLength >> (8 * i)) & 0xFF);
    std::vector<uint8_t> bytes;
    if (!Rbm_ConvertGguf(gguf.data(), gguf.size(), &bytes, err)) return false;
    if (!PtLlm_WriteFile("models/trader_synth_engine.rbm", std::string((const char*)bytes.data(), bytes.size()))) { *err = "cannot write models/trader_synth_engine.rbm"; return false; }
    return true;
}

// RAYLIBGAME_SCENARIO_LLM_WEIGHTS: stage the named .rbm into models/ so LlmEngineLoad picks it (sole .rbm, no manifest). Unset is not an error; set + unusable is.
bool StageEnvWeights(std::string* err) {
    namespace fs = std::filesystem;
    const char* v = getenv("RAYLIBGAME_SCENARIO_LLM_WEIGHTS");
    if (!v || !*v) return true;
    g_envWeights = true;
    g_envWeightsPath = v;
    std::error_code ec;
    if (!fs::is_regular_file(v, ec)) { *err = "RAYLIBGAME_SCENARIO_LLM_WEIGHTS file missing: " + g_envWeightsPath; return false; }
    const std::string base = fs::path(v).filename().string();
    if (base.size() < 5 || base.compare(base.size() - 4, 4, ".rbm") != 0) { *err = "RAYLIBGAME_SCENARIO_LLM_WEIGHTS is not an .rbm file: " + g_envWeightsPath; return false; }
    if (!fs::exists("models", ec)) { fs::create_directories("models", ec); g_modelsCreated = true; }
    for (const auto& e : fs::directory_iterator("models", ec)) {
        const std::string n = e.path().filename().string();
        if (n.size() >= 4 && n.compare(n.size() - 4, 4, ".rbm") == 0) { *err = "another .rbm in models/; refusing to stage env weights: " + n; return false; }
    }
    { std::ifstream mf("models/manifest.txt"); if (mf) { *err = "models/manifest.txt present; refusing to stage env weights"; return false; } }
    g_linkedDest = "models/" + base;
    if (fs::exists(g_linkedDest, ec)) { *err = "refusing to overwrite existing " + g_linkedDest; return false; }
    fs::create_hard_link(v, g_linkedDest, ec);
    if (ec) { ec.clear(); fs::copy_file(v, g_linkedDest, fs::copy_options::none, ec); }
    if (ec) { *err = "cannot stage env weights into " + g_linkedDest + ": " + ec.message(); return false; }
    return true;
}

// A fallback reply (or any recorded engine error, or a no-reply reason) means the engine did not really answer.
bool ReplyIsFallback(const TraderTalk& t, const std::string& eng) {
    return t.reply.usedFallback || !eng.empty() || t.reply.reason.rfind("no reply", 0) == 0;
}
// Synthetic fixture only: the only defect is the engine error "generation did not finish".
bool ReplyIsUnfinishedOnly(const TraderTalk& t, const std::string& eng) {
    return eng == "generation did not finish" && !t.reply.usedFallback && t.reply.reason.rfind("no reply", 0) != 0;
}
bool ReplyIsExemptFallback(const TraderTalk& t, const std::string& eng) {
    return !g_envWeights && ReplyIsUnfinishedOnly(t, eng);
}

// Idempotent: a failed warm-up/measure already cleaned up, so the cleanup step must not repeat it.
void CleanupStaged(TraderTalk* t) {
    if (g_cleanupDone) return;
    g_cleanupDone = true;
    if (t) Trader_TalkCancel(*t);
    for (int i = 0; i < 4; ++i) {
#ifdef _WIN32
        if (g_envHad[i]) _putenv_s(kEnvNames[i], g_envSaved[i].c_str()); else _putenv_s(kEnvNames[i], "");
#else
        if (g_envHad[i]) setenv(kEnvNames[i], g_envSaved[i].c_str(), 1); else unsetenv(kEnvNames[i]);
#endif
    }
    Trader_TalkSetDeadlineForTests(4.0);
    if (g_fixtureBuilt) std::remove("models/trader_synth_engine.rbm");
    if (!g_linkedDest.empty()) std::remove(g_linkedDest.c_str());
    if (g_modelsCreated) { std::error_code ec; std::filesystem::remove("models", ec); }
}

struct St { Vector3 dir{}, east{}, north{}; float ground = 0.0f; };
St S;
void Orbit(ScenarioCtx& c, double t) {
    const float a = (float)(t * 0.15);
    const Vector3 centre = Vector3Add(Vector3Scale(S.dir, S.ground), Vector3Add(Vector3Scale(S.east, 50.0f), Vector3Scale(S.north, 15.0f)));
    const Vector3 off = Vector3Add(Vector3Scale(S.east, 60.0f * cosf(a)), Vector3Scale(S.north, 60.0f * sinf(a)));
    c.camera(Vector3Add(Vector3Add(centre, off), Vector3Scale(S.dir, 70.0f)), centre, S.dir);
}
}

SCENARIO("perf/llm-reply-frame") {
    s.tags = { "perf", "trader-llm" };
    s.world = ScenarioWorld::Sandbox;
    s.record = false;
    s.realTime = true;
    s.timeout = 1200.0; // wall s for the whole scenario: covers the 600 s warm-up wait plus setup, measure and cleanup

    static TraderRecord rec;
    static int64_t copper = 5000;
    static std::map<std::string, int64_t> items = { { "egg", 2 } };
    static TraderTalk t;
    static Trader_Conversation conv;
    static std::vector<double> frameMs; // ms per frame, timed window only
    static std::chrono::steady_clock::time_point lastFrame{};
    static bool haveLastFrame = false;
    static int finished = 0, nonFallback = 0, unfinished = 0;
    static bool sawPartial = false;
    static bool warmStarted = false;
    static std::chrono::steady_clock::time_point warmWaitStart{}, firstAskStart{}; // wall-clock: timing metrics
    static bool warmWaitDone = false, firstAskStarted = false, firstWordsSeen = false;
    static double warmWaitSecs = 0.0, firstReplySecs = 0.0, firstWordsSecs = 0.0;
    static std::vector<double> replySecs; // wall seconds per finished reply, measure window only
    static std::chrono::steady_clock::time_point replyStart{}; // wall-clock: a timing metric
    static bool haveReplyStart = false;

    s.step("setup", 60.0, [&](ScenarioCtx& c) {
        if (c.T < 1.0 || !WorldIdle()) return false;
        S.dir = c.spawnDirLocal();
        S.east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, S.dir));
        S.north = Vector3CrossProduct(S.dir, S.east);
        S.ground = c.field->radius + c.field->elevation(S.dir);
        const char* talkV = getenv("RAYLIBGAME_SCENARIO_LLM_TALK");
        g_cleanupDone = false;
        g_fixtureBuilt = false;
        g_linkedDest.clear();
        g_envWeights = false;
        g_talksOff = talkV && std::strcmp(talkV, "0") == 0;
        if (g_talksOff) { c.note("talks=off: no-reply baseline"); Orbit(c, 0.0); return true; }
        for (int i = 0; i < 4; ++i) { const char* v = getenv(kEnvNames[i]); g_envHad[i] = v != nullptr; g_envSaved[i] = v ? v : ""; }
        { std::string err;
          if (!StageEnvWeights(&err)) { CleanupStaged(nullptr); c.fail(err); }
          if (g_envWeights) c.note("model: " + g_linkedDest + " (from " + g_envWeightsPath + ")");
          else if (!Llm_WeightsPresent()) { // engine loads models/*.rbm (or manifest base) from cwd; build the fixture only when none
              if (!WriteEngineFixture(&err)) { CleanupStaged(nullptr); c.fail(err); }
              g_fixtureBuilt = true;
          } }
        if (g_envWeights) c.note("mode: real weights (" + g_linkedDest + ") - strict: any fallback fails");
        else c.note("mode: synthetic fixture - timing covers generation load only, not finished replies; only 'generation did not finish' fallback is exempt, counted separately");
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
        Trader_TalkSetDeadlineForTests(120.0);
        rec.name = "Otto";
        rec.stock = { { "egg", 120, 32 }, { "shears", 180, 4 } };
        copper = 5000;
        items = { { "egg", 2 } };
        conv = Trader_Conversation{};
        Orbit(c, 0.0);
        return true;
    });

    s.step("warm-up", 800.0, [&](ScenarioCtx& c) { // s of both sim and wall time (realTime): 600 s warm-up wall limit + settle + first reply
        Orbit(c, c.T);
        static BudgetSettle settle;
        if (!settle.done(c)) { c.waitingFor("the world to settle"); return false; }
        if (g_talksOff) return true;
        if (!warmStarted) {
            warmStarted = true;
            warmWaitStart = std::chrono::steady_clock::now(); // wall-clock: a timing metric
            Llm_WarmUp(); // no-op when talks/weights/backend off, so behaviour is unchanged then
        }
        if (!firstAskStarted) {
            // Orbit already ran above, so frames keep running while waiting for warm-up.
            const double warmElapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - warmWaitStart).count(); // wall-clock: the warm-up build takes wall time, not sim time
            if (Llm_WarmUpState() == 1 && warmElapsed < 600.0) return false; // 600 s own wall-clock limit
            if (!warmWaitDone) {
                if (Llm_WarmUpState() == 1 && warmElapsed >= 600.0) c.note("warm-up wait limit hit: 600 s elapsed, warm-up still in progress; asking anyway"); // wall-clock: the limit is on wall time
                warmWaitSecs = warmElapsed; warmWaitDone = true;
            }
            firstAskStarted = true;
            firstAskStart = std::chrono::steady_clock::now(); // wall-clock: a timing metric
            Trader_TalkBegin(t, rec, "Hello", &conv, &copper, &items);
        }
        c.waitingForWall("warm-up llm pump");
        Trader_TalkPump(t);
        if (!firstWordsSeen && !t.partial.empty()) { firstWordsSecs = std::chrono::duration<double>(std::chrono::steady_clock::now() - firstAskStart).count(); firstWordsSeen = true; } // wall-clock: a timing metric
        if (Trader_TalkBusy(t)) return false;
        if (t.state == TraderTalkState::Done) {
            firstReplySecs = std::chrono::duration<double>(std::chrono::steady_clock::now() - firstAskStart).count(); // wall-clock: a timing metric
            static bool firstReplyReported = false;
            if (!firstReplyReported) {
                firstReplyReported = true;
                c.metric("first reply warm-up wait", warmWaitSecs, "s");
                c.metric("first reply seconds", firstReplySecs, "s");
                if (firstWordsSeen) c.metric("first reply first words seconds", firstWordsSecs, "s");
                else c.note("first reply first words: no partial streamed");
            }
        }
        const std::string eng = Llm_LastEngineError();
        if (t.state == TraderTalkState::Done && ReplyIsFallback(t, eng) && !ReplyIsExemptFallback(t, eng)) { CleanupStaged(&t); c.check("warm-up reply not fallback", false, "engine: " + eng); }
        return true;
    });

    s.step("measure", 200.0, [&](ScenarioCtx& c) {
        Orbit(c, c.T);
        const auto now = std::chrono::steady_clock::now(); // wall-clock: a timing metric
        if (haveLastFrame) frameMs.push_back(std::chrono::duration<double, std::milli>(now - lastFrame).count());
        lastFrame = now; haveLastFrame = true;
        if (!g_talksOff) {
            c.waitingForWall("llm reply frame");
            if (!haveReplyStart) { replyStart = now; haveReplyStart = true; }
            const bool wasBusy = Trader_TalkBusy(t);
            const bool wasStreaming = t.state == TraderTalkState::Streaming;
            Trader_TalkPump(t);
            if (wasBusy && !Trader_TalkBusy(t) && t.state == TraderTalkState::Done) {
                ++finished;
                if (haveReplyStart) { replySecs.push_back(std::chrono::duration<double>(now - replyStart).count()); haveReplyStart = false; }
                const std::string eng = Llm_LastEngineError();
                if (ReplyIsFallback(t, eng)) {
                    if (ReplyIsExemptFallback(t, eng)) ++unfinished;
                    else { CleanupStaged(&t); c.check("reply not fallback", false, "engine: " + eng); }
                } else ++nonFallback;
                if (!t.partial.empty() || wasStreaming) sawPartial = true;
            } else if (!t.partial.empty()) {
                sawPartial = true;
            }
            if (!Trader_TalkBusy(t) && !g_cleanupDone) {
                Trader_TalkCancel(t);
                Trader_TalkBegin(t, rec, "Hello", &conv, &copper, &items);
                replyStart = now; haveReplyStart = true;
            }
        }
        if (g_envWeights) {
            // Strict mode: a fast host reaches 60+ frames in seconds, long before a reply finishes.
            if (c.wall < 180.0 && (c.t <= 20.0 || frameMs.size() < 60 || finished < 2)) return false; // wall-clock: a timing metric
        } else if (c.t <= 20.0) return false;
        std::vector<double> sorted = frameMs;
        std::sort(sorted.begin(), sorted.end());
        double sum = 0.0; for (double v : sorted) sum += v;
        auto pct = [&](double q) { return sorted.empty() ? 0.0 : sorted[std::min(sorted.size() - 1, (size_t)(q * sorted.size()))]; };
        c.metric("frame mean", sorted.empty() ? 0.0 : sum / sorted.size(), "ms");
        c.metric("frame p50", pct(0.50), "ms");
        c.metric("frame p95", pct(0.95), "ms");
        c.metric("frame p99", pct(0.99), "ms");
        c.metric("frame max", sorted.empty() ? 0.0 : sorted.back(), "ms");
        c.metric("finished replies", (double)finished, "", false);
        c.metric("non-fallback replies", (double)nonFallback, "", false);
        c.metric("unfinished replies", (double)unfinished, "", false);
        c.note(g_envWeights ? "mode: real weights, strict fallback check" : "mode: synthetic fixture, timing covers generation load only, not finished replies");
        c.metric("frames timed", (double)sorted.size(), "", false);
        if (!replySecs.empty()) {
            std::vector<double> sortedReplySecs = replySecs;
            std::sort(sortedReplySecs.begin(), sortedReplySecs.end());
            double replySum = 0.0; for (double v : sortedReplySecs) replySum += v;
            c.metric("reply seconds: min", sortedReplySecs.front(), "s");
            c.metric("reply seconds: mean", replySum / sortedReplySecs.size(), "s");
            c.metric("reply seconds: p95", sortedReplySecs[std::min(sortedReplySecs.size() - 1, (size_t)(0.95 * sortedReplySecs.size()))], "s");
            c.metric("reply seconds: max", sortedReplySecs.back(), "s");
        }
        c.check("frames >= 60", sorted.size() >= 60, "frames=" + std::to_string(sorted.size()));
        if (!g_talksOff) {
            c.check("finished >= 1", finished >= 1, "finished=" + std::to_string(finished));
            const int modelOrUnfinished = g_envWeights ? nonFallback : nonFallback + unfinished;
            c.check("model or unfinished replies >= 1", modelOrUnfinished >= 1, "nonFallback=" + std::to_string(nonFallback) + " unfinished=" + std::to_string(unfinished));
            c.check("saw partial", sawPartial);
        }
        return true;
    });

    s.step("cleanup", 30.0, [&](ScenarioCtx& c) {
        CleanupStaged(&t);
        return true;
    });
}
