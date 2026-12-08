// Async LLM API: scripted backend only (step 1 of #3116).
#include "llm.h"

#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <fstream>
#include <string>
#include <vector>

// --- internal state -------------------------------------------------------------------

namespace {

struct PendingEntry {
    LlmRequestId id;
    LlmCallback cb;
    double deadlineSec;
    std::string text;
};

std::vector<PendingEntry> g_pending;
LlmRequestId g_nextId = 0;

// Scripted reply: static counter incremented per call.
std::string ScriptedReply() {
    static int n = 0;
    ++n;
    const char* file = getenv("RAYLIBGAME_LLM_SCRIPTED_FILE");
    if (file && *file) {
        // Read file once per call (split on '\n', drop empty lines).
        std::vector<std::string> lines;
        std::ifstream f(file);
        std::string line;
        while (std::getline(f, line)) {
            if (!line.empty()) lines.push_back(line);
        }
        if (!lines.empty()) return lines[(n - 1) % static_cast<int>(lines.size())];
    }
    return "scripted reply " + std::to_string(n);
}

double SteadyNowSec() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

} // namespace

// --- public API -----------------------------------------------------------------------

LlmRequestId Llm_Submit(const LlmRequest & req, LlmCallback onDone) {
    const LlmRequestId id = ++g_nextId;
    PendingEntry e;
    e.id = id;
    e.cb = std::move(onDone);
    e.deadlineSec = req.deadlineSec;
    e.text = ScriptedReply();
    g_pending.push_back(e);
    return id;
}

void Llm_Cancel(LlmRequestId id) {
    g_pending.erase(
        std::remove_if(g_pending.begin(), g_pending.end(),
                       [id](const PendingEntry& e) { return e.id == id; }),
        g_pending.end());
}

void Llm_Pump() {
    const double now = SteadyNowSec();
    auto it = g_pending.begin();
    while (it != g_pending.end()) {
        LlmResult res;
        if (it->deadlineSec != 0.0 && now > it->deadlineSec) {
            res.status = LlmStatus::Timeout;
            res.text.clear();
            res.ms = 0.0;
        } else {
            res.status = LlmStatus::Ok;
            res.text = it->text;
            res.ms = 0.0;
        }
        if (it->cb) it->cb(res);
        ++it;
    }
    g_pending.clear();
}

bool Llm_WeightsPresent() { return false; } // stub; defined in a later chunk

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"

namespace {
void UnsetScriptedFile() {
#ifdef _WIN32
    _putenv("RAYLIBGAME_LLM_SCRIPTED_FILE=");
#else
    unsetenv("RAYLIBGAME_LLM_SCRIPTED_FILE");
#endif
}
} // namespace

TEST(Llm, ScriptedReplyArrivesOnlyInPump) {
    UnsetScriptedFile();
    bool fired = false;
    std::string text;
    LlmRequest r;
    r.persona = "p";
    r.messages.push_back({"user", "hi"});
    Llm_Submit(r, [&](const LlmResult& res) { fired = true; text = res.text; });
    EXPECT_FALSE(fired);
    Llm_Pump();
    EXPECT_TRUE(fired);
    EXPECT_EQ(text.find("scripted reply"), 0u);
}

TEST(Llm, CancelledRequestNeverCallbacks) {
    UnsetScriptedFile();
    bool fired = false;
    LlmRequest r;
    r.persona = "p";
    r.messages.push_back({"user", "hi"});
    const LlmRequestId id = Llm_Submit(r, [&](const LlmResult&) { fired = true; });
    Llm_Cancel(id);
    Llm_Pump();
    Llm_Pump();
    EXPECT_FALSE(fired);
}

TEST(Llm, DeadlineExpiryCallsBackWithTimeout) {
    UnsetScriptedFile();
    bool fired = false;
    LlmStatus status = LlmStatus::Ok;
    LlmRequest r;
    r.persona = "p";
    r.messages.push_back({"user", "hi"});
    r.deadlineSec = -1.0;
    Llm_Submit(r, [&](const LlmResult& res) { fired = true; status = res.status; });
    Llm_Pump();
    EXPECT_TRUE(fired);
    EXPECT_EQ(status, LlmStatus::Timeout);
}
#endif
