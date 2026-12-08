// Async LLM API: scripted backend, plus the dev backend (#3116).
#include "llm.h"
#include "ptllm.h"
#include "ptjson.h"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <vector>
#ifdef _WIN32
// _putenv_s is the native MSVC name; setenv/unsetenv come from <stdlib.h> on POSIX.
#else
#include <unistd.h>
#endif

// --- internal state -------------------------------------------------------------------

namespace {

// The dev backend's per-request state: the detached thread owns it, Llm_Pump only reads it once done.
struct DevState {
    std::mutex m;
    bool done = false;
    bool ok = false;
    std::string text, error;
    double ms = 0;
};

struct PendingEntry {
    LlmRequestId id;
    LlmCallback cb;
    double deadlineSec;
    std::string text;
    bool dev = false;          // false: scripted reply, ready at once; true: the detached thread fills dev
    std::string devPath;       // the request body file the thread wrote (removed once the entry is delivered)
    bool cancelled = false;    // Llm_Cancel'd: the pump drops the entry without calling back
    std::shared_ptr<DevState> devState;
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

// The dev backend's server URL; empty unless RAYLIBGAME_LLM_DEV_BACKEND is set non-empty.
std::string DevBackendUrl() {
    const char* v = getenv("RAYLIBGAME_LLM_DEV_BACKEND");
    return (v && *v) ? std::string(v) : std::string();
}

} // namespace

// --- public API -----------------------------------------------------------------------

LlmRequestId Llm_Submit(const LlmRequest & req, LlmCallback onDone) {
    const LlmRequestId id = ++g_nextId;
    PendingEntry e;
    e.id = id;
    e.cb = std::move(onDone);
    e.deadlineSec = req.deadlineSec;
    const std::string url = DevBackendUrl();
    if (!url.empty()) {
        // Dev backend: the blocking call runs on a detached thread; the entry only carries its state.
        const std::string path = "llm_body_" + std::to_string(id) + ".json";
        std::string user;
        for (const LlmMessage& m : req.messages) {
            if (!user.empty()) user += "\n";
            user += m.content;
        }
        const std::string body = PtJson_ChatRequest("dev", req.persona, user, req.maxTokens);
        PtLlm_WriteFile(path, body);
        e.dev = true;
        e.devPath = path;
        e.devState = std::make_shared<DevState>();
        std::shared_ptr<DevState> st = e.devState;
        std::thread([st, url, path, body] {
            PtLlmReply rep = PtLlm_Call(url, path, 10); // 10 s: the transport's own timeout
            std::lock_guard<std::mutex> lock(st->m);
            if (!rep.ok) {
                st->ok = false;
                st->error = rep.error;
            } else if (!PtJson_Content(rep.body, st->text)) {
                st->ok = false;
                st->error = "no content in reply";
            } else {
                st->ok = true;
            }
            st->ms = rep.ms;
            st->done = true;
        }).detach();
        g_pending.push_back(e);
        return id;
    }
    e.text = ScriptedReply();
    g_pending.push_back(e);
    return id;
}

void Llm_Cancel(LlmRequestId id) {
    for (PendingEntry& e : g_pending) {
        if (e.id != id) continue;
        if (e.dev) {
            // The detached thread never touches the entry: the pump drops the entry without calling back.
            e.cancelled = true;
            continue;
        }
        g_pending.erase(
            std::remove_if(g_pending.begin(), g_pending.end(),
                           [id](const PendingEntry& p) { return p.id == id; }),
            g_pending.end());
        return;
    }
}

void Llm_Pump() {
    const double now = SteadyNowSec();
    auto it = g_pending.begin();
    while (it != g_pending.end()) {
        if (it->dev) {
            bool done = false, ok = false;
            std::string text, error;
            double ms = 0.0;
            {
                std::lock_guard<std::mutex> lock(it->devState->m);
                done = it->devState->done;
                ok = it->devState->ok;
                text = it->devState->text;
                error = it->devState->error;
                ms = it->devState->ms;
            }
            if (!done) { ++it; continue; }
            std::remove(it->devPath.c_str()); // the request body is spent
            const bool expired = it->deadlineSec != 0.0 && now > it->deadlineSec;
            if (it->cancelled || expired) { // an expired deadline still delivers Timeout, like the scripted path
                it = g_pending.erase(it);
                continue;
            }
            LlmResult res;
            res.status = ok ? LlmStatus::Ok : LlmStatus::Failed;
            res.text = ok ? text : std::string();
            res.ms = ms;
            if (it->cb) it->cb(res);
            it = g_pending.erase(it);
            continue;
        }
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

namespace {
void SetEnv(const std::string& name, const std::string& value) {
#ifdef _WIN32
    _putenv_s(name.c_str(), value.c_str());
#else
    setenv(name.c_str(), value.c_str(), 1);
#endif
}
void UnsetEnv(const std::string& name) {
#ifdef _WIN32
    _putenv((name + "=").c_str());
#else
    unsetenv(name.c_str());
#endif
}
} // namespace

TEST(Llm, DevBackendRoundTrip) {
    ASSERT_TRUE(PtLlm_WriteFile("llm_test_fixture.json",
        "{\"choices\":[{\"index\":0,\"message\":{\"role\":\"assistant\",\"content\":\"hello from fake\"},\"finish_reason\":\"stop\"}]}"));
#ifdef _WIN32
    SetEnv("RAYLIBGAME_PLAYTEST_LLM_CMD", "type \"llm_test_fixture.json\"");
#else
    SetEnv("RAYLIBGAME_PLAYTEST_LLM_CMD", "cat \"llm_test_fixture.json\"");
#endif
    SetEnv("RAYLIBGAME_LLM_DEV_BACKEND", "http://127.0.0.1:9/v1/chat/completions");
    bool fired = false;
    LlmStatus status = LlmStatus::Failed;
    std::string text;
    LlmRequest r;
    r.persona = "p";
    r.messages.push_back({"user", "hi"});
    Llm_Submit(r, [&](const LlmResult& res) { fired = true; status = res.status; text = res.text; });
    for (int i = 0; i < 500; ++i) { // the detached thread posts the request; the pump delivers it
        Llm_Pump();
        if (fired) break;
        std::this_thread::sleep_for(std::chrono::milliseconds(10));
    }
    std::string bodyFile;
    if (const char* c = getenv("RAYLIBGAME_PLAYTEST_LLM_CMD")) bodyFile = c;
    std::string body;
    { std::ifstream f("llm_body_1.json"); std::string l; while (std::getline(f, l)) body += l; }
    std::string ls;
    { std::ifstream f("llm_test_fixture.json"); std::string l; while (std::getline(f, l)) ls += l; }
    std::string direct;
    { FILE* p = popen(bodyFile.c_str(), "r"); if (p) { char b[512]; size_t n; while ((n = fread(b, 1, sizeof b, p)) > 0) direct.append(b, n); pclose(p); } }
    std::string viaCall;
    { PtLlmReply rep = PtLlm_Call("http://127.0.0.1:9/v1/chat/completions", "llm_body_1.json", 10); viaCall = rep.body + "|" + rep.error; }
    UnsetEnv("RAYLIBGAME_PLAYTEST_LLM_CMD");
    UnsetEnv("RAYLIBGAME_LLM_DEV_BACKEND");
    std::remove("llm_test_fixture.json");
    EXPECT_TRUE(fired);
    EXPECT_EQ(status, LlmStatus::Ok);
    EXPECT_EQ(text, "hello from fake");
    EXPECT_EQ(bodyFile, std::string("|CMD|") + bodyFile);
    EXPECT_EQ(body, std::string("|BODY|") + body);
    EXPECT_EQ(ls, std::string("|FIX|") + ls);
    EXPECT_EQ(direct, std::string("|DIRECT|") + direct);
    EXPECT_EQ(viaCall, std::string("|VIA|") + viaCall);
}

TEST(Llm, DevBackendFailsWhenCmdFails) {
    ASSERT_TRUE(PtLlm_WriteFile("llm_test_fixture.json",
        "{\"choices\":[{\"index\":0,\"message\":{\"role\":\"assistant\",\"content\":\"hello from fake\"},\"finish_reason\":\"stop\"}]}"));
    SetEnv("RAYLIBGAME_PLAYTEST_LLM_CMD", "false");
    SetEnv("RAYLIBGAME_LLM_DEV_BACKEND", "http://127.0.0.1:9/v1/chat/completions");
    bool fired = false;
    LlmStatus status = LlmStatus::Ok;
    LlmRequest r;
    r.persona = "p";
    r.messages.push_back({"user", "hi"});
    Llm_Submit(r, [&](const LlmResult& res) { fired = true; status = res.status; });
    for (int i = 0; i < 500; ++i) {
        Llm_Pump();
        if (fired) break;
        std::this_thread::sleep_for(std::chrono::milliseconds(10));
    }
    UnsetEnv("RAYLIBGAME_PLAYTEST_LLM_CMD");
    UnsetEnv("RAYLIBGAME_LLM_DEV_BACKEND");
    std::remove("llm_test_fixture.json");
    EXPECT_TRUE(fired);
    EXPECT_EQ(status, LlmStatus::Failed);
}
#endif
