// Async LLM API: scripted backend, plus the dev backend (#3116).
#include "llm.h"
#include "ptllm.h"
#include "ptjson.h"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <cstring>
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
// After the other includes: windows.h clashes with raylib's names (hostprocess.cpp), so it stays last here.
#ifdef _WIN32
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#else
#include <dirent.h>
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

    // Move entries to deliver out of g_pending first: a callback may call Llm_Submit or
    // Llm_Cancel, so it must never run while g_pending is being iterated.
    std::vector<std::pair<LlmCallback, LlmResult>> ready;

    auto it = g_pending.begin();
    while (it != g_pending.end()) {
        if (!it->dev) {
            // Scripted entry: deliver now.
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
            ready.emplace_back(it->cb, std::move(res));
            it = g_pending.erase(it);
            continue;
        }

        // Dev entry: read state under the lock.
        bool done = false, ok = false;
        std::string text;
        double ms = 0.0;
        {
            std::lock_guard<std::mutex> lock(it->devState->m);
            done = it->devState->done;
            ok = it->devState->ok;
            text = it->devState->text;
            ms = it->devState->ms;
        }

        if (it->cancelled) {
            // Cancelled: erase only once the thread is done, then remove the request body.
            if (done) {
                std::remove(it->devPath.c_str());
                it = g_pending.erase(it);
            } else {
                ++it;
            }
            continue;
        }

        const bool expired = it->deadlineSec != 0.0 && now > it->deadlineSec;
        if (expired) {
            // Deadline passed: deliver Timeout now, mark cancelled so the next pump erases silently.
            LlmResult res;
            res.status = LlmStatus::Timeout;
            res.text.clear();
            res.ms = 0.0;
            ready.emplace_back(it->cb, std::move(res));
            it->cancelled = true;
            ++it;
            continue;
        }

        if (!done) {
            // Not done, not expired: keep it.
            ++it;
            continue;
        }

        // Dev entry, done (not cancelled, not expired): deliver now.
        LlmResult res;
        res.status = ok ? LlmStatus::Ok : LlmStatus::Failed;
        res.text = ok ? std::move(text) : std::string();
        res.ms = ms;
        ready.emplace_back(it->cb, std::move(res));
        std::remove(it->devPath.c_str());
        it = g_pending.erase(it);
    }

    // Invoke callbacks after the loop.
    for (auto& [cb, res] : ready) {
        if (cb) cb(res);
    }
}

// Whether a weights pack exists under the weights path, without loading anything: the cwd-relative "models" folder
// (like settings.txt and saves/) holding at least one ".rbm" file, the plan's weights-pack extension.
bool Llm_WeightsPresent() {
#ifdef _WIN32
    WIN32_FIND_DATAA fd; // FindFirstFileA writes the first match here; it must not be null
    const HANDLE h = FindFirstFileA("models/*.rbm", &fd);
    if (h == INVALID_HANDLE_VALUE) return false;
    FindClose(h);
    return true;
#else
    DIR* d = opendir("models");
    if (!d) return false;
    bool found = false;
    struct dirent* e;
    while ((e = readdir(d)) != nullptr) {
        const size_t n = std::strlen(e->d_name);
        if (n >= 4 && std::strcmp(e->d_name + (n - 4), ".rbm") == 0) { found = true; break; }
    }
    closedir(d);
    return found;
#endif
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"
#ifdef _WIN32
#include <direct.h> // _mkdir/_rmdir
#else
#include <sys/stat.h> // mkdir/rmdir
#endif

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
    UnsetEnv("RAYLIBGAME_PLAYTEST_LLM_CMD");
    UnsetEnv("RAYLIBGAME_LLM_DEV_BACKEND");
    std::remove("llm_test_fixture.json");
    EXPECT_TRUE(fired);
    EXPECT_EQ(status, LlmStatus::Ok);
    EXPECT_EQ(text, "hello from fake");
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

TEST(Llm, WeightsDetectedFromModelsDir) {
#ifdef _WIN32
    _mkdir("models"); // already there: fine, only a missing folder has to be created
#else
    mkdir("models", 0777);
#endif
    ASSERT_TRUE(PtLlm_WriteFile("models/test.rbm", "x"));
    EXPECT_TRUE(Llm_WeightsPresent());
    std::remove("models/test.rbm");
#ifdef _WIN32
    _rmdir("models");
#else
    rmdir("models");
#endif
    EXPECT_FALSE(Llm_WeightsPresent());
}
#endif
