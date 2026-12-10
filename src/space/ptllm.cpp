#include "ptllm.h"

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <string>

#ifdef _WIN32
// _popen/_pclose are the native MSVC names (bugreport.cpp does the same)
#else
#define _popen popen
#define _pclose pclose
#include <sys/wait.h>
#endif

bool PtLlm_WriteFile(const std::string& path, const std::string& text) {
    FILE* f = fopen(path.c_str(), "wb");
    if (!f) return false;
    const size_t n = fwrite(text.data(), 1, text.size(), f);
    fclose(f);
    return n == text.size();
}

PtLlmReply PtLlm_Call(const std::string& url, const std::string& bodyFile, int timeoutS) {
    PtLlmReply r;
    const auto t0 = std::chrono::steady_clock::now();
    const char* o = getenv("RAYLIBGAME_PLAYTEST_LLM_CMD");
    std::string cmd;
    if (o && *o) {
        cmd = o; // whole command replaced; tests use this
    } else {
#ifdef _WIN32
        cmd = "curl.exe";
#else
        cmd = "curl";
#endif
        cmd += " -s -S -m " + std::to_string(timeoutS);
        cmd += " -H \"Content-Type: application/json\"";
        cmd += " --data-binary @\"" + bodyFile + "\"";
        cmd += " \"" + url + "\""; // paths quoted; no 2>&1: curl -S stderr goes to the console, fine
    }
    FILE* p = _popen(cmd.c_str(), "r");
    if (!p) {
#ifdef _WIN32
        r.error = "could not run curl.exe";
#else
        r.error = "could not run curl";
#endif
        r.ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        return r; // ok stays false
    }
    char buf[512];
    while (fgets(buf, sizeof buf, p)) r.body += buf;
    const int rc = _pclose(p);
    int code;
#ifdef _WIN32
    code = rc;
#else
    code = (rc != -1 && WIFEXITED(rc)) ? WEXITSTATUS(rc) : rc;
#endif
    r.ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    if (rc != 0) {
        r.ok = false;
        r.error = "curl exit " + std::to_string(code);
        r.body.clear();
        return r;
    }
    while (!r.body.empty() && (r.body.back() == '\n' || r.body.back() == '\r')) r.body.pop_back();
    if (r.body.empty()) {
        r.ok = false;
        r.error = "empty reply";
        return r;
    }
    r.ok = true;
    return r;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"

TEST(PtLlm, WriteFileRoundTrip) {
    const std::string path = UnitTest::ScratchDir() + "/req.json";
    EXPECT_TRUE(PtLlm_WriteFile(path, "{\"model\":\"qwen4\"}"));
    FILE* f = fopen(path.c_str(), "rb");
    ASSERT_NE(f, nullptr);
    std::string got; char buf[256]; size_t n;
    while ((n = fread(buf, 1, sizeof buf, f)) > 0) got.append(buf, n);
    fclose(f);
    EXPECT_EQ(got, "{\"model\":\"qwen4\"}");
}

TEST(PtLlm, WriteFileBadPath) {
    // Parent directory does not exist: fopen must fail on both Windows and Linux.
    EXPECT_FALSE(PtLlm_WriteFile(UnitTest::ScratchDir() + "/no-such-subdir/req.json", "{}"));
}

namespace {
void SetLlmCmd(const char* v) {
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_PLAYTEST_LLM_CMD", v);
#else
    setenv("RAYLIBGAME_PLAYTEST_LLM_CMD", v, 1);
#endif
}
void UnsetLlmCmd() {
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_PLAYTEST_LLM_CMD", "");
#else
    unsetenv("RAYLIBGAME_PLAYTEST_LLM_CMD");
#endif
}
} // namespace

TEST(PtLlm, CommandOverrideOk) {
    const std::string path = UnitTest::ScratchDir() + "/req.json";
    ASSERT_TRUE(PtLlm_WriteFile(path, "{}"));
    // cmd.exe echoes the backslashes, sh strips them: only the word is common to both. No network is touched.
    SetLlmCmd("echo {\\\"choices\\\":[]}");
    const PtLlmReply r = PtLlm_Call("http://127.0.0.1:1/v1/chat/completions", path, 5);
    UnsetLlmCmd();
    EXPECT_TRUE(r.ok) << r.error;
    EXPECT_NE(r.body.find("choices"), std::string::npos) << r.body;
    EXPECT_GT(r.ms, 0.0);
}

TEST(PtLlm, CommandFails) {
    const std::string path = UnitTest::ScratchDir() + "/req.json";
    ASSERT_TRUE(PtLlm_WriteFile(path, "{}"));
    SetLlmCmd("exit 3");
    const PtLlmReply r = PtLlm_Call("http://127.0.0.1:1/v1/chat/completions", path, 5);
    UnsetLlmCmd();
    EXPECT_FALSE(r.ok);
    EXPECT_NE(r.error.find("exit"), std::string::npos);
}

TEST(PtLlm, EmptyReply) {
    const std::string path = UnitTest::ScratchDir() + "/req.json";
    ASSERT_TRUE(PtLlm_WriteFile(path, "{}"));
    SetLlmCmd("exit 0"); // prints nothing
    const PtLlmReply r = PtLlm_Call("http://127.0.0.1:1/v1/chat/completions", path, 5);
    UnsetLlmCmd();
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "empty reply");
}
#endif
