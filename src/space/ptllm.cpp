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

static PtLlmReply PtLlm_CallCore(const std::string& url, const std::string& bodyFile, const std::string& headerFile, int timeoutS) {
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
        if (!headerFile.empty()) {
            cmd += " -H @\"" + headerFile + "\"";
        }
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

PtLlmReply PtLlm_Call(const std::string& url, const std::string& bodyFile, int timeoutS) {
    return PtLlm_CallCore(url, bodyFile, "", timeoutS);
}

bool PtLlm_CallAuth(const std::string& url, const std::string& bodyFile, const std::string& keyFile, int timeoutS, std::string& reply, std::string& err) {
    std::string key;
    FILE* f = fopen(keyFile.c_str(), "rb");
    if (f) {
        char buf[256];
        size_t n;
        while ((n = fread(buf, 1, sizeof buf, f)) > 0) key.append(buf, n);
        fclose(f);
    }

    size_t start = 0;
    size_t end = key.size();
    while (start < end && (key[start] == ' ' || key[start] == '\t' || key[start] == '\r' || key[start] == '\n')) start++;
    while (end > start && (key[end - 1] == ' ' || key[end - 1] == '\t' || key[end - 1] == '\r' || key[end - 1] == '\n')) end--;
    std::string trimmedKey = key.substr(start, end - start);

    if (!f || trimmedKey.empty()) {
        err = "llm key file missing: " + keyFile;
        return false;
    }

    std::string headerPath = bodyFile + ".authheader";
    if (!PtLlm_WriteFile(headerPath, "Authorization: Bearer " + trimmedKey + "\n")) {
        std::remove(headerPath.c_str());
        err = "could not write auth header file";
        return false;
    }

    PtLlmReply r = PtLlm_CallCore(url, bodyFile, headerPath, timeoutS);
    std::remove(headerPath.c_str());

    if (r.ok) {
        reply = r.body;
        err.clear();
        return true;
    } else {
        reply.clear();
        err = r.error;
        return false;
    }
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

TEST(PtLlm, CallAuthSendsKeyHeader) {
#ifdef _WIN32
    GTEST_SKIP() << "type quoting is awkward";
#else
    const std::string body = UnitTest::ScratchDir() + "/auth-body.json";
    const std::string key = UnitTest::ScratchDir() + "/auth-key.txt";
    ASSERT_TRUE(PtLlm_WriteFile(body, "{}"));
    ASSERT_TRUE(PtLlm_WriteFile(key, " sk-test-123 \n"));

    std::string cmd = "cat \"" + body + ".authheader\"";
    SetLlmCmd(cmd.c_str());

    std::string reply, err;
    bool ok = PtLlm_CallAuth("http://127.0.0.1:1/v1/chat/completions", body, key, 5, reply, err);
    UnsetLlmCmd();

    ASSERT_TRUE(ok);
    EXPECT_NE(reply.find("Authorization: Bearer sk-test-123"), std::string::npos);

    FILE* f = fopen((body + ".authheader").c_str(), "rb");
    EXPECT_EQ(f, nullptr);
    if (f) fclose(f);

    std::remove(body.c_str());
    std::remove(key.c_str());
#endif
}

TEST(PtLlm, CallAuthMissingOrEmptyKeyFile) {
    const std::string body = UnitTest::ScratchDir() + "/auth-body2.json";
    const std::string key = UnitTest::ScratchDir() + "/no-such-key.txt";
    ASSERT_TRUE(PtLlm_WriteFile(body, "{}"));

    std::string reply, err;
    EXPECT_FALSE(PtLlm_CallAuth("http://127.0.0.1:1/v1/chat/completions", body, key, 5, reply, err));
    EXPECT_EQ(err, "llm key file missing: " + key);

    ASSERT_TRUE(PtLlm_WriteFile(key, "  \n"));
    EXPECT_FALSE(PtLlm_CallAuth("http://127.0.0.1:1/v1/chat/completions", body, key, 5, reply, err));
    EXPECT_EQ(err, "llm key file missing: " + key);

    std::remove(body.c_str());
    std::remove(key.c_str());
}
#endif
