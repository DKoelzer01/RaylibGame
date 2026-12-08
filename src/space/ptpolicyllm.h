#pragma once
#include <functional>
#include <string>
#include <vector>
#include "ptpolicy.h"

struct PtLlmConfig {
    std::string url = "http://127.0.0.1:8080/v1/chat/completions"; // GUESS: the launcher (chunk 15) passes the real one
    std::string model = "qwen4";
    std::string outDir;          // req.json is written here; "" = the system temp directory
    int timeoutS = 120, maxTokens = 400, retryWaitMs = 10000, maxFails = 5;
    std::function<std::string(int)> frameGrab; // (#3218) 1-based look number -> base64 PNG of the screen, or ""
    int lookEvery = 0; // (#3218) every this many model turns the prompt carries the rendered frame on its own (env RAYLIBGAME_PLAYTEST_LOOK_EVERY); 0 = off
};

// (#3218) The fixed system message; look=true also lists the "look" verb (a frame costs no game time).
const std::string& PtPolicy_SystemPrompt(bool look = false);
// (#3218) True when the reply's last ACT: line is exactly the "look" verb (case-insensitive, trailing spaces ignored).
bool PtPolicy_IsLook(const std::string& reply);
// (#3218) True when the turn-th model turn of the run (counted from 1) carries an attached frame on its own:
// every `every`-th turn (turn % every == 0). `every` <= 0 (off) or turn < 1 -> false.
bool PtLlm_LookThisTurn(int turn, int every);

class PtPolicy_Llm : public PtPolicy {
public:
    explicit PtPolicy_Llm(PtLlmConfig c);
    const char* Name() const override { return "llm"; }
    bool Next(const PtObs& obs, PtAction& out) override;
    const char* StopReason() const override;
    bool LastParsed() const override { return parsed; }
    std::string LastReply() const override { return reply; }
    double LastModelMs() const override { return modelMs; }
    int LastPromptTokens() const { return promptTokens; }
    int LastCompletionTokens() const { return completionTokens; }

    PtLlmConfig cfg;
    std::vector<std::string> recent;
    int fails = 0, calls = 0;
    int turns = 0; // (#3218) model turns played this run (Next() calls), counted from 1
    int looks = 0, looksEmpty = 0; // (#3218) looks asked for, and of those the ones that got no frame
    long long totalPromptTokens = 0, totalCompletionTokens = 0; // (#3201) every call of the run, not just the last turn
    bool parsed = true, down = false;
    std::string reply;
    double modelMs = 0;

private:
    int promptTokens = 0, completionTokens = 0;
    bool Call(const std::string& user, std::string& content, const std::string& imageB64 = "");
};
