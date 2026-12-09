// llm/api-fake (#3116): the async Llm API against the dev backend, with RAYLIBGAME_PLAYTEST_LLM_CMD replacing curl by a
// command that prints a fixture reply. The URL is never contacted: the command override replaces curl.
#include "scenario.h"
#include "llm.h"
#include "ptllm.h"
#include <string>

SCENARIO("llm/api-fake") {
    s.tags = { "llm", "local" }; // like playtest/llm-fake: run on this PC, not on the runner
    s.needsWorld = false;
    s.realTime = true;
    s.step("dev backend round-trip", 60.0, [](ScenarioCtx& c) {
        static bool started = false;
        static bool fired = false;
        static std::string reply;
        static LlmStatus st = LlmStatus::Ok;
        if (!started) {
            PtLlm_WriteFile("llm_api_fixture.json",
                "{\"choices\":[{\"index\":0,\"message\":{\"role\":\"assistant\",\"content\":\"fixture says hello\"},"
                "\"finish_reason\":\"stop\"}]}");
#ifdef _WIN32
            _putenv_s("RAYLIBGAME_PLAYTEST_LLM_CMD", "type \"llm_api_fixture.json\"");
            _putenv_s("RAYLIBGAME_LLM_DEV_BACKEND", "http://127.0.0.1:9/v1/chat/completions");
#else
            setenv("RAYLIBGAME_PLAYTEST_LLM_CMD", "cat \"llm_api_fixture.json\"", 1);
            setenv("RAYLIBGAME_LLM_DEV_BACKEND", "http://127.0.0.1:9/v1/chat/completions", 1);
#endif
            LlmRequest r;
            r.persona = "you are a test";
            r.messages.push_back({ "user", "hi" });
            r.maxTokens = 32;
            Llm_Submit(r, [&](const LlmResult& x) { fired = true; reply = x.text; st = x.status; });
            started = true;
        }
        c.waitingForWall("llm dev reply");
        Llm_Pump();
        if (!fired) return false;
        c.check("status ok", st == LlmStatus::Ok);
        c.check("reply text", reply == "fixture says hello");
        return true;
    });
}
