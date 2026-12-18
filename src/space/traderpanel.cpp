#include "traderpanel.h"
#include "trader.h"
#include "gameui.h"
#include <vector>

// The panel keeps the trader record loaded once per process: the stock file never changes mid-game.
static TraderRecord gRecord;
static TraderTalk gTalk;
static Trader_Conversation gConv;
static const Scene* gWorld = nullptr;   // the Scene Update was last given; null without one
static char gInput[256] = {};           // the line being typed; NUL-terminated
static std::vector<std::string> gLines; // display lines: what was said, what the trader answered
static std::string gStatus;             // the last deal or refusal, drawn under the lines
static bool gOpen = false;
static bool gLoaded = false;
static bool gFocus = false;             // chunk 2: the panel has the keyboard

void TraderPanel_Open(const std::string& traderName) {
    if (gOpen) return;
    if (!gLoaded) {
        // Once per process: a failed load or another trader's name leaves the panel shut.
        gLoaded = true;
        std::string err;
        const bool ok = Trader_LoadStock("resources/data/trader_stock.txt", &gRecord, &err);
        if (!ok || gRecord.name != traderName) return;
    }
    gOpen = gFocus = true;
    gInput[0] = '\0';
    gLines.clear();
    gStatus.clear();
    gConv = Trader_Conversation{};
    gTalk = TraderTalk{};
}

void TraderPanel_Close() {
    if (Trader_TalkBusy(gTalk)) Trader_TalkCancel(gTalk);
    gOpen = gFocus = false;
    gWorld = nullptr;
    gInput[0] = '\0';
    gLines.clear();
    gStatus.clear();
    gConv = Trader_Conversation{};
}

bool TraderPanel_IsOpen() { return gOpen; }

// What Enter does: one player line goes out, the input empties. A talk in flight keeps its reply.
static void Send(const std::string& line) {
    if (Trader_TalkBusy(gTalk)) return;
    gLines.push_back(line);
    gInput[0] = '\0';
    Trader_TalkBegin(gTalk, gRecord, line, &gConv, nullptr, nullptr, gWorld);
}

void TraderPanel_TestSend(const std::string& line) { Send(line); }

// Per-frame drive: pump the talk, then settle a finished one into the display lines and the status.
static void Step() {
    Trader_TalkPump(gTalk);
    if (Trader_TalkBusy(gTalk)) return;
    if (gTalk.state == TraderTalkState::Done || gTalk.state == TraderTalkState::Failed) {
        gLines.push_back(Trader_PartialSpeech(gTalk.reply.text));
        gStatus = gTalk.reply.usedFallback ? "the trader is busy"
                  : gTalk.trade.ok ? "sold/bought x" + std::to_string(gTalk.trade.qty) + " for " + std::to_string(gTalk.trade.price) + " copper"
                  : (!gTalk.trade.reason.empty() ? gTalk.trade.reason : !gTalk.reply.reason.empty() ? gTalk.reply.reason : "the deal failed");
        Trader_TalkCancel(gTalk);
    }
}

void TraderPanel_Update(Scene& world) { gWorld = &world; Step(); }
void TraderPanel_TestUpdate() { Step(); }

int TraderPanel_TestLineCount() { return (int)gLines.size(); }
std::string TraderPanel_TestStreaming() { return Trader_TalkBusy(gTalk) ? Trader_TalkSpeech(gTalk) : ""; }
std::string TraderPanel_TestStatus() { return gStatus; }

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "unit_helpers.h"
#ifdef _WIN32
// _putenv is the native MSVC name for clearing a variable; unsetenv comes from <stdlib.h> on POSIX.
#include <stdlib.h>
#endif

// Same as trader.cpp's UnsetEnvVar (trader.cpp:739), which is in an anonymous namespace there: the
// model-off lane the tests below need is unset here directly.
static void TraderPanelUnsetLlmEnv() {
#ifdef _WIN32
    _putenv((std::string("RAYLIBGAME_TRADER_LLM") + "=").c_str());
    _putenv((std::string("RAYLIBGAME_LLM_SCRIPTED_FILE") + "=").c_str());
#else
    unsetenv("RAYLIBGAME_TRADER_LLM");
    unsetenv("RAYLIBGAME_LLM_SCRIPTED_FILE");
#endif
}

TEST(TraderPanel, FallbackLineWhenLlmOff) {
    TraderPanelUnsetLlmEnv();
    TraderPanel_Open("Otto");
    ASSERT_TRUE(TraderPanel_IsOpen());
    TraderPanel_TestSend("Hello");
    TraderPanel_TestUpdate();
    // Model off: the talk settles at Send, so one update settles it into two display lines.
    EXPECT_EQ(TraderPanel_TestLineCount(), 2);
    EXPECT_EQ(TraderPanel_TestStreaming(), "");
    EXPECT_NE(TraderPanel_TestStatus().find("busy"), std::string::npos);
}

TEST(TraderPanel, CloseResets) {
    TraderPanelUnsetLlmEnv();
    TraderPanel_Open("Otto");
    ASSERT_TRUE(TraderPanel_IsOpen());
    TraderPanel_TestSend("Hello");
    TraderPanel_TestUpdate();
    TraderPanel_Close();
    EXPECT_FALSE(TraderPanel_IsOpen());
    EXPECT_EQ(TraderPanel_TestLineCount(), 0);
}
#endif
