#include "traderpanel.h"
#include "trader.h"
#include "llm/aischema.h"
#include "gameui.h"
#include <vector>

#include "imgui.h"
#include <raylib.h>
#include <algorithm>

// The panel keeps the trader record loaded once per process: the stock file never changes mid-game.
static TraderRecord gRecord;
static TraderTalk gTalk;
static Trader_Conversation gConv;
static const Scene* gWorld = nullptr;   // the Scene Update was last given; null without one
static char gInput[256] = {};           // the line being typed; NUL-terminated
static std::vector<std::string> gLines; // display lines: what was said, what the trader answered
static size_t gLastLineCount = 0;       // history line count at the last Draw
static std::string gStatus;             // the last deal or refusal, drawn under the lines
static bool gOpen = false;
static bool gStockLoaded = false;
static bool gFocus = false;             // chunk 2: the panel has the keyboard

void TraderPanel_Open(const std::string& traderName) {
    if (gOpen) return;
    if (!gStockLoaded) {
        // The stock file is loaded once per process and cached in gRecord; the name check below runs on every Open.
        std::string err;
        if (!Trader_LoadStock("resources/data/trader_stock.txt", &gRecord, &err)) return;
        gStockLoaded = true;
    }
    if (gRecord.name != traderName) return; // unknown trader name: the panel stays shut, in any test order
    gOpen = gFocus = true;
    gInput[0] = '\0';
    gLines.clear();
    gLastLineCount = 0;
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
    gLastLineCount = 0;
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

// (#3212) Deal status: side word, qty, item, total, unit price. The item comes from re-parsing the
// validated reply (TraderTradeResult has no item); a parse failure keeps the old wording.
static std::string DealStatusText(const std::string& replyText, const TraderTradeResult& trade) {
    const std::string legacy = "sold/bought x" + std::to_string(trade.qty) + " for " + std::to_string(trade.price * trade.qty) + " copper";
    AiJson obj;
    if (!Ai_ParseTradeText(replyText, &obj, nullptr)) return legacy;
    const AiJson* deal = obj.Get("deal");
    const AiJson* side = deal ? deal->Get("side") : nullptr;
    const AiJson* item = deal ? deal->Get("item") : nullptr;
    if (!deal || deal->kind != AiJson::Obj || !side || side->kind != AiJson::Str || !item || item->kind != AiJson::Str) return legacy;
    return std::string(side->s == "sell" ? "sold" : "bought") + " " + std::to_string(trade.qty) + " " + item->s +
           " for " + std::to_string(trade.price * trade.qty) + " copper (" + std::to_string(trade.price) + " each)";
}

// Per-frame drive: pump the talk, then settle a finished one into the display lines and the status.
static void Step() {
    Trader_TalkPump(gTalk);
    if (Trader_TalkBusy(gTalk)) return;
    if (gTalk.state == TraderTalkState::Done || gTalk.state == TraderTalkState::Failed) {
        gLines.push_back(Trader_PartialSpeech(gTalk.reply.text));
        gStatus = gTalk.reply.usedFallback ? "the trader is busy"
                  : gTalk.trade.ok ? DealStatusText(gTalk.reply.text, gTalk.trade)
                  : (!gTalk.trade.reason.empty() ? gTalk.trade.reason : !gTalk.reply.reason.empty() ? gTalk.reply.reason : "the deal failed");
        Trader_TalkCancel(gTalk);
    }
}

void TraderPanel_Update(Scene& world) { gWorld = &world; Step(); }
void TraderPanel_TestUpdate() { Step(); }

int TraderPanel_TestLineCount() { return (int)gLines.size(); }
std::string TraderPanel_TestStreaming() { return Trader_TalkBusy(gTalk) ? Trader_TalkSpeech(gTalk) : ""; }
std::string TraderPanel_TestStatus() { return gStatus; }

void TraderPanel_Draw() {
    if (!gOpen) return;

    const float s = GameUI_HudScale(); // (#3212) HUD's size scale, not the menus'
    const ImGuiIO& io = ImGui::GetIO();

    ImGui::SetNextWindowPos(ImVec2(20.0f * s, io.DisplaySize.y - 80.0f * s), ImGuiCond_Always, ImVec2(0.0f, 1.0f));
    ImGui::SetNextWindowSize(ImVec2(std::min(760.0f * s, io.DisplaySize.x - 40.0f * s), 0.0f));
    ImGui::SetNextWindowBgAlpha(0.8f);
    ImGui::Begin("##traderpanel", nullptr, ImGuiWindowFlags_NoSavedSettings);
    ImGui::SetWindowFontScale(GameUI_HudScale() / GameUI_Scale());

    // History child: all display lines, wrapped.
    const float h = std::min(320.0f * s, io.DisplaySize.y * 0.5f);
    ImGui::BeginChild("##tphistory", ImVec2(0.0f, h), true);
    for (const auto& line : gLines) {
        ImGui::PushTextWrapPos(0.0f);
        ImGui::TextUnformatted(line.c_str());
        ImGui::PopTextWrapPos();
    }
    // Scroll to the bottom on the first open frame or when the history line count grew since the last Draw.
    const bool grew = gLines.size() != gLastLineCount;
    gLastLineCount = gLines.size();
    const bool firstFrame = gFocus;
    if (gFocus || grew) {
        ImGui::SetScrollHereY(1.0f);
        gFocus = false;
    }
    ImGui::EndChild();

    // Streaming line: partial speech while the trader is responding.
    const std::string streaming = TraderPanel_TestStreaming();
    if (!streaming.empty()) {
        ImGui::PushTextWrapPos(0.0f);
        ImGui::TextUnformatted(streaming.c_str());
        ImGui::PopTextWrapPos();
    }

    // Status line under the history.
    if (!gStatus.empty()) {
        ImGui::TextDisabled("%s", gStatus.c_str());
    }

    // Focus the input on the first open frame.
    if (firstFrame) {
        ImGui::SetKeyboardFocusHere();
    }

    ImGui::SetNextItemWidth(-1.0f);
    if (ImGui::InputText("##tpinput", gInput, sizeof(gInput), ImGuiInputTextFlags_EnterReturnsTrue)) {
        Send(gInput);
    }

    if (ImGui::IsKeyPressed(ImGuiKey_Escape)) {
        TraderPanel_Close();
    }

    ImGui::End();
}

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

TEST(TraderPanel, FailedOpenLeavesPanelShut) {
    TraderPanelUnsetLlmEnv();
    TraderPanel_Open("NoSuchTrader");   // stock file loads, the name does not match
    EXPECT_FALSE(TraderPanel_IsOpen());
    TraderPanel_Open("SomeoneElse");    // must retry the load and still refuse
    EXPECT_FALSE(TraderPanel_IsOpen());
    TraderPanel_Close();
    TraderPanel_Open("Otto");
    EXPECT_TRUE(TraderPanel_IsOpen());
    TraderPanel_Close();
}

TEST(TraderPanel, NameCheckRunsAfterFirstLoad) {
    // (#3212) The name check must not be skipped once the stock file is cached.
    TraderPanel_Close();
    TraderPanel_Open("Otto");                  // first load: caches the stock
    ASSERT_TRUE(TraderPanel_IsOpen());
    TraderPanel_Close();
    TraderPanel_Open("NoSuchTrader");          // stock cached, name still checked
    EXPECT_FALSE(TraderPanel_IsOpen());
    TraderPanel_Close();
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

TEST(TraderPanel, EscapeClosesPanel) {
    // Headless ImGui context (same pattern as gameui.cpp:2870-2903).
    ImGuiContext* prev = ImGui::GetCurrentContext();
    ImGuiContext* ctx = ImGui::CreateContext();
    ImGui::SetCurrentContext(ctx);
    ImGuiIO& io = ImGui::GetIO();
    io.DisplaySize = ImVec2(800.0f, 600.0f);
    io.DeltaTime = 1.0f / 60.0f;
    io.IniFilename = nullptr;
    io.BackendFlags |= ImGuiBackendFlags_RendererHasTextures;
    io.Fonts->AddFontDefault();

    TraderPanelUnsetLlmEnv();
    TraderPanel_Open("Otto");
    ASSERT_TRUE(TraderPanel_IsOpen());
    TraderPanel_TestSend("Hello");
    TraderPanel_TestUpdate();
    ASSERT_TRUE(TraderPanel_IsOpen());

    // One frame with Escape pressed.
    io.AddKeyEvent(ImGuiKey_Escape, true);
    io.AddKeyEvent(ImGuiKey_Escape, false);
    ImGui::NewFrame();
    TraderPanel_Draw();
    ImGui::Render();

    EXPECT_FALSE(TraderPanel_IsOpen());

    ImGui::DestroyContext(ctx);
    ImGui::SetCurrentContext(prev);
}

TEST(TraderPanel, DealStatusNamesItemAndTotal) {
    TraderTradeResult trade;
    trade.ok = true; trade.qty = 2; trade.price = 120;
    EXPECT_EQ(DealStatusText("offer warm\nTwo eggs for you.\nsell egg 2 120\n", trade),
              "sold 2 egg for 240 copper (120 each)");
    trade.qty = 3; trade.price = 100;
    EXPECT_EQ(DealStatusText("counter wry\nEggs are cheap.\nbuy egg 3 100\n", trade),
              "bought 3 egg for 300 copper (100 each)");
    EXPECT_EQ(DealStatusText("hello there\n", trade), "sold/bought x3 for 300 copper");
}

#ifndef _WIN32
// Proof probe for #5503 (local, not for merge): a panel sell settles with no player wallet.
TEST(TraderPanel, Probe5503SellDropsStock) {
    setenv("RAYLIBGAME_TRADER_LLM", "1", 1);
    unsetenv("RAYLIBGAME_LLM_SCRIPTED_FILE");
    setenv("RAYLIBGAME_LLM_DEV_BACKEND", "http://127.0.0.1:1/v1/chat/completions", 1);
    setenv("RAYLIBGAME_PLAYTEST_LLM_CMD",
           "printf '%s' '{\"content\":\"offer warm\\nTwo eggs for you.\\nsell egg 2 120\\n\"}'", 1);
    TraderPanel_Close();
    TraderPanel_Open("Otto");
    const int64_t before = gRecord.Find("egg")->stock;
    TraderPanel_TestSend("two eggs");
    for (int i = 0; i < 20000 && TraderPanel_TestLineCount() < 2; ++i) TraderPanel_TestUpdate();
    EXPECT_EQ(TraderPanel_TestStatus(), "sold 2 egg for 240 copper (120 each)");
    EXPECT_EQ(gRecord.Find("egg")->stock, before - 2);
    for (TraderStockEntry& e : gRecord.stock) if (e.item == "egg") e.stock = before;
    TraderPanel_Close();
    TraderPanelUnsetLlmEnv();
    unsetenv("RAYLIBGAME_LLM_DEV_BACKEND");
    unsetenv("RAYLIBGAME_PLAYTEST_LLM_CMD");
}
#endif
#endif
