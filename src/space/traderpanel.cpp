#include "traderpanel.h"
#include "trader.h"
#include "trader_talk.h"
#include "llm.h"
#include "llm/aischema.h"
#include "gameui.h"
#include "menus.h" // (#6474) settings.hudPos: hotbar/vitals anchors for TraderPanel_Rect
#include "navigation.h" // (#6474) Nav_MinimapRect: the minimap column TraderPanel_Rect keeps clear of
#include "inventory.h"
#include "net.h"
#include "netclient.h"
#include "playerrecord.h"
#include "survival.h"
#include "uicues.h"
#include "world.h"
#include "subtitles.h"
#include "audio.h"
#include <vector>

#include "imgui.h"
#include <raylib.h>
#include <algorithm>
#include <cctype>

static TraderRecord* gRecord = nullptr; // Trader_Stock(): the record the host settles joined players' deals on too
// (#5643) A joined player's deal at the host, until its answer comes (0: none).
static uint32_t gPendingReq = 0, gNextReq = 0;
static TradeDeal gPendingDeal;
static TradeDeal gOffer; // (#5643) an offered or countered deal the player has not agreed to (side empty: none)
static std::vector<TraderTalkButton> gButtons; // (#3087) Buy/Sell buttons for the last talk reply
static TraderTalk gTalk;
static Trader_Conversation gConv;
static const Scene* gWorld = nullptr;   // the Scene Update was last given; null without one
static char gInput[256] = {};           // the line being typed; NUL-terminated
static std::vector<std::string> gLines; // display lines: what was said, what the trader answered
static std::vector<bool> gLinePlayer; // parallel to gLines: true for the player's line, false for the trader's
static size_t gLastLineCount = 0;       // history line count at the last Draw
static std::string gStatus;             // the last deal or refusal, drawn under the lines
static bool gOpen = false;
static bool gFocus = false;             // chunk 2: the panel has the keyboard
static bool gPrepare = false;           // #3123: read the next prompt ahead at the next idle step
static std::vector<std::string> gSubtitleSeen; // clauses already emitted as subtitles this turn
static std::vector<std::string> gSubtitleShown; // every clause shown this open, for Close's Subtitles_Remove

void TraderPanel_Open(const std::string& traderName) {
    if (gOpen) return;
    gRecord = Trader_Stock(); // loaded once per process; the name check below runs on every Open
    if (!gRecord || gRecord->name != traderName) return; // unknown trader name: the panel stays shut, in any test order
    gOpen = gFocus = true;
    gInput[0] = '\0';
    gLines.clear();
    gLinePlayer.clear();
    gLastLineCount = 0;
    gStatus.clear();
    gOffer = {};
    gButtons.clear();
    gConv = Trader_Conversation{};
    gTalk = TraderTalk{};
    gSubtitleSeen.clear();
    gSubtitleShown.clear();
    gPrepare = true;  // on the first step, when gWorld is known
}

void TraderPanel_Close() {
    Llm_CancelPrepare();
    gPrepare = false;
    gPendingReq = 0; // (the host still settles it; MsgWallet and the inventory show what happened)
    if (Trader_TalkBusy(gTalk)) Trader_TalkCancel(gTalk);
    gOpen = gFocus = false;
    gWorld = nullptr;
    gInput[0] = '\0';
    gLines.clear();
    gLinePlayer.clear();
    gLastLineCount = 0;
    gStatus.clear();
    gOffer = {};
    gButtons.clear();
    gConv = Trader_Conversation{};
    for (const std::string& clause : gSubtitleShown) Subtitles_Remove(clause);
    gSubtitleSeen.clear();
    gSubtitleShown.clear();
}

bool TraderPanel_IsOpen() { return gOpen; }
bool TraderPanel_HidesAim() { return gOpen; }

// (#3087) A whole line that takes the standing offer. Case, spaces, apostrophes and , . ! do not count; anything else
// does not match ("no deal", "deal?", "yes please").
static bool TakesOffer(const std::string& line) {
    std::string s;
    for (size_t i = 0; i < line.size(); ++i) {
        const unsigned char c = (unsigned char)line[i];
        if (line.compare(i, 3, "\xe2\x80\x99") == 0) { i += 2; continue; }  // typographic apostrophe
        if (c == '\'') continue;
        if (c == ' ' || c == ',' || c == '.' || c == '!') { if (!s.empty() && s.back() != ' ') s += ' '; }
        else s += (char)std::tolower(c);
    }
    if (!s.empty() && s.back() == ' ') s.pop_back();
    return s == "deal" || s == "ok deal" || s == "yes deal" || s == "ill take it" ||
           s == "yes" || s == "agreed" || s == "ok";
}

static void AgreeImpl(bool byButton); // defined below, after SettleDeal

// What Enter does: one player line goes out, the input empties. A talk in flight keeps its reply.
static void Send(const std::string& line) {
    if (Trader_TalkBusy(gTalk)) return;
    gSubtitleSeen.clear(); // per turn: a repeated clause gets its subtitle again
    gButtons.clear();
    gLines.push_back(line);
    gLinePlayer.push_back(true);
    gInput[0] = '\0';
    if (!gOffer.side.empty() && TakesOffer(line)) return AgreeImpl(false); // (#3087) no model call; the typed line is already in the log
    gOffer = {};
    if (!Trader_HistoryEnabled()) gConv.history.clear();  // switch off: no history in the prompt; on: keep the last turns for the next request
    Trader_TalkBegin(gTalk, *gRecord, line, &gConv, nullptr, nullptr, gWorld); // the deal settles in Step
}

void TraderPanel_TestSend(const std::string& line) { Send(line); }

// The click path, without ImGui: copy the line first, then Send (which clears gButtons).
void TraderPanel_TestPressButton(int index) {
    if (index < 0 || index >= (int)gButtons.size()) return;
    Send(Trader_TalkButtonLine(gButtons[index]));
}

static NetClient* JoinedClient() {
    return gNetRole == NetRole::Client && gNetClient && gNetClient->state == NetClient::State::Joined ? gNetClient : nullptr;
}

// (#6474) Copper in silver and copper: 100 copper = 1 silver (trader_price.cpp's Amount uses the same ratio).
// 550 -> "5 silver 50 copper", 300 -> "3 silver", 50 -> "50 copper", 0 -> "0 copper".
static std::string MoneyText(int64_t copper) {
    const int64_t silver = copper / 100, rest = copper % 100;
    if (silver && rest) return std::to_string(silver) + " silver " + std::to_string(rest) + " copper";
    if (silver) return std::to_string(silver) + " silver";
    return std::to_string(rest) + " copper"; // rest is copper itself when silver is 0, and 0 -> "0 copper"
}

// (#6474) The good name as counted: plural for a count other than 1, last word only. Mirrors Trader_PriceSentence's
// rules (uncountables and words ending in 's' stay; ch/sh/x/z take "es"), plus consonant+y -> "ies".
static std::string CountedGood(int64_t count, const std::string& item) {
    if (count == 1) return item;
    const size_t sep = item.find_last_of("_ ");
    const size_t start = sep == std::string::npos ? 0 : sep + 1;
    std::string word = item.substr(start);
    if (word.empty() || word == "bread" || word == "salt" || word == "wool" || word.back() == 's') return item;
    if (word.size() >= 2 && (word.compare(word.size() - 2, 2, "ch") == 0 || word.compare(word.size() - 2, 2, "sh") == 0) ||
        word.back() == 'x' || word.back() == 'z')
        word += "es";
    else if (word.size() >= 2 && word.back() == 'y' && word[word.size() - 2] != 'a' && word[word.size() - 2] != 'e' &&
             word[word.size() - 2] != 'i' && word[word.size() - 2] != 'o' && word[word.size() - 2] != 'u')
        word = word.substr(0, word.size() - 1) + "ies";
    else
        word += "s";
    return item.substr(0, start) + word;
}

// (#6474) The sale as a log line, from the filled amount and the real total: "Sold: 2 eggs for 3 silver."
static std::string SaleLineText(const TradeDeal& deal, int64_t filled) {
    return std::string(deal.side == "sell" ? "Sold: " : "Bought: ") + std::to_string(filled) +
           (filled < deal.qty ? " of " + std::to_string(deal.qty) : "") + " " + CountedGood(filled, deal.item) + " for " +
           MoneyText(deal.price * filled) + ".";
}
static void PushSaleLine(const TradeDeal& deal, int64_t filled) {
    gLines.push_back(SaleLineText(deal, filled));
    gLinePlayer.push_back(false); // written by the code, not the model
}

// (#3212) Deal status: side word (the trader's), qty, item, total, unit price. (#5643) A part sale says "3 of 10".
static std::string DealStatusText(const TradeDeal& deal, int64_t filled) {
    return std::string(deal.side == "sell" ? "sold " : "bought ") + std::to_string(filled) +
           (filled < deal.qty ? " of " + std::to_string(deal.qty) : "") + " " + CountedGood(filled, deal.item) + " for " +
           MoneyText(deal.price * filled) + " (" + MoneyText(deal.price) + " each)";
}

// (#5643) A deal the player agreed to: settled here, or sent to the host when we have joined one. Returns the status line.
static std::string SettleDeal(const TradeDeal& deal) {
    if (NetClient* c = JoinedClient()) {
        gPendingDeal = deal;
        gPendingReq = ++gNextReq;
        NetClient_Trade(*c, gPendingReq, deal.side == "sell" ? 0 : 1, deal.item, deal.qty, deal.price);
        return "waiting for the trader";
    }
    const TraderTradeResult r = Trader_Settle(*gRecord, inventory, survival.copper, deal, PlayerId_Local());
    if (!r.ok) return r.reason; // refused or failed: status only, no sale line
    UiCue_Play(UiCue::Trade); // (#5256) a settled deal only
    PushSaleLine(deal, r.qty); // (#6474) the log says the sale too, from the filled amount
    return DealStatusText(deal, r.qty);
}

// (#5643) "Buy 2 eggs for 300 copper": the offered deal as the player's choice.
static std::string OfferText(const TradeDeal& deal) {
    return std::string(deal.side == "sell" ? "Buy " : "Sell ") + std::to_string(deal.qty) + " " +
           CountedGood(deal.qty, deal.item) + " for " + MoneyText(deal.price * deal.qty);
}

// (#5643) The reply's deal. "accept" settles it; "offer" and "counter" only quote a price, so the deal waits for the
// player (TraderPanel_Agree): asking a price moves nothing.
static std::string TakeDeal(const std::string& replyText, const TradeDeal& deal) {
    if (replyText.rfind("accept ", 0) == 0) return SettleDeal(deal);
    gOffer = deal;
    return "not agreed yet: " + OfferText(deal) + "?";
}

// The button path pushes a player line first; Send already pushed the typed line, so it passes false.
static void AgreeImpl(bool byButton) {
    if (gOffer.side.empty()) return;
    const TradeDeal deal = gOffer;
    gOffer = {};
    gConv.carried = {}; // the carry duplicates the standing offer; settling it ends both
    if (byButton) { gLines.push_back("Agreed."); gLinePlayer.push_back(true); }
    gStatus = SettleDeal(deal); // a settled deal appends its sale line after this
}
void TraderPanel_Agree() { AgreeImpl(true); }

// The host's answer to our deal, if it is in.
static void PollHost() {
    if (!gPendingReq) return;
    NetClient* c = JoinedClient();
    if (!c) { gPendingReq = 0; return; }
    if (c->lastTrade.reqId != gPendingReq) return;
    gPendingReq = 0;
    if (c->lastTrade.applied) {
        UiCue_Play(UiCue::Trade);
        PushSaleLine(gPendingDeal, c->lastTrade.filled); // (#6474) only an applied host answer is a sale
    }
    gStatus = c->lastTrade.applied ? DealStatusText(gPendingDeal, c->lastTrade.filled) : c->lastTrade.reason;
}

static std::string DisplayClauses(const std::string& speech) {
    std::string out = speech;
    std::replace(out.begin(), out.end(), '|', ' ');
    return out;
}

static void EmitSubtitleClauses(const std::vector<std::string>& clauses) {
    for (const std::string& clause : clauses) {
        if (clause.empty()) continue;
        if (std::find(gSubtitleSeen.begin(), gSubtitleSeen.end(), clause) != gSubtitleSeen.end()) continue;
        Subtitles_Event(clause, true, nullptr, Audio_GetListener());
        gSubtitleSeen.push_back(clause);
        if (std::find(gSubtitleShown.begin(), gSubtitleShown.end(), clause) == gSubtitleShown.end())
            gSubtitleShown.push_back(clause);
    }
}

// Per-frame drive: pump the talk, then settle a finished one into the display lines and the status.
static void Step() {
    PollHost();
    Trader_TalkPump(gTalk);
    if (Trader_TalkBusy(gTalk)) {
        EmitSubtitleClauses(Trader_TalkSpeechClauses(gTalk));
        return;
    }
    if (gTalk.state == TraderTalkState::Done || gTalk.state == TraderTalkState::Failed) {
        {
            // Emit settled clauses (e.g. the LLM-off fallback) not already streamed.
            std::vector<std::string> clauses;
            const std::string speech = Trader_PartialSpeech(gTalk.reply.text);
            size_t start = 0;
            while (start <= speech.size()) {
                const size_t bar = speech.find('|', start);
                const std::string clause = speech.substr(start, bar == std::string::npos ? std::string::npos : bar - start);
                if (!clause.empty()) clauses.push_back(clause);
                if (bar == std::string::npos) break;
                start = bar + 1;
            }
            EmitSubtitleClauses(clauses);
        }
        gLines.push_back(DisplayClauses(Trader_PartialSpeech(gTalk.reply.text)));
        gLinePlayer.push_back(false);
        TradeDeal deal;
        gStatus = gTalk.reply.usedFallback ? "the trader is busy"
                  : Trader_ReplyDeal(gTalk.reply.text, &deal) ? TakeDeal(gTalk.reply.text, deal)
                  : gTalk.decided ? std::string()  // (#3087) talk or a refusal: the trader's words say it all
                  : (!gTalk.trade.reason.empty() ? gTalk.trade.reason : !gTalk.reply.reason.empty() ? gTalk.reply.reason : "the deal failed");
        if (gTalk.decided && gTalk.result.action == "refuse")
            gConv.carried = {}; // a decided refuse ends the carry, as Trader_TalkBegin's rule
        if (gTalk.decided && gTalk.result.action == "talk")
            gButtons = Trader_TalkButtons(*gRecord, gTalk.playerLine, TradeRel_Outer(),
                                          [](const std::string& id) { return inventory.count(id) > 0; });
        else
            gButtons.clear();
        Trader_TalkCancel(gTalk);
        gPrepare = true;
    }
    if (gPrepare && gOpen) {
        gPrepare = false;
        if (!Trader_HistoryEnabled()) gConv.history.clear();  // as Send: switch off, the prepare carries no history
        Trader_TalkPrepare(*gRecord, gConv, gWorld);
    }
}

void TraderPanel_Update(Scene& world) { gWorld = &world; Llm_ExpireIdleConvs(); Step(); }
void TraderPanel_TestUpdate() { Step(); }

int TraderPanel_TestLineCount() { return (int)gLines.size(); }
std::string TraderPanel_TestStreaming() { return Trader_TalkBusy(gTalk) ? Trader_TalkSpeech(gTalk) : ""; }
int TraderPanel_TestSubtitleCount() { return (int)gSubtitleSeen.size(); }
std::string TraderPanel_TestStatus() { return gStatus; }

static std::string TraderPanel_Title(const std::string& name) {
    return name + "###traderpanel"; // ### fixes the window ID whatever the name contains
}

struct TraderPanelRect { float x, y, w, h, historyH; }; // top-left, size, history child height
// (#6474) Pure layout: clear of the hotbar (top) and vitals (left), inside 20s margins, history at
// least 80s and the window tall for reservedPx (rows below the history) plus the history.
static float TraderPanel_ChromeHeight(float titleH, float paddingY, float spacingY) {
    return titleH + 2.0f * paddingY + spacingY; // title bar, top+bottom padding, gap to first row
}
static int TraderPanel_WrappedLines(const char* text, float wrap, float lineH) {
    if (!text || !*text) return 0;
    return std::max(1, (int)std::ceil(ImGui::CalcTextSize(text, nullptr, true, wrap).y / std::max(1.0f, lineH)));
}
static float TraderPanel_FooterHeight(float frameH, float textH, float spacingY, int streamingLines, int purseLines, bool hasStatus, bool hasOffer, int buttonCount) {
    const int textRows = std::max(0, streamingLines) + std::max(1, purseLines) + (hasStatus ? 1 : 0), frameRows = (hasOffer ? 1 : 0) + std::max(0, buttonCount) + 1;
    return textRows * textH + frameRows * frameH + spacingY * std::max(0, textRows + frameRows - 1);
}
static float gFooterPx = 250.0f; // previous frame's footer, used before Begin
static float TraderPanel_TextWidthPx(const char* text, float s) { return (float)std::strlen(text) * 8.0f * s; } // 8px/char at the 16px HUD font
static float TraderPanel_WorstReadoutWidthPx(float s) { // (#6474) longest readout beside the vitals bars (survival.cpp)
    static const char* kReadouts[] = { "-12 C  cold: insulated", "BREATHABLE AIR", "VACUUM: suit rated", "VACUUM: suit failing - get to air or a cockpit" };
    float w = 0.0f; for (const char* t : kReadouts) w = std::max(w, TraderPanel_TextWidthPx(t, s)); return w;
}
static Rectangle TraderPanel_MinimapColumnFrom(Rectangle mm, Rectangle cap, bool shown) { // (#6474) minimap plus its location caption, as one column; zero when neither is shown
    // The caption rect is never cleared when hidden, so gate on shown, not on rect width.
    if (!shown) return {};
    if (mm.width <= 0.0f) return cap;
    if (cap.width <= 0.0f) return mm;
    const float x = std::min(mm.x, cap.x), y = std::min(mm.y, cap.y);
    return { x, y, std::max(mm.x + mm.width, cap.x + cap.width) - x, std::max(mm.y + mm.height, cap.y + cap.height) - y };
}
static Rectangle TraderPanel_MinimapColumn() {
    return TraderPanel_MinimapColumnFrom(Nav_MinimapRect(), GameUI_MapCaptionRect(), Nav_MinimapShown());
}
static TraderPanelRect TraderPanel_Rect(float W, float H, float s, float hotbarFracY, float vitalsFracX, float reservedPx, Rectangle minimapColumn = {}) {
    // (#6474) widest O2/PWR bar (380s) + 20s gap + longest readout text + 8s margin.
    float left = std::max(20.0f * s, vitalsFracX * W + 380.0f * s + 20.0f * s + TraderPanel_WorstReadoutWidthPx(s) + 8.0f * s);
    const float minW = std::min(200.0f * s, std::max(20.0f * s, W - 40.0f * s));
    const float historyDesired = std::max(80.0f * s, std::min(320.0f * s, H * 0.5f));
    const float height = std::min(reservedPx + historyDesired, std::max(0.0f, H - 40.0f * s));
    const float historyH = std::min(historyDesired, std::max(0.0f, height - reservedPx));
    const float y = std::clamp(hotbarFracY * H - 32.0f * s - 8.0f * s - height, 20.0f * s, std::max(20.0f * s, H - 20.0f * s - height));
    float rightLimit = W - 20.0f * s;
    if (minimapColumn.width > 0.0f && y < minimapColumn.y + minimapColumn.height && y + height > minimapColumn.y
            && minimapColumn.x - 8.0f * s - left >= minW)
        rightLimit = std::min(rightLimit, minimapColumn.x - 8.0f * s); // (#6474) cap at the column when the rows overlap, only if it leaves a usable width
    float width = std::min(760.0f * s, rightLimit - left);
    if (width < minW) { width = minW; left = std::max(20.0f * s, rightLimit - width); }
    return { left, y, width, height, historyH };
}

static std::string TraderPanel_DisplayLine(const std::string& line, bool isPlayer, const std::string& traderName) {
    return (isPlayer ? std::string("You: ") : traderName + ": ") + line; // (#6474) text prefix, not colour alone
}
static std::string TraderPanel_StreamingDisplay(const std::string& streaming, const std::string& traderName) {
    if (streaming.empty()) return ""; // (#6474) no bare "Otto: " when idle
    return TraderPanel_DisplayLine(streaming, false, traderName); // (#6474) the one prefixed form, measured and drawn
}

static float TraderPanel_FontScale(float hudScale, float menuScale, float fontSizeBase) {
    // (#6474) Match the HUD's 20px-at-1080p text (aim/vitals), not the menus' 2x ImGui scale: the window scale
    // multiplies fontSizeBase * menuScale (FontScaleMain), so divide the target by both.
    return (20.0f * hudScale) / std::max(1.0f, fontSizeBase * std::max(0.01f, menuScale));
}

void TraderPanel_Draw() {
    if (!gOpen) return;

    const float s = GameUI_HudScale(); // (#3212) HUD's size scale, not the menus'
    const ImGuiIO& io = ImGui::GetIO();

    const TraderPanelRect rect = TraderPanel_Rect(io.DisplaySize.x, io.DisplaySize.y, s,
        settings.hudPos[kHudHotbar][1], settings.hudPos[kHudVitals][0], gFooterPx, TraderPanel_MinimapColumn());
    ImGui::SetNextWindowPos(ImVec2(rect.x, rect.y), ImGuiCond_Always, ImVec2(0.0f, 0.0f));
    ImGui::SetNextWindowSize(ImVec2(rect.w, rect.h));
    ImGui::SetNextWindowBgAlpha(0.8f);
    ImGui::Begin(TraderPanel_Title(gRecord ? gRecord->name : std::string()).c_str(), nullptr, ImGuiWindowFlags_NoSavedSettings);
    ImGui::SetWindowFontScale(TraderPanel_FontScale(GameUI_HudScale(), GameUI_Scale(), ImGui::GetStyle().FontSizeBase));
    const std::string streamingShown = TraderPanel_StreamingDisplay(TraderPanel_TestStreaming(), gRecord ? gRecord->name : std::string());
    NetClient* joined = JoinedClient();
    const std::string purse = "You have " + MoneyText(joined ? joined->wallet.copper : survival.copper) + ". Trader has " +
                              MoneyText(joined ? joined->wallet.traderPurse : TradePurse_Get(gRecord->name, TradeRel_Day(WorldTime())).left) + ".";
    { // Measure this frame's footer after the font scale is set; next frame's rect uses it.
        const ImGuiStyle& st = ImGui::GetStyle();
        const float wrap = std::max(1.0f, rect.w - 2.0f * (st.WindowPadding.x + st.FramePadding.x));
        const float lineH = ImGui::GetTextLineHeight();
        const int lines = streamingShown.empty() ? 0 : TraderPanel_WrappedLines(streamingShown.c_str(), wrap, lineH);
        const int purseLines = TraderPanel_WrappedLines(purse.c_str(), wrap, lineH);
        gFooterPx = TraderPanel_ChromeHeight(ImGui::GetFrameHeight(), st.WindowPadding.y, st.ItemSpacing.y) + TraderPanel_FooterHeight(ImGui::GetFrameHeight(), ImGui::GetTextLineHeight(), st.ItemSpacing.y, lines, purseLines, !gStatus.empty(), !gOffer.side.empty(), (int)gButtons.size());
    }

    // History child: all display lines, wrapped; the remainder of the window height.
    ImGui::BeginChild("##tphistory", ImVec2(0.0f, std::max(1.0f, rect.historyH)), true); // never 0: ImGui reads it as fill
    ImGui::SetWindowFontScale(TraderPanel_FontScale(GameUI_HudScale(), GameUI_Scale(), ImGui::GetStyle().FontSizeBase)); // (#6474) the child resets to the menu scale
    const std::string traderName = gRecord ? gRecord->name : std::string();
    for (size_t i = 0; i < gLines.size(); ++i) {
        const std::string shown = TraderPanel_DisplayLine(gLines[i], i < gLinePlayer.size() && gLinePlayer[i], traderName);
        ImGui::PushTextWrapPos(0.0f);
        ImGui::TextUnformatted(shown.c_str());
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
    if (!streamingShown.empty()) {
        const std::string& shown = streamingShown;
        ImGui::PushTextWrapPos(0.0f);
        ImGui::TextUnformatted(shown.c_str());
        ImGui::PopTextWrapPos();
    }

    // Status line under the history.
    if (!gStatus.empty()) {
        ImGui::TextDisabled("%s", gStatus.c_str());
    }
    if (!gOffer.side.empty() && ImGui::Button(OfferText(gOffer).c_str())) TraderPanel_Agree();
    std::string clicked;
    bool hasClicked = false;
    for (const TraderTalkButton& b : gButtons) {
        std::string good = b.good;
        std::replace(good.begin(), good.end(), '_', ' ');
        std::string label = (b.traderBuys ? "Sell " : "Buy ") + good;
        if (ImGui::Button(label.c_str())) { clicked = Trader_TalkButtonLine(b); hasClicked = true; }
    }
    if (hasClicked) Send(clicked); // after the loop: Send clears gButtons

    // (#5643) Both purses: ours and what the trader can still pay. The measured string above, drawn as-is.
    ImGui::TextWrapped("%s", purse.c_str());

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
#include <chrono>
#include <cstdlib>
#include <fstream>
#include <thread>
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

TEST(TraderPanel, RectClearsLongestVitalsReadout) {
    const TraderPanelRect r = TraderPanel_Rect(1920.0f, 1080.0f, 1.0f, 0.9f, 0.05f, 250.0f);
    EXPECT_GT(TraderPanel_TextWidthPx("VACUUM: suit failing - get to air or a cockpit", 1.0f), TraderPanel_TextWidthPx("-12 C  cold: insulated", 1.0f));
    EXPECT_GE(r.x, 0.05f * 1920.0f + 380.0f + 20.0f + TraderPanel_WorstReadoutWidthPx(1.0f) + 8.0f - 0.01f);
}
TEST(TraderPanel, TitleShowsNameWithStableId) {
    EXPECT_EQ(TraderPanel_Title("Otto"), "Otto###traderpanel");
    EXPECT_EQ(TraderPanel_Title("Evil##Name"), "Evil##Name###traderpanel");
}
TEST(TraderPanel, DisplayLinePrefixesYou) { EXPECT_EQ(TraderPanel_DisplayLine("cold dawn, eh", true, "Otto"), "You: cold dawn, eh"); }
TEST(TraderPanel, DisplayLinePrefixesTraderName) { EXPECT_EQ(TraderPanel_DisplayLine("trade with me", false, "Otto"), "Otto: trade with me"); }
TEST(TraderPanel, StreamingDisplayIncludesPrefix) { EXPECT_EQ(TraderPanel_StreamingDisplay("hello", "Otto"), "Otto: hello"); }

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

TEST(TraderPanel, HidesAimOnlyWhileOpen) {
    TraderPanelUnsetLlmEnv();
    TraderPanel_Open("NoSuchTrader");
    EXPECT_FALSE(TraderPanel_HidesAim());
    TraderPanel_Open("Otto");
    ASSERT_TRUE(TraderPanel_IsOpen());
    EXPECT_TRUE(TraderPanel_HidesAim());
    TraderPanel_Close();
    EXPECT_FALSE(TraderPanel_HidesAim());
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

TEST(TraderPanel, FallbackLineSubtitledOnce) {
    const SubtitleLevel savedLevel = Subtitles_Level();
    Subtitles_SetLevel(SubtitleLevel::Important);
    TraderPanelUnsetLlmEnv();
    TraderPanel_Open("Otto");
    TraderPanel_TestSend("Hello");
    TraderPanel_TestUpdate();
    bool dir;
    EXPECT_TRUE(Subtitles_DebugLine("Not today, friend.", nullptr, &dir));
    EXPECT_FALSE(dir);
    EXPECT_EQ(TraderPanel_TestSubtitleCount(), 1);
    TraderPanel_TestUpdate();
    EXPECT_EQ(TraderPanel_TestSubtitleCount(), 1);
    Subtitles_SetLevel(savedLevel);
    TraderPanel_Close();
}

TEST(TraderPanel, RepeatClauseResubtitledNextTurn) {
    const SubtitleLevel savedLevel = Subtitles_Level();
    Subtitles_SetLevel(SubtitleLevel::Important);
    TraderPanelUnsetLlmEnv();
    TraderPanel_Open("Otto");
    TraderPanel_TestSend("Hello");
    TraderPanel_TestUpdate();
    EXPECT_TRUE(Subtitles_DebugLine("Not today, friend.", nullptr, nullptr));
    EXPECT_EQ(TraderPanel_TestSubtitleCount(), 1);
    Subtitles_Remove("Not today, friend."); // stands for the 2.5 s expiry
    EXPECT_FALSE(Subtitles_DebugLine("Not today, friend.", nullptr, nullptr));
    TraderPanel_TestSend("Hello");
    TraderPanel_TestUpdate();
    EXPECT_TRUE(Subtitles_DebugLine("Not today, friend.", nullptr, nullptr));
    EXPECT_EQ(TraderPanel_TestSubtitleCount(), 1);
    TraderPanel_Close();
    EXPECT_FALSE(Subtitles_DebugLine("Not today, friend.", nullptr, nullptr));
    EXPECT_EQ(TraderPanel_TestSubtitleCount(), 0);
    Subtitles_SetLevel(savedLevel);
}

TEST(TraderPanel, CloseClearsSubtitleTracking) {
    TraderPanelUnsetLlmEnv();
    TraderPanel_Open("Otto");
    TraderPanel_TestSend("Hello");
    TraderPanel_TestUpdate();
    TraderPanel_Close();
    EXPECT_EQ(TraderPanel_TestSubtitleCount(), 0);
    EXPECT_FALSE(Subtitles_DebugLine("Not today, friend.", nullptr, nullptr));
}

TEST(TraderPanel, NoBarInSettledOrStreamedSpeech) {
    TraderPanelUnsetLlmEnv();
    TraderPanel_Close();
    TraderPanel_Open("Otto");
    ASSERT_TRUE(TraderPanel_IsOpen());
    // Settled line: two clauses in the reply text land space-joined in gLines.
    gTalk.state = TraderTalkState::Done;
    gTalk.reply.text = "chat warm\nFresh this morning.|For egg, one silver fifty each.\n-\n";
    gTalk.decided = false;
    TraderPanel_TestUpdate();
    ASSERT_FALSE(gLines.empty());
    EXPECT_EQ(gLines.back(), "Fresh this morning. For egg, one silver fifty each.");
    EXPECT_EQ(gLines.back().find('|'), std::string::npos);
    // Streamed partial: closed, agreeing clauses come back space-joined.
    TraderTalk t;
    t.trader = gRecord;
    t.playerLine = "eggs?";
    t.partial = "inform warm\nFresh today.|Eggs, one silver fifty copper each.\n";
    EXPECT_EQ(Trader_TalkSpeech(t), "Fresh today. Eggs, one silver fifty copper each.");
    TraderPanel_Close();
}

TEST(TraderPanel, ButtonClickTakesFirstOfTwo) {
    TraderPanelUnsetLlmEnv();
    TraderPanel_Close();
    TraderPanel_Open("Otto");
    ASSERT_TRUE(TraderPanel_IsOpen());
    gButtons = { {"egg", false}, {"bread", false} };
    ASSERT_EQ(gButtons.size(), 2u);
    TraderPanel_TestPressButton(5); // out of range: no-op
    EXPECT_EQ(TraderPanel_TestLineCount(), 0);
    TraderPanel_TestPressButton(0); // first button, with a second still in the vector
    EXPECT_EQ(TraderPanel_TestLineCount(), 1);
    EXPECT_EQ(gLines[0], "I'll take 1 egg");
    TraderPanel_TestUpdate();
    EXPECT_EQ(TraderPanel_TestLineCount(), 2); // settles; no crash from the cleared vector
    TraderPanel_Close();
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

// The panel sends no earlier exchange: the second request is a decided talk without the first reply.
TEST(TraderPanel, SendsNoHistory) {
    { std::ofstream f("panel_dump.txt"); }  // truncate: the command appends the request bodies to it
    auto setEnv = [](const char* name, const std::string& value) {
#ifdef _WIN32
        _putenv((std::string(name) + "=" + value).c_str());
#else
        if (value.empty()) unsetenv(name); else setenv(name, value.c_str(), 1);
#endif
    };
    // Restores the env, the panel and the dump file, also when an assert returns early.
    struct Restore {
        decltype(setEnv)& set;
        std::vector<std::pair<const char*, std::string>> saved;
        ~Restore() {
            TraderPanel_Close();
            for (const auto& v : saved) set(v.first, v.second);
            std::remove("panel_dump.txt");
        }
    } restore{setEnv, {}};
    for (const char* name : {"RAYLIBGAME_TRADER_LLM", "RAYLIBGAME_LLM_SCRIPTED_FILE",
                             "RAYLIBGAME_LLM_DEV_BACKEND", "RAYLIBGAME_PLAYTEST_LLM_CMD"}) {
        const char* v = std::getenv(name);
        restore.saved.emplace_back(name, v ? v : "");
    }
    const std::string content = "warm\\na quokka crossed my mind\\n";
#ifdef _WIN32
    const std::string cmd = "type llm_body_*.json>>panel_dump.txt & echo {\"content\":\"" + content + "\"}";
#else
    const std::string cmd = "cat llm_body_*.json >> panel_dump.txt; printf '%s' '{\"content\":\"" + content + "\"}'";
#endif
    TraderPanelUnsetLlmEnv();
    setEnv("RAYLIBGAME_TRADER_LLM", "1");
    setEnv("RAYLIBGAME_LLM_DEV_BACKEND", "http://127.0.0.1:1/v1/chat/completions");
    setEnv("RAYLIBGAME_PLAYTEST_LLM_CMD", cmd);
    TraderPanel_Close();
    TraderPanel_Open("Otto");
    ASSERT_TRUE(TraderPanel_IsOpen());
    for (int lines = 2; lines <= 4; lines += 2) {  // two sends, each settled into two display lines
        TraderPanel_TestSend("Hello");
        for (int i = 0; i < 1000 && TraderPanel_TestLineCount() < lines; ++i) {
            std::this_thread::sleep_for(std::chrono::milliseconds(10));
            TraderPanel_TestUpdate();
        }
        ASSERT_EQ(TraderPanel_TestLineCount(), lines);
    }
    std::ifstream dump("panel_dump.txt");
    const std::string bodies((std::istreambuf_iterator<char>(dump)), std::istreambuf_iterator<char>());
    EXPECT_NE(bodies.find("decided: talk"), std::string::npos) << bodies;
    EXPECT_NE(gLines[1].find("quokka"), std::string::npos) << gLines[1];  // the first reply passed the checks
    EXPECT_EQ(bodies.find("quokka"), std::string::npos) << bodies;
}

TEST(TraderPanel, SendsHistoryOnlyWhenSwitchOn) {
    { std::ofstream f("panel_dump.txt"); }
    auto setEnv = [](const char* name, const std::string& value) {
#ifdef _WIN32
        _putenv((std::string(name) + "=" + value).c_str());
#else
        if (value.empty()) unsetenv(name); else setenv(name, value.c_str(), 1);
#endif
    };
    struct Restore {
        decltype(setEnv)& set;
        std::vector<std::pair<const char*, std::string>> saved;
        ~Restore() {
            TraderPanel_Close();
            for (const auto& v : saved) set(v.first, v.second);
            std::remove("panel_dump.txt");
        }
    } restore{setEnv, {}};
    for (const char* name : {"RAYLIBGAME_TRADER_LLM", "RAYLIBGAME_LLM_SCRIPTED_FILE",
                             "RAYLIBGAME_LLM_DEV_BACKEND", "RAYLIBGAME_PLAYTEST_LLM_CMD",
                             "RAYLIBGAME_TRADER_HISTORY"}) {
        const char* v = std::getenv(name);
        restore.saved.emplace_back(name, v ? v : "");
    }
    const std::string content = "warm\\na quokka crossed my mind\\n";
#ifdef _WIN32
    const std::string cmd = "type llm_body_*.json>>panel_dump.txt & echo {\"content\":\"" + content + "\"}";
#else
    const std::string cmd = "cat llm_body_*.json >> panel_dump.txt; printf '%s' '{\"content\":\"" + content + "\"}'";
#endif
    auto bodies = [] {
        std::ifstream dump("panel_dump.txt");
        return std::string((std::istreambuf_iterator<char>(dump)), std::istreambuf_iterator<char>());
    };
    auto sendUntil = [](int lines) {
        TraderPanel_TestSend("Hello");
        for (int i = 0; i < 1000 && TraderPanel_TestLineCount() < lines; ++i) {
            std::this_thread::sleep_for(std::chrono::milliseconds(10));
            TraderPanel_TestUpdate();
        }
        ASSERT_EQ(TraderPanel_TestLineCount(), lines);
    };
    TraderPanelUnsetLlmEnv();
    setEnv("RAYLIBGAME_TRADER_LLM", "1");
    setEnv("RAYLIBGAME_LLM_DEV_BACKEND", "http://127.0.0.1:1/v1/chat/completions");
    setEnv("RAYLIBGAME_PLAYTEST_LLM_CMD", cmd);
    setEnv("RAYLIBGAME_TRADER_HISTORY", "");  // off: two sends, no history in any request
    TraderPanel_Close();
    TraderPanel_Open("Otto");
    ASSERT_TRUE(TraderPanel_IsOpen());
    sendUntil(2);
    sendUntil(4);
    EXPECT_EQ(bodies().find("quokka"), std::string::npos) << bodies();
    { std::ofstream f("panel_dump.txt"); }  // on: the second request carries the first pair
    setEnv("RAYLIBGAME_TRADER_HISTORY", "1");
    TraderPanel_Close();
    TraderPanel_Open("Otto");
    ASSERT_TRUE(TraderPanel_IsOpen());
    sendUntil(2);
    sendUntil(4);
    const std::string on = bodies();
    EXPECT_NE(on.find("quokka"), std::string::npos) << on;
    EXPECT_NE(on.find("decided: talk", on.find("decided: talk") + 1), std::string::npos) << on;
    { std::ofstream f("panel_dump.txt"); }  // reopen resets gConv: no history again
    TraderPanel_Close();
    TraderPanel_Open("Otto");
    ASSERT_TRUE(TraderPanel_IsOpen());
    sendUntil(2);
    EXPECT_EQ(bodies().find("quokka"), std::string::npos) << bodies();
}

// (#5643) Only "accept" moves copper and goods; an offered or countered price waits for the player's agreement.
TEST(TraderPanel, OnlyAcceptOrAgreementMoves) {
    TraderPanelUnsetLlmEnv();
    TraderPanel_Close();
    TraderPanel_Open("Otto");
    ASSERT_TRUE(TraderPanel_IsOpen());
    const TradeDeal deal{ "sell", "egg", 2, 150 };
    const int eggs = inventory.count("egg");
    const int64_t copper = survival.copper;
    survival.copper = 1000;
    TradePurse_Reset();
    Trader_StockReset();
    Trader_Stock();
    for (const char* act : { "offer", "counter" }) {
        gStatus = TakeDeal(std::string(act) + " warm\nTwo eggs.\nsell egg 2 150\n", deal);
        EXPECT_EQ(gStatus, "not agreed yet: Buy 2 eggs for 3 silver?");
        EXPECT_EQ(survival.copper, 1000) << act;
        EXPECT_EQ(inventory.count("egg"), eggs) << act;
        EXPECT_EQ(Trader_Stock()->Find("egg")->stock, 32) << act;
    }
    TraderPanel_Agree();
    TraderPanel_Agree(); // one agreement, one trade
    EXPECT_EQ(survival.copper, 700);
    EXPECT_EQ(inventory.count("egg"), eggs + 2);
    gStatus = TakeDeal("accept glad\nDone.\nsell egg 2 150\n", deal);
    EXPECT_EQ(survival.copper, 400);
    EXPECT_EQ(inventory.count("egg"), eggs + 4);
    inventory.remove("egg", 4);
    survival.copper = copper;
    TradePurse_Reset();
    Trader_StockReset();
    TradeRel_Reset();
    TraderPanel_Close();
}

// (#3087) A whole typed "deal" is the offer's button; without a standing offer it moves nothing.
TEST(TraderPanel, TypedDealTakesTheStandingOffer) {
    TraderPanelUnsetLlmEnv();
    TraderPanel_Close();
    TraderPanel_Open("Otto");
    ASSERT_TRUE(TraderPanel_IsOpen());
    const int eggs = inventory.count("egg"), bread = inventory.count("bread");
    const int64_t copper = survival.copper;
    survival.copper = 1000;
    TradePurse_Reset();
    Trader_StockReset();
    Trader_Stock();
    auto offer = [](const char* item, int64_t price) {
        TakeDeal(std::string("offer warm\nHere.\nsell ") + item + " 1 " + std::to_string(price) + "\n",
                 TradeDeal{ "sell", item, 1, price });
    };
    auto send = [](const char* line) { TraderPanel_TestSend(line); TraderPanel_TestUpdate(); };
    for (const char* line : { "deal", "i'll take it" }) send(line);  // nothing on the table
    EXPECT_EQ(survival.copper, 1000);
    for (const char* line : { "no deal", "what a deal", "deal?", "not a deal", "deal or no deal" }) {
        offer("egg", 150);
        send(line);
        EXPECT_EQ(survival.copper, 1000) << line;
        send("deal");  // the line above cleared the offer
        EXPECT_EQ(survival.copper, 1000) << line;
    }
    EXPECT_EQ(inventory.count("egg"), eggs);
    int64_t paid = 0;
    for (const char* line : { "deal", "OK, deal!", "Yes deal.", "I'll take it", "i\xe2\x80\x99ll take it", " ill take it " }) {
        offer("egg", 150);
        send(line);
        send("deal");  // one agreement, one trade
        paid += 150;
        EXPECT_EQ(survival.copper, 1000 - paid) << line;
    }
    EXPECT_EQ(inventory.count("egg"), eggs + 6);
    offer("egg", 150);
    offer("bread", 30);  // the newer offer replaces the older one
    send("deal");
    EXPECT_EQ(survival.copper, 1000 - paid - 30);
    EXPECT_EQ(inventory.count("egg"), eggs + 6);
    EXPECT_EQ(inventory.count("bread"), bread + 1);
    inventory.remove("egg", 6);
    inventory.remove("bread", 1);
    survival.copper = copper;
    TradePurse_Reset();
    Trader_StockReset();
    TradeRel_Reset();
    TraderPanel_Close();
}

// (#3087) A bare "yes", "agreed" or "ok" takes the standing offer; with extra text, no offer, or after the offer was cleared it moves nothing.
TEST(TraderPanel, TypedYesAgreedOkTakeTheStandingOffer) {
    TraderPanelUnsetLlmEnv();
    TraderPanel_Close();
    TraderPanel_Open("Otto");
    ASSERT_TRUE(TraderPanel_IsOpen());
    const int eggs = inventory.count("egg"), bread = inventory.count("bread");
    const int64_t copper = survival.copper;
    survival.copper = 1000;
    TradePurse_Reset();
    Trader_StockReset();
    Trader_Stock();
    auto offer = [](const char* item, int64_t price) {
        TakeDeal(std::string("offer warm\nHere.\nsell ") + item + " 1 " + std::to_string(price) + "\n",
                 TradeDeal{ "sell", item, 1, price });
    };
    auto send = [](const char* line) { TraderPanel_TestSend(line); TraderPanel_TestUpdate(); };
    for (const char* line : { "yes", "agreed", "ok" }) send(line);  // nothing on the table
    EXPECT_EQ(survival.copper, 1000);
    for (const char* line : { "yes, but 30", "yes \xe2\x9d\x8c", "ok?", "yes please", "not agreed", "yes no" }) {
        offer("egg", 150);
        send(line);
        EXPECT_EQ(survival.copper, 1000) << line;
        send("deal");  // the line above cleared the offer
        EXPECT_EQ(survival.copper, 1000) << line;
    }
    int64_t paid = 0;
    for (const char* line : { "yes", "YES!", " agreed ", "Ok", "ok." }) {
        offer("egg", 150);
        send(line);
        send("deal");  // one agreement, one trade
        paid += 150;
        EXPECT_EQ(survival.copper, 1000 - paid) << line;
    }
    EXPECT_EQ(inventory.count("egg"), eggs + 5);
    offer("egg", 150);
    offer("bread", 30);  // the newer offer replaces the older one
    send("yes");
    EXPECT_EQ(survival.copper, 1000 - paid - 30);
    EXPECT_EQ(inventory.count("egg"), eggs + 5);
    EXPECT_EQ(inventory.count("bread"), bread + 1);
    inventory.remove("egg", 5);
    inventory.remove("bread", 1);
    survival.copper = copper;
    TradePurse_Reset();
    Trader_StockReset();
    TradeRel_Reset();
    TraderPanel_Close();
}

TEST(TraderPanel, CarriedOfferClearedAfterAgree) {
    TraderPanelUnsetLlmEnv();
    TraderPanel_Close();
    TraderPanel_Open("Otto");
    ASSERT_TRUE(TraderPanel_IsOpen());
    const int64_t copper = survival.copper;
    survival.copper = 1000;
    TradePurse_Reset();
    Trader_StockReset();
    Trader_Stock();
    TakeDeal("offer warm\nHere.\nsell egg 1 150\n", TradeDeal{ "sell", "egg", 1, 150 });
    gConv.carried = { true, TradeDeal{ "sell", "egg", 1, 150 }, true }; // a carry from a previous TalkBegin
    TraderPanel_TestSend("yes");
    TraderPanel_TestUpdate();
    EXPECT_EQ(survival.copper, 850);
    EXPECT_FALSE(gConv.carried.active);
    TraderPanel_TestSend("yes");
    TraderPanel_TestUpdate();
    EXPECT_EQ(survival.copper, 850);
    inventory.remove("egg", 1);
    survival.copper = copper;
    TradePurse_Reset();
    Trader_StockReset();
    TradeRel_Reset();
    TraderPanel_Close();
}

TEST(TraderPanel, DealStatusNamesItemAndTotal) {
    EXPECT_EQ(DealStatusText({ "sell", "egg", 2, 120 }, 2), "sold 2 eggs for 2 silver 40 copper (1 silver 20 copper each)");
    EXPECT_EQ(DealStatusText({ "buy", "egg", 3, 100 }, 3), "bought 3 eggs for 3 silver (1 silver each)");
    EXPECT_EQ(DealStatusText({ "buy", "egg", 10, 100 }, 3), "bought 3 of 10 eggs for 3 silver (1 silver each)"); // (#5643) a part sale
    EXPECT_EQ(DealStatusText({ "sell", "egg", 1, 150 }, 1), "sold 1 egg for 1 silver 50 copper (1 silver 50 copper each)");
}

TEST(TraderPanel, MoneyTextSilverAndCopper) {
    EXPECT_EQ(MoneyText(550), "5 silver 50 copper");
    EXPECT_EQ(MoneyText(300), "3 silver");
    EXPECT_EQ(MoneyText(50), "50 copper");
    EXPECT_EQ(MoneyText(0), "0 copper");
    EXPECT_EQ(MoneyText(100), "1 silver");
    EXPECT_EQ(MoneyText(101), "1 silver 1 copper");
}
TEST(TraderPanel, SaleLineTextUsesFilledAndTotal) {
    EXPECT_EQ(SaleLineText({ "sell", "egg", 2, 150 }, 2), "Sold: 2 eggs for 3 silver.");
    EXPECT_EQ(SaleLineText({ "buy", "egg", 2, 150 }, 2), "Bought: 2 eggs for 3 silver.");
    EXPECT_EQ(SaleLineText({ "buy", "egg", 10, 100 }, 3), "Bought: 3 of 10 eggs for 3 silver.");
    EXPECT_EQ(OfferText({ "sell", "egg", 2, 150 }), "Buy 2 eggs for 3 silver");
}
TEST(TraderPanel, OfferTextPluralGood) {
    EXPECT_EQ(OfferText({ "sell", "egg", 2, 150 }), "Buy 2 eggs for 3 silver");
    EXPECT_EQ(OfferText({ "sell", "egg", 1, 150 }), "Buy 1 egg for 1 silver 50 copper");
    EXPECT_EQ(OfferText({ "buy", "bread", 2, 24 }), "Sell 2 bread for 48 copper");
}
TEST(TraderPanel, SaleLinePluralGood) {
    EXPECT_EQ(SaleLineText({ "sell", "egg", 1, 150 }, 1), "Sold: 1 egg for 1 silver 50 copper.");
    EXPECT_EQ(SaleLineText({ "buy", "egg", 10, 100 }, 1), "Bought: 1 of 10 egg for 1 silver.");
    EXPECT_EQ(SaleLineText({ "sell", "bread", 2, 24 }, 2), "Sold: 2 bread for 48 copper.");
    EXPECT_EQ(SaleLineText({ "sell", "salt", 2, 8 }, 2), "Sold: 2 salt for 16 copper.");
    EXPECT_EQ(SaleLineText({ "buy", "wool", 2, 40 }, 2), "Bought: 2 wool for 80 copper.");
    EXPECT_EQ(SaleLineText({ "sell", "shears", 2, 180 }, 2), "Sold: 2 shears for 3 silver 60 copper.");
    EXPECT_EQ(SaleLineText({ "sell", "glass", 2, 30 }, 2), "Sold: 2 glass for 60 copper.");
    EXPECT_EQ(SaleLineText({ "sell", "torch", 2, 32 }, 2), "Sold: 2 torches for 64 copper.");
    EXPECT_EQ(SaleLineText({ "buy", "feather", 2, 8 }, 2), "Bought: 2 feathers for 16 copper.");
    EXPECT_EQ(SaleLineText({ "sell", "iron_ore", 2, 20 }, 2), "Sold: 2 iron_ores for 40 copper.");
}
TEST(TraderPanel, EmptyStreamingDisplayIsEmpty) {
    EXPECT_EQ(TraderPanel_StreamingDisplay("", "Otto"), "");
}

// (#6474) A settled deal writes one sale line; the button path adds "Agreed." first, a typed "yes" does not double it.
TEST(TraderPanel, SettledDealsWriteOneSaleLine) {
    // (#7029) SettleDeal consumes from the global inventory: restore it on exit, early ASSERT returns included.
    struct InventoryRestore7029 { Inventory saved; InventoryRestore7029() : saved(inventory) {} ~InventoryRestore7029() { inventory = saved; } } restoreInventory;
    TraderPanelUnsetLlmEnv();
    TraderPanel_Close();
    TraderPanel_Open("Otto");
    ASSERT_TRUE(TraderPanel_IsOpen());
    const int64_t copper = survival.copper;
    survival.copper = 1000;
    TradePurse_Reset();
    Trader_StockReset();
    Trader_Stock();
    const TradeDeal deal{ "sell", "egg", 2, 150 };
    TakeDeal("accept glad\nDone.\nsell egg 2 150\n", deal); // accept: sale line only
    ASSERT_EQ(TraderPanel_TestLineCount(), 1);
    EXPECT_EQ(gLines[0], "Sold: 2 eggs for 3 silver.");
    EXPECT_FALSE(gLinePlayer[0]);
    TakeDeal("offer warm\nHere.\nsell egg 2 150\n", deal);
    TraderPanel_Agree(); // button: player line, then sale line
    ASSERT_EQ(TraderPanel_TestLineCount(), 3);
    EXPECT_EQ(gLines[1], "Agreed."); EXPECT_TRUE(gLinePlayer[1]);
    EXPECT_EQ(gLines[2], "Sold: 2 eggs for 3 silver."); EXPECT_FALSE(gLinePlayer[2]);
    TakeDeal("offer warm\nHere.\nsell egg 2 150\n", deal);
    TraderPanel_TestSend("yes"); // typed: the typed line only, no second player line
    ASSERT_EQ(TraderPanel_TestLineCount(), 5);
    EXPECT_EQ(gLines[3], "yes"); EXPECT_TRUE(gLinePlayer[3]);
    EXPECT_EQ(gLines[4], "Sold: 2 eggs for 3 silver.");
    survival.copper = copper;
    TradePurse_Reset();
    Trader_StockReset();
    TradeRel_Reset();
    TraderPanel_Close();
}

// (#6474) A refused settle (no copper) writes no sale line; the status stays the reason.
TEST(TraderPanel, RefusedSettleWritesNoSaleLine) {
    TraderPanelUnsetLlmEnv();
    TraderPanel_Close();
    TraderPanel_Open("Otto");
    ASSERT_TRUE(TraderPanel_IsOpen());
    const int64_t copper = survival.copper;
    survival.copper = 0;
    TradePurse_Reset();
    Trader_StockReset();
    Trader_Stock();
    const std::string status = SettleDeal(TradeDeal{ "sell", "egg", 2, 150 });
    EXPECT_FALSE(status.empty());
    EXPECT_EQ(TraderPanel_TestLineCount(), 0);
    survival.copper = copper;
    TradePurse_Reset();
    Trader_StockReset();
    TradeRel_Reset();
    TraderPanel_Close();
}

// (#6474) Joined player: PollHost writes the sale line only when the host applied the deal.
TEST(TraderPanel, PollHostSaleLineOnlyWhenApplied) {
    TraderPanelUnsetLlmEnv();
    TraderPanel_Close();
    TraderPanel_Open("Otto");
    ASSERT_TRUE(TraderPanel_IsOpen());
    NetClient c; c.state = NetClient::State::Joined;
    const NetRole role = gNetRole;
    gNetRole = NetRole::Client;
    gNetClient = &c;
    auto poll = [&](bool applied, int64_t filled) {
        gPendingDeal = TradeDeal{ "sell", "egg", 10, 100 };
        gPendingReq = 7;
        c.lastTrade = MsgTradeResult{ 7, applied, applied ? "" : "not enough copper", filled, 0 };
        PollHost();
    };
    poll(false, 0); // refused by the host: no sale line
    EXPECT_EQ(TraderPanel_TestLineCount(), 0);
    poll(true, 3); // applied in part: filled amount and real total
    ASSERT_EQ(TraderPanel_TestLineCount(), 1);
    EXPECT_EQ(gLines[0], "Sold: 3 of 10 eggs for 3 silver.");
    EXPECT_FALSE(gLinePlayer[0]);
    PollHost(); // already answered: no second line
    EXPECT_EQ(TraderPanel_TestLineCount(), 1);
    gNetClient = nullptr;
    gNetRole = role;
    TraderPanel_Close();
}

static void TraderPanel_RectFits(float W, float H, float s) {
    const TraderPanelRect r = TraderPanel_Rect(W, H, s, 0.93f, 0.0104f, 100.0f * s);
    EXPECT_LE(r.y + r.h, 0.93f * H - 32.0f * s - 8.0f * s);
    EXPECT_GE(r.x, 0.0104f * W + 260.0f * s + 8.0f * s);
    EXPECT_LE(r.x + r.w, W - 20.0f * s);
    EXPECT_GE(r.y, 20.0f * s);
    EXPECT_GE(r.historyH, 80.0f * s);
    EXPECT_GE(r.h, 100.0f * s + r.historyH);
}
TEST(TraderPanel, RectFits960x540) { TraderPanel_RectFits(960.0f, 540.0f, 0.6f); }
TEST(TraderPanel, RectFits1280x720) { TraderPanel_RectFits(1280.0f, 720.0f, 2.0f / 3.0f); }
TEST(TraderPanel, RectFits1920x1080) { TraderPanel_RectFits(1920.0f, 1080.0f, 1.0f); }
static void TraderPanel_RectClearsTemperature(float W, float H, float s) {
    const TraderPanelRect r = TraderPanel_Rect(W, H, s, 0.93f, 0.0104f, 100.0f * s);
    EXPECT_GE(r.x, 0.0104f * W + 460.0f * s + 8.0f * s); // right of the temperature readout
    EXPECT_LE(r.x + r.w, W - 20.0f * s);
    EXPECT_GE(r.historyH, 80.0f * s);
    EXPECT_GE(r.h, 100.0f * s + r.historyH);
}
TEST(TraderPanel, RectClearsTemperature960x540) { TraderPanel_RectClearsTemperature(960.0f, 540.0f, 0.6f); }
TEST(TraderPanel, RectClearsTemperature1280x720) { TraderPanel_RectClearsTemperature(1280.0f, 720.0f, 2.0f / 3.0f); }
TEST(TraderPanel, RectClearsTemperature1920x1080) { TraderPanel_RectClearsTemperature(1920.0f, 1080.0f, 1.0f); }
TEST(TraderPanel, FontScaleMatchesHudText) {
    EXPECT_NEAR(TraderPanel_FontScale(1.0f, 2.0f, 13.0f), 20.0f / 26.0f, 1e-6f); // 1080p: 20px HUD text
    EXPECT_NEAR(TraderPanel_FontScale(0.6f, 1.2f, 13.0f), 12.0f / 15.6f, 1e-6f); // 540p
    EXPECT_NEAR(TraderPanel_FontScale(1.0f, 2.0f, 10.0f), 1.0f, 1e-6f);
}
TEST(TraderPanel, FooterHeightMatchesRows) { EXPECT_FLOAT_EQ(TraderPanel_FooterHeight(60.0f, 28.0f, 8.0f, 2, 1, true, true, 2), 408.0f); EXPECT_FLOAT_EQ(TraderPanel_FooterHeight(60.0f, 28.0f, 8.0f, 0, 1, false, false, 0), 96.0f); }
TEST(TraderPanel, FooterAtLeast250s) { for (float s : {1.0f, 0.6f}) EXPECT_GE(TraderPanel_FooterHeight(60.0f * s, 28.0f * s, 8.0f * s, 2, 1, true, true, 2), 250.0f * s); }
TEST(TraderPanel, FooterIncludesChromeAndPurseWrap) {
    EXPECT_FLOAT_EQ(TraderPanel_ChromeHeight(48.0f, 16.0f, 8.0f), 88.0f); // 48 + 2*16 + 8
    EXPECT_FLOAT_EQ(TraderPanel_FooterHeight(60.0f, 28.0f, 8.0f, 0, 2, false, false, 0), 132.0f); // 2 text rows + 1 frame row
    EXPECT_FLOAT_EQ(TraderPanel_FooterHeight(60.0f, 28.0f, 8.0f, 0, 1, false, false, 0), 96.0f);
    EXPECT_FLOAT_EQ(TraderPanel_ChromeHeight(48.0f, 16.0f, 8.0f) + TraderPanel_FooterHeight(60.0f, 28.0f, 8.0f, 0, 2, false, false, 0), 220.0f);
}
TEST(TraderPanel, RectClearsMinimapColumn960x540) {
    // Minimap 208px at centre (0.92*960, 0.20*540); caption right-aligned below it (384..425).
    const TraderPanelRect r = TraderPanel_Rect(960.0f, 540.0f, 0.6f, 0.93f, 0.0104f, 100.0f * 0.6f, { 700.0f, 4.0f, 288.0f, 421.0f });
    EXPECT_LE(r.x + r.w, 700.0f - 8.0f * 0.6f); // clear of minimap and caption
    EXPECT_GE(r.w, 120.0f); // minW at this scale: content still fits
    EXPECT_GE(r.historyH, 80.0f * 0.6f);
    EXPECT_LE(r.y + r.h, 0.93f * 540.0f - 40.0f * 0.6f); // hotbar still clear
}
TEST(TraderPanel, RectUnchangedAt1920x1080WithMinimapColumn) {
    const TraderPanelRect r = TraderPanel_Rect(1920.0f, 1080.0f, 1.0f, 0.93f, 0.0104f, 100.0f, { 1650.0f, 112.0f, 220.4f, 313.0f });
    EXPECT_FLOAT_EQ(r.w, 760.0f); // natural width: the cap is above the panel's right edge
    EXPECT_LE(r.x + r.w, 1650.0f - 8.0f);
}
TEST(TraderPanel, RectUncappedWhenMinimapColumnAbove) {
    const TraderPanelRect r = TraderPanel_Rect(960.0f, 540.0f, 0.6f, 0.93f, 0.0104f, 100.0f * 0.6f, { 700.0f, 4.0f, 288.0f, 100.0f });
    EXPECT_GT(r.x + r.w, 700.0f); // rows do not overlap (panel y ~226), so no cap
}
TEST(TraderPanel, RectUncappedWhenMinimapColumnAtLeft) {
    const TraderPanelRect r = TraderPanel_Rect(960.0f, 540.0f, 0.6f, 0.93f, 0.0104f, 100.0f * 0.6f, { 20.0f, 4.0f, 288.0f, 421.0f });
    EXPECT_GT(r.x + r.w, 308.0f); // past the column's right edge, not capped at 20 - 8*0.6
    EXPECT_GE(r.w, 200.0f * 0.6f); // usable width, not the ~120 px sliver
}
TEST(TraderPanel, RectStaysOnScreenAtExtremeAnchors) {
    auto check = [](float W, float H, float s) {
        const TraderPanelRect r = TraderPanel_Rect(W, H, s, 0.1f, 0.955f, 250.0f * s);
        EXPECT_GE(r.x, 20.0f * s); EXPECT_LE(r.x + r.w, W - 20.0f * s); EXPECT_GE(r.y, 20.0f * s); EXPECT_LE(r.y + r.h, H - 20.0f * s);
        EXPECT_GE(r.historyH, 80.0f * s); EXPECT_GE(r.h, 330.0f * s);
    };
    check(1920.0f, 1080.0f, 1.0f); check(960.0f, 540.0f, 0.6f);
}
TEST(TraderPanel, MinimapColumnEmptyWhenNotShown) {
    EXPECT_EQ(TraderPanel_MinimapColumnFrom({700.0f, 4.0f, 288.0f, 421.0f}, {700.0f, 300.0f, 100.0f, 20.0f}, false).width, 0.0f);
    const Rectangle shown = TraderPanel_MinimapColumnFrom({700.0f, 4.0f, 288.0f, 421.0f}, {700.0f, 300.0f, 100.0f, 20.0f}, true);
    EXPECT_EQ(shown.x, 700.0f); EXPECT_EQ(shown.width, 288.0f); EXPECT_EQ(shown.height, 421.0f);
}
#endif
