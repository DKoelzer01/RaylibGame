#ifndef TRADERPANEL_H
#define TRADERPANEL_H
#include <string>
class Scene;
// The trader's talk panel (#3212): the stand-in trader's stock, one conversation at a time and the
// display lines it has settled. Chunk 1 is the state and the Talk seam; chunk 2 draws it.
void TraderPanel_Open(const std::string& traderName); // loads trader_stock.txt once; no-op if load fails or the name differs
void TraderPanel_Close();  // Trader_TalkCancel when busy; clears input, history, status
bool TraderPanel_IsOpen();
bool TraderPanel_HidesAim(); // (#6474) aim text and crosshair stay hidden while the panel is open
void TraderPanel_Update(Scene& world); // per frame, before ImGui
void TraderPanel_Agree(); // the offer's button: settles the deal on the table; no-op without one
void TraderPanel_Draw();  // inside ImGui (defined in chunk 2)
void TraderPanel_TestSend(const std::string& line); // what Enter does; ignored while Trader_TalkBusy
void TraderPanel_TestPressButton(int index); // what clicking the index-th button does; no-op out of range
void TraderPanel_TestUpdate(); // same per-frame logic as Update, without a Scene (unit tests)
int  TraderPanel_TestLineCount();  // completed display lines
std::string TraderPanel_TestStreaming();  // "" when not Streaming
std::string TraderPanel_TestStatus();     // last deal or fallback status line
#endif
