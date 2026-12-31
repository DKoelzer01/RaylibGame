#pragma once
#include <cstdint>
#include <string>
// Trader v0 part 3 (#3781): the barter panel of the caravan (buttons only) and its pure trade logic.
// Copper here is a module-local unsaved ledger that starts at 0 (there is no persistent player copper yet, #3079).
void BarterUI_Draw();   // draws the panel while Caravan_BarterOpen(); closes the barter when the visit ends
bool BarterUI_Buy(const std::string& item, int qty);    // the player pays buyCopper per unit and gets the item
bool BarterUI_Sell(const std::string& item, int qty);   // the player gives the item and gets buyCopper / 2 per unit
// The same deal on any inventory and ledger (the host runs a joined player's through it, #3781); `why` gets the refusal or "".
class Inventory;
// (#5643) The caravan buys only what its purse pays for: *filled gets the units moved.
bool BarterUI_Apply(Inventory& inv, int64_t& copper, const std::string& item, int qty, bool playerBuys, std::string* why,
                    int64_t* filled = nullptr);
// (#3781) Joined as a client the buttons go to the host: the host's CaravanState is the visit the panel shows (Caravan_*),
// a click is a BarterRequest, and the BarterResult it answers with sets the reason line and the copper shown.
struct NetClient;
bool BarterUI_Request(NetClient& c, const std::string& item, int qty, bool playerBuys);   // false if `c` is not joined (nothing sent)
void BarterUI_Poll(NetClient& c);               // takes the host's answers off c.barters
int64_t BarterUI_Copper();
const std::string& BarterUI_LastReason();   // "" after a success or before any
void BarterUI_ResetForTests();
