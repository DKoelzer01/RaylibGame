#pragma once
#include <cstdint>
#include <string>
// Trader v0 part 3 (#3781): the barter panel of the caravan (buttons only) and its pure trade logic.
// Copper here is a module-local unsaved ledger that starts at 0 (there is no persistent player copper yet, #3079).
void BarterUI_Draw();   // draws the panel while Caravan_BarterOpen(); closes the barter when the visit ends
bool BarterUI_Buy(const std::string& item, int qty);    // the player pays buyCopper per unit and gets the item
bool BarterUI_Sell(const std::string& item, int qty);   // the player gives the item and gets buyCopper / 2 per unit
int64_t BarterUI_Copper();
const std::string& BarterUI_LastReason();   // "" after a success or before any
void BarterUI_ResetForTests();
