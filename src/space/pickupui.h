#ifndef PICKUPUI_H
#define PICKUPUI_H

// (#5637) The pickup rules pop-up of the game window: collect, keep up to N or leave for one material, and the list of
// every rule set. The rules themselves are Inventory::pickup (not saved and not sent yet).
#include <string>

struct InvSlot;

void PickupUI_Open(const std::string& item); // "" = the list alone; shown by the next PickupUI_Draw
// Ctrl+right-click on inventory cell `cell` (-1: not over one of your cells) with `held` on the cursor: opens the pop-up
// for the cell's item (an empty cell: the held one). False when there is no item there: the click stays an ordinary one.
bool PickupUI_CtrlRightClick(int cell, const InvSlot& held);
void PickupUI_Draw(); // inside the game window, every frame it is open
bool PickupUI_IsOpen();
void PickupUI_Close();

#endif
