#ifndef HOTBAR_H
#define HOTBAR_H

// The hotbar: keys 1-9 and 0 select one of ten slots, each bound to a tool or an item.
//   tool:terrain     the terrain tool (LMB dig, RMB fill) - build mode off
//   a material item  build mode with that material (bricks, wood, iron plate, glass,
//                    dirt): the wheel picks any shape (cube, block, slope, corner, beams)
//   a machine item   build mode placing that machine (or a conveyor / cable)
//   a consumable     used at once (oxygen canister, power cell)
// In the inventory (Tab), hover an item and press 1-0 to bind it. Bindings are saved.

#include <cstdio>
#include <string>

class Scene;

constexpr int kHotbarSlots = 10;
extern const char* const kHotbarTerrainTool; // "tool:terrain"

// One player's hotbar (#313, in their PlayerSession): the slot in hand and right-click eating (#202).
struct HotbarState {
    int selected = 0;
    float eatProgress = 0.0f;   // 0..1 while the button is held
    bool eatBlocked = false;    // this press was refused (full): wait for the release
    int eatenCount = 0;
};

void Hotbar_Reset();                                  // the default bindings
struct PlayerInput;
void Hotbar_Update(Scene& world, const PlayerInput& in, bool piloting);
void Hotbar_DrawHUD(bool piloting);
bool Hotbar_Shown();                                        // (#575) settings.showHotbar: the hotbar and the off hand hide when it is off
void Hotbar_Bind(int slot, const std::string& id);    // slot 0..9 (key 1 .. key 0)
void Hotbar_Unbind(const std::string& id);            // quietly empty its slot (a broken tool, #209); the hand empties if it held it
const std::string& Hotbar_Slot(int slot);
int Hotbar_Selected();
inline bool Hotbar_IsLight(const std::string& id) { return id == "torch" || id == "fibre_torch"; } // held for light (#218)
bool Hotbar_PlantSapling();  // the sapling in hand into the ground at the crosshair (RMB), #4325
bool Hotbar_PlaceTorch();   // the torch or snare in hand onto the ground at the crosshair (RMB; tests call it after aiming), #218 #176
inline bool Hotbar_IsPlaceable(const std::string& id) { return id == "snare"; } // set down from the hand with RMB (#176)
std::string Hotbar_HeldFood();                        // the food or animal feed in hand (a selected slot), or ""
bool Hotbar_TestEatHold(float seconds);               // tests (#202): hold right-click this long with food in hand; true if a bite was eaten
// A number key pressed this frame: its slot (0..9), or -1.
int Hotbar_KeySlot();
void Hotbar_Press(int slot, bool piloting);           // as if its key were pressed (tests)
void Hotbar_Save(FILE* f);                            // "hotbar <slot> <id>" lines
bool Hotbar_LoadLine(const char* tok, FILE* f);       // true if it consumed a hotbar line

#endif
