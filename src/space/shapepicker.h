#ifndef SHAPEPICKER_H
#define SHAPEPICKER_H

#include "playerinput.h"
#include <cstdio>
#include <string>
#include <unordered_map>
#include <vector>

namespace ShapePicker {

enum class Cat { All, Recent, Favourites, Structure, Walls, Trim, Windows, Posts, Roofs, Count };

const char* CatName(Cat c);
Cat CategoryOf(int shapeIndex);
const char* TileName(int shapeIndex);
std::string HoverText(int shapeIndex, int material); // the tile tooltip: name, then size in m and per-piece cost in the BuildMaterial

void Reset();
void Frame(const PlayerInput& in, bool buildActive, float dt);
bool IsOpen();
bool IsPinned();

void SetCategory(Cat c);
Cat Category();

void SetSearch(const char* s);
const char* Search();

std::vector<int> Visible();
bool ToggleFavourite(int shapeIndex);
bool IsFavourite(int shapeIndex);
std::vector<int> Recent();
void NotePicked(int shapeIndex);
std::vector<int> CycleOrder(); // Favourites (ascending) then Recent not already in it; every shape when both are empty
int NextInCycle(int currentShape, int dir); // the shape index one step (dir +1/-1) on in CycleOrder()
void CycleList(int dir); // the Ctrl/Alt+wheel step: sets buildTool.part; never calls NotePicked
std::string FavouritesLine(); // "favourites 2 7\n" (ascending), "" when none: the profile's record line
bool LoadFavouritesLine(const char* tok, FILE* f); // true if tok is "favourites" (reads the rest of the line)
void BindSlot(int slot, const char* partName);      // remember partName for slot 0..kHotbarSlots-1; ignore bad input
const std::string& HotbarShape(int slot);           // the bound part name, "" when none
void ApplySlotShape(int slot);                      // buildTool.part = the bound shape when bound
void HotbarShapeSave(FILE* f);                      // "hotbarshape <slot> <partname>" lines, ascending slot
bool LoadHotbarShapeLine(const char* tok, FILE* f); // true if tok is "hotbarshape"; consumes the rest of the line
int Pick(int shapeIndex); // NotePicked(shapeIndex), then return (int)kShapes[shapeIndex]
void MoveFocus(int step);
int Focus();
int PickFocused();
void Close();
struct CarriedMaterial { std::string item; std::string name; int count; }; // one build material carried: item id, display name, whole units
std::vector<CarriedMaterial> CarriedMaterials(const std::unordered_map<std::string, int>& owned); // build materials with owned[item] > 0, count desc then name asc, max 5
int MaterialIndexForItem(const char* item, int current); // keep current if its item matches, else first index for item, -1 if none
void PickMaterial(const char* item); // buildTool.material = MaterialIndexForItem(item, buildTool.material); no-op on -1
void Draw(); // the panel; call every frame while IsOpen(), inside an ImGui frame

} // namespace ShapePicker

#endif // SHAPEPICKER_H
