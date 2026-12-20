#ifndef SHAPEPICKER_H
#define SHAPEPICKER_H

#include "playerinput.h"
#include <vector>

namespace ShapePicker {

enum class Cat { All, Recent, Favourites, Structure, Walls, Trim, Windows, Posts, Roofs, Count };

const char* CatName(Cat c);
Cat CategoryOf(int shapeIndex);
const char* TileName(int shapeIndex);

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
int Pick(int shapeIndex); // NotePicked(shapeIndex), then return (int)kShapes[shapeIndex]
void Draw(); // the panel; call every frame while IsOpen(), inside an ImGui frame

} // namespace ShapePicker

#endif // SHAPEPICKER_H
