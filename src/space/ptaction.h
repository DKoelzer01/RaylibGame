#pragma once
#include <string>
#include <vector>
#include "ptparse.h"
#include "craftplan.h"
#include "inventory.h"

class Scene;

// One action's result. gameSeconds = game time consumed (frame dt, never the wall clock).
struct PtResult { bool ok = false; std::string code, text; double gameSeconds = 0; int gained = 0; };

// Starts act (src/space/ptparse.h). Call PtAct_Step every frame until it returns true:
// the action is done and out is filled. code is "" on success.
void PtAct_Begin(const PtAction& act);
bool PtAct_Step(Scene& s, PtResult& out);

// The playtester's in-memory handbook (note lines), oldest first, at most 40 lines.
const std::vector<std::string>& PtAct_Handbook();
// Appends line; false and appends nothing when the cap (40) is reached.
bool PtAct_Handbook_Append(const std::string& line);
// Composed-tool table: task item -> (tool class, head part). False when task is not composed.
bool PtAct_ComposedLookup(const std::string& task, std::string& cls, std::string& head);
// First cell of grid whose id == id; -1 when none.
int PtAct_FindCell(const std::vector<InvSlot>& grid, const std::string& id);
// Formats plan.missing as "id xN" entries joined ", " (std::map order); "" when empty.
std::string PtAct_MissingText(const CraftPlan& plan);
std::string PtAct_RecipeText(const Recipe& r);
