#pragma once
#include <string>
#include <utility>
#include <vector>
#include "ptparse.h"
#include "craftplan.h"
#include "inventory.h"

class Scene;
class Planetoid;
struct DVec3;
struct Int3;
void PtAct_SetHome(Planetoid* body, int plot, const DVec3& homeLocal); // body-local metres, never world space
const std::vector<std::pair<std::string, int>>& PtAct_Machines();      // name -> part index, placement order
Int3 PtAct_LayoutCell(int k);
std::string PtAct_MachineName(const std::string& type, int k);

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
// (#1449) Non-empty cells of grid with id == id and, when headMaterial is not empty, a copy whose head material
// (Composed_HeadOf) is headMaterial.
int PtAct_CountCells(const std::vector<InvSlot>& grid, const std::string& id, const std::string& headMaterial);
// A head part's material: the text before the first '_' ("stone_pick_head" -> "stone"); no '_' -> the whole string.
std::string PtAct_HeadMaterial(const std::string& headPart);
// First cell of grid whose id == id; -1 when none.
int PtAct_FindCell(const std::vector<InvSlot>& grid, const std::string& id);
// Formats plan.missing as "id xN" entries joined ", " (std::map order); "" when empty.
std::string PtAct_MissingText(const CraftPlan& plan);
std::string PtAct_RecipeText(const Recipe& r);
std::string PtAct_PickPile(const std::vector<std::pair<int, std::string>>& piles, const std::string& want);
bool PtAct_OutChanged(const std::vector<std::pair<std::string, int>>& before, const std::vector<std::pair<std::string, int>>& now);
// (#3099) True when some item's count in now exceeds its count in before (an item absent from before counts 0).
bool PtAct_OutGained(const std::vector<std::pair<std::string, int>>& before, const std::vector<std::pair<std::string, int>>& now);
// (#3097) wait <machine>: true once the machine has been seen Working and is no longer Working.
bool PtAct_WaitStop(bool& sawWorking, bool workingNow);

double PtAct_Metres();                                // metres charged so far this action
void PtAct_SetSpot(const DVec3& local, const std::string& item); // mine's last find (chunk D)
bool PtAct_GetSpot(DVec3& local, std::string& item);  // false if none yet
