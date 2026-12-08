#pragma once
#include <string>
#include <vector>
#include "ptparse.h"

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
