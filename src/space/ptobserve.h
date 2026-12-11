#pragma once

#include <string>
#include <vector>
#include <utility>
#include "dvec3.h"

class Scene;
struct PtTask { std::string text; bool done = false; std::string progress; };  // progress like "3/8" or empty
struct PtObs {
    int turn = 0; int day = 1; int hour = 0; int minute = 0; double gameMinutes = 0;
    int tier = 0; std::string tierName; double tierMinutes = 0;
    std::string pos;            // e.g. "home+(12 E, -40 N) m"
    bool onGround = true; int health = 100; int food = 100;
    std::string held; int heldWear = -1;   // wear percent; -1 = none shown
    std::string last;           // result line of the last action, may be empty
    std::vector<PtTask> tasks; std::string hint;
    int invKinds = 0, cellsUsed = 0, cellsTotal = 0; std::vector<std::string> inventory;  // each "oak_log 6"
    std::vector<std::string> nearby, machines, canCraft, newRecipes, events;
    std::string machinesHome;   // e.g. "home 43 m SW"
};

// What PtObs_Collect needs from the run that Scene does not hold: home, the
// playtester's turn bookkeeping and the run's machine table. Plain data.
struct PtWorldRefs {
    DVec3 home{};       // home base position, body-local metres (the body's frame, as Planetoid::toLocalD returns); never absolute world space, and the collector uses it as is
    int turn = 0;       // playtester turn number
    std::string last;   // last result line, "" if none yet
    std::vector<std::pair<std::string, int>> machines; // machine name -> count in this run
};

// Fill `out` from the live game. Read-only: never changes game state, no GL calls.
void PtObs_Collect(Scene& s, const PtWorldRefs& refs, PtObs& out);
std::string PtObs_Text(const PtObs& o);
