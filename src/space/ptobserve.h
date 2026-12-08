#pragma once

#include <string>
#include <vector>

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
std::string PtObs_Text(const PtObs& o);
