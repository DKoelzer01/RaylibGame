#pragma once
#include <string>
#include <vector>

// One playtester turn; the run loop (ptrun.cpp, a later chunk) fills it.
struct PtTurn {
  int turn = 0;
  double gameSeconds = 0;  // cumulative game seconds at turn end
  std::string verb, code;  // code is "" when ok
  bool ok = false;
  bool parsed = true;      // false: the model reply was unparseable
  int tasksDone = 0;
  int taskProgress = 0;
  std::string invKey;      // inventory line, compared by equality only
  long long posKeyX = 0, posKeyZ = 0;  // position in whole metres
  bool died = false;
};

// Stall rule name for the newest turn of h, or "" when h.back() is not a stall.
std::string PtStall_Check(const std::vector<PtTurn>& h);
