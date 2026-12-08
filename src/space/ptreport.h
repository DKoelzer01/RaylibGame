#pragma once
#include <string>
#include <vector>
#include "ptstall.h"  // PtTurn

struct PtMilestone {
  int tier = 0;
  std::string task, text;
  int doneTurn = -1;
  double doneGameMin = -1;
  int turnsSpent = 0, calls = 0, failedActions = 0, assists = 0;
  double walkthroughMin = -1;
};

struct PtStallRec {
  std::string rule;
  int turn = 0;
  std::string task, tried, assist, snapshot;
};

struct PtTurnLog {
  PtTurn t;
  std::string obs, reply, action, resultText, think;
  double modelMs = 0;
  int promptTokens = 0, completionTokens = 0;
};

struct PtRunLog {
  std::string commit, policy, model, verdict;
  int seed = 0, calls = 0, badReplies = 0, assists = 0;
  double wallS = 0, gameMin = 0;
  std::vector<PtMilestone> milestones;
  std::vector<PtStallRec> stalls;
  std::vector<PtTurnLog> turns;
  std::vector<std::string> handbook;
};

// milestones.csv content (pure).
std::string PtReport_Csv(const PtRunLog& log);
// Writes report.md, milestones.csv, turns.jsonl, stalls.md, handbook.md into dir.
bool PtReport_Write(const PtRunLog& log, const std::string& dir);
