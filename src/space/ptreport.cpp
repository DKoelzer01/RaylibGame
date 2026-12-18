#include "ptreport.h"
#include "ptjson.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <string>

// One CSV field: quoted (RFC 4180) when the text could otherwise split the field.
static std::string PtCsvField(const std::string& s) {
  if (s.find(',') == std::string::npos && s.find('"') == std::string::npos) return s;
  std::string out = "\"";
  for (char c : s) {
    if (c == '"') out += "\"\"";
    else out += c;
  }
  return out + "\"";
}

// Minutes with one decimal, or "" when the value is unset (a negative sentinel).
static std::string PtNum1(double v) {
  if (v < 0) return "";
  char buf[64];
  snprintf(buf, sizeof(buf), "%.1f", v);
  return buf;
}

// A count that was never reached stays empty rather than printing a negative number.
static std::string PtIntOrEmpty(int v) {
  if (v < 0) return "";
  return std::to_string(v);
}

std::string PtReport_Csv(const PtRunLog& log) {
  std::string s = "tier,task,text,done_turn,done_game_min,turns_spent,calls,failed_actions,assists,walkthrough_min\n";
  for (const PtMilestone& m : log.milestones) {
    s += std::to_string(m.tier);
    s += ",";
    s += PtCsvField(m.task);
    s += ",";
    s += PtCsvField(m.text);
    s += ",";
    s += PtIntOrEmpty(m.doneTurn);
    s += ",";
    s += PtNum1(m.doneGameMin);
    s += ",";
    s += std::to_string(m.turnsSpent);
    s += ",";
    s += std::to_string(m.calls);
    s += ",";
    s += std::to_string(m.failedActions);
    s += ",";
    s += std::to_string(m.assists);
    s += ",";
    s += PtNum1(m.walkthroughMin);
    s += "\n";
  }
  return s;
}

// Minutes with one decimal, always: 0 prints "0.0", never "". JSON has no empty-number slot, so an unset
// measurement still needs a valid literal.
static std::string PtFix1(double v) {
  char buf[64];
  snprintf(buf, sizeof(buf), "%.1f", v);
  return buf;
}

// Labels for one turn, joined with "," and "" when the turn used neither. "assist": the scaffold appended a
// stall hint or a scripted tip to the result line (ptrun.cpp), which this turn's obs shows after "LAST ".
// "shortcut": the turn's own result text says travel was charged or the ore oracle found the material.
static std::string PtTurn_Labels(const PtTurnLog& TL) {
  std::string s;
  if (TL.obs.find("| STALL ") != std::string::npos || TL.obs.find("| TIP ") != std::string::npos) s = "assist";
  if (TL.resultText.find("travel charged") != std::string::npos ||
      TL.resultText.find("oracle found it") != std::string::npos) {
    if (!s.empty()) s += ",";
    s += "shortcut";
  }
  return s;
}

// One JSON object per turn, one line each, so the playtester log stays machine-readable.
static std::string PtReport_Jsonl(const PtRunLog& log) {
  std::string s;
  for (const PtTurnLog& TL : log.turns) {
    s += "{\"turn\":";
    s += std::to_string(TL.t.turn);
    s += ",\"game_s\":";
    s += PtFix1(TL.t.gameSeconds);
    s += ",\"obs\":\"";
    s += PtJson_Escape(TL.obs);
    s += "\",\"reply\":\"";
    s += PtJson_Escape(TL.reply);
    s += "\",\"action\":\"";
    s += PtJson_Escape(TL.action);
    s += "\",\"code\":\"";
    s += PtJson_Escape(TL.t.code);
    s += "\",\"result\":\"";
    s += PtJson_Escape(TL.resultText);
    s += "\",\"model_ms\":";
    s += PtFix1(TL.modelMs);
    s += ",\"prompt_tokens\":";
    s += std::to_string(TL.promptTokens);
    s += ",\"completion_tokens\":";
    s += std::to_string(TL.completionTokens);
    s += ",\"labels\":\"" + PtTurn_Labels(TL) + "\"}\n";
  }
  return s;
}

// Markdown of every stall the detector fired, newest last, so a reader sees the run's stuck points.
static std::string PtReport_Stalls(const PtRunLog& log) {
  std::string s = "# Stalls\n\n";
  if (log.stalls.empty()) {
    s += "none\n";
    return s;
  }
  for (size_t k = 0; k < log.stalls.size(); ++k) {
    const PtStallRec& r = log.stalls[k];
    s += "## Stall " + std::to_string(k + 1) + ": " + r.rule + " (turn " + std::to_string(r.turn) + ")\n\n";
    s += "task: " + r.task + "\n";
    s += "tried: " + r.tried + "\n";
    s += "assist: " + r.assist + "\n\n";
    s += r.snapshot + "\n\n";
  }
  return s;
}

// The learned handbook lines, one per line, ready to read or paste back into a prompt.
static std::string PtReport_Handbook(const PtRunLog& log) {
  std::string s;
  for (const std::string& line : log.handbook) s += line + "\n";
  return s;
}

// The human-readable report.md: run header, milestone and stall tables, the most confusing steps, model
// timing percentiles, then the learned handbook.
static std::string PtReport_Report(const PtRunLog& log) {
  std::string s = "# Playtest report\n\n";
  s += "commit: " + log.commit + "\n";
  s += "seed: " + std::to_string(log.seed) + "\n";
  s += "policy: " + log.policy + "\n";
  s += "model: " + log.model + "\n";
  s += "turns: " + std::to_string(log.turns.size()) + "\n";
  s += "calls: " + std::to_string(log.calls) + "\n";
  long long promptTokens = 0, completionTokens = 0;
  for (const PtTurnLog& TL : log.turns) { promptTokens += TL.promptTokens; completionTokens += TL.completionTokens; }
  s += "tokens: " + std::to_string(promptTokens) + " prompt / " + std::to_string(completionTokens) + " completion\n";
  s += "wall: " + PtFix1(log.wallS) + " s\n";
  s += "game minutes: " + PtFix1(log.gameMin) + "\n";
  s += "verdict: " + log.verdict + "\n";
  s += "\n";

  s += "## Milestones\n\n";
  s += "| tier | task | game min | turns | failed | assists |\n";
  s += "| --- | --- | --- | --- | --- | --- |\n";
  for (const PtMilestone& m : log.milestones) {
    s += "| " + std::to_string(m.tier) + " | " + m.task + " | " + PtNum1(m.doneGameMin) + " | ";
    s += std::to_string(m.turnsSpent) + " | " + std::to_string(m.failedActions) + " | ";
    s += std::to_string(m.assists) + " |\n";
  }
  s += "\n";

  s += "## Stalls\n\n";
  s += "| rule | turn | task | tried | assist |\n";
  s += "| --- | --- | --- | --- | --- |\n";
  for (const PtStallRec& r : log.stalls) {
    s += "| " + r.rule + " | " + std::to_string(r.turn) + " | " + r.task + " | " + r.tried + " | ";
    s += r.assist + " |\n";
  }
  s += "\n";

  // #3086 Q6: the scaffold's assists and the M1 shortcuts (charged travel, the ore oracle), counted and
  // listed per turn; the labels come from what the loop recorded (the obs and the result text).
  s += "## Assists\n\n";
  int assistTurns = 0, shortcutTurns = 0;
  for (const PtTurnLog& TL : log.turns) {
    const std::string lab = PtTurn_Labels(TL);
    if (lab.find("assist") != std::string::npos) ++assistTurns;
    if (lab.find("shortcut") != std::string::npos) ++shortcutTurns;
  }
  s += "assisted turns: " + std::to_string(assistTurns) + "\n";
  s += "shortcut turns: " + std::to_string(shortcutTurns) + "\n";
  for (const PtTurnLog& TL : log.turns) {
    const std::string lab = PtTurn_Labels(TL);
    if (!lab.empty()) s += "- turn " + std::to_string(TL.t.turn) + ": " + lab + "\n";
  }
  s += "\n";

  // The five worst steps by spent turns plus failed actions; a stable sort keeps log order on ties.
  s += "## Confusing steps\n\n";
  std::vector<const PtMilestone*> candidates;
  for (const PtMilestone& m : log.milestones) {
    if (m.task == "TIER CLOSED") continue;
    candidates.push_back(&m);
  }
  std::stable_sort(candidates.begin(), candidates.end(), [](const PtMilestone* a, const PtMilestone* b) {
    return (a->turnsSpent + a->failedActions) > (b->turnsSpent + b->failedActions);
  });
  if (candidates.size() > 5) candidates.resize(5);
  if (candidates.empty()) {
    s += "(none)\n";
  } else {
    for (size_t i = 0; i < candidates.size(); ++i) {
      const PtMilestone& m = *candidates[i];
      s += std::to_string(i + 1) + ". " + m.task + ": " + std::to_string(m.turnsSpent) + " turns, ";
      s += std::to_string(m.failedActions) + " failed actions, " + std::to_string(m.calls) + " calls\n";
    }
  }
  s += "\n";

  s += "## Model stats\n\n";
  std::vector<double> v;
  for (const PtTurnLog& TL : log.turns) {
    if (TL.modelMs > 0) v.push_back(TL.modelMs);
  }
  std::sort(v.begin(), v.end());
  const size_t n = v.size();
  if (n > 0) {
    const double median = (n % 2 == 1) ? v[n / 2] : (v[n / 2 - 1] + v[n / 2]) / 2.0;
    size_t i = (size_t)std::ceil(0.95 * (double)n);
    if (i > n - 1) i = n - 1;
    const double p95 = v[i];
    s += "median model ms: " + PtFix1(median) + "\n";
    s += "p95 model ms: " + PtFix1(p95) + "\n";
  } else {
    s += "median model ms: n/a\n";
    s += "p95 model ms: n/a\n";
  }
  s += "bad replies: " + std::to_string(log.badReplies) + "\n";
  s += "\n";

  s += "## Handbook\n\n";
  if (log.handbook.empty()) {
    s += "(none)\n";
  } else {
    for (const std::string& line : log.handbook) s += line + "\n";
  }
  return s;
}

// The five report files in dir, each written whole; false as soon as one file cannot be opened.
bool PtReport_Write(const PtRunLog& log, const std::string& dir) {
  std::error_code ec;
  std::filesystem::create_directories(dir, ec);
  const char* names[5] = { "report.md", "milestones.csv", "turns.jsonl", "stalls.md", "handbook.md" };
  std::string contents[5] = { PtReport_Report(log), PtReport_Csv(log), PtReport_Jsonl(log), PtReport_Stalls(log), PtReport_Handbook(log) };
  for (int i = 0; i < 5; ++i) {
    FILE* f = fopen((std::filesystem::path(dir) / names[i]).string().c_str(), "wb");  // "wb": no CRLF translation on Windows
    if (!f) return false;
    fwrite(contents[i].data(), 1, contents[i].size(), f);
    fclose(f);
  }
  return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"

TEST(PtReport, Csv) {
  PtRunLog log;
  PtMilestone m1;
  m1.tier = 0; m1.task = "Chop a tree for logs"; m1.text = "Chop trees with LMB";
  m1.doneTurn = 3; m1.doneGameMin = 2.1;
  m1.turnsSpent = 3; m1.calls = 4; m1.failedActions = 0; m1.assists = 0;
  m1.walkthroughMin = -1;
  PtMilestone m2;
  m2.tier = 0; m2.task = "Craft a stone pickaxe (Tab)"; m2.text = "Craft \"stone pickaxe\", then equip";
  m2.doneTurn = -1; m2.doneGameMin = -1;
  m2.turnsSpent = 14; m2.calls = 20; m2.failedActions = 6; m2.assists = 1;
  m2.walkthroughMin = -1;
  PtMilestone m3;
  m3.tier = 0; m3.task = "TIER CLOSED"; m3.text = "Tier 0 closed";
  m3.doneTurn = 61; m3.doneGameMin = 47.0;
  m3.turnsSpent = 61; m3.calls = 70; m3.failedActions = 11; m3.assists = 1;
  m3.walkthroughMin = 60.0;
  log.milestones = {m1, m2, m3};

  const std::string want =
      "tier,task,text,done_turn,done_game_min,turns_spent,calls,failed_actions,assists,walkthrough_min\n"
      "0,Chop a tree for logs,Chop trees with LMB,3,2.1,3,4,0,0,\n"
      "0,Craft a stone pickaxe (Tab),\"Craft \"\"stone pickaxe\"\", then equip\",,,14,20,6,1,\n"
      "0,TIER CLOSED,Tier 0 closed,61,47.0,61,70,11,1,60.0\n";
  EXPECT_EQ(PtReport_Csv(log), want);
}

TEST(PtReport, Jsonl) {
  PtRunLog log;
  PtTurnLog TL1;
  TL1.t.turn = 1; TL1.t.gameSeconds = 46.5; TL1.t.code = "";
  TL1.obs = std::string("line1") + '\n' + "line2";
  TL1.reply = "ACT: gather tree 4"; TL1.action = "gather tree 4"; TL1.resultText = "ok +4 stone";
  TL1.modelMs = 1234.5; TL1.promptTokens = 900; TL1.completionTokens = 40;
  PtTurnLog TL2;
  TL2.t.turn = 2; TL2.t.gameSeconds = 90.0; TL2.t.code = "unknown_item";
  TL2.obs = ""; TL2.reply = ""; TL2.action = "craft kiln";
  TL2.resultText = "craft kiln -> unknown_item";
  TL2.modelMs = 0; TL2.promptTokens = 0; TL2.completionTokens = 0;
  log.turns = {TL1, TL2};

  const std::string want =
      "{\"turn\":1,\"game_s\":46.5,\"obs\":\"line1\\nline2\",\"reply\":\"ACT: gather tree 4\","
      "\"action\":\"gather tree 4\",\"code\":\"\",\"result\":\"ok +4 stone\","
      "\"model_ms\":1234.5,\"prompt_tokens\":900,\"completion_tokens\":40,\"labels\":\"\"}\n"
      "{\"turn\":2,\"game_s\":90.0,\"obs\":\"\",\"reply\":\"\",\"action\":\"craft kiln\","
      "\"code\":\"unknown_item\",\"result\":\"craft kiln -> unknown_item\","
      "\"model_ms\":0.0,\"prompt_tokens\":0,\"completion_tokens\":0,\"labels\":\"\"}\n";
  EXPECT_EQ(PtReport_Jsonl(log), want);
}

TEST(PtReport, Labels) {
  PtRunLog log;
  PtTurnLog TL1;  // charged travel: a shortcut
  TL1.t.turn = 1; TL1.obs = "TURN 1  day 1\nYOU  at 0, 0"; TL1.resultText = "goto tree: travel charged 42 m";
  PtTurnLog TL2;  // the stall hint in LAST: an assist
  TL2.t.turn = 2;
  TL2.obs = "TURN 2\nLAST T1 goto tree: travel charged 42 m | STALL repeat_fail: chop the oak with LMB";
  TL2.resultText = "craft kiln: missing parts";
  PtTurnLog TL3;  // the scripted tip in LAST: an assist
  TL3.t.turn = 3;
  TL3.obs = "TURN 3\nLAST T2 craft kiln: missing parts | TIP craft a stone pickaxe first";
  TL3.resultText = "craft kiln: missing parts";
  PtTurnLog TL4;  // neither
  TL4.t.turn = 4; TL4.obs = "TURN 4"; TL4.resultText = "waited 5 s";
  log.turns = {TL1, TL2, TL3, TL4};

  const std::string j = PtReport_Jsonl(log);
  EXPECT_NE(j.find("\"labels\":\"shortcut\"}"), std::string::npos) << j;
  EXPECT_NE(j.find("\"labels\":\"assist\"}"), std::string::npos) << j;
  EXPECT_NE(j.find("\"labels\":\"\"}"), std::string::npos) << j;
  const std::string r = PtReport_Report(log);
  EXPECT_NE(r.find("## Assists\n\nassisted turns: 2\nshortcut turns: 1\n"
                    "- turn 1: shortcut\n- turn 2: assist\n- turn 3: assist\n"), std::string::npos) << r;
}

TEST(PtReport, Stalls) {
  PtRunLog log;
  PtStallRec r;
  r.rule = "repeat_fail"; r.turn = 3;
  r.task = "craft kiln"; r.tried = "craft kiln x3"; r.assist = "hint shown again"; r.snapshot = "obs text here";
  log.stalls = {r};

  const std::string want =
      "# Stalls\n\n"
      "## Stall 1: repeat_fail (turn 3)\n\n"
      "task: craft kiln\n"
      "tried: craft kiln x3\n"
      "assist: hint shown again\n\n"
      "obs text here\n\n";
  EXPECT_EQ(PtReport_Stalls(log), want);
}

TEST(PtReport, Handbook) {
  PtRunLog log;
  log.handbook = {"know the recipe", "campfire needs logs"};
  EXPECT_EQ(PtReport_Handbook(log), "know the recipe\ncampfire needs logs\n");
}

TEST(PtReport, Report) {
  PtRunLog log;
  log.commit = "abc1234";
  log.seed = 42;
  log.policy = "scripted";
  log.model = "none";
  log.verdict = "PASS";
  log.calls = 70;
  log.wallS = 3600.0;
  log.gameMin = 47.0;
  log.badReplies = 1;
  PtMilestone m1;
  m1.tier = 0; m1.task = "Chop a tree for logs"; m1.doneGameMin = 2.1;
  m1.turnsSpent = 3; m1.calls = 4; m1.failedActions = 0; m1.assists = 0;
  PtMilestone m2;
  m2.tier = 0; m2.task = "Craft a stone pickaxe (Tab)"; m2.doneGameMin = -1;
  m2.turnsSpent = 14; m2.calls = 20; m2.failedActions = 6; m2.assists = 1;
  PtMilestone m3;
  m3.tier = 0; m3.task = "TIER CLOSED"; m3.doneGameMin = 47.0;
  m3.turnsSpent = 61; m3.calls = 70; m3.failedActions = 11; m3.assists = 1;
  m3.walkthroughMin = 60.0;
  log.milestones = {m1, m2, m3};
  PtStallRec r;
  r.rule = "repeat_fail"; r.turn = 3;
  r.task = "craft kiln"; r.tried = "craft kiln x3"; r.assist = "hint";
  log.stalls = {r};
  PtTurnLog TL1;
  TL1.t.turn = 1; TL1.modelMs = 100.0;
  PtTurnLog TL2;
  TL2.t.turn = 2; TL2.modelMs = 200.0;
  PtTurnLog TL3;
  TL3.t.turn = 3; TL3.modelMs = 300.0;
  log.turns = {TL1, TL2, TL3};
  log.handbook = {"campfire needs logs"};

  const std::string s = PtReport_Report(log);
  EXPECT_NE(std::string::npos, s.find(
      "commit: abc1234\nseed: 42\npolicy: scripted\nmodel: none\nturns: 3\ncalls: 70\ntokens: 0 prompt / 0 completion\n"
      "wall: 3600.0 s\ngame minutes: 47.0\nverdict: PASS\n"));
  EXPECT_NE(std::string::npos, s.find("| 0 | TIER CLOSED | 47.0 | 61 | 11 | 1 |"));
  EXPECT_NE(std::string::npos, s.find("| repeat_fail | 3 | craft kiln | craft kiln x3 | hint |"));
  EXPECT_NE(std::string::npos, s.find(
      "## Confusing steps\n\n"
      "1. Craft a stone pickaxe (Tab): 14 turns, 6 failed actions, 20 calls\n"
      "2. Chop a tree for logs: 3 turns, 0 failed actions, 4 calls\n"));
  EXPECT_NE(std::string::npos, s.find("median model ms: 200.0\np95 model ms: 300.0\nbad replies: 1\n"));
  EXPECT_NE(std::string::npos, s.find("## Handbook\n\ncampfire needs logs\n"));
}

TEST(PtReport, Write) {
  PtRunLog log;
  PtMilestone m;
  m.tier = 0; m.task = "TIER CLOSED"; m.text = "Tier 0 closed";
  m.doneTurn = 61; m.doneGameMin = 47.0;
  m.turnsSpent = 61; m.calls = 70; m.failedActions = 11; m.assists = 1;
  m.walkthroughMin = 60.0;
  log.milestones = {m};
  PtStallRec r;
  r.rule = "repeat_fail"; r.turn = 3;
  r.task = "craft kiln"; r.tried = "craft kiln x3"; r.assist = "hint"; r.snapshot = "obs";
  log.stalls = {r};
  PtTurnLog TL;
  TL.t.turn = 1; TL.t.gameSeconds = 46.5; TL.modelMs = 1234.5; TL.action = "gather tree 4";
  log.turns = {TL};
  log.handbook = {"note"};

  const std::filesystem::path dir = std::filesystem::temp_directory_path() / "ptreport-write-test";
  std::filesystem::remove_all(dir);
  EXPECT_TRUE(PtReport_Write(log, dir.string()));
  for (const char* name : { "report.md", "milestones.csv", "turns.jsonl", "stalls.md", "handbook.md" })
    EXPECT_TRUE(std::filesystem::exists(dir / name)) << name;

  std::ifstream report((dir / "report.md").string());
  const std::string all((std::istreambuf_iterator<char>(report)), std::istreambuf_iterator<char>());
  EXPECT_NE(std::string::npos, all.find("TIER CLOSED"));

  std::ifstream csv((dir / "milestones.csv").string());
  std::string first;
  std::getline(csv, first);
  EXPECT_EQ("tier,task,text,done_turn,done_game_min,turns_spent,calls,failed_actions,assists,walkthrough_min", first);

  report.close(); csv.close(); // Windows cannot remove a file that is still open
  std::filesystem::remove_all(dir);
}
#endif // RAYLIBGAME_UNIT_TESTS
