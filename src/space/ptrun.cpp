#include "ptrun.h"

#include <cctype>
#include <chrono>
#include <functional>
#include <sstream>

#include "buildcommit.h"
#include "ptpolicyllm.h"
#include "survival.h"

extern const char* kGameVersion; // "<branch> <commit>", generated at build time by cmake/game_version.cmake (#501)

namespace {

// (#3099) The run loop's state: one run at a time, owned by PtRun_Begin.
PtPolicy* gPolicy = nullptr;
PtRunConfig gCfg;
bool gRunning = false;
int gTurn = 0;
double gGameS = 0.0;          // cumulative game seconds, the clock PtAct_Step charges
std::string gLast;            // last result line, fed back into the next observation
PtAction gAct;                // the action in flight
std::vector<PtTurn> gHistory;
std::string gLastRule;       // the stall rule of the turn before this one, so a lasting stall is logged once
std::string gAssistTask;     // the task the last stall was about
int gAssistTurn = 0;         // the turn that stall was recorded on
bool gTipGiven = true;       // the tip for gAssistTask was already given
std::vector<PtTask> gPrevTasks; // the tasks of the last observation, so a tier change can close the previous tier
int gPrevTier = -1;            // the tier of the last observation; -1 before the first one
std::chrono::steady_clock::time_point gStartWall; // when the run began, for the report's wall time
int gDeathsAtBegin = 0; // survival.deaths when the action in flight began, so its turn can set died (#3099)

// The action's words without its result: "gather tree 5", "insert campfire any_log 3".
std::string PtRun_ActionText(const PtAction& a) {
    std::string s = a.verb;
    if (!a.a.empty()) s += " " + a.a;
    if (!a.b.empty()) s += " " + a.b;
    if (a.n != 1) s += " " + std::to_string(a.n);
    return s;
}

} // namespace

int PtRun_TasksDone(const std::vector<PtTask>& t) {
    int done = 0;
    for (const PtTask& task : t) if (task.done) ++done;
    return done;
}

int PtRun_TaskProgress(const std::vector<PtTask>& t) {
    // Each progress is "K/D"; only the integer before '/' counts, and a task with no progress adds 0.
    int sum = 0;
    for (const PtTask& task : t) {
        const size_t slash = task.progress.find('/');
        if (slash == std::string::npos) continue;
        try {
            sum += std::stoi(task.progress.substr(0, slash));
        } catch (const std::exception&) {
            // Not a number: the task contributes nothing.
        }
    }
    return sum;
}

std::string PtRun_ResultLine(int turn, const PtAction& a, const PtResult& r) {
    std::ostringstream os;
    os << "T" << turn << " " << PtRun_ActionText(a) << " -> ";
    if (r.ok) {
        os << "ok";
        if (r.gained != 0) os << (r.gained > 0 ? " +" : " ") << r.gained;
    } else {
        os << (r.code.empty() ? std::string("fail") : r.code);
    }
    os << " (" << (long long)r.gameSeconds << " s)";
    return os.str();
}

std::string PtRun_TaskKey(const std::string& text) {
    // One trailing " (K/D)" with K and D digits is the progress suffix: "Chop a tree (2/2)" -> "Chop a tree".
    if (text.empty() || text.back() != ')') return text;
    const size_t open = text.rfind(" (");
    if (open == std::string::npos) return text;
    const std::string inner = text.substr(open + 2, text.size() - open - 3); // "2/2"
    const size_t slash = inner.find('/');
    if (slash == std::string::npos || slash == 0 || slash + 1 == inner.size()) return text;
    for (size_t i = 0; i < inner.size(); ++i)
        if (i != slash && !std::isdigit((unsigned char)inner[i])) return text;
    return text.substr(0, open);
}

void PtRun_Milestones(const std::vector<PtTask>& tasks, int tier, int turn, double gameMin,
                      std::vector<PtMilestone>& ms) {
    // A task is logged once: its text without the progress suffix is the key, so a second call with the same task adds nothing.
    for (const PtTask& task : tasks) {
        if (!task.done) continue;
        const std::string key = PtRun_TaskKey(task.text);
        bool seen = false;
        for (const PtMilestone& m : ms) if (m.task == key) { seen = true; break; }
        if (seen) continue;
        PtMilestone m;
        m.tier = tier;
        m.task = key;
        m.text = key;
        m.doneTurn = turn;
        m.doneGameMin = gameMin;
        ms.push_back(m);
    }
}

void PtRun_CloseTier(const std::vector<PtTask>& prevTasks, int prevTier, int turn, double gameMin,
                     std::vector<PtMilestone>& ms) {
    // The tier is over: log its tasks as done, then make sure the closure itself is logged.
    std::vector<PtTask> tasks = prevTasks;
    for (PtTask& task : tasks) task.done = true;
    PtRun_Milestones(tasks, prevTier, turn, gameMin, ms);
    for (const PtMilestone& m : ms) if (m.task == "TIER CLOSED" && m.tier == prevTier) return;
    PtMilestone m;
    m.tier = prevTier;
    m.task = "TIER CLOSED";
    m.text = "tier " + std::to_string(prevTier) + " closed";
    m.doneTurn = turn;
    m.doneGameMin = gameMin;
    ms.push_back(m);
}

void PtRun_MilestoneStats(std::vector<PtMilestone>& ms, const std::vector<PtTurnLog>& turns) {
    // Each milestone covers the turns since the previous one: its cost and its failed actions.
    int prev = 0;
    for (PtMilestone& m : ms) {
        m.turnsSpent = m.doneTurn - prev;
        int failed = 0;
        for (const PtTurnLog& e : turns) if (!e.t.ok && prev < e.t.turn && e.t.turn <= m.doneTurn) ++failed;
        m.failedActions = failed;
        prev = m.doneTurn;
    }
}

bool PtRun_NewStall(const std::string& rule, std::string& lastRule) {
    const bool fresh = !rule.empty() && rule != lastRule;
    lastRule = rule;
    return fresh;
}

void PtRun_Begin(PtPolicy* policy, const PtRunConfig& cfg) {
    gPolicy = policy;
    gCfg = cfg;
    gRunning = false;
    gTurn = 0;
    gGameS = 0.0;
    gLast.clear();
    gAct = PtAction{};
    gHistory.clear();
    gLastRule.clear();
    gAssistTask.clear();
    gAssistTurn = 0;
    gTipGiven = true;
    gPrevTasks.clear();
    gPrevTier = -1;
    gStartWall = std::chrono::steady_clock::now();
}

bool PtRun_Step(Scene& s, PtRunLog& log) {
    if (!gRunning) {
        // Before an action: observe, then decide whether the run is over or the policy has a next move.
        PtWorldRefs refs;
        refs.home = gCfg.home;
        refs.turn = gTurn;
        refs.last = gLast;
        for (const auto& machine : PtAct_Machines()) refs.machines.push_back({ machine.first, 1 });
        PtObs obs;
        PtObs_Collect(s, refs, obs);
        if (gPrevTier >= 0 && obs.tier > gPrevTier) PtRun_CloseTier(gPrevTasks, gPrevTier, gTurn, gGameS / 60.0, log.milestones);
        gPrevTasks = obs.tasks;
        gPrevTier = obs.tier;
        PtRun_Milestones(obs.tasks, obs.tier, gTurn, gGameS / 60.0, log.milestones);
        if (obs.tier >= gCfg.goalTier) {
            log.verdict = "PASS";
        } else if ((int)log.stalls.size() >= gCfg.maxStalls) {
            log.verdict = "stalls"; // by default 3 stalls were assisted and a 4th came
        } else if (gTurn >= gCfg.maxTurns) {
            log.verdict = "turn_budget";
        } else if (!gPolicy->Next(obs, gAct)) {
            log.verdict = gPolicy->StopReason();
        } else {
            ++gTurn;
            PtAct_Begin(gAct);
            gRunning = true;
            gDeathsAtBegin = survival.deaths;
            return false;
        }
        PtRun_MilestoneStats(log.milestones, log.turns);
        log.policy = gPolicy->Name();
        log.seed = gCfg.seed;
        log.commit = gCfg.commit;
        log.model = gCfg.model.empty() ? std::string("none") : gCfg.model;
        log.wallS = std::chrono::duration<double>(std::chrono::steady_clock::now() - gStartWall).count();
        log.calls = 0;
        for (const auto& t : log.turns) if (t.modelMs > 0) ++log.calls;
        if (log.commit.empty()) log.commit = Build_CommitOf(kGameVersion);
        log.gameMin = gGameS / 60.0;
        log.handbook = PtAct_Handbook();
        if (!gCfg.outDir.empty()) PtReport_Write(log, gCfg.outDir);
        return true;
    }

    // An action in flight: PtAct_Step charges game time and reports when it is done.
    PtResult r;
    if (!PtAct_Step(s, r)) return false;
    gGameS += r.gameSeconds;

    PtWorldRefs refs;
    refs.home = gCfg.home;
    refs.turn = gTurn;
    refs.last = gLast;
    for (const auto& machine : PtAct_Machines()) refs.machines.push_back({ machine.first, 1 });
    PtObs obs;
    PtObs_Collect(s, refs, obs);
    if (gPrevTier >= 0 && obs.tier > gPrevTier) PtRun_CloseTier(gPrevTasks, gPrevTier, gTurn, gGameS / 60.0, log.milestones);
    gPrevTasks = obs.tasks;
    gPrevTier = obs.tier;

    PtTurn t;
    t.turn = gTurn;
    t.gameSeconds = gGameS;
    t.verb = gAct.verb;
    t.code = r.ok ? std::string() : r.code;
    t.ok = r.ok;
    t.parsed = gPolicy->LastParsed();
    if (!t.parsed) {
        t.ok = false;
        t.code = "bad_reply";
    }
    t.tasksDone = PtRun_TasksDone(obs.tasks);
    t.taskProgress = PtRun_TaskProgress(obs.tasks);
    t.died = survival.deaths > gDeathsAtBegin; // (#3099) stall rule 1 needs died set
    std::ostringstream inv;
    for (size_t i = 0; i < obs.inventory.size(); ++i) {
        if (i != 0) inv << ", ";
        inv << obs.inventory[i];
    }
    t.invKey = inv.str();
    t.posKeyX = (long long)std::hash<std::string>{}(obs.pos);
    t.posKeyZ = 0;
    gHistory.push_back(t);

    PtTurnLog entry;
    entry.t = t;
    entry.obs = PtObs_Text(obs);
    entry.action = PtRun_ActionText(gAct);
    entry.resultText = r.text;
    entry.reply = gPolicy->LastReply();
    entry.modelMs = gPolicy->LastModelMs();
    if (auto* llm = dynamic_cast<PtPolicy_Llm*>(gPolicy)) {
        entry.promptTokens = llm->LastPromptTokens();
        entry.completionTokens = llm->LastCompletionTokens();
    }
    log.turns.push_back(entry);
    if (!t.parsed) ++log.badReplies;

    // The task the stall is about: the first one still open.
    const std::string rule = PtStall_Check(gHistory);
    std::string openTask;
    for (const PtTask& task : obs.tasks) {
        if (!task.done) { openTask = task.text; break; }
    }

    gPolicy->Result(r);
    gLast = PtRun_ResultLine(gTurn, gAct, r);

    if (PtRun_NewStall(rule, gLastRule)) {
        PtStallRec rec;
        rec.rule = rule;
        rec.turn = gTurn;
        rec.task = openTask;
        rec.tried = PtRun_ActionText(gAct);
        rec.assist = "hint";
        rec.snapshot = entry.obs;
        log.stalls.push_back(rec);
        // Assist 1: the observation's hint, appended to the result line the next turn sees.
        gLast += " | STALL " + rule + ": " + obs.hint;
        gAssistTask = openTask;
        gAssistTurn = gTurn;
        gTipGiven = false;
    } else if (!gTipGiven && !gAssistTask.empty() && gTurn - gAssistTurn >= 20) {
        // Assist 2: once the hint has had 20 turns and the task is still open, name the scripted action for it.
        gTipGiven = true;
        bool stillOpen = false;
        for (const PtTask& task : obs.tasks) {
            if (task.text == gAssistTask && !task.done) { stillOpen = true; break; }
        }
        if (stillOpen) {
            const std::string tip = PtPolicy_Tip(obs);
            if (!tip.empty()) {
                gLast += " | TIP " + tip;
                ++log.assists;
                log.stalls.back().assist = "hint+tip"; // log.stalls is non-empty here: this turn is a fresh stall
            }
        }
    }

    gRunning = false;
    return false;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(PtRun, TasksDone) {
    EXPECT_EQ(PtRun_TasksDone({}), 0);
    EXPECT_EQ(PtRun_TasksDone({ { "a", true, "" }, { "b", false, "1/4" }, { "c", true, "" } }), 2);
}

TEST(PtRun, TaskProgress) {
    EXPECT_EQ(PtRun_TaskProgress({ { "a", false, "3/8" }, { "b", false, "2/4" }, { "c", false, "" } }), 5);
    EXPECT_EQ(PtRun_TaskProgress({}), 0);
    EXPECT_EQ(PtRun_TaskProgress({ { "a", false, "no slash" } }), 0);
}

TEST(PtRun, ResultLine) {
    PtAction a; a.verb = "gather"; a.a = "tree"; a.n = 5;
    PtResult ok; ok.ok = true; ok.gained = 5; ok.gameSeconds = 9.0;
    EXPECT_EQ(PtRun_ResultLine(3, a, ok), "T3 gather tree 5 -> ok +5 (9 s)");

    PtAction m; m.verb = "mine"; m.a = "clay"; m.n = 4;
    PtResult fail; fail.ok = false; fail.code = "need_tool"; fail.gameSeconds = 0.0;
    EXPECT_EQ(PtRun_ResultLine(3, m, fail), "T3 mine clay 4 -> need_tool (0 s)");

    // b is appended when not empty, n only when != 1.
    PtAction ins; ins.verb = "insert"; ins.a = "campfire"; ins.b = "any_log"; ins.n = 3;
    PtResult none; none.ok = true; none.gained = 0; none.gameSeconds = 0.0;
    EXPECT_EQ(PtRun_ResultLine(1, ins, none), "T1 insert campfire any_log 3 -> ok (0 s)");
    PtAction one; one.verb = "goto"; one.a = "home"; one.n = 1;
    EXPECT_EQ(PtRun_ResultLine(2, one, none), "T2 goto home -> ok (0 s)");
}

TEST(PtRun, NewStall) {
    std::string lastRule;
    EXPECT_FALSE(PtRun_NewStall("", lastRule));
    EXPECT_TRUE(PtRun_NewStall("repeat_fail", lastRule));
    EXPECT_FALSE(PtRun_NewStall("repeat_fail", lastRule));
    EXPECT_TRUE(PtRun_NewStall("loop", lastRule));
    EXPECT_FALSE(PtRun_NewStall("", lastRule));
    EXPECT_TRUE(PtRun_NewStall("loop", lastRule));
}

TEST(PtRun, ConfigModelDefault) {
    PtRunConfig c;
    EXPECT_TRUE(c.model.empty());
}

TEST(PtRun, Milestones) {
    std::vector<PtMilestone> ms;
    const std::vector<PtTask> tasks = { { "Gather 8 oak logs", true, "" }, { "Chop 8 birch logs", false, "3/8" } };
    PtRun_Milestones(tasks, 0, 4, 2.5, ms);
    ASSERT_EQ(ms.size(), 1u);
    EXPECT_EQ(ms[0].tier, 0);
    EXPECT_EQ(ms[0].task, "Gather 8 oak logs");
    EXPECT_EQ(ms[0].doneTurn, 4);
    EXPECT_DOUBLE_EQ(ms[0].doneGameMin, 2.5);
    // A second call with the same done task adds no duplicate.
    PtRun_Milestones(tasks, 0, 9, 5.0, ms);
    EXPECT_EQ(ms.size(), 1u);
}

TEST(PtRun, TaskKey) {
    EXPECT_EQ(PtRun_TaskKey("Chop a tree (2/2)"), "Chop a tree");
    EXPECT_EQ(PtRun_TaskKey("Dig stone (12/16)"), "Dig stone");
    EXPECT_EQ(PtRun_TaskKey("Craft a pickaxe (Tab)"), "Craft a pickaxe (Tab)");
    EXPECT_EQ(PtRun_TaskKey("x (2/2) y"), "x (2/2) y");
    EXPECT_EQ(PtRun_TaskKey(""), "");
}

TEST(PtRun, CloseTier) {
    std::vector<PtMilestone> ms;
    const std::vector<PtTask> prevTasks = { { "A (1/2)", false, "1/2" }, { "B", true, "" } };
    PtRun_CloseTier(prevTasks, 0, 9, 3.0, ms);
    ASSERT_EQ(ms.size(), 3u);
    EXPECT_EQ(ms[0].task, "A");
    EXPECT_EQ(ms[1].task, "B");
    EXPECT_EQ(ms[2].task, "TIER CLOSED");
    for (const PtMilestone& m : ms) {
        EXPECT_EQ(m.tier, 0);
        EXPECT_EQ(m.doneTurn, 9);
    }
    // A second identical call leaves ms.size() 3.
    PtRun_CloseTier(prevTasks, 0, 9, 3.0, ms);
    EXPECT_EQ(ms.size(), 3u);
}

TEST(PtRun, MilestoneStats) {
    std::vector<PtMilestone> ms(3);
    ms[0].doneTurn = 2;
    ms[1].doneTurn = 5;
    ms[2].doneTurn = 5;
    std::vector<PtTurnLog> turns(5);
    for (int i = 1; i <= 5; ++i) {
        turns[i - 1].t.turn = i;
        turns[i - 1].t.ok = (i != 2 && i != 4);
    }
    PtRun_MilestoneStats(ms, turns);
    EXPECT_EQ(ms[0].turnsSpent, 2);
    EXPECT_EQ(ms[1].turnsSpent, 3);
    EXPECT_EQ(ms[2].turnsSpent, 0);
    EXPECT_EQ(ms[0].failedActions, 1);
    EXPECT_EQ(ms[1].failedActions, 1);
    EXPECT_EQ(ms[2].failedActions, 0);
}
#endif
