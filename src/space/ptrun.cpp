#include "ptrun.h"

#include <functional>
#include <sstream>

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

void PtRun_Milestones(const std::vector<PtTask>& tasks, int tier, int turn, double gameMin,
                      std::vector<PtMilestone>& ms) {
    // A task is logged once: its text is the key, so a second call with the same task adds nothing.
    for (const PtTask& task : tasks) {
        if (!task.done) continue;
        bool seen = false;
        for (const PtMilestone& m : ms) if (m.task == task.text) { seen = true; break; }
        if (seen) continue;
        PtMilestone m;
        m.tier = tier;
        m.task = task.text;
        m.text = task.text;
        m.doneTurn = turn;
        m.doneGameMin = gameMin;
        ms.push_back(m);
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
        PtRun_Milestones(obs.tasks, obs.tier, gTurn, gGameS / 60.0, log.milestones);
        if (obs.tier >= gCfg.goalTier) {
            log.verdict = "PASS";
        } else if (log.stalls.size() >= 4) {
            log.verdict = "stalls"; // 3 stalls were assisted and a 4th came
        } else if (gTurn >= gCfg.maxTurns) {
            log.verdict = "turn_budget";
        } else if (!gPolicy->Next(obs, gAct)) {
            log.verdict = "policy_done";
        } else {
            ++gTurn;
            PtAct_Begin(gAct);
            gRunning = true;
            return false;
        }
        log.policy = gPolicy->Name();
        log.seed = gCfg.seed;
        log.commit = gCfg.commit;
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

    PtTurn t;
    t.turn = gTurn;
    t.gameSeconds = gGameS;
    t.verb = gAct.verb;
    t.code = r.ok ? std::string() : r.code;
    t.ok = r.ok;
    t.parsed = true;
    t.tasksDone = PtRun_TasksDone(obs.tasks);
    t.taskProgress = PtRun_TaskProgress(obs.tasks);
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
    log.turns.push_back(entry);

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
#endif
