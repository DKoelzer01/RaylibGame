// Main-thread budget scopes (#2437). See mainbudget.h.
#include "mainbudget.h"

#include <raylib.h>
#include <cstdio>
#include <cstring>

namespace {
struct Entry { MainBudgetStat stat; double loggedAt = -1e9; long loggedOverruns = 0; };
std::vector<Entry> entries; // a dozen scopes: a linear search by pointer, then by text (the same literal in two units)
bool loading = false;

Entry& Find(const char* name) {
    for (Entry& e : entries) if (e.stat.name == name) return e;
    for (Entry& e : entries) if (strcmp(e.stat.name, name) == 0) return e;
    entries.push_back(Entry{ MainBudgetStat{ name, 0.0, 0, 0.0, 0 } });
    return entries.back();
}
double WallSeconds() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
}

void MainBudget_SetLoading(bool on) { loading = on; }

void MainBudget_Record(const char* name, double budgetMs, double ms) {
    if (loading) return;
    Entry& e = Find(name);
    e.stat.budgetMs = budgetMs;
    ++e.stat.runs;
    if (ms <= budgetMs) return;
    ++e.stat.overruns;
    if (ms > e.stat.worstMs) e.stat.worstMs = ms;
    // At most one line a second per scope (the log's own I/O on the main thread is a hitch source, #2412 round 2).
    const double now = WallSeconds();
    if (now - e.loggedAt < 1.0) return;
    TraceLog(LOG_WARNING, "budget: %s %.1f ms over %.1f ms (%ld overruns, %ld since the last line; worst %.1f ms)", name, ms, budgetMs,
             e.stat.overruns, e.stat.overruns - e.loggedOverruns, e.stat.worstMs);
    e.loggedAt = now;
    e.loggedOverruns = e.stat.overruns;
}

std::vector<MainBudgetStat> MainBudget_Stats() {
    std::vector<MainBudgetStat> out;
    out.reserve(entries.size());
    for (const Entry& e : entries) out.push_back(e.stat);
    return out;
}

void MainBudget_Reset() {
    for (Entry& e : entries) { e.stat.overruns = 0; e.stat.worstMs = 0.0; e.stat.runs = 0; e.loggedOverruns = 0; }
}

std::string MainBudget_SummaryJson() {
    std::string s = "[";
    char buf[256];
    for (size_t i = 0; i < entries.size(); ++i) {
        const MainBudgetStat& m = entries[i].stat;
        snprintf(buf, sizeof buf, "%s{\"name\":\"%s\",\"budgetMs\":%.3f,\"overruns\":%ld,\"worstMs\":%.3f,\"runs\":%ld}", i ? "," : "",
                 m.name, m.budgetMs, m.overruns, m.worstMs, m.runs);
        s += buf;
    }
    return s + "]";
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#2437): overruns counted outside loading only, the worst kept, a reset, the macro times its scope ----
#include "unit_helpers.h"

namespace {
const MainBudgetStat* StatOf(const char* name, std::vector<MainBudgetStat>& all) {
    all = MainBudget_Stats();
    for (const MainBudgetStat& s : all) if (strcmp(s.name, name) == 0) return &s;
    return nullptr;
}
}

TEST(MainBudget, CountsOverrunsAndKeepsTheWorst) {
    MainBudget_SetLoading(false);
    MainBudget_Record("unit/a", 2.0, 1.5);  // under
    MainBudget_Record("unit/a", 2.0, 25.0); // over
    MainBudget_Record("unit/a", 2.0, 4.0);  // over, not the worst
    std::vector<MainBudgetStat> all;
    const MainBudgetStat* s = StatOf("unit/a", all);
    ASSERT_NE(s, nullptr);
    EXPECT_EQ(s->runs, 3);
    EXPECT_EQ(s->overruns, 2);
    EXPECT_DOUBLE_EQ(s->worstMs, 25.0);
    EXPECT_DOUBLE_EQ(s->budgetMs, 2.0);
    EXPECT_NE(MainBudget_SummaryJson().find("\"name\":\"unit/a\""), std::string::npos);
}

TEST(MainBudget, LoadingScreensDontCount) {
    MainBudget_SetLoading(true);
    MainBudget_Record("unit/loading", 1.0, 500.0);
    MainBudget_SetLoading(false);
    std::vector<MainBudgetStat> all;
    EXPECT_EQ(StatOf("unit/loading", all), nullptr); // not even a run
    MainBudget_Record("unit/loading", 1.0, 500.0);
    const MainBudgetStat* s = StatOf("unit/loading", all);
    ASSERT_NE(s, nullptr);
    EXPECT_EQ(s->overruns, 1);
}

TEST(MainBudget, ResetClearsTheCounts) {
    MainBudget_SetLoading(false);
    MainBudget_Record("unit/reset", 1.0, 3.0);
    MainBudget_Reset();
    std::vector<MainBudgetStat> all;
    const MainBudgetStat* s = StatOf("unit/reset", all);
    ASSERT_NE(s, nullptr); // the scope stays listed, its counts go
    EXPECT_EQ(s->runs, 0);
    EXPECT_EQ(s->overruns, 0);
    EXPECT_DOUBLE_EQ(s->worstMs, 0.0);
}

TEST(MainBudget, TheMacroTimesItsScope) {
    MainBudget_SetLoading(false);
    for (int i = 0; i < 3; ++i) {
        MAIN_BUDGET("unit/macro-tight", 0.0); // any work is over a 0 ms budget
        volatile double x = 0.0;
        for (int k = 0; k < 20000; ++k) x = x + k * 0.5;
    }
    { MAIN_BUDGET("unit/macro-loose", 1e6); }
    std::vector<MainBudgetStat> all;
    const MainBudgetStat* tight = StatOf("unit/macro-tight", all);
    ASSERT_NE(tight, nullptr);
    EXPECT_EQ(tight->runs, 3);
    EXPECT_EQ(tight->overruns, 3);
    EXPECT_GT(tight->worstMs, 0.0);
    const MainBudgetStat* loose = StatOf("unit/macro-loose", all);
    ASSERT_NE(loose, nullptr);
    EXPECT_EQ(loose->overruns, 0);
}
#endif
