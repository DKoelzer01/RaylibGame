#ifndef MAINBUDGET_H
#define MAINBUDGET_H

// Main-thread budget scopes (#2437, perf review #2412 A9). MAIN_BUDGET("structures", 2.0) around one main-loop system
// update: a profiler zone of that name ("budget: structures"), and the scope always times itself (steady_clock, a few
// tens of ns). A run over its budget outside a loading screen is an overrun: counted per scope, its worst kept, and logged
// at most once a second per scope ("budget: structures 23.4 ms over 2.0 ms (5 overruns)"). The numbers live in code where
// they are checked: each budget starts at about twice the scope's p99 on the PC when it was set.
//
// Scenarios (Tools and CI's gate) read MainBudget_Stats(): an overrun over 20 ms fails a scenario that isn't exempt.
#include <chrono>
#include <string>
#include <vector>
#include "profiler.h"
#include "joinprobe.h"

struct MainBudgetStat {
    const char* name;  // the scope's name ("structures")
    double budgetMs;   // the budget it was declared with (the last one seen)
    long overruns;     // runs over budget since the last reset, outside loading
    double worstMs;    // the longest of those (0: none)
    long runs;         // runs since the last reset, outside loading
};

void MainBudget_SetLoading(bool loading);      // the main loop: true while a loading screen is up (overruns not counted)
void MainBudget_Record(const char* name, double budgetMs, double ms);
std::vector<MainBudgetStat> MainBudget_Stats(); // every scope seen since the last reset, in first-seen order
void MainBudget_Reset();                        // a timed window starts (scenarios)
std::string MainBudget_SummaryJson();           // [{"name":..,"budgetMs":..,"overruns":..,"worstMs":..,"runs":..}, ...]

namespace MainBudgetDetail {
struct Scope {
    const char* name; double budgetMs; std::chrono::steady_clock::time_point t0;
    Scope(const char* n, double ms) : name(n), budgetMs(ms), t0(std::chrono::steady_clock::now()) {}
    ~Scope() { JP::Add((std::string("b:") + name).c_str(), std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count()); MainBudget_Record(name, budgetMs, std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count()); }
    Scope(const Scope&) = delete; Scope& operator=(const Scope&) = delete;
};
}

// name: a string literal (kept by pointer). The profiler zone (or Tracy zone) is "budget: <name>". Two declarations: use it
// as a statement at the top of a block.
#define MAIN_BUDGET(name, ms) PROFILE_SCOPE("budget: " name); MainBudgetDetail::Scope PROFILE_CONCAT(mainBudget_, __LINE__)(name, ms)

#endif
