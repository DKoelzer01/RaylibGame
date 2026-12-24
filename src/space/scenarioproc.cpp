// Child processes for `--scenario tag:TAG` (#870): each scenario runs in a game process of its own, with a hard timeout.
// Kept apart from scenario.cpp: windows.h and raylib.h clash (CloseWindow, Rectangle, ...).
#include <string>
#include <cstdlib>
#include <thread>
#include <chrono>

// (#3186) timeout(1) sends SIGTERM at the cap; a child that ignores it holds the CI step past its cap.
// -k gives the child this many seconds to exit before timeout(1) sends SIGKILL.
constexpr int kScenarioKillGraceSec = 10;

// "timeout -k <grace> <whole seconds> <cmdline>"; cmdline unchanged when timeoutSec <= 0 (no cap).
std::string ScenarioProc_TimeoutCmd(const std::string& cmdline, double timeoutSec) {
    if (timeoutSec <= 0.0) return cmdline;
    return "timeout -k " + std::to_string(kScenarioKillGraceSec) + " " + std::to_string((int)timeoutSec) + " " + cmdline;
}

// timeout(1) exit codes: 124 = SIGTERM at the cap, 137 = SIGKILL after the grace (#3186).
// Both are a timeout (-2); any other code passes through unchanged.
int ScenarioProc_ClassifyExit(int code) { return (code == 124 || code == 137) ? -2 : code; }

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#include <windows.h>

// Runs `cmdline` (stdout/stderr inherited), waits up to timeoutSec; past it the process is ended. Returns its exit code
// (-1 when it could not start, -2 when it timed out).
int ScenarioProc_Run(const std::string& cmdline, double timeoutSec) {
    STARTUPINFOA si{}; si.cb = sizeof si;
    PROCESS_INFORMATION pi{};
    std::string cmd = cmdline; // CreateProcessA may write to it
    if (!CreateProcessA(nullptr, cmd.data(), nullptr, nullptr, TRUE, BELOW_NORMAL_PRIORITY_CLASS, nullptr, nullptr, &si, &pi)) return -1;
    const DWORD ms = timeoutSec > 0.0 ? (DWORD)(timeoutSec * 1000.0) : INFINITE;
    int rc;
    if (WaitForSingleObject(pi.hProcess, ms) == WAIT_TIMEOUT) { TerminateProcess(pi.hProcess, 124); WaitForSingleObject(pi.hProcess, 5000); rc = -2; }
    else { DWORD code = 0; GetExitCodeProcess(pi.hProcess, &code); rc = (int)code; }
    CloseHandle(pi.hThread); CloseHandle(pi.hProcess);
    return rc;
}
std::string ScenarioProc_Exe() {
    char buf[MAX_PATH * 2] = {};
    GetModuleFileNameA(nullptr, buf, sizeof buf);
    return buf;
}
int ScenarioProc_Pid() { return (int)GetCurrentProcessId(); }
// (#2433) Busy cores on the machine over the next 200 ms (Windows has no load average); -1 when unknown.
double ScenarioProc_HostLoad() {
    auto ticks = [](const FILETIME& f) { return (double)(((unsigned long long)f.dwHighDateTime << 32) | f.dwLowDateTime); };
    FILETIME i0, k0, u0, i1, k1, u1;
    if (!GetSystemTimes(&i0, &k0, &u0)) return -1.0;
    std::this_thread::sleep_for(std::chrono::milliseconds(200));
    if (!GetSystemTimes(&i1, &k1, &u1)) return -1.0;
    const double all = (ticks(k1) - ticks(k0)) + (ticks(u1) - ticks(u0)); // kernel time includes idle
    if (all <= 0.0) return -1.0;
    return (1.0 - (ticks(i1) - ticks(i0)) / all) * (double)std::thread::hardware_concurrency();
}
#else
#include <unistd.h>
#include <climits>
int ScenarioProc_Run(const std::string& cmdline, double timeoutSec) {
    const std::string c = ScenarioProc_TimeoutCmd(cmdline, timeoutSec);
    const int r = std::system(c.c_str());
    if (r == -1) return -1;
    const int code = (r >> 8) & 255;
    return ScenarioProc_ClassifyExit(code);
}
std::string ScenarioProc_Exe() {
    char buf[PATH_MAX] = {};
    const ssize_t n = readlink("/proc/self/exe", buf, sizeof buf - 1);
    return n > 0 ? std::string(buf, (size_t)n) : std::string("./game");
}
int ScenarioProc_Pid() { return (int)getpid(); }
// (#2433) The 1-minute load average: what else ran on the machine before this run; -1 when unknown.
double ScenarioProc_HostLoad() {
    double l[1];
    return getloadavg(l, 1) == 1 ? l[0] : -1.0;
}
#endif

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#3186) ----
#include <gtest/gtest.h>

TEST(ScenarioProc, TimeoutCmdAddsKillAfterGrace) {
    EXPECT_EQ(ScenarioProc_TimeoutCmd("game --scenario x", 60.0), "timeout -k 10 60 game --scenario x");
    EXPECT_EQ(ScenarioProc_TimeoutCmd("game", 0.0), "game");
    EXPECT_EQ(ScenarioProc_TimeoutCmd("game", -1.0), "game");
}

TEST(ScenarioProc, ClassifyExitTreatsTermAndKillAsTimeout) {
    EXPECT_EQ(ScenarioProc_ClassifyExit(124), -2);
    EXPECT_EQ(ScenarioProc_ClassifyExit(137), -2);
    EXPECT_EQ(ScenarioProc_ClassifyExit(0), 0);
    EXPECT_EQ(ScenarioProc_ClassifyExit(1), 1);
}

TEST(ScenarioProc, HostLoadIsKnownHere) { // (#2433) results.json "stamp": {"host_load": ...}
    EXPECT_GE(ScenarioProc_HostLoad(), 0.0);
}
#endif
