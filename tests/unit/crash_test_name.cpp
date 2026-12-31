// (#5688) A crash in game_tests writes the name of the test that was running to stderr. Nothing is printed otherwise:
// CI runs with --gtest_brief=1, which names no passing test, and a crash loses the buffered stdout.
#include <gtest/gtest.h>

#include <csignal>
#include <cstdio>
#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#else
#include <unistd.h>
#endif

namespace {

char gName[512] = "(none)";
volatile bool gRunning = false;

// No stdio or allocation here: the process is crashing.
void Put(const char* s) {
    size_t n = 0;
    while (s[n]) ++n;
#ifdef _WIN32
    DWORD done;
    WriteFile(GetStdHandle(STD_ERROR_HANDLE), s, (DWORD)n, &done, nullptr);
#else
    if (write(2, s, n) < 0) {}
#endif
}
void Report() {
    Put("\ngame_tests crashed; last test started: ");
    Put(gName);
    Put(gRunning ? " (still running)\n" : " (finished)\n");
}

#ifdef _WIN32
LPTOP_LEVEL_EXCEPTION_FILTER gOldFilter = nullptr;
LONG WINAPI OnException(EXCEPTION_POINTERS* ep) {
    Report();
    return gOldFilter ? gOldFilter(ep) : EXCEPTION_CONTINUE_SEARCH;
}
void OnAbort(int) { // abort() raises no Windows exception
    Report();
    signal(SIGABRT, SIG_DFL);
}
void Install() {
    gOldFilter = SetUnhandledExceptionFilter(OnException);
    signal(SIGABRT, OnAbort);
}
#else
constexpr int kSignals[] = { SIGSEGV, SIGBUS, SIGFPE, SIGILL, SIGABRT };
struct sigaction gOld[NSIG];
void OnSignal(int sig, siginfo_t* info, void*) {
    Report();
    sigaction(sig, &gOld[sig], nullptr); // the default action, or the handler before this one (AddressSanitizer's)
    if (info->si_code <= 0) raise(sig);  // sent by abort() or kill; a fault repeats by itself on return
}
void Install() {
    // A stack overflow leaves the handler nowhere to run without a second stack (this thread's only).
    // AddressSanitizer installs one itself: keep that.
    static char stack[64 * 1024];
    stack_t current = {};
    if (sigaltstack(nullptr, &current) == 0 && (current.ss_flags & SS_DISABLE)) {
        stack_t own = {};
        own.ss_sp = stack;
        own.ss_size = sizeof stack;
        sigaltstack(&own, nullptr);
    }
    struct sigaction sa = {};
    sa.sa_sigaction = OnSignal;
    sa.sa_flags = SA_SIGINFO | SA_ONSTACK;
    for (int sig : kSignals) sigaction(sig, &sa, &gOld[sig]);
}
#endif

class CrashTestName : public ::testing::EmptyTestEventListener {
    void OnTestProgramStart(const ::testing::UnitTest&) override { Install(); }
    void OnTestStart(const ::testing::TestInfo& t) override {
        snprintf(gName, sizeof gName, "%s.%s", t.test_suite_name(), t.name());
        gRunning = true;
    }
    void OnTestEnd(const ::testing::TestInfo&) override { gRunning = false; }
};

// The test main is gtest_main's: the listener registers itself before it runs (gtest owns and deletes it).
[[maybe_unused]] const bool gRegistered = (::testing::UnitTest::GetInstance()->listeners().Append(new CrashTestName), true);

} // namespace
