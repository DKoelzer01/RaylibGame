#ifndef FUZZ_UTIL_H
#define FUZZ_UTIL_H
// Seeded mutation helpers for the parser fuzz tests (#3526): the `Fuzz*` suites and `SaveTest.Fuzzed*` in game_tests.
// Each test mutates a valid save text, save file or network message a fixed number of times from a fixed seed, so a run
// repeats exactly. Longer or different runs, from the repo root:
//   RAYLIBGAME_FUZZ_ITERS=20000 RAYLIBGAME_FUZZ_SEED=7 game_tests --gtest_filter='Fuzz*:SaveTest.Fuzzed*'
//   RAYLIBGAME_FUZZ_ONLY=<iter>   one iteration of a file test alone (the reproducer a failure names)
//   --gtest_also_run_disabled_tests   the tests parked on a known bug (the issue number is in the test's name)
// With sanitizers (Linux): cmake --build <dir> --target game_tests_san, then the same filter on game_tests_san with
//   ASAN_OPTIONS=detect_leaks=0:max_allocation_size_mb=256 (the allocation guard below is off under ASan).
#include <cstdint>
#include <functional>
#include <random>
#include <string>
#include <vector>

namespace Fuzz {
int Iterations(int dflt);          // RAYLIBGAME_FUZZ_ITERS (> 0), else dflt
uint32_t Seed(uint32_t dflt);      // RAYLIBGAME_FUZZ_SEED, else dflt
std::mt19937 RngFor(uint32_t seed, int iter); // any iteration is reproducible alone
std::string MutateText(const std::string& valid, std::mt19937& rng);
std::vector<uint8_t> MutateBytes(const std::vector<uint8_t>& valid, std::mt19937& rng);
bool WriteFile(const std::string& path, const std::string& bytes);
// Runs fn. "" when it returned and no single allocation was over limitBytes; else why.
std::string Guarded(size_t limitBytes, const std::function<void()>& fn);
// The loop every file fuzz test runs: Iterations(dfltIters) times, make(rng) gives the input, it is written to
// <dir>/fuzz-input.bin (still there after a crash), parse(path) reads it under Guarded(limitBytes). An iteration that
// fails the guard or takes over 5 s is a test failure with the iteration, the seed and the start of the input; the
// loop stops after 5. Returns the number of failures.
int RunFile(const char* what, const std::string& dir, int dfltIters, uint32_t dfltSeed, size_t limitBytes,
            const std::function<std::string(std::mt19937&)>& make, const std::function<void(const std::string& path)>& parse);
}
#endif
