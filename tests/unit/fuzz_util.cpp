#include "fuzz_util.h"
#include "unit_helpers.h"
#include <algorithm>
#include <atomic>
#include <cctype>
#include <chrono>
#include <cstdlib>
#include <cstring>
#include <new>
#include <stdexcept>

namespace {
std::atomic<size_t> gLimit{ 0 }, gLargest{ 0 };
}

#if !defined(__SANITIZE_ADDRESS__)
static void* FuzzAlloc(size_t n) {
    const size_t limit = gLimit.load(std::memory_order_relaxed);
    if (limit) {
        size_t was = gLargest.load(std::memory_order_relaxed);
        while (n > was && !gLargest.compare_exchange_weak(was, n)) {}
        if (n > limit) throw std::bad_alloc();
    }
    void* p = malloc(n ? n : 1);
    if (!p) throw std::bad_alloc();
    return p;
}
void* operator new(size_t n) { return FuzzAlloc(n); }
void* operator new[](size_t n) { return FuzzAlloc(n); }
void operator delete(void* p) noexcept { free(p); }
void operator delete[](void* p) noexcept { free(p); }
void operator delete(void* p, size_t) noexcept { free(p); }
void operator delete[](void* p, size_t) noexcept { free(p); }
#endif

namespace Fuzz {
int Iterations(int dflt) { const char* e = getenv("RAYLIBGAME_FUZZ_ITERS"); const int n = e ? atoi(e) : 0; return n > 0 ? n : dflt; }
uint32_t Seed(uint32_t dflt) { const char* e = getenv("RAYLIBGAME_FUZZ_SEED"); return e && *e ? (uint32_t)strtoul(e, nullptr, 10) : dflt; }
std::mt19937 RngFor(uint32_t seed, int iter) { return std::mt19937(seed * 2654435761u + (uint32_t)iter); }

static std::vector<size_t> LineStarts(const std::string& s) {
    std::vector<size_t> at;
    if (s.empty()) return at;
    at.push_back(0);
    for (size_t i = 0; i + 1 < s.size(); ++i) if (s[i] == '\n') at.push_back(i + 1);
    return at;
}
static size_t LineEnd(const std::string& s, size_t start) { const size_t e = s.find('\n', start); return e == std::string::npos ? s.size() : e + 1; }

std::string MutateText(const std::string& valid, std::mt19937& rng) {
    static const std::string junk[] = { "-1", "0", "2147483647", "-2147483648", "4294967295", "9223372036854775807", "18446744073709551615", "99999999999999999999",
                                        "nan", "inf", "-inf", "1e308", "1e-320", "%s%n", std::string(5000, 'A') };
    std::string s = valid;
    const int ops = 1 + (int)(rng() % 3);
    for (int o = 0; o < ops; ++o) {
        if (s.empty()) break;
        switch (rng() % 8) {
            case 0: { const int flips = 1 + (int)(rng() % 8); for (int k = 0; k < flips; ++k) s[rng() % s.size()] ^= (char)(1u << (rng() % 8)); break; }
            case 1: s.resize(rng() % s.size()); break;
            case 2: { // one token
                size_t a = rng() % s.size();
                while (a < s.size() && isspace((unsigned char)s[a])) ++a;
                while (a > 0 && !isspace((unsigned char)s[a - 1])) --a;
                size_t b = a;
                while (b < s.size() && !isspace((unsigned char)s[b])) ++b;
                s.replace(a, b - a, junk[rng() % (sizeof junk / sizeof junk[0])]);
                break;
            }
            case 3: { const auto at = LineStarts(s); const size_t a = at[rng() % at.size()]; s.erase(a, LineEnd(s, a) - a); break; }
            case 4: { const auto at = LineStarts(s); const size_t a = at[rng() % at.size()]; std::string l = s.substr(a, LineEnd(s, a) - a); if (l.empty() || l.back() != '\n') l += '\n'; s.insert(a, l); break; }
            case 5: { // move a line
                const auto at = LineStarts(s); const size_t a = at[rng() % at.size()];
                std::string l = s.substr(a, LineEnd(s, a) - a); if (l.empty() || l.back() != '\n') l += '\n';
                s.erase(a, LineEnd(s, a) - a);
                const auto at2 = LineStarts(s);
                s.insert(at2.empty() ? 0 : at2[rng() % at2.size()], l);
                break;
            }
            case 6: s.insert(s.begin() + (long)(rng() % (s.size() + 1)), (char)(rng() & 255)); break;
            case 7: { const auto at = LineStarts(s); std::string l; for (int k = 0; k < 3000; ++k) l += "7 "; l += '\n'; s.insert(at[rng() % at.size()], l); break; }
        }
    }
    return s;
}

std::vector<uint8_t> MutateBytes(const std::vector<uint8_t>& valid, std::mt19937& rng) {
    static const uint32_t big[] = { 0xFFFFFFFFu, 0x7FFFFFFFu, 0x80000000u, 0u, 0x7FFFFFF0u };
    std::vector<uint8_t> b = valid;
    const int ops = 1 + (int)(rng() % 3);
    for (int o = 0; o < ops; ++o) {
        if (b.empty()) break;
        switch (rng() % 6) {
            case 0: { const int flips = 1 + (int)(rng() % 8); for (int k = 0; k < flips; ++k) b[rng() % b.size()] ^= (uint8_t)(1u << (rng() % 8)); break; }
            case 1: b.resize(rng() % b.size()); break;
            case 2: { const uint32_t v = big[rng() % 5]; const size_t at = rng() % b.size(); for (size_t k = 0; k < 4 && at + k < b.size(); ++k) b[at + k] = (uint8_t)(v >> (8 * k)); break; }
            case 3: { static const uint8_t bomb[5] = { 0xFF, 0xFF, 0xFF, 0xFF, 0x0F }; const size_t at = rng() % b.size(); for (size_t k = 0; k < 5 && at + k < b.size(); ++k) b[at + k] = bomb[k]; break; }
            case 4: { const size_t at = rng() % (b.size() + 1); const int n = 1 + (int)(rng() % 16); for (int k = 0; k < n; ++k) b.insert(b.begin() + (long)at, (uint8_t)(rng() & 255)); break; }
            case 5: { const size_t at = rng() % b.size(); const size_t n = std::min<size_t>(1 + rng() % 64, b.size() - at); const std::vector<uint8_t> cut(b.begin() + (long)at, b.begin() + (long)(at + n)); b.insert(b.begin() + (long)(at + n), cut.begin(), cut.end()); break; }
        }
    }
    return b;
}

bool WriteFile(const std::string& path, const std::string& bytes) {
    FILE* f = fopen(path.c_str(), "wb");
    if (!f) return false;
    const bool ok = fwrite(bytes.data(), 1, bytes.size(), f) == bytes.size();
    fclose(f);
    return ok;
}

std::string Guarded(size_t limitBytes, const std::function<void()>& fn) {
    std::string why;
    gLargest = 0; gLimit = limitBytes;
    try { fn(); }
    catch (const std::bad_alloc&) { gLimit = 0; why = "threw: std::bad_alloc"; }
    catch (const std::exception& e) { gLimit = 0; why = std::string("threw: ") + e.what(); }
    catch (...) { gLimit = 0; why = "threw an unknown exception"; }
    gLimit = 0;
    const size_t largest = gLargest.load();
    if (largest > limitBytes) why = "one allocation of " + std::to_string(largest) + " bytes (limit " + std::to_string(limitBytes) + ")";
    return why;
}

int RunFile(const char* what, const std::string& dir, int dfltIters, uint32_t dfltSeed, size_t limitBytes,
            const std::function<std::string(std::mt19937&)>& make, const std::function<void(const std::string& path)>& parse) {
    const int iters = Iterations(dfltIters);
    const uint32_t seed = Seed(dfltSeed);
    const std::string path = dir + "/fuzz-input.bin";
    const char* only = getenv("RAYLIBGAME_FUZZ_ONLY"); // one iteration alone (a reproducer)
    int failures = 0;
    for (int iter = only ? atoi(only) : 0; iter < iters && failures < 5; ++iter) {
        std::mt19937 rng = RngFor(seed, iter);
        const std::string input = make(rng);
        if (!WriteFile(path, input)) { ADD_FAILURE() << what << ": could not write " << path; return failures + 1; }
        const auto t0 = std::chrono::steady_clock::now();
        std::string why = Guarded(limitBytes, [&] { parse(path); });
        const double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        if (why.empty() && s > 5.0) why = "took " + std::to_string(s) + " s";
        if (!why.empty()) {
            ++failures;
            std::string head;
            for (size_t i = 0; i < input.size() && head.size() < 400; ++i) { const unsigned char c = (unsigned char)input[i]; if (c == '\n' || (c >= 32 && c < 127)) head += (char)c; else { char h[8]; snprintf(h, sizeof h, "\\x%02x", c); head += h; } }
            ADD_FAILURE() << what << ": iter " << iter << " seed " << seed << ": " << why << "\ninput (" << input.size() << " bytes) starts:\n" << head;
        }
        if (only) break;
    }
    return failures;
}
}

TEST(FuzzUtil, MutationsAreDeterministicAndSafe) {
    const std::string seedText = "plot 1 2.5 3\nslot 4 iron 5\n";
    int changed = 0;
    for (int i = 0; i < 2000; ++i) {
        std::mt19937 a = Fuzz::RngFor(7, i), b = Fuzz::RngFor(7, i), c = Fuzz::RngFor(7, i);
        const std::string x = Fuzz::MutateText(seedText, a);
        EXPECT_EQ(x, Fuzz::MutateText(seedText, b));
        if (x != seedText) ++changed;
        Fuzz::MutateText("", c);
        Fuzz::MutateBytes({}, c);
        Fuzz::MutateBytes({ 1, 2, 3 }, c);
    }
    EXPECT_GE(changed, 1500);
}

TEST(FuzzUtil, GuardedReportsAHugeAllocation) {
#if defined(__SANITIZE_ADDRESS__)
    GTEST_SKIP() << "the allocation guard is off under AddressSanitizer";
#else
    EXPECT_NE(Fuzz::Guarded(1 << 20, [] { std::vector<char> v(8 << 20); v[5] = 1; EXPECT_EQ(v[5], 1); }).find("allocation"), std::string::npos);
    EXPECT_EQ(Fuzz::Guarded(1 << 20, [] { std::vector<char> v(1000); v[5] = 1; EXPECT_EQ(v[5], 1); }), "");
    EXPECT_NE(Fuzz::Guarded(1 << 20, [] { throw std::runtime_error("x"); }).find("threw"), std::string::npos);
#endif
}
