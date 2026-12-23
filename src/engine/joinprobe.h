#pragma once
// PROBE (#5439, scratch branches only): main-thread time per bucket between two frame markers.
#include <chrono>
#include <cstdio>
#include <map>
#include <string>
#include <thread>
namespace JP {
inline const std::thread::id mainId = std::this_thread::get_id();
inline std::map<std::string, double> acc;
inline double Wall() { return std::chrono::duration<double>(std::chrono::system_clock::now().time_since_epoch()).count(); }
inline void Add(const char* n, double ms) { if (std::this_thread::get_id() == mainId) acc[n] += ms; }
struct S {
    const char* n; std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
    explicit S(const char* name) : n(name) {}
    ~S() { Add(n, std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count()); }
};
inline void Frame(double gapMs) {
    if (gapMs > 300.0) {
        fprintf(stderr, "PROBE gap t=%.3f ms=%.0f", Wall(), gapMs);
        for (auto& [n, v] : acc) if (v >= 5.0) fprintf(stderr, " %s=%.0f", n.c_str(), v);
        fprintf(stderr, "\n");
    }
    acc.clear();
}
}
#define JP_CAT_(a, b) a##b
#define JP_CAT(a, b) JP_CAT_(a, b)
#define JP_SCOPE(n) JP::S JP_CAT(jp_, __LINE__)(n)
