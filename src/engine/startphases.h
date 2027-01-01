// World-start phases (#2433, perf review #2412 A2): each part of starting a world records its wall time here, so one
// "[Load] phases:" log line and results.json's "load" object say where a slow start went (bake hit or miss and why,
// river network, shader compile, arena reserve, spawn preload...). Any thread may record; the list is small and mutexed.
#ifndef STARTPHASES_H
#define STARTPHASES_H
#include <chrono>
#include <cstdio>
#include <mutex>
#include <string>
#include <vector>

struct StartPhase { std::string name, detail; double ms = 0.0; int count = 0; };

namespace StartPhases {
struct Store { std::mutex mx; std::vector<StartPhase> list; };
inline Store& S() { static Store s; return s; }
// A phase that took `ms`; `detail` is a short free text ("cache hit", "miss: no file").
inline void Add(const std::string& name, double ms, const std::string& detail = "") {
    std::lock_guard<std::mutex> l(S().mx);
    S().list.push_back({ name, detail, ms });
}
// Many small pieces of one phase (shader loads): one entry whose ms add up and whose detail counts them ("12 x").
inline void Accum(const std::string& name, double ms, const std::string& what) {
    std::lock_guard<std::mutex> l(S().mx);
    for (StartPhase& p : S().list)
        if (p.name == name) { p.ms += ms; p.count += 1; p.detail = std::to_string(p.count) + " " + what; return; }
    S().list.push_back({ name, "1 " + what, ms, 1 });
}
// Accum of the enclosing scope's wall time (a shader load with several ways out).
struct Timed {
    const char* name; const char* what;
    std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
    Timed(const char* n, const char* w) : name(n), what(w) {}
    ~Timed() { Accum(name, std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count(), what); }
};
inline std::vector<StartPhase> Snapshot() { std::lock_guard<std::mutex> l(S().mx); return S().list; }
inline void Clear() { std::lock_guard<std::mutex> l(S().mx); S().list.clear(); }
inline std::string JsonEscape(const std::string& s) {
    std::string o;
    for (char c : s) { if (c == '"' || c == '\\') { o += '\\'; o += c; } else if ((unsigned char)c >= 0x20) o += c; }
    return o;
}
// "bake 0.4 s (hit), river 1.2 s": the log line's body.
inline std::string Line() {
    std::string o;
    char b[48];
    for (const StartPhase& p : Snapshot()) {
        snprintf(b, sizeof b, " %.2f s", p.ms / 1000.0);
        o += (o.empty() ? "" : ", ") + p.name + b + (p.detail.empty() ? "" : " (" + p.detail + ")");
    }
    return o;
}
// results.json's "load" phases array: [{"name": ..., "ms": ..., "detail": ...}, ...].
inline std::string Json() {
    std::string o = "[";
    char b[48];
    bool first = true;
    for (const StartPhase& p : Snapshot()) {
        snprintf(b, sizeof b, "%.1f", p.ms);
        o += std::string(first ? "" : ", ") + "{\"name\": \"" + JsonEscape(p.name) + "\", \"ms\": " + b + ", \"detail\": \"" + JsonEscape(p.detail) + "\"}";
        first = false;
    }
    return o + "]";
}
} // namespace StartPhases
#endif
