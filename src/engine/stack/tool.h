#ifndef STACK_TOOL_H
#define STACK_TOOL_H

// (#2516 new stack) The offline run behind both Stack.Tool (game_tests, switches in the environment) and stacksim (the same
// switches as arguments): build a list over a square area, print times and hashes, draw the pictures, try the other orders.
#include <cstdio>
#include "frame.h"
#include "stacks.h"

namespace stack {

struct ToolOptions {
    int64_t km = 20, worldKm = 0;
    int64_t atX = 0, atY = 0; // km: the middle of the world built (0: its corner lies at 0, 0)
    uint64_t seed = 42;
    int threads = 6;
    std::string dir = "stack-out", only, list = "demo";
    bool fresh = false, order = true, pictures = true;
    // The grid pattern cures, one switch each (off: the layers' defaults). jitter: permille, every river layer.
    // -1: the layers' own.
    int jitter = -1, turned = -1, nodes = 0, eight = -1;
    int spline = -1; // Layer::smooth
    std::vector<std::pair<std::string, int>> smooth; // Layer::smooth of one layer, by name
    std::vector<std::pair<std::string, int>> set; // a setting of every layer that has it
};

// The order test (from A2): tile order, tile size and thread count change no byte of any field over the area. Returns what
// differs (empty: nothing).
inline std::string OrderDiff(const std::vector<Layer>& list, Config c, std::string* report) {
    const struct { int tile, threads; Order order; } runs[] = { { 256, 1, Order::Forward }, { 256, 5, Order::Reverse }, { 384, 12, Order::Shuffled }, { 64, 3, Order::Shuffled } };
    std::map<std::string, uint64_t> first;
    c.dir.clear(); c.only.clear();
    for (const auto& run : runs) {
        c.tile = run.tile; c.threads = run.threads; c.order = run.order;
        const Result r = Run(list, c);
        if (!r.ok) return r.error;
        for (const auto& [name, f] : r.fields) {
            const uint64_t h = HashIn(f, c.area);
            auto [it, isNew] = first.emplace(name, h);
            if (!isNew && it->second != h) return "field " + name + " differs with tile " + std::to_string(run.tile) + ", " + std::to_string(run.threads) + " threads";
            if (isNew && report) { char line[96]; snprintf(line, sizeof line, "  %s %016llx\n", name.c_str(), (unsigned long long)h); *report += line; }
        }
    }
    return {};
}

inline std::vector<Layer> ToolList(const std::string& which) {
    return which == "thin" ? ThinStack() : which == "skeleton" ? SkeletonStack() : which == "s100" ? WideStack(100) : which == "s50" ? WideStack(50) : DemoStack();
}

inline Config ToolConfig(const ToolOptions& o) {
    const int64_t side = o.km * 1000, world = std::max<int64_t>(side, o.worldKm * 1000);
    Config c;
    c.world = { 0, 0, world, world };
    c.area = { (world - side) / 2, (world - side) / 2, (world - side) / 2 + side, (world - side) / 2 + side };
    if (o.atX || o.atY) {
        const int64_t dx = FloorDiv(o.atX * 1000 - world / 2, 2000) * 2000, dy = FloorDiv(o.atY * 1000 - world / 2, 2000) * 2000;
        for (Box* b : { &c.world, &c.area }) { b->x0 += dx; b->x1 += dx; b->y0 += dy; b->y1 += dy; }
    }
    c.seed = o.seed; c.threads = o.threads; c.dir = o.dir; c.only = o.only; c.fresh = o.fresh;
    return c;
}

inline void Cures(std::vector<Layer>& list, const ToolOptions& o) {
    for (Layer& l : list) {
        for (Setting& s : l.settings) {
            const std::string n = s.name;
            if (n == "jitter" && o.jitter >= 0) s.value = o.jitter;
            if (n == "turned" && o.turned >= 0) s.value = o.turned;
            if (n == "eight" && o.eight >= 0) s.value = o.eight;
            for (const auto& [name, v] : o.set) if (n == name && (n != "angle" || l.cell >= 200)) s.value = v;
            for (const auto& [name, v] : o.set) if (l.name + "." + n == name) s.value = v; // <layer>.<setting>
        }
        l.nodes = o.nodes;
        if (o.spline >= 0 && l.smooth != 4) l.smooth = o.spline;
        for (const auto& [name, v] : o.smooth) if (l.name == name) l.smooth = v;
    }
}

// The run without the order test; `out` gets the result.
inline bool RunTool(const std::vector<Layer>& list, const ToolOptions& o, Result& r) {
    const Config c = ToolConfig(o);
    r = Run(list, c);
    if (!r.ok) { printf("stack: %s\n", r.error.c_str()); return false; }
    printf("stack: area %lld km, world %lld km, %d threads, seed %llu\n%s", (long long)o.km, (long long)(c.world.x1 / 1000), c.threads, (unsigned long long)c.seed, Table(r).c_str());
    for (const auto& [name, f] : r.fields) {
        printf("stack: %s, hash over the area %016llx", name.c_str(), (unsigned long long)HashIn(f, c.area));
        if (o.pictures && !o.dir.empty()) { const std::string path = o.dir + "/" + name + ".png"; Picture(f, c.area, path); printf(", picture %s", path.c_str()); }
        printf("\n");
    }
    if (o.pictures && !o.dir.empty() && r.newest.count("area")) {
        const Field& top = r.at("height");
        const std::string path = o.dir + "/map.png";
        Map(top, r.at("area"), r.at("lake"), 2000, c.area, path);
        printf("stack: map (relief, rivers from 2 km2, lakes from 1 m) %s\n", path.c_str());
    }
    return true;
}

} // namespace stack

#endif // STACK_TOOL_H
