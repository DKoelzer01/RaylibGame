#ifdef STACKSIM
// (#2516 new stack) The stack alone on the command line (CMake target stacksim; no engine, game, raylib or gtest).
//   stacksim [--km 20] [--world-km 0] [--seed 42] [--threads 6] [--list demo|thin|skeleton|s100|s50] [--out stack-out]
//            [--only <layer>] [--fresh] [--no-order] [--no-pictures] [--jitter permille] [--turned] [--nodes] [--eight] [--spline | --spline-all] [--cured] [--ruler name]
//            [--mesh 0..3] [--mesh-out m]: rivers on an irregular mesh (default 4)
//            [--rock400]: layer 1 from noise (the reference; default: plates); [--report]: its marks and sheet; [--at <x km> <y km>]: the world's middle lies there
//            [--moving] [--move name=value]: after the stack, one river that moves while the ground wears down (moving_river.h; --list thin);
//            [--width 0|1]: how wide rivers run, in course10 and the moving river: 1 by flow and fall (river_width.h), 0 by the area alone
//            [--drawn]: the drawn draws, benches and ledges of before, in place of the fine erosion pass (layer fine10)
//            [--erode] [--fine-set name=value]...: after the stack, that pass once more over a box (fine_erosion.h; --list thin); a
//            second --erode starts another run with its own settings, on top of the ones before;
//            with --fine-set river=1 the river of --move moves in the same steps (B and D as one stage; its reach: --move x=.. y=..);
//            [--course-levels]: does course10's river level fall downstream
//            [--floors]: which way valley floors run, after every run; [--floors-real <file.fld>]...: the same for real ground, no stack
//            [--null]: the ridge ruler on a made-up ground without any grid pattern of its own
#include <cstdlib>
#include <cstring>
#include <algorithm>
#include <memory>
#include "fine_erosion.h"
#include "moving_river.h"
#include "plates_report.h"
#include "rulers.h"
#include "tool.h"


// PROBE (#2516): which reach a box gets; not for merge
static int ReachProbe(uint64_t seed, int64_t ax, int64_t ay) {
    using namespace stack;
    Config c; c.world = { 0, 0, 24000, 24000 }; c.area = { 0, 0, 20000, 20000 }; c.threads = 6; c.seed = seed;
    std::vector<Layer> list = ToolList("thin"); while (list.back().name != "course10") list.pop_back();
    const Result r = Run(list, c); if (!r.ok) { printf("%s\n", r.error.c_str()); return 1; }
    auto show = [&](const char* name, int64_t x, int64_t y, const Box& area) {
        MovingRiver m; m.s.atX = x; m.s.atY = y; if (!m.find(r, area)) { printf("PROBE %s: no reach fits\n", name); return m; }
        const auto a = m.chain.front(), b = m.chain.back();
        printf("PROBE %s: centre %lld %lld, area %lld..%lld %lld..%lld: chain %zu nodes %lld %lld -> %lld %lld; width %lld m, gap %lld, least %lld, points %zu, top %.2f m\n", name, (long long)x, (long long)y,
               (long long)area.x0, (long long)area.x1, (long long)area.y0, (long long)area.y1, m.chain.size(), (long long)a.first * 25, (long long)a.second * 25, (long long)b.first * 25, (long long)b.second * 25,
               (long long)m.width, (long long)m.gap, (long long)m.least, m.line.size(), m.line[0].z / 1000.0);
        return m; };
    auto lines = [&](const MovingRiver& p, const MovingRiver& q) {
        size_t shared = 0, sameAt = 0, chain = 0;
        for (const auto& n : p.chain) chain += std::find(q.chain.begin(), q.chain.end(), n) != q.chain.end();
        for (const auto& a : p.line) for (const auto& b : q.line) if (a.x == b.x && a.y == b.y) { ++sameAt; shared += a.z == b.z && a.half == b.half; break; }
        printf("PROBE   shared 25 m nodes %zu; of A's %zu line points B has %zu at the same place, %zu also with the same level and width\n", chain, p.line.size(), sameAt, shared); };
    const MovingRiver a = show("A", ax, ay, c.area), b = show("B (+700 -430)", ax + 700, ay - 430, c.area);
    lines(a, b);
    show("auto, whole area", 0, 0, c.area); show("auto, area west+2 km", 0, 0, Box{ 2000, 0, 20000, 20000 }); show("auto, area 10 km SW", 0, 0, Box{ 0, 0, 10000, 10000 }); show("auto, area 10 km NE", 0, 0, Box{ 10000, 10000, 20000, 20000 });
    show("A, area cut at 18 km", ax, ay, Box{ 0, 0, 20000, 18000 });
    FineSettings s; s.river = 1; s.box = 5000;
    auto pass = [&](int64_t bx, int64_t by, int64_t rx, int64_t ry) {
        auto m = std::make_unique<FineErosion>(); m->s = s; m->s.atX = bx; m->s.atY = by; MovingSettings mv; mv.atX = rx; mv.atY = ry;
        FineInputs from = FineInputs::Of(r, c); from.move = &mv; if (!m->load(from, c)) exit(1); m->run(); m->pond(); return m; };
    const auto base = pass(ax, ay, ax, ay);
    auto compare = [&](const char* name, const FineErosion& o) {
        const int64_t x0 = std::max(base->i0 + base->bx, o.i0 + o.bx), x1 = std::min(base->i0 + base->bx + base->bw, o.i0 + o.bx + o.bw);
        const int64_t y0 = std::max(base->j0 + base->by, o.j0 + o.by), y1 = std::min(base->j0 + base->by + base->bh, o.j0 + o.by + o.bh);
        size_t n = 0, differ = 0, water = 0; int64_t most = 0;
        for (int64_t j = y0; j < y1; ++j) for (int64_t i = x0; i < x1; ++i) {
            const size_t p = (size_t)(j - base->j0) * base->W + (size_t)(i - base->i0), q = (size_t)(j - o.j0) * o.W + (size_t)(i - o.i0);
            const int64_t d = std::abs((int64_t)base->h[p] - o.h[q]); ++n; differ += d != 0; most = std::max(most, d); water += base->lakes[p] != o.lakes[q]; }
        printf("PROBE %s: shared ground %zu nodes, height differs on %zu (most %.2f m), lake on %zu\n", name, n, differ, most / 1000.0, water); };
    compare("box moved, river centre kept (what the tests do)", *pass(ax + 700, ay - 430, ax, ay));
    compare("box and river centre moved together", *pass(ax + 700, ay - 430, ax + 700, ay - 430));
    return 0;
}

int main(int argc, char** argv) {
    using namespace stack;
    if (argc == 5 && std::string(argv[1]) == "--reach-probe") return ReachProbe(strtoull(argv[2], nullptr, 10), atoll(argv[3]), atoll(argv[4]));
    ToolOptions o;
    bool rocks = false; // the rock measures and maps (board 11499)
    bool report = false; // land, heights, rock shares, and with --plates the sheet (board 11579)
    bool moving = false, levels = false; MovingSettings mv; std::vector<FineSettings> fine;
    bool floors = false; // which way valley floors run, after every run (board 12367)
    std::string ruler; // a name: run the grid pattern rulers on the result (--list thin)
    for (int k = 1; k < argc; ++k) {
        const std::string a = argv[k];
        auto next = [&]() -> const char* { return k + 1 < argc ? argv[++k] : ""; };
        if (a == "--km") o.km = atoll(next());
        else if (a == "--world-km") o.worldKm = atoll(next());
        else if (a == "--seed") o.seed = (uint64_t)atoll(next());
        else if (a == "--threads") o.threads = atoi(next());
        else if (a == "--list") o.list = next();
        else if (a == "--out") o.dir = next();
        else if (a == "--only") o.only = next();
        else if (a == "--fresh") o.fresh = true;
        else if (a == "--no-order") o.order = false;
        else if (a == "--no-pictures") o.pictures = false;
        else if (ExtraArg(a)) continue;
        else if (a == "--jitter") o.jitter = atoi(next());
        else if (a == "--turned") o.turned = 1;
        else if (a == "--nodes") o.nodes = 1;
        else if (a == "--eight") o.eight = 1;
        else if (a == "--spline") o.spline = 2;
        else if (a == "--spline-all") o.spline = 3;
        else if (a == "--bilinear") o.spline = 0;
        else if (a == "--set") { const std::string v = next(); const size_t q = v.find('='); if (q == std::string::npos) return 2; o.set.push_back({ v.substr(0, q), atoi(v.c_str() + q + 1) }); }
        else if (a == "--smooth") { const std::string v = next(); const size_t q = v.find('='); if (q == std::string::npos) return 2; o.smooth.push_back({ v.substr(0, q), atoi(v.c_str() + q + 1) }); } // Layer::smooth of one layer
        else if (a == "--cured") { o.jitter = 400; o.spline = 2; o.turned = o.eight = 1; } // the grid pattern cures that measured well
        else if (a == "--null") { RidgeNull(o.seed); return 0; }
        else if (a == "--ruler") ruler = next();
        else if (a == "--floors") floors = true;
        else if (a == "--floors-real") { if (!RealDirections(next())) return 1; if (k + 1 == argc) return 0; }
        else if (a == "--rocks") rocks = true;
        else if (a == "--mesh") UseMesh() = atoi(next());
        else if (a == "--mesh-out") MeshOut() = atoi(next());
        else if (a == "--plates") UsePlates() = true;
        else if (a == "--rock400") UsePlates() = false;
        else if (a == "--report") report = true;
        else if (a == "--width") RiverWidth() = atoi(next());
        else if (a == "--moving") moving = true;
        else if (a == "--course-levels") levels = true;
        else if (a == "--erode") fine.push_back(fine.empty() ? FineSettings{} : fine.back());
        else if (a == "--fine-set") {
            const std::string v = next(); const size_t q = v.find('='); if (q == std::string::npos || fine.empty()) return 2;
            const std::string n = v.substr(0, q), w = v.substr(q + 1); const int x = atoi(w.c_str()); FineSettings& f = fine.back();
            const std::pair<const char*, int*> known[] = { { "box", &f.box }, { "steps", &f.steps }, { "cut", &f.cut }, { "uplift", &f.uplift }, { "rule", &f.rule }, { "sweeps", &f.sweeps }, { "creep", &f.creep }, { "bend", &f.bend }, { "cap", &f.cap }, { "ease", &f.ease }, { "wall", &f.wall }, { "hold", &f.hold }, { "sides", &f.sides },
                { "closing", &f.closing }, { "cross", &f.cross }, { "split", &f.split }, { "flat", &f.flat }, { "outlet", &f.outlet }, { "stream", &f.stream }, { "edge", &f.edge }, { "clear", &f.clear }, { "span", &f.span }, { "river", &f.river }, { "floor", &f.floor }, { "x0", &f.line[0] }, { "y0", &f.line[1] }, { "x1", &f.line[2] }, { "y1", &f.line[3] }, { "corner", &f.corner }, { "plain", &f.plain }, { "check", &f.check } };
            bool ok = n == "name" || n == "x" || n == "y";
            if (n == "name") f.name = w; else if (n == "x") f.atX = x; else if (n == "y") f.atY = x;
            for (const auto& [k, to] : known) if (n == k) { *to = x; ok = true; }
            if (!ok || f.steps < 1) return 2;
        }
        else if (a == "--move") {
            const std::string v = next(); const size_t q = v.find('='); const std::string n = v.substr(0, q); const int x = q == std::string::npos ? 0 : atoi(v.c_str() + q + 1);
            if (n == "box") mv.box = x; else if (n == "steps") mv.steps = x; else if (n == "cut") mv.cut = x; else if (n == "uplift") mv.uplift = x; else if (n == "swing") mv.swing = x;
            else if (n == "friction") mv.friction = x; else if (n == "check") mv.check = x; else if (n == "even") mv.even = x; else if (n == "carry") mv.carry = x; else if (n == "moves") mv.moves = std::max(1, x); else if (n == "wall") mv.wall = std::max(1, x); else if (n == "steep") mv.steep = x; else if (n == "bank") mv.bank = x; else if (n == "flood") mv.flood = x; else if (n == "silt") mv.silt = x; else if (n == "creep") mv.creep = x; else if (n == "radius") mv.radius = x; else if (n == "push") mv.push = x; else if (n == "smooth") mv.smooth = x; else if (n == "ends") mv.ends = std::max(0, x); else if (n == "hills") mv.hills = x; else if (n == "grip") mv.grip = x; else if (n == "side") mv.side = x; else if (n == "keep") mv.keep = x; else if (n == "oxbow") mv.oxbow = std::max(0, x); else if (n == "spells") mv.spells = std::clamp(x, 0, 1000);
            else if (n == "x") mv.atX = x; else if (n == "y") mv.atY = x; else return 2;
        }
        else if (a == "--at") { o.atX = atoll(next()); o.atY = atoll(next()); }
        else { printf("stacksim: unknown argument %s\n", a.c_str()); return 2; }
    }
    std::vector<Layer> list = ToolList(o.list);
    Cures(list, o);
    Result r;
    if (!RunTool(list, o, r)) return 1;
    if (!ruler.empty()) Rulers((ruler + " seed " + std::to_string(o.seed)).c_str(), r, ToolConfig(o), std::max(0, o.jitter));
    if (floors) for (const Layer& l : list) if (r.fields.count(l.name + ".height") && l.cell <= 200)
        ValleyDirections(("seed " + std::to_string(o.seed) + " " + l.name).c_str(), r.fields.at(l.name + ".height"), ToolConfig(o).area);
    if (levels) CourseLevels(r, ToolConfig(o).area);
    if (moving && !RunMoving(r, ToolConfig(o), mv)) return 1;
    for (const FineSettings& f : fine) if (!RunFine(r, ToolConfig(o), f, mv)) return 1;
    if (report) {
        const Config c = ToolConfig(o);
        const std::string name = std::string(UsePlates() ? "plates" : "rock400") + " seed " + std::to_string(o.seed);
        PlanetReport(name.c_str(), r, c.area);
        int32_t set[5] = {};
        if (UsePlates()) { for (int k = 0; k < 5; ++k) set[k] = list[0].settings[k].value; FaultRivers(name.c_str(), r, c.area, o.seed, set);
            const Jumps j = PlatesJumps(o.seed, set, c.area, 64);
            printf("report %s: largest change over 20 m: height %.1f m (over 1 m there: %.1f m), basin weight %lld of 1024\n", name.c_str(), j.height / 1000.0, j.step / 1000.0, (long long)j.front); }
        if (UsePlates() && !o.dir.empty()) {
            PlatesSheet(name + (o.atX ? " " + std::to_string(o.km) + " km at " + std::to_string(o.atX) + " " + std::to_string(o.atY) : ""), r, c.area, o.seed, set, o.dir + "/sheet.png", o.threads);
        }
    }
    if (rocks) {
        const Config c = ToolConfig(o);
        RockRuler(("seed " + std::to_string(o.seed)).c_str(), r, c.area);
        if (o.pictures && !o.dir.empty()) {
            RockPicture(r, c.area, o.dir + "/rock-map.png");
            Picture(r.at("height"), c.area, o.dir + "/relief.png");
            int64_t x, y;
            if (Crossing(r, c.area, x, y)) {
                const Box b{ x - 2000, y - 2000, x + 2000, y + 2000 };
                RockPicture(r, b, o.dir + "/crossing-rock.png", 800);
                Map(r.at("height"), r.at("area"), r.at("lake"), 2000, b, o.dir + "/crossing-relief.png", 800);
                printf("stack: hard to soft crossing at %lld %lld m\n", (long long)x, (long long)y);
            }
        }
    }
    if (o.order) {
        std::string report;
        const std::string diff = OrderDiff(list, ToolConfig(o), &report);
        printf("stack: order test %s %s\n%s", diff.empty() ? "PASSED" : "FAILED", diff.c_str(), report.c_str());
        if (!diff.empty()) return 1;
    }
    return 0;
}
#endif
