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
#include <tuple>
#include "fine_erosion.h"
#include "moving_river.h"
#include "plates_report.h"
#include "rulers.h"
#include "tool.h"

// PROBE: closing as before | cured, corner pass off and on
static bool ClosingCount(std::vector<stack::Layer> list, const stack::ToolOptions& o) {
    using namespace stack;
    const Config c = ToolConfig(o); const unsigned long long seed = o.seed;
    struct Run_ { Field z, lo, flow; CloseProbe p; } r[4]; // 0 old/off, 1 old/on, 2 new/off, 3 new/on
    for (int k = 0; k < 4; ++k) {
        for (Layer& l : list) if (l.name == "fine10") for (Setting& s : l.settings) { if (std::string(s.name) == "cornerpass") s.value = k & 1; if (std::string(s.name) == "closeold") s.value = k < 2; }
        Result a = Run(list, c); if (!a.ok) { printf("%s\n", a.error.c_str()); return false; }
        r[k].z = a.fields.at("fine10.height"); r[k].lo = a.fields.at("fine10.loose"); r[k].flow = a.fields.at("fine10.flow"); r[k].p = CloseProbe::Get();
        const char* name = k == 0 ? "old off" : k == 1 ? "old on " : k == 2 ? "new off" : "new on ";
        for (const Timing& t : a.times) if (t.layer == "fine10") printf("CC %llu %s height %016llx loose %016llx fine10 %.2f s\n", seed, name, (unsigned long long)HashIn(r[k].z, c.area), (unsigned long long)HashIn(r[k].lo, c.area), t.seconds);
        const CloseProbe& p = r[k].p; int64_t land = 0, one = 0, three = 0, most = 0, mx = 0, my = 0, flagged = 0, s0 = 0, s1 = 0, s3 = 0, sm = 0, low = 0, low1 = 0, up1 = 0, up3 = 0, upm = 0, ux = 0, uy = 0, looseSum = 0, thick = 0;
        for (int y = 1; y + 1 < p.h; ++y) for (int x = 1; x + 1 < p.w; ++x) {
            const size_t n = (size_t)y * p.w + x; if (p.type[n] == 2) continue; ++land; looseSum += p.lo[n]; thick += p.lo0[n] > 500;
            const int64_t v = (int64_t)p.z0[n] - p.lo0[n] - p.z[n] + p.lo[n]; one += v > 1000; three += v > 3000; if (v > most) { most = v; mx = (p.i0 + x) * 10; my = (p.j0 + y) * 10; }
            flagged += p.flagged[n]; s0 += p.steps[n] > 0; s1 += p.steps[n] > 1000; s3 += p.steps[n] > 3000; sm = std::max<int64_t>(sm, p.steps[n]);
            int32_t least = INT32_MAX, high = INT32_MIN; for (int v2 = -1; v2 <= 1; ++v2) for (int u = -1; u <= 1; ++u) if (u || v2) { const int32_t q = p.z[n + (ptrdiff_t)v2 * p.w + u]; least = std::min(least, q); high = std::max(high, q); }
            low += least > p.z[n]; low1 += least > p.z[n] + 1000; const int64_t over = (int64_t)p.z[n] - high; up1 += over > 1000; up3 += over > 3000; if (over > upm) { upm = over; ux = (p.i0 + x) * 10; uy = (p.j0 + y) * 10; }
        }
        printf("CC %llu %s closing: land %lld, loose over 0.5 m before it %lld; ROCK lost over 1 m %lld, 3 m %lld, most %lld mm at %lld %lld; lowest-of-nine %lld, by over 1 m %lld; spikes over all 8 by 1 m %lld, 3 m %lld, most %lld mm at %lld %lld; loose left mean %.1f mm\n", seed, name, (long long)land, (long long)thick, (long long)one, (long long)three, (long long)most, (long long)mx, (long long)my, (long long)low, (long long)low1, (long long)up1, (long long)up3, (long long)upm, (long long)ux, (long long)uy, (double)looseSum / land);
        if (k < 2) printf("CC %llu %s 90 sweeps: held as loose in a step at least once %lld; of them ROCK lost while so held: any %lld, over 1 m %lld, over 3 m %lld, most %lld mm\n", seed, name, (long long)flagged, (long long)s0, (long long)s1, (long long)s3, (long long)sm);
        if (!(k & 1)) { const int64_t x = (o.seed == 3 ? 197 : mx / 10) - p.i0, y = (o.seed == 3 ? 933 : my / 10) - p.j0; for (int v = -2; v <= 2; ++v) { printf("CC most %s y%+d:", name, v); for (int u = -3; u <= 3; ++u) if (x + u >= 0 && y + v >= 0 && x + u < p.w && y + v < p.h) { const size_t n = (size_t)(y + v) * p.w + x + u; printf(" %d/%d>%d/%d(%d)%s", p.z0[n], p.lo0[n], p.z[n], p.lo[n], p.stand[n], p.type[n] == 2 ? "w" : p.type[n] == 1 ? "h" : ""); } printf("\n"); } }
        if (o.seed == 3) { const int64_t x = 1126 - p.i0, y = 453 - p.j0; for (int v = -2; v <= 2; ++v) { printf("CC node %s y%+d:", name, v); for (int u = -3; u <= 3; ++u) { const size_t n = (size_t)(y + v) * p.w + x + u; printf(" %d/%d>%d(%d)", p.z0[n], p.lo0[n], p.z[n], p.stand[n]); } printf("\n"); } }
    }
    for (const auto& [a, b, what] : { std::tuple<int, int, const char*>{ 0, 1, "corner off/on, old closing" }, { 2, 3, "corner off/on, new closing" }, { 0, 2, "old/new closing, corner off" } }) {
        const CloseProbe &p = r[a].p, &q = r[b].p; int64_t n1 = 0, n3 = 0, n05 = 0, most = 0, mx = 0, my = 0, flat = 0, flat1 = 0, flat01 = 0, higher = 0;
        for (int y = 1; y + 1 < p.h; ++y) for (int x = 1; x + 1 < p.w; ++x) {
            const size_t n = (size_t)y * p.w + x; if (p.type[n] == 2) continue; const int64_t e = (int64_t)q.z[n] - p.z[n], v = std::abs(e); n05 += v > 500; n1 += v > 1000; n3 += v > 3000; higher += e > 1000; if (v > most) { most = v; mx = (p.i0 + x) * 10; my = (p.j0 + y) * 10; }
            if (std::max(std::abs(p.z[n + 1] - p.z[n - 1]), std::abs(p.z[n + p.w] - p.z[n - p.w])) < 10000) { ++flat; flat1 += v > 1000; flat01 += v > 100; }
        }
        printf("CC %llu %s: over 0.5 m %lld, 1 m %lld (second higher %lld), 3 m %lld, most %lld mm at %lld %lld; on ground under 0.5 m a m (%lld nodes) over 0.1 m %lld, 1 m %lld\n", seed, what, (long long)n05, (long long)n1, (long long)higher, (long long)n3, (long long)most, (long long)mx, (long long)my, (long long)flat, (long long)flat01, (long long)flat1);
    }
    if (o.seed == 3) for (int k : { 0, 2 }) { FILE* f = fopen((o.dir + (k ? "/new.i32" : "/old.i32")).c_str(), "wb"); const CloseProbe& p = r[k].p; const int32_t head[4] = { (int32_t)p.i0, (int32_t)p.j0, p.w, p.h }; fwrite(head, 4, 4, f); fwrite(p.z.data(), 4, p.z.size(), f); fwrite(p.type.data(), 1, p.type.size(), f); fclose(f); }
    fflush(stdout); return true;
}

int main(int argc, char** argv) {
    using namespace stack;
    ToolOptions o;
    bool closing = false; bool rocks = false; // the rock measures and maps (board 11499)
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
        else if (a == "--closing-count") closing = true;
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
                { "mouths", &f.mouths }, { "bed", &f.bed }, { "closing", &f.closing }, { "cross", &f.cross }, { "split", &f.split }, { "flat", &f.flat }, { "outlet", &f.outlet }, { "stream", &f.stream }, { "edge", &f.edge }, { "clear", &f.clear }, { "span", &f.span }, { "river", &f.river }, { "floor", &f.floor }, { "cornerpass", &f.cornerPass }, { "x0", &f.line[0] }, { "y0", &f.line[1] }, { "x1", &f.line[2] }, { "y1", &f.line[3] }, { "corner", &f.corner }, { "plain", &f.plain }, { "check", &f.check } };
            bool ok = n == "name" || n == "x" || n == "y";
            if (n == "name") f.name = w; else if (n == "x") f.atX = x; else if (n == "y") f.atY = x;
            for (const auto& [k, to] : known) if (n == k) { *to = x; ok = true; }
            if (!ok || f.steps < 1) return 2;
        }
        else if (a == "--move") {
            const std::string v = next(); const size_t q = v.find('='); const std::string n = v.substr(0, q); const int x = q == std::string::npos ? 0 : atoi(v.c_str() + q + 1);
            if (n == "box") mv.box = x; else if (n == "steps") mv.steps = x; else if (n == "cut") mv.cut = x; else if (n == "uplift") mv.uplift = x; else if (n == "swing") mv.swing = x;
            else if (n == "friction") mv.friction = x; else if (n == "check") mv.check = x; else if (n == "even") mv.even = x; else if (n == "carry") mv.carry = x; else if (n == "moves") mv.moves = std::max(1, x); else if (n == "wall") mv.wall = std::max(1, x); else if (n == "steep") mv.steep = x; else if (n == "bank") mv.bank = x; else if (n == "flood") mv.flood = x; else if (n == "silt") mv.silt = x; else if (n == "creep") mv.creep = x; else if (n == "radius") mv.radius = x; else if (n == "push") mv.push = x; else if (n == "smooth") mv.smooth = x; else if (n == "ends") mv.ends = std::max(0, x); else if (n == "hills") mv.hills = x; else if (n == "grip") mv.grip = x; else if (n == "side") mv.side = x; else if (n == "keep") mv.keep = x; else if (n == "oxbow") mv.oxbow = std::max(0, x); else if (n == "spells") mv.spells = std::clamp(x, 0, 1000);
            else if (n == "over") mv.over = std::max(0, x); else if (n == "lip") mv.lip = x; else if (n == "x") mv.atX = x; else if (n == "y") mv.atY = x; else return 2;
        }
        else if (a == "--at") { o.atX = atoll(next()); o.atY = atoll(next()); }
        else { printf("stacksim: unknown argument %s\n", a.c_str()); return 2; }
    }
    std::vector<Layer> list = ToolList(o.list);
    Cures(list, o);
    if (closing) return ClosingCount(list, o) ? 0 : 1;
    Result r;
    if (!RunTool(list, o, r)) return 1;
    if (!ruler.empty()) Rulers((ruler + " seed " + std::to_string(o.seed)).c_str(), r, ToolConfig(o), std::max(0, o.jitter));
    if (floors) for (const Layer& l : list) if (r.fields.count(l.name + ".height") && l.cell <= 200)
        ValleyDirections(("seed " + std::to_string(o.seed) + " " + l.name).c_str(), r.fields.at(l.name + ".height"), ToolConfig(o).area);
    if (levels) CourseLevels(r, ToolConfig(o).area);
    if (moving && !RunMoving(r, ToolConfig(o), mv)) return 1;
    for (const FineSettings& f : fine) if (!RunFine(r, ToolConfig(o), f, mv, &list)) return 1;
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
