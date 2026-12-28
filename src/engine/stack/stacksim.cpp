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
#include "export.h"
#include "fine_erosion.h"
#include "moving_river.h"
#include "plates_report.h"
#include "rulers.h"
#include "tool.h"

// PROBE: fine10 with the corner wear in the cut and as a pass of its own, over the area.
static bool CornerCompare(std::vector<stack::Layer> list, const stack::ToolOptions& o) {
    using namespace stack;
    Config c = ToolConfig(o); c.dir.clear(); Result r[2]; int64_t draws[2][6];
    if (getenv("STACK_EXPORT_FLAGS")) { ExtraOn().ice = ExtraOn().under = ExtraOn().weather = true; ExtraOn().rock3d = ExtraOn().fine = ExtraOn().creek = false; list = ThinStack(); } // the ground --export writes
    for (int k = 0; k < 2; ++k) {
        for (Layer& l : list) if (l.name == "fine10") for (Setting& s : l.settings) if (std::string(s.name) == "cornerpass") s.value = k;
        for (int64_t& v : StageProbe::Get().draws) v = 0;
        r[k] = Run(list, c); if (!r[k].ok) { printf("%s\n", r[k].error.c_str()); return false; }
        std::copy_n(StageProbe::Get().draws, 6, draws[k]);
        for (const char* n : { "fine10.height", "fine10.loose", "fine10.flow" }) printf("CORNER seed %llu pass %d %s %016llx\n", (unsigned long long)o.seed, k, n, (unsigned long long)HashIn(r[k].fields.at(n), c.area));
        for (const Timing& t : r[k].times) if (t.layer == "fine10") printf("CORNER pass %d fine10 wall %.2f s\n", k, t.seconds);
    }
    const Field &A = r[0].fields.at("fine10.height"), &B = r[1].fields.at("fine10.height"), &fa = r[0].fields.at("fine10.flow"), &fb = r[1].fields.at("fine10.flow");
    const int64_t i0 = FloorDiv(c.area.x0 + 9, 10), i1 = FloorDiv(c.area.x1, 10), j0 = FloorDiv(c.area.y0 + 9, 10), j1 = FloorDiv(c.area.y1, 10);
    const int lim[6] = { 0, 10, 100, 500, 1000, 3000 }; int64_t over[6] = {}, land = 0, sum = 0, abs = 0, pits[2] = {}, draw = 0, drawOver = 0; int32_t most = 0; int64_t mx = 0, my = 0; std::map<std::pair<int64_t, int64_t>, int> where; // 1 km squares
    for (int64_t j = j0; j <= j1; ++j) for (int64_t i = i0; i <= i1; ++i) {
        if (!fa.at(i, j) && !fb.at(i, j)) continue; // rivers, lakes, the sea
        ++land; const int32_t d = B.at(i, j) - A.at(i, j), a = std::abs(d); sum += d; abs += a; for (int k = 0; k < 6; ++k) over[k] += a > lim[k];
        const bool in = std::max(fa.at(i, j), fb.at(i, j)) >= 2000; draw += in; drawOver += in && a > 100;
        if (a > 100) ++where[{ FloorDiv(i, 100), FloorDiv(j, 100) }];
        if (a > most) { most = a; mx = i * 10; my = j * 10; }
        for (int k = 0; k < 2; ++k) { const Field& f = k ? B : A; bool low = true; for (int y = -1; y <= 1 && low; ++y) for (int x = -1; x <= 1; ++x) if ((x || y) && f.at(i + x, j + y) <= f.at(i, j)) { low = false; break; } pits[k] += low; }
    }
    printf("CORNER seed %llu land nodes %lld; changed at all %lld, over 10 mm %lld, 100 mm %lld, 0.5 m %lld, 1 m %lld, 3 m %lld; mean change %.2f mm, mean size %.2f mm, most %d mm at %lld %lld\n", (unsigned long long)o.seed, (long long)land, (long long)over[0], (long long)over[1], (long long)over[2], (long long)over[3], (long long)over[4], (long long)over[5], (double)sum / land, (double)abs / land, most, (long long)mx, (long long)my);
    printf("CORNER seed %llu draws (2000 m2 up) %lld, over 100 mm %lld; lowest-of-nine nodes %lld -> %lld\n", (unsigned long long)o.seed, (long long)draw, (long long)drawOver, (long long)pits[0], (long long)pits[1]);
    for (int k = 0; k < 2; ++k) printf("CORNER seed %llu pass %d diagonal draw links %lld, with a bead over 100 mm %lld, bead mean %.1f mm\n", (unsigned long long)o.seed, k, (long long)draws[k][2], (long long)draws[k][3], (double)draws[k][4] / std::max<int64_t>(1, draws[k][2]));
    { // the 50 m square that changed most
        int64_t top = 0, tx = 0, ty = 0; for (int64_t j = j0 + 160; j <= j1 - 160; ++j) for (int64_t i = i0 + 160; i <= i1 - 160; ++i) { int64_t v = 0; for (int y = -2; y <= 2; ++y) for (int x = -2; x <= 2; ++x) v += std::abs(B.at(i + x, j + y) - A.at(i + x, j + y)); if (v > top) { top = v; tx = i; ty = j; } }
        printf("CORNER seed %llu most changed 50 m square: at %lld %lld m, mean size %.0f mm; height %d -> %d mm\n", (unsigned long long)o.seed, (long long)tx * 10, (long long)ty * 10, top / 25.0, A.at(tx, ty), B.at(tx, ty));
        for (int y = 5; y >= -5; --y) { printf("CORNER   "); for (int x = -5; x <= 5; ++x) printf("%7d", B.at(tx + x, ty + y) - A.at(tx + x, ty + y)); printf("\n"); }
    }
    std::pair<int64_t, int64_t> at{ 0, 0 }; int best = -1; for (const auto& [q, v] : where) if (v > best) { best = v; at = q; }
    if (best < 0 || o.dir.empty()) return true;
    const Box b{ at.first * 1000 - 500, at.second * 1000 - 500, at.first * 1000 + 1500, at.second * 1000 + 1500 };
    const std::string p = o.dir + "/corner-" + std::to_string(o.seed);
    Picture(A, b, p + "-a.png", 804); Picture(B, b, p + "-b.png", 804);
    const int side = 201, zoom = 4; std::vector<uint8_t> px((size_t)side * side * zoom * zoom * 3);
    for (int y = 0; y < side * zoom; ++y) for (int x = 0; x < side * zoom; ++x) { // lower blue, higher red, full at 1 m
        const int64_t i = b.x0 / 10 + x / zoom, j = b.y1 / 10 - y / zoom; const int d = std::clamp(B.at(i, j) - A.at(i, j), -1000, 1000), v = std::abs(d) * 235 / 1000; uint8_t* q = &px[((size_t)y * side * zoom + x) * 3];
        q[0] = (uint8_t)(d < 0 ? 245 - v : 245); q[1] = (uint8_t)(245 - v); q[2] = (uint8_t)(d > 0 ? 245 - v : 245);
    }
    WritePng(p + "-d.png", side * zoom, side * zoom, px);
    printf("CORNER seed %llu pictures: 2 km at %lld %lld m, %d nodes over 100 mm in its middle 1 km\n", (unsigned long long)o.seed, (long long)b.x0, (long long)b.y0, best);
    return true;
}

// PROBE: ways, levels and lakes of the finished 25 m drainage (rivers25), over the whole world built.
static bool RiverCount(std::vector<stack::Layer> list, const stack::ToolOptions& o) {
    using namespace stack;
    Config c = ToolConfig(o); c.dir.clear(); c.area = c.world;
    size_t end = 0; while (end < list.size() && list[end].name != "rivers25") ++end;
    if (end == list.size()) return false;
    list.erase(list.begin() + (ptrdiff_t)end + 1, list.end());
    const Result r = Run(list, c); if (!r.ok) { printf("%s\n", r.error.c_str()); return false; }
    const Field &dn = r.fields.at("rivers25.down"), &L = r.fields.at("rivers25.lake"), &H = r.fields.at("rivers25.height"); const size_t N = dn.v.size();
    std::vector<int32_t> to(N, -1), givers(N, 0), down(N, 0), up(N, 0), order; std::vector<uint8_t> wet(N, 0); int64_t land = 0, viaLake = 0, lake = 0;
    for (size_t k = 0; k < N; ++k) { const int32_t d = dn.v[k]; if (d < 0) continue; const int64_t x = (int64_t)(k % dn.w) + d % 3 - 1, y = (int64_t)(k / dn.w) + d / 3 - 1; if (x >= 0 && y >= 0 && x < dn.w && y < dn.h && d != 4) { to[k] = (int32_t)(y * dn.w + x); ++givers[to[k]]; } }
    for (size_t k = 0; k < N; ++k) if (!givers[k]) order.push_back((int32_t)k);
    for (size_t i = 0; i < order.size(); ++i) { const int32_t k = order[i], t = to[k]; if (t < 0) continue; up[t] = std::max(up[t], up[k] + 1); if (!--givers[t]) order.push_back(t); }
    std::vector<int64_t> byDown(N + 1), byUp(N + 1); int most = 0, mostUp = 0;
    for (size_t i = order.size(); i-- > 0;) { const int32_t k = order[i], t = to[k]; if (t >= 0) { down[k] = down[t] + 1; wet[k] = wet[t]; } if (L.v[k] > 0) wet[k] = 1; if (H.v[k] <= 0) continue; ++land; viaLake += wet[k]; lake += L.v[k] > 0; ++byDown[down[k]]; ++byUp[up[k]]; most = std::max(most, (int)down[k]); mostUp = std::max(mostUp, (int)up[k]); }
    int few[2][3] = {}; const int lim[3] = { 64, 1000, 4000 }; for (int k = 0; k <= std::max(most, mostUp); ++k) for (int q = 0; q < 3; ++q) { few[0][q] += k <= most && byDown[k] < lim[q]; few[1][q] += k <= mostUp && byUp[k] < lim[q]; }
    printf("RIVERS25 seed %llu world %lld km: nodes %zu, in a ring %zu, land %lld; levels from the outlet %d (under 64/1000/4000 nodes: %d %d %d), from the sources %d (%d %d %d); in a lake %lld, way crosses a lake %lld\n", (unsigned long long)o.seed, (long long)((c.world.x1 - c.world.x0) / 1000), N, N - order.size(), (long long)land, most + 1, few[0][0], few[0][1], few[0][2], mostUp + 1, few[1][0], few[1][1], few[1][2], (long long)lake, (long long)viaLake);
    return true;
}

int main(int argc, char** argv) {
    using namespace stack;
    ToolOptions o;
    ExportOptions e; // (#2516) --export <file> [--fine x y side]: the game's preview world (export.h)
    bool find = false;  // (#2516) which 4 km window to export (export.h)
    bool compare = false, rivers = false;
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
        else if (a == "--export") e.path = next();
        else if (a == "--find-window") find = true;
        else if (a == "--export-walk") { e.fallX = atoll(next()); e.fallY = atoll(next()); e.lakeX = atoll(next()); e.lakeY = atoll(next()); }
        else if (a == "--export-river") { e.riverX = atoll(next()); e.riverY = atoll(next()); }
        else if (a == "--export-cavities") e.cavities = true;
        else if (a == "--export-box") { e.fineX = atoll(next()); e.fineY = atoll(next()); e.fineSide = atoll(next()); }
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
        else if (a == "--corner-compare") compare = true;
        else if (a == "--river-count") rivers = true;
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
                { "closing", &f.closing }, { "cross", &f.cross }, { "split", &f.split }, { "flat", &f.flat }, { "outlet", &f.outlet }, { "stream", &f.stream }, { "edge", &f.edge }, { "clear", &f.clear }, { "span", &f.span }, { "river", &f.river }, { "floor", &f.floor }, { "x0", &f.line[0] }, { "y0", &f.line[1] }, { "x1", &f.line[2] }, { "y1", &f.line[3] }, { "corner", &f.corner }, { "cornerpass", &f.cornerPass }, { "plain", &f.plain }, { "check", &f.check } };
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
    if (find) { e.seed = o.seed; e.threads = o.threads; if (o.worldKm) e.worldKm = o.worldKm; return FindWindows(e) ? 0 : 1; }
    if (!e.path.empty()) { e.seed = o.seed; e.threads = o.threads; if (o.worldKm) e.worldKm = o.worldKm; return Export(e) ? 0 : 1; }
    std::vector<Layer> list = ToolList(o.list);
    Cures(list, o);
    if (rivers) return RiverCount(list, o) ? 0 : 1;
    if (compare) return CornerCompare(list, o) ? 0 : 1;
    Result r;
    if (!RunTool(list, o, r)) return 1;
    if (stack::StageProbe::On()) stack::StageProbe::Get().print(30);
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
