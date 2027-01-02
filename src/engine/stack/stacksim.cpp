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
#include "karst.h"
#include "moving_river.h"
#include "plates_report.h"
#include "rulers.h"
#include "tool.h"

int main(int argc, char** argv) {
    using namespace stack;
    ToolOptions o;
    ExportOptions e; // (#2516) --export <file> [--fine x y side]: the game's preview world (export.h)
    bool find = false;  // (#2516) which 4 km window to export (export.h)
    bool rocks = false; // the rock measures and maps (board 11499)
    bool karst = false; // the karst report (off by default)
    bool report = false; // land, heights, rock shares, and with --plates the sheet (board 11579)
    bool moving = false, levels = false; MovingSettings mv; std::vector<FineSettings> fine;
    int64_t maskX = 0, maskY = 0; // --mask-at: metres, the centre of the 500 m mask picture (--detail)
    bool floors = false; // which way valley floors run, after every run (board 12367)
    bool detailSquares = false; // --detail-squares: rock mask share per 5 km square, worst square as a picture (board 15411)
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
        else if (a == "--detail-squares") detailSquares = true;
        else if (a == "--floors-real") { if (!RealDirections(next())) return 1; if (k + 1 == argc) return 0; }
        else if (a == "--rocks") rocks = true;
        else if (a == "--karst") karst = true;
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
                { "mouths", &f.mouths }, { "bed", &f.bed }, { "corners", &f.corners }, { "closing", &f.closing }, { "cross", &f.cross }, { "split", &f.split }, { "flat", &f.flat }, { "outlet", &f.outlet }, { "stream", &f.stream }, { "edge", &f.edge }, { "clear", &f.clear }, { "span", &f.span }, { "river", &f.river }, { "floor", &f.floor }, { "x0", &f.line[0] }, { "y0", &f.line[1] }, { "x1", &f.line[2] }, { "y1", &f.line[3] }, { "corner", &f.corner }, { "plain", &f.plain }, { "check", &f.check } };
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
        else if (a == "--mask-at") { maskX = atoll(next()); maskY = atoll(next()); }
        else { printf("stacksim: unknown argument %s\n", a.c_str()); return 2; }
    }
    if (find) { e.seed = o.seed; e.threads = o.threads; if (o.worldKm) e.worldKm = o.worldKm; return FindWindows(e) ? 0 : 1; }
    if (!e.path.empty()) { e.seed = o.seed; e.threads = o.threads; if (o.worldKm) e.worldKm = o.worldKm; return Export(e) ? 0 : 1; }
    std::vector<Layer> list = ToolList(o.list);
    Cures(list, o);
    Result r;
    if (!RunTool(list, o, r)) return 1;
    if (ExtraOn().detail && r.newest.count("rockmask")) {
        const Config c = ToolConfig(o);
        const Field& h = r.at("height");
        for (const char* name : { "rockmask", "rockmask1000", "rockmask1400" }) {
            const Field& m = r.at(name);
            int64_t land = 0, marked = 0;
            for (int j = 0; j < m.h; ++j)
                for (int i = 0; i < m.w; ++i) {
                    const int64_t x = (m.i0 + i) * m.cell, y = (m.j0 + j) * m.cell;
                    if (x < c.area.x0 || x > c.area.x1 || y < c.area.y0 || y > c.area.y1) continue;
                    if (h.sample(x, y) <= 0) continue;
                    ++land; marked += m.v[(size_t)j * m.w + i] != 0;
                }
            printf("detail: %s covers %.2f%% of land (%lld of %lld nodes) over the area\n", name, land ? 100.0 * (double)marked / (double)land : 0.0, (long long)marked, (long long)land);
        }
        const Field& m = r.at("rockmask");
        if (maskX || maskY) {
            const Box b{ maskX - 250, maskY - 250, maskX + 250, maskY + 250 };
            const std::string path = o.dir + "/detailmask-500.png";
            Picture(m, b, path, 1000);
            printf("detail: mask picture %s (500 m at %lld %lld)\n", path.c_str(), (long long)maskX, (long long)maskY);
        }
        if (detailSquares) {
            std::map<std::pair<int64_t, int64_t>, std::pair<int64_t, int64_t>> sq; // (x0, y0) -> (land, marked)
            for (int j = 0; j < m.h; ++j)
                for (int i = 0; i < m.w; ++i) {
                    const int64_t x = (m.i0 + i) * m.cell, y = (m.j0 + j) * m.cell;
                    if (x < c.area.x0 || x >= c.area.x1 || y < c.area.y0 || y >= c.area.y1) continue;
                    if (h.sample(x, y) <= 0) continue;
                    auto& p = sq[{ FloorDiv(x, 5000) * 5000, FloorDiv(y, 5000) * 5000 }];
                    ++p.first; p.second += m.v[(size_t)j * m.w + i] != 0;
                }
            double worst = -1; std::pair<int64_t, int64_t> worstAt{ 0, 0 };
            for (const auto& [at, p] : sq) {
                const double share = p.first ? 100.0 * (double)p.second / (double)p.first : 0.0;
                printf("detail: square %lld %lld covers %.2f%% of land (%lld of %lld nodes)\n", (long long)at.first, (long long)at.second, share, (long long)p.second, (long long)p.first);
                if (share > worst) { worst = share; worstAt = at; }
            }
            if (worst >= 0 && !o.dir.empty()) {
                const Box b{ worstAt.first, worstAt.second, worstAt.first + 5000, worstAt.second + 5000 };
                const std::string path = o.dir + "/detailmask-worst-5km.png";
                Picture(m, b, path, 1600);
                printf("detail: worst square picture %s (5 km at %lld %lld, %.2f%%)\n", path.c_str(), (long long)worstAt.first, (long long)worstAt.second, worst);
            }
        }
    }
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
    if (karst) KarstReport(r, ToolConfig(o).area, o.seed, o.dir, &list);
    if (o.order) {
        std::string report;
        const std::string diff = OrderDiff(list, ToolConfig(o), &report);
        printf("stack: order test %s %s\n%s", diff.empty() ? "PASSED" : "FAILED", diff.c_str(), report.c_str());
        if (!diff.empty()) return 1;
    }
    return 0;
}
#endif
