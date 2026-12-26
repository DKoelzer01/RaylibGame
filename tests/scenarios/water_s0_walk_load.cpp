// water/s0-walk-after-load (#6368): twin runs of the walking window. One site goes on, the other is that one saved and loaded;
// both then walk the same path at the same ticks, over at least 10 window moves, with the same source, drain and placed walls.
// The terrain is world/s0-window-soak's channel (2 m of water, banks 2 m above it, a gutter with a source on it). Fails on a
// difference in any column's water, in which columns are wet, in the window's hash, or in the ledger. A column the save left
// out (#6244: its water is the generated one, waterUm answers -1 until a window holds it again) counts as its generated water;
// that and the matching share of Ledger::generated are only noted. Saved standing (slow walk, and timed as the soak) and
// while a move builds. Wet bank columns are noted, not checked: the unbroken run has them too.
#include "scenario.h"
#include "jobsystem.h"
#include "s0save.h"
#include "s0sites.h"
#include <chrono>
#include <cstdio>
#include <filesystem>
#include <string>
#include <thread>
#include <vector>

namespace {

using s0sites::Column;
using s0sites::Config;
using s0sites::Site;

constexpr int kRegion = 1024, kMid = kRegion / 2, kRows = 150; // compared: rows kMid +- kRows, every column of them
constexpr int kGutterX = -61, kGutterW = 3, kGutterY = 40, kSourceY = 38, kDrainX = 200, kDrainY = -2, kDrainN = 4;
constexpr int64_t kSourceUm = 25000, kDrainUm = 1563, kWetUm = 10000; // um a tick: 1 m^3/s
constexpr int kEast = 160, kStand = 400, kWalkTicks = 2 * kEast + kStand; // a walk: a column every 2 ticks, then a wait

bool Wet(int y) { return y >= -12 && y < 12; }
bool Gutter(int x, int y) { return x >= kGutterX && x < kGutterX + kGutterW && y >= 12 && y < kGutterY; }

struct Channel : s0sites::ColumnSource {
    void chunk(int cx, int cy, Column* out) const override {
        for (int j = 0; j < s0sites::kChunk; ++j)
            for (int i = 0; i < s0sites::kChunk; ++i) {
                const int x = cx * s0sites::kChunk + i - kMid, y = cy * s0sites::kChunk + j - kMid;
                Column c;
                c.bedUm = Wet(y) ? 4000000 : Gutter(x, y) ? 7000000 + (int64_t)(y - 12) * 20000 : 8000000;
                c.depthUm = Wet(y) ? 2000000 : 0;
                out[j * s0sites::kChunk + i] = c;
            }
    }
};

Config Cfg() {
    Config c;
    c.regionNx = c.regionNy = kRegion;
    c.layers = 16;
    c.pinSwap = true; // every swap at its tick, whatever the build's run time
    return c;
}

// the water of a column, one never visited (or left out of a save) as the source generates it
int64_t Filled(const Site& s, int i, int j) {
    const int64_t um = s.waterUm(i, j);
    return um >= 0 ? um : Wet(j - kMid) ? 2000000 : 0;
}

// How the player walks: ticks a walk (with the wait after it), and columns a tick. Slow gives several moves a walk, fast (the
// soak's 3 m a frame) one.
struct Walk {
    int ticks, ticksBefore, after; // one walk; ticks before the save; walks after the load
    double perTick;
};
constexpr Walk kSlow{ kWalkTicks, kStand + 2 * kWalkTicks - 50, 4, 0.5 };
constexpr Walk kAsSoak{ 454, 19200, 12, 3.0 }; // leg 1 of the soak: 8 sim minutes, then the save
Walk gWalk = kSlow;

// The player at tick t: kStand in the west, then walk east, wait, walk west, wait, ...
int PlayerX(int t) {
    if (t < kStand) return kMid;
    const int w = (t - kStand) / gWalk.ticks, u = std::min((int)((t - kStand) % gWalk.ticks * gWalk.perTick), kEast);
    return kMid + (w % 2 == 0 ? u : kEast - u);
}

int BankWet(const Site& s, std::string* first = nullptr) {
    int n = 0;
    for (int j = kMid - kRows; j < kMid + kRows; ++j)
        for (int i = 0; i < kRegion; ++i)
            if (!Wet(j - kMid) && !Gutter(i - kMid, j - kMid) && Filled(s, i, j) > 0) { // the soak counts any water
                if (!n++ && first) *first = TextFormat(" (first x %d y %d, %lld um)", i - kMid, j - kMid, (long long)Filled(s, i, j));
            }
    return n;
}

// the soak's room: walls a column thick on the channel's bed, sent by the owner again after a load
void SendRoom(Site& s) {
    std::vector<swe::ColumnRock> rock;
    for (int j = 0; j < 6; ++j)
        for (int i = 0; i < 6; ++i) {
            swe::ColumnRock c;
            c.i = kMid + 77 + i;
            c.j = kMid - 3 + j;
            c.solid.push_back({ 0, i == 0 || j == 0 || i == 5 || j == 5 ? 7500000ll : 4500000ll });
            rock.push_back(c);
        }
    s.setColumns(swe::RockOf::Ground, rock);
}

// one game step, in s0world's order
void Step(Site& s, int t) {
    const int px = PlayerX(t);
    s.update(px, kMid);
    for (;;) {
        if (s.window() && !s.overdue()) {
            const int sx = kMid + kGutterX + 1, sy = kMid + kSourceY;
            if (s.loaded(sx, sy)) // up to the spring's head (s0world::kSpringStandUm)
                if (const int64_t room = 1500000 - s.waterUm(sx, sy); room > 0) s.sourceUm(sx, sy, std::min(room, kSourceUm));
            for (int y = kMid + kDrainY; y < kMid + kDrainY + kDrainN; ++y)
                for (int x = kMid + kDrainX; x < kMid + kDrainX + kDrainN; ++x)
                    if (s.loaded(x, y)) s.takeUm(x, y, kDrainUm);
            if (s.tick()) return;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
        s.update(px, kMid);
    }
}

struct First {
    bool seen[6] = {};
    int n = 0;
    void note(ScenarioCtx& c, int kind, const std::string& text) {
        static const char* const names[6] = { "known", "water", "wet", "window hash", "ledger", "above edges" };
        if (seen[kind]) return;
        seen[kind] = true;
        n += kind >= 1 && kind <= 4; // water, wet, hash, ledger: the others are bookkeeping
        c.note(std::string("first ") + names[kind] + " difference: " + text);
    }
};

void Compare(ScenarioCtx& c, First& f, const Site& a, const Site& b, int t) {
    const std::string at = TextFormat("tick %d after the load, move %d (origin %d/%d), ", t, a.moves(), a.originX(), b.originX());
    int known = 0, water = 0, wet = 0, bankA = 0, bankB = 0;
    std::string k0, w0, d0;
    int64_t leftOut = 0; // generated water the loaded twin does not count yet
    for (int j = kMid - kRows; j < kMid + kRows; ++j)
        for (int i = 0; i < kRegion; ++i) {
            const int64_t ua = a.waterUm(i, j), ub = b.waterUm(i, j), fa = Filled(a, i, j), fb = Filled(b, i, j);
            const std::string col = TextFormat("column x %d y %d%s: %lld, loaded twin %lld um", i - kMid, j - kMid,
                                               a.loaded(i, j) ? " (in the window)" : " (stored)", (long long)ua, (long long)ub);
            if ((ua < 0) != (ub < 0) && !known++) k0 = col;
            if (ua >= 0 && ub < 0) leftOut += Filled(b, i, j);
            if (fa != fb && !water++) w0 = col;
            if ((fa > kWetUm) != (fb > kWetUm) && !wet++) d0 = col;
            if (!Wet(j - kMid) && !Gutter(i - kMid, j - kMid)) { bankA += fa > kWetUm; bankB += fb > kWetUm; }
        }
    if (known) f.note(c, 0, at + std::to_string(known) + " columns; " + k0);
    if (water) f.note(c, 1, at + std::to_string(water) + " columns; " + w0);
    if (wet) f.note(c, 2, at + std::to_string(wet) + " columns; " + d0 + TextFormat("; wet bank columns %d, loaded twin %d", bankA, bankB));
    if (a.window() && b.window() && a.window()->stateHashFull() != b.window()->stateHashFull()) f.note(c, 3, at);
    const s0sites::Ledger la = a.ledger(), lb = b.ledger();
    if (la.generated != lb.generated + leftOut || la.sourced != lb.sourced || la.sunk != lb.sunk || la.leftEdges != lb.leftEdges ||
        la.evaporated != lb.evaporated || la.edits != lb.edits)
        f.note(c, 4, at + TextFormat("generated %lld/%lld sourced %lld/%lld left %lld/%lld edits %lld/%lld", (long long)la.generated,
                                     (long long)lb.generated, (long long)la.sourced, (long long)lb.sourced, (long long)la.leftEdges,
                                     (long long)lb.leftEdges, (long long)la.edits, (long long)lb.edits));
}

// what a build asked for now at the player would be given as the water round it (Site::aboveEdges)
void CompareAbove(ScenarioCtx& c, First& f, const Site& a, const Site& b, int t) {
    const int W = a.config().window, px = PlayerX(t);
    const int nx = (std::clamp(px - W / 2 + 8, 0, kRegion - W) / 16) * 16, ny = (std::clamp(kMid - W / 2 + 8, 0, kRegion - W) / 16) * 16;
    int n = 0;
    std::string first;
    for (int side = 0; side < 4; ++side)
        for (int p = 0; p < W; ++p) {
            const int i = nx + (side == 0 ? -1 : side == 1 ? W : p), j = ny + (side == 2 ? -1 : side == 3 ? W : p);
            const int64_t ua = a.waterUm(i, j), ub = b.waterUm(i, j);
            if (ua != ub && !n++) first = TextFormat("column x %d y %d: %lld, loaded twin %lld um", i - kMid, j - kMid, (long long)ua, (long long)ub);
        }
    if (n) f.note(c, 5, TextFormat("tick %d, move %d, window at %d: ", t, a.moves(), nx) + std::to_string(n) + " columns; " + first);
}

bool Twin(ScenarioCtx& c, const std::string& what, bool midBuild, JobSystem& js) {
    const auto src = std::make_shared<Channel>();
    Site a(Cfg(), src, &js);
    int t = 0;
    for (; t < 2; ++t) Step(a, t);
    SendRoom(a);
    for (; t < 100; ++t) Step(a, t);
    for (int j = 1; j < 5; ++j)
        for (int i = 1; i < 5; ++i) a.takeUm(kMid + 77 + i, kMid - 3 + j, 10000000); // the room's inside emptied
    // there and back, so there are columns behind, then saved: standing, or 10 ticks into the next walk's first build
    int lastMoves = a.moves(), wetSaid = 0;
    for (; t < gWalk.ticksBefore; ++t) {
        Step(a, t);
        if (a.moves() == lastMoves) continue;
        lastMoves = a.moves();
        std::string where;
        if (const int n = BankWet(a, &where); n != wetSaid)
            c.note(TextFormat("%s: before the save, tick %d move %d: %d wet bank columns", what.c_str(), t, lastMoves, wetSaid = n) + where);
    }
    int asked = -1;
    if (midBuild) {
        for (; !a.building(); ++t) Step(a, t);
        asked = t - 1;
        for (; t < asked + 10; ++t) Step(a, t);
    }
    c.check(what + ": build in flight at the save", a.building() == midBuild);
    const auto dir = std::filesystem::temp_directory_path() / "raylibgame-s0-walk-load";
    std::filesystem::create_directories(dir);
    const std::string path = s0save::PathFor((dir / "world.sav").string());
    Site b(Cfg(), src, &js);
    {
        s0sites::SaveSite from(a, 1, 1), into(b, 1, 1);
        if (!c.check(what + ": saved", s0save::Save(path, from)) || !c.check(what + ": loaded", s0save::Load(path, into) == s0save::Result::Ok)) return false;
    }
    std::filesystem::remove(path);
    SendRoom(b);
    First f;
    // a move in flight at the save is asked again by the loaded site: let it swap at the same tick as the unbroken one's
    if (midBuild) const_cast<Config&>(b.config()).swapTicks = asked + a.config().swapTicks - t;
    const int movesAtSave = a.moves(), end = t + gWalk.after * gWalk.ticks;
    bool warned = false;
    int bankA = -1, bankB = -1;
    const int from = t;
    for (; t < end; ++t) {
        CompareAbove(c, f, a, b, t);
        Step(a, t);
        Step(b, t);
        if (midBuild && b.building()) const_cast<Config&>(b.config()).swapTicks = a.config().swapTicks;
        if (t - from < 60 || t % 16 == 0) Compare(c, f, a, b, t - from);
        if (a.moves() != lastMoves) {
            lastMoves = a.moves();
            const int na = BankWet(a), nb = BankWet(b);
            if (na != bankA || nb != bankB) c.note(TextFormat("%s: tick %d after the load, move %d: wet bank columns %d, loaded twin %d", what.c_str(), t - from, b.moves(), bankA = na, bankB = nb));
        }
        if (!warned && a.moves() - movesAtSave != b.moves()) {
            warned = true;
            c.note(TextFormat("%s: moves differ at tick %d: %d, loaded twin %d", what.c_str(), t - from, a.moves() - movesAtSave, b.moves()));
        }
    }
    Compare(c, f, a, b, end - from);
    c.note(TextFormat("%s: at the end wet bank columns %d, loaded twin %d", what.c_str(), BankWet(a), BankWet(b)));
    c.check(what + ": at least 10 moves after the load", b.moves() >= 10, std::to_string(b.moves()));
    c.check(what + ": the loaded twin matches the unbroken one", f.n == 0, std::to_string(f.n) + " kinds of difference");
    return true;
}

} // namespace

SCENARIO("water/s0-walk-after-load") {
    s.tags = { "water", "local" };
    s.world = ScenarioWorld::Sandbox;
    s.needsWorld = false;
    s.timeout = 3500.0;
    s.step("saved standing", 700.0, [](ScenarioCtx& c) {
        JobSystem js(8);
        Twin(c, "standing", false, js);
        return true;
    });
    s.step("saved while a move builds", 700.0, [](ScenarioCtx& c) {
        JobSystem js(8);
        Twin(c, "mid build", true, js);
        return true;
    });

}

// On its own: 19200 ticks before the save, a long run.
SCENARIO("water/s0-walk-after-load-soak") {
    s.tags = { "water", "local" };
    s.world = ScenarioWorld::Sandbox;
    s.needsWorld = false;
    s.timeout = 3500.0;
    s.step("as the soak", 3000.0, [](ScenarioCtx& c) {
        JobSystem js(8);
        gWalk = kAsSoak;
        Twin(c, "as the soak", false, js);
        gWalk = kSlow;
        return true;
    });
}
