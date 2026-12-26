// world/s0-window-soak (#5655 step 5): the moving S0 window over a channel with moving water, for S0_SOAK_MIN sim minutes
// (default 2): mass exact, no move loses mass, no velocity spike, as the player walks the window back and forth.
// A room of placed walls on a placed floor stands in the channel, where both windows hold it: leg 1 builds it and takes the
// water inside; no water gets in after that, and after a load its parts and columns are as before.
// The moving water: a source (s0world::AddSource) at the head of a gutter in the north bank, the stream down it and its
// fall of 1 m into the channel (in the west window), and a drain (takeUm) in the channel (in the east window).
// Control (#5655, diag): S0_SOAK_CONTROL=1 runs the legs' walk as one run with no save and no load, drawing nothing. At
// S0_SOAK_CONTROL_LEG_MIN (default 8) sim minutes it does what a leg boundary does to the walk (no walk asked for in the 20 s
// before it, the next one 10 s after), and at S0_SOAK_WALL_S (default 1650) seconds of wall time it ends early.
// Tick-timed (#6368, diag): the player jumps to the far side at fixed water ticks (every kWalkPeriod from kWalkFirst
// ticks past the leg's or segment's start), windows swap at a fixed tick (Config::pinSwap), and the source is added by
// the same rule at the boundary, so leg 2 and the control do the same at the same water tick. S0_SOAK_UNDRAWN=1 (as the
// control always): nothing drawn, lod 1.5. The player is pinned and kept alive: a death moved the window on its own.
// Chained legs: with S0_SOAK_CHAIN=<name> and S0_SOAK_LEG=1.. a leg ends with a normal save into
// <dir>/<name>/leg<N>/ and leg N+1 loads it and goes on. <dir> is S0_SOAK_DIR, else <RAYLIBGAME_CAPTURE_ROOT>/soak-chain
// (the one folder a GPU job can write that the next job reads). Legs of one chain run one after another, in order.
#include "scenario.h"
#include "player.h"
#include "plots.h"
#include "profiler.h"
#include "s0world.h"
#include "survival.h"
#include "terrainarena.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include "headless.h"
#include <raymath.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <map>
#include <memory>
#include <string>
#ifdef __GLIBC__
#include <malloc.h>
#endif

namespace {

constexpr int kRegion = 1024, kMid = kRegion / 2;
constexpr int32_t kWetUm = 10000; // columns thinner than this have no speed of their own
// Metres from the first anchor (region column - kMid). The walk's two windows are x -128..128 and 32..288.
constexpr int kGutterX = -61, kGutterW = 3, kGutterY = 40;  // the gutter: x [kGutterX, +W), y [12, kGutterY)
constexpr int kSourceY = 38;
constexpr float kSourceM3s = 1.0f;
constexpr int kDrainX = 200, kDrainY = -2, kDrainN = 4;     // the drain: kDrainN x kDrainN columns of the channel
constexpr int64_t kDrainUm = 1563;                          // a column a tick: 1 m^3/s over the 16
// The least speed that counts as flow, m/s: the stream and the drain run at metres per second, so water under this is
// only settling.
constexpr double kFlowMs = 1.0;
// The fall counts only after the source has put in this much this leg, um: more than the 84 m^2 gutter holds at the 0.21 m
// its mouth runs at (18 m^3), so water the last leg's save left in it cannot pass alone.
constexpr int64_t kFallSourcedUm = 20000000;
constexpr int64_t kWalkFirst = 400, kWalkPeriod = 480; // ticks past the segment's start
// Absolute water ticks of a first leg's (and the control's) room and soak: a step's change of frame moved them by a tick.
constexpr int64_t kRoomBuildTick = 400, kRoomTakeTick = 1000, kSoakTick = 1600;

// The room, columns as metres from the first anchor: outside [kRoomX, +kRoomN) x [kRoomY, +kRoomN), in both windows, walls a
// column thick round a floor of half-metre blocks on the channel's bed, the walls on it up to kRoomTopUm.
constexpr int kRoomX = 77, kRoomY = -3, kRoomN = 6;
constexpr int64_t kRoomBedUm = 4000000, kRoomFloorUm = 4500000, kRoomTopUm = 7500000, kRoomSnapUm = 20000;
constexpr int64_t kRoomOutsideUm = 500000; // the least water that counts as standing against a wall (the channel holds 2 m)

struct Channel : s0sites::ColumnSource {
    void chunk(int cx, int cy, s0sites::Column* out) const override {
        for (int j = 0; j < s0sites::kChunk; ++j)
            for (int i = 0; i < s0sites::kChunk; ++i) {
                const int y = cy * s0sites::kChunk + j - kMid;
                const int x = cx * s0sites::kChunk + i - kMid;
                const bool wet = y >= -12 && y < 12;
                const bool gutter = x >= kGutterX && x < kGutterX + kGutterW && y >= 12 && y < kGutterY;
                s0sites::Column c;
                c.bedUm = wet ? 4000000 : gutter ? 7000000 + (int64_t)(y - 12) * 20000 : 8000000; // the gutter falls 0.02 to 7 m
                c.depthUm = wet ? 2000000 : 0;
                out[j * s0sites::kChunk + i] = c;
            }
    }
};

s0world::Anchor gAnchor;
bool gHaveAnchor = false;

struct State {
    bool started = false;
    int64_t startTick = 0, lastMoveTick = 0, lastActualMoveTick = 0, maxGapTicks = 0;
    bool pending = false;
    float x = 0.0f;                           // where the player is pinned, m east of the anchor
    bool pinned = false;
    int64_t segStart = 0, nextWalk = kWalkFirst, lastTick = -1, maxTickStep = 0;
    int pendingOrigin = 0, movesSeen = 0;
    std::vector<std::array<int64_t, 3>> strip; // the columns the pending move brings in: region i, j, um booked
    int lastMoves = -1, lastOriginX = -1, lastOriginY = -1; // last seen, for moves the test did not request
    double fast = 0.0, legFast = 0.0; // fastest water of the chain, of this leg
    bool gapReported = false;
    int source = -1;                       // AddSource's handle; not saved, so added again each leg
    int64_t drained = 0, legDrained = 0;   // um the drain took: of the chain, of this leg
    int64_t sourcedAtStart = 0, drainTick = 0;
    int64_t mouthUm = 0;                   // the most water the gutter's last column held
    double mouthFast = 0.0;                // fastest water at the gutter's mouth after kFallSourcedUm: the stream reached the fall
    int boxes = 0;                         // the most 3D boxes
    double rssFirst = 0.0, rssLast = 0.0;
    int64_t nFirst = 0, nLast = 0;
    int roomParts = 0;                     // blocks placed for the room (leg 1)
    int64_t roomTick = -1;                 // when its inside was emptied
    int minute = 0;
    double minuteSum = 0.0;
    int64_t minuteN = 0;
    // diag (#5655)
    int64_t moveTick = -1;               // the last window move: tick, the origin before it
    int moveFromX = 0, moveFromY = 0;
    int64_t lastBankLook = -1, lastBankLine = -1;
    bool firstWet = false, boundaryDone = false;
    int shotFrames = 0;
    int shotX = 0, shotY = 0;
} S;

// What a leg hands to the next (carry.txt): "key value" lines.
using Carry = std::map<std::string, std::string>;
Carry gPrev; // the previous leg's

std::string Env(const char* name, const char* none = "") {
    const char* v = getenv(name);
    return v && *v ? v : none;
}

bool Control() { return Env("S0_SOAK_CONTROL") == "1"; }
bool Undrawn() { return Control() || Env("S0_SOAK_UNDRAWN") == "1"; }

int Leg() { return Control() ? 1 : atoi(Env("S0_SOAK_LEG", "1").c_str()); }

// Empty: no chain, a single leg as before.
std::filesystem::path ChainDir() {
    const std::string chain = Env("S0_SOAK_CHAIN"), root = Env("RAYLIBGAME_CAPTURE_ROOT");
    const std::string dir = Env("S0_SOAK_DIR", root.empty() ? "" : (root + "/soak-chain").c_str());
    return Control() || chain.empty() || dir.empty() ? std::filesystem::path() : std::filesystem::path(dir) / chain;
}

int64_t Num(const Carry& k, const char* key) {
    const auto it = k.find(key);
    return it == k.end() ? 0 : strtoll(it->second.c_str(), nullptr, 10);
}

// The save's parts, without the erosion bake (rebuildable, large) and the backups.
const char* const kSaveParts[] = { "", ".s0", ".regions", ".players" };

// All the water of every column visited so far. A column the save left out (waterUm -1 until the window holds it again)
// is the source's own water, which the Channel gives exactly: 2 m in its bed, none on the banks.
struct Stored {
    int64_t um = 0, generatedUm = 0, ioUm = 0, columns = 0;
    // water = generated + sources - drains: `drained` is the test's own count; sunk, left and evaporated drain too
    int64_t offUm(const s0sites::Ledger& l) const { return um - generatedUm - l.sourced + S.drained + l.sunk + l.leftEdges + l.evaporated; }
    uint64_t hash = 0xcbf29ce484222325ull; // of (column, water)
    int64_t bankWet = 0;                   // columns of the banks (not channel, not gutter) that hold water: none should
    int64_t balanceUm() const { return um - generatedUm - ioUm; } // 0: exact
    std::vector<std::array<int64_t, 3>> wetBank; // diag (#5655): region i, j, um
};

Stored Count(const s0sites::Site& site) {
    Stored t;
    const std::vector<uint8_t> stored = site.storedColumns();
    const bool wetTest = Env("S0_SOAK_WETTEST") == "1"; // smoke only: the gutter counts as bank, to run the wet-bank prints
    for (int j = 0; j < kRegion; ++j)
        for (int i = 0; i < kRegion; ++i) {
            if (!stored[(size_t)j * kRegion + i] && !site.loaded(i, j)) continue;
            const int x = i - kMid, y = j - kMid;
            const bool wet = y >= -12 && y < 12, gutter = x >= kGutterX && x < kGutterX + kGutterW && y >= 12 && y < kGutterY;
            const int64_t gen = wet ? 2000000 : 0;
            int64_t um = site.waterUm(i, j);
            if (um < 0) um = gen;
            if (!wet && (!gutter || wetTest) && um != 0) { ++t.bankWet; t.wetBank.push_back({ i, j, um }); }
            t.um += um;
            t.generatedUm += gen;
            ++t.columns;
            t.hash = (t.hash ^ (uint64_t)(j * kRegion + i)) * 0x100000001b3ull;
            t.hash = (t.hash ^ (uint64_t)um) * 0x100000001b3ull;
        }
    const s0sites::Ledger l = site.ledger();
    t.ioUm = l.sourced - l.sunk - l.leftEdges - l.evaporated + l.edits;
    return t;
}

std::string Line(const s0sites::Site& site, const Stored& t) {
    const s0sites::Ledger l = site.ledger();
    return TextFormat("water %lld um in %lld columns (hash %016llx), generated %lld, sourced %lld, sunk %lld, left %lld, evaporated %lld, edits %lld, balance %lld um; site total %lld um, saved hash %016llx",
                      (long long)t.um, (long long)t.columns, (unsigned long long)t.hash, (long long)t.generatedUm, (long long)l.sourced, (long long)l.sunk,
                      (long long)l.leftEdges, (long long)l.evaporated, (long long)l.edits, (long long)t.balanceUm(), (long long)site.totalUm(), (unsigned long long)site.savedHash());
}

// body-local, x m east and y m north of the first anchor, z m over the real ground there
Vector3 At(ScenarioCtx& c, float x, float y, float z) {
    const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(gAnchor.up, gAnchor.radius),
                                                  Vector3Add(Vector3Scale(gAnchor.east, x), Vector3Scale(gAnchor.north, y))));
    return Vector3Scale(d, c.field->radius + c.field->elevation(d) + z);
}

void CheckWater(ScenarioCtx& c, const char* when, const s0sites::Site& site, const Stored& t) {
    c.check(TextFormat("water balance exact %s", when), t.balanceUm() == 0, std::to_string(t.balanceUm()));
    const s0sites::Ledger l = site.ledger();
    c.check(TextFormat("water = generated + sources - drains %s", when), t.offUm(l) == 0,
            TextFormat("%lld um off: water %lld, generated %lld, sourced %lld, drained %lld, sunk %lld, left %lld, evaporated %lld",
                       (long long)t.offUm(l), (long long)t.um, (long long)t.generatedUm, (long long)l.sourced, (long long)S.drained,
                       (long long)l.sunk, (long long)l.leftEdges, (long long)l.evaporated));
    c.check(TextFormat("nothing sunk, left or evaporated %s", when), l.sunk == 0 && l.leftEdges == 0 && l.evaporated == 0,
            TextFormat("sunk %lld, left %lld, evaporated %lld", (long long)l.sunk, (long long)l.leftEdges, (long long)l.evaporated));
    // bankWet only counts the wet bank columns (not channel, not gutter) among those visited so far; columns are compared
    // one by one only across the leg boundary (save -> load), not across window moves
    c.check(TextFormat("the banks stayed dry %s", when), t.bankWet == 0, TextFormat("%lld wet columns", (long long)t.bankWet));
}

// The fastest water on the gutter's last two rows, above the fall: 2D columns or a 3D box's cells. 0: not loaded.
double MouthSpeed(const s0sites::Site& site) {
    const swe::Hybrid& h = *site.window();
    double fast = 0.0;
    for (int y = kMid + 12; y < kMid + 14; ++y)
        for (int x = kMid + kGutterX; x < kMid + kGutterX + kGutterW; ++x) {
            if (!site.loaded(x, y)) continue;
            const int i = x - site.originX(), j = y - site.originY(), b = h.boxAt(i, j);
            if (b < 0) {
                if (h.g.depthUm(i, j) >= kWetUm) fast = std::max(fast, (double)h.g.speedMmS(i, j) * 1e-3);
                continue;
            }
            const swe::Cells& cells = *h.cells(b);
            for (int k = 0; k < cells.nz(); ++k) {
                if (cells.fillUm(i - h.boxX(b), j - h.boxY(b), k) < kWetUm) continue;
                double v2 = 0.0;
                for (int a = 0; a < 3; ++a) { const double v = (double)cells.velE9(i - h.boxX(b), j - h.boxY(b), k, a) * 1e-9; v2 += v * v; }
                fast = std::max(fast, std::sqrt(v2));
            }
        }
    return fast;
}

// Once a frame: the source added when its column is loaded (the site then pauses it outside the window), the drain's take
// for the ticks since the last one, and what shows the water ran.
void MoveWater(ScenarioCtx& c, const s0sites::Site& site, int64_t tick) {
    if (S.source < 0) {
        S.source = s0world::AddSource(*c.body, At(c, (float)kGutterX + 1.5f, (float)kSourceY + 0.5f, 1.0f), kSourceM3s, 1);
        if (S.source >= 0) c.note(TextFormat("source added at abs tick %lld", (long long)tick));
    }
    const int64_t ticks = tick - S.drainTick;
    S.drainTick = tick;
    if (ticks > 0) {
        s0world::ForSave([&](uint64_t, s0sites::Site& w) {
            for (int y = kMid + kDrainY; y < kMid + kDrainY + kDrainN; ++y)
                for (int x = kMid + kDrainX; x < kMid + kDrainX + kDrainN; ++x) {
                    if (!w.loaded(x, y)) continue;
                    const int64_t got = std::max<int64_t>(0, w.takeUm(x, y, kDrainUm * ticks));
                    S.drained += got;
                    S.legDrained += got;
                }
        });
    }
    if (site.loaded(kMid + kGutterX + 1, kMid + 12)) S.mouthUm = std::max(S.mouthUm, site.waterUm(kMid + kGutterX + 1, kMid + 12));
    if (site.ledger().sourced - S.sourcedAtStart >= kFallSourcedUm) S.mouthFast = std::max(S.mouthFast, MouthSpeed(site));
    S.boxes = std::max(S.boxes, site.window()->boxCount());
}

// Diagnostic (#5655): what moves in the water now.
void MotionNote(ScenarioCtx& c, const char* when, const s0sites::Site& site) {
    const swe::Hybrid& h = *site.window();
    double sumSpeed = 0.0, maxSpeed = 0.0, sumFace = 0.0, maxFace = 0.0, sumFlux = 0.0, maxFlux = 0.0; // m/s, m/s, m^3/s (1 m columns)
    for (int j = 0; j < h.g.ny(); ++j)
        for (int i = 0; i < h.g.nx(); ++i) {
            if (h.g.depthUm(i, j) >= kWetUm) {
                const double v = (double)h.g.speedMmS(i, j) * 1e-3;
                sumSpeed += v; maxSpeed = std::max(maxSpeed, v);
            }
            for (int a = 0; a < 2; ++a) {
                if (a == 0 ? i == 0 : j == 0) continue;
                const double v = std::fabs((double)h.g.faceVelE9(a, i, j) * 1e-9);
                const double q = v * 1e-6 * std::max(h.g.depthUm(i, j), h.g.depthUm(i - (a == 0), j - (a == 1)));
                sumFace += v; maxFace = std::max(maxFace, v);
                sumFlux += q; maxFlux = std::max(maxFlux, q);
            }
        }
    int64_t boxUm = 0, portsUm = 0;
    double boxSum = 0.0, boxMax = 0.0;
    std::string boxes;
    for (int b = 0; b < h.boxCount(); ++b) {
        const swe::Cells& cells = *h.cells(b);
        boxUm += cells.totalUm();
        portsUm += cells.ledger().ports;
        boxes += TextFormat(" (%d,%d um=%lld)", site.originX() + h.boxX(b) - kMid, site.originY() + h.boxY(b) - kMid, (long long)cells.totalUm());
        for (int k = 0; k < cells.nz(); ++k)
            for (int j = 0; j < cells.ny(); ++j)
                for (int i = 0; i < cells.nx(); ++i) {
                    if (cells.fillUm(i, j, k) < kWetUm) continue;
                    double v2 = 0.0;
                    for (int a = 0; a < 3; ++a) { const double v = (double)cells.velE9(i, j, k, a) * 1e-9; v2 += v * v; }
                    boxSum += std::sqrt(v2); boxMax = std::max(boxMax, std::sqrt(v2));
                }
    }
    std::string src;
    for (const auto& q : site.sources()) src += TextFormat(" (%d,%d rate %lld)", q.i - kMid, q.j - kMid, (long long)q.rate);
    c.note(TextFormat("loaddiag %s: column speed sum %.6f max %.6f m/s; face vel sum %.6f max %.6f m/s; face flux sum %.6f max %.6f m^3/s; "
                      "boxes %d water %lld um cell speed sum %.6f max %.6f m/s; seam ledger %lld um, box ports %lld um; source rate %lld mm3/s, sources:",
                      when, sumSpeed, maxSpeed, sumFace, maxFace, sumFlux, maxFlux, h.boxCount(), (long long)boxUm, boxSum, boxMax,
                      (long long)h.g.ledger().seam, (long long)portsUm, (long long)site.sourceRateMm3s()) + src + "; box list:" + boxes);
}

// Window origin, move phase and sources, to compare two runs at the same water tick (absolute).
std::string Phase(ScenarioCtx& c, const s0sites::Site& site, int64_t tick) {
    const Vector3 feet = c.body->toLocalD(player.position).toFloat();
    return TextFormat("abs tick %lld (segment %lld), origin=(%d,%d), %s, player x=%.3f, building=%d, added sources %d, sourced total %lld um, drained total %lld um, deaths %d",
                      (long long)tick, (long long)(tick - S.segStart), site.originX(), site.originY(), S.pending ? "waiting for the move" : "standing",
                      (double)(Vector3DotProduct(Vector3Normalize(feet), gAnchor.east) * (float)c.field->radius), (int)site.building(),
                      s0world::SourceCount(), (long long)site.ledger().sourced, (long long)S.drained, (int)survival.deaths);
}

// Water over (um) or under the generated, over the whole region: the same whether or not a load left a column unstored.
int64_t OffGenerated(const s0sites::Site& site) {
    int64_t sum = 0;
    for (int j = 0; j < kRegion; ++j) {
        const int64_t gen = j - kMid >= -12 && j - kMid < 12 ? 2000000 : 0;
        for (int i = 0; i < kRegion; ++i) {
            const int64_t um = site.waterUm(i, j);
            sum += um < 0 ? 0 : um - gen;
        }
    }
    return sum;
}

// The window's state now: hashes, water, wet bank columns, the 3D boxes and the fastest water (now, not the leg's).
void StateNote(ScenarioCtx& c, const std::string& head, const s0sites::Site& site, int64_t tick) {
    const Stored t = Count(site);
    const swe::Hybrid& h = *site.window();
    double fast2d = 0.0;
    for (int j = 0; j < h.g.ny(); ++j)
        for (int i = 0; i < h.g.nx(); ++i)
            if (h.g.depthUm(i, j) >= kWetUm) fast2d = std::max(fast2d, (double)h.g.speedMmS(i, j) * 1e-3);
    std::string boxes;
    double fastBox = 0.0;
    int moving = 0;
    for (int b = 0; b < h.boxCount(); ++b) {
        const swe::Cells& cells = *h.cells(b);
        double fast = 0.0;
        for (int k = 0; k < cells.nz(); ++k)
            for (int j = 0; j < cells.ny(); ++j)
                for (int i = 0; i < cells.nx(); ++i) {
                    if (cells.fillUm(i, j, k) < kWetUm) continue;
                    double v2 = 0.0;
                    for (int a = 0; a < 3; ++a) { const double v = (double)cells.velE9(i, j, k, a) * 1e-9; v2 += v * v; }
                    fast = std::max(fast, std::sqrt(v2));
                }
        moving += fast >= kFlowMs;
        fastBox = std::max(fastBox, fast);
        boxes += TextFormat(" [box %d at (%d,%d) %dx%d um=%lld fastest %.3f]", b, site.originX() + h.boxX(b) - kMid, site.originY() + h.boxY(b) - kMid,
                            cells.nx(), cells.ny(), (long long)cells.totalUm(), fast);
    }
    c.note(head + ": " + Phase(c, site, tick));
    c.note(head + TextFormat(": window hash %016llx, saved hash %016llx, window water %lld um, region water minus generated %lld um, boxes %d (moving %d), fastest 2D %.3f box %.3f m/s;",
                             (unsigned long long)h.stateHash(), (unsigned long long)site.savedHash(), (long long)site.totalUm(), (long long)OffGenerated(site),
                             h.boxCount(), moving, fast2d, fastBox) + boxes);
    std::vector<std::array<int64_t, 3>> wet = t.wetBank;
    std::sort(wet.begin(), wet.end(), [](const auto& a, const auto& b) { return a[1] != b[1] ? a[1] < b[1] : a[0] < b[0]; });
    int64_t sum = 0;
    for (const auto& w : wet) sum += w[2];
    std::string list;
    for (size_t k = 0; k < wet.size() && k < 300; ++k) list += TextFormat(" (%d,%d):%lld", (int)wet[k][0] - kMid, (int)wet[k][1] - kMid, (long long)wet[k][2]);
    c.note(head + TextFormat(": wet bank columns %d, sum %lld um:", (int)wet.size(), (long long)sum) + list);
}

// The columns a window at (nx, ny) brings in, with the water the site books for them now.
void BookStrip(const s0sites::Site& site, int nx, int ny) {
    S.strip.clear();
    for (int j = ny; j < ny + 256; ++j)
        for (int i = nx; i < nx + 256; ++i) {
            if (site.loaded(i, j)) continue;
            const int64_t um = site.waterUm(i, j);
            S.strip.push_back({ i, j, um < 0 ? (j - kMid >= -12 && j - kMid < 12 ? 2000000 : 0) : um });
        }
}

void StripNote(ScenarioCtx& c, const std::string& head, const s0sites::Site& site) {
    if (S.strip.empty()) return;
    int64_t booked = 0, placed = 0;
    int differ = 0, missing = 0;
    int x0 = kRegion, x1 = 0, y0 = kRegion, y1 = 0;
    std::vector<std::array<int64_t, 4>> off; // |diff|, column, booked, placed
    for (size_t k = 0; k < S.strip.size(); ++k) {
        const int i = (int)S.strip[k][0], j = (int)S.strip[k][1];
        x0 = std::min(x0, i - kMid); x1 = std::max(x1, i - kMid); y0 = std::min(y0, j - kMid); y1 = std::max(y1, j - kMid);
        if (!site.loaded(i, j)) { ++missing; continue; }
        const int64_t now = site.waterUm(i, j), was = S.strip[k][2];
        booked += was; placed += now;
        if (now != was) { ++differ; off.push_back({ std::llabs(now - was), (int64_t)k, was, now }); }
    }
    std::sort(off.rbegin(), off.rend());
    std::string worst;
    for (size_t k = 0; k < off.size() && k < 12; ++k)
        worst += TextFormat(" (%d,%d) %lld->%lld", (int)S.strip[(size_t)off[k][1]][0] - kMid, (int)S.strip[(size_t)off[k][1]][1] - kMid,
                            (long long)off[k][2], (long long)off[k][3]);
    c.note(head + TextFormat(": strip in: x [%d,%d] y [%d,%d], %d columns (%d not loaded), booked %lld um, placed %lld um (after the ticks run since the swap), %d columns differ:",
                             x0, x1, y0, y1, (int)S.strip.size(), missing, (long long)booked, (long long)placed, differ) + worst);
    S.strip.clear();
}

// The player where the walk has him, alive: standing over the planet's ground he fell, died and respawned at x = 0.
void Pin(ScenarioCtx& c) {
    survival.health = 100.0f; survival.oxygen = 100.0f; survival.food = 100.0f; survival.power = 100.0f; survival.dead = false;
    if (!S.pinned || !gHaveAnchor) return;
    const Vector3 render = c.body->toWorld(At(c, S.x, 0.5f, 7.0f));
    player.position = c.world.renderOrigin + DVec3(render);
    player.velocity = c.body->surfaceVelocity(render);
    player.nearest = c.body;
    player.flyMode = false;
}

// One wet bank column and what stands round it.
std::string WetColumn(const s0sites::Site& site, int i, int j, int64_t um) {
    const swe::Hybrid& h = *site.window();
    int64_t w = 0, bed = 0;
    site.columnWater(i, j, w, bed);
    std::string s = TextFormat("wet column (%d,%d): film %lld um, bed %lld um, %s", i - kMid, j - kMid, (long long)um, (long long)bed, site.loaded(i, j) ? "loaded" : "stored");
    const int li = i - site.originX(), lj = j - site.originY();
    if (!site.loaded(i, j) || li < 1 || lj < 1 || li >= h.g.nx() - 1 || lj >= h.g.ny() - 1) return s;
    s += TextFormat(", film marks %d, box %d", (int)h.g.filmMarks(li, lj), h.boxAt(li, lj));
    const int di[4] = { -1, 1, 0, 0 }, dj[4] = { 0, 0, -1, 1 };
    const char* const side[4] = { "W", "E", "S", "N" };
    for (int k = 0; k < 4; ++k) {
        const int x = li + di[k], y = lj + dj[k];
        const int64_t drop = (int64_t)h.g.bedUm(li, lj) + h.g.depthUm(li, lj) - h.g.bedUm(x, y) - h.g.depthUm(x, y);
        s += TextFormat("; %s depth %d bed %d marks %d, surface here minus there %lld um, face vel %.6f m/s", side[k], h.g.depthUm(x, y), h.g.bedUm(x, y),
                        (int)h.g.filmMarks(x, y), (long long)drop, (double)h.g.faceVelE9(k < 2 ? 0 : 1, li + (k == 1), lj + (k == 3)) * 1e-9);
    }
    return s;
}

// Every 1 s of water: the first wet bank column in full; every 10 s: a line with the count and the film depths.
void BankWatch(ScenarioCtx& c, const s0sites::Site& site, int64_t tick) {
    if (tick == S.lastBankLook || tick % 40 != 0) return;
    S.lastBankLook = tick;
    const Stored t = Count(site);
    std::vector<int64_t> um;
    int64_t sum = 0;
    for (const auto& w : t.wetBank) { um.push_back(w[2]); sum += w[2]; }
    std::sort(um.begin(), um.end());
    const bool first = !S.firstWet && !um.empty();
    if (tick % 400 == 0) StateNote(c, TextFormat("tickline %lld", (long long)tick), site, tick);
    if (first || tick % 400 == 0) {
        S.lastBankLine = tick;
        c.note(TextFormat("bankline: wet bank columns %d, film max %lld um, median %lld um, sum %lld um, evaporated %lld um; ", (int)um.size(),
                          (long long)(um.empty() ? 0 : um.back()), (long long)(um.empty() ? 0 : um[um.size() / 2]), (long long)sum,
                          (long long)site.ledger().evaporated) + Phase(c, site, tick));
    }
    if (!first) return;
    S.firstWet = true;
    c.note("FIRST WET BANK: " + Phase(c, site, tick));
    for (size_t k = 0; k < t.wetBank.size() && k < 60; ++k)
        c.note("FIRST WET BANK: " + WetColumn(site, (int)t.wetBank[k][0], (int)t.wetBank[k][1], t.wetBank[k][2]));
    MotionNote(c, "at the first wet bank", site);
}

// A point over the Channel's banks: x, y as At(), z m over their top (their ground is not drawn: the planet's is).
Vector3 OverBank(ScenarioCtx& c, float x, float y, float z) {
    const auto pf = std::dynamic_pointer_cast<const PlanetField>(c.body->field);
    const float floor = gAnchor.radius + pf->elevation(gAnchor.up) - 5.0f;
    const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(gAnchor.up, gAnchor.radius),
                                                  Vector3Add(Vector3Scale(gAnchor.east, x), Vector3Scale(gAnchor.north, y))));
    return Vector3Scale(d, floor + 8.0f + z);
}

// The room's floor radius is the region's (SetMaker's formula).
float RegionFloor(ScenarioCtx& c) {
    const auto pf = std::dynamic_pointer_cast<const PlanetField>(c.body->field);
    return gAnchor.radius + pf->elevation(gAnchor.up) - 5.0f;
}

bool RoomWall(int i, int j) { return i == 0 || j == 0 || i == kRoomN - 1 || j == kRoomN - 1; }

// Half-metre blocks, each placed by where its middle falls on the columns. False: no plot, or a block refused.
bool BuildRoom(ScenarioCtx& c) {
    const float floor = RegionFloor(c);
    const Vector3 dir = Vector3Normalize(Vector3Add(Vector3Scale(gAnchor.up, gAnchor.radius),
                                                    Vector3Add(Vector3Scale(gAnchor.east, kRoomX + kRoomN / 2), Vector3Scale(gAnchor.north, kRoomY + kRoomN / 2))));
    if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
    Plot* pl = c.body->plots->found(Vector3Scale(dir, floor + (float)kRoomBedUm * 1e-6f), gAnchor.north);
    if (!pl) return false;
    gPrev["roomPlot"] = std::to_string(pl->id);
    const int layers = (int)((kRoomTopUm - kRoomBedUm) / 500000);
    int refused = 0;
    for (int a = -10; a < 10; ++a)
        for (int b = -10; b < 10; ++b)
            for (int h = 0; h < layers; ++h) {
                const Vector3 mid = pl->toBody({ (a + 0.5f) * kCellSize, (h + 0.5f) * kCellSize, (b + 0.5f) * kCellSize });
                const float along = Vector3DotProduct(mid, gAnchor.up);
                const int i = (int)std::floor(Vector3DotProduct(mid, gAnchor.east) / along * gAnchor.radius) - kRoomX;
                const int j = (int)std::floor(Vector3DotProduct(mid, gAnchor.north) / along * gAnchor.radius) - kRoomY;
                if (i < 0 || j < 0 || i >= kRoomN || j >= kRoomN || (h > 0 && !RoomWall(i, j))) continue;
                if (pl->place(Part{ PartType::Cube, { a, h, b }, 0, 0 }) < 0) ++refused;
                else ++S.roomParts;
            }
    // 2 x 2 blocks a column and layer: a floor under all of it, walls on the ring
    const int want = 4 * (kRoomN * kRoomN + (layers - 1) * (4 * kRoomN - 4));
    return c.check("the room's blocks placed", refused == 0 && S.roomParts == want, TextFormat("%d placed of %d, %d refused", S.roomParts, want, refused));
}

// The room's columns that are not loaded, or do not stand at the floor inside and at the walls' top round it; off (not null)
// gets each as "i,j:ground".
int RoomOff(const s0sites::Site& site, std::string* off = nullptr) {
    int n = 0;
    for (int j = 0; j < kRoomN; ++j)
        for (int i = 0; i < kRoomN; ++i) {
            const int x = kMid + kRoomX + i, y = kMid + kRoomY + j;
            const int64_t want = RoomWall(i, j) ? kRoomTopUm : kRoomFloorUm;
            if (site.loaded(x, y) && std::llabs(site.groundUm(x, y) - want) <= kRoomSnapUm) continue;
            ++n;
            if (off) *off += TextFormat(" %d,%d:%lld", i, j, (long long)(site.loaded(x, y) ? site.groundUm(x, y) : -1));
        }
    return n;
}

// The room's parts and its columns' ground, for the carry.
std::string RoomParts(ScenarioCtx& c) {
    const Plot* pl = c.body->plots ? c.body->plots->byId((uint32_t)Num(gPrev, "roomPlot")) : nullptr;
    if (!pl) return "no plot";
    uint64_t h = 0xcbf29ce484222325ull;
    int n = 0;
    for (const Part& p : pl->parts) {
        if (p.type == PartType::Count) continue;
        ++n;
        for (int v : { (int)p.type, p.origin.x, p.origin.y, p.origin.z, (int)p.orient, (int)p.material }) h = (h ^ (uint64_t)(uint32_t)v) * 0x100000001b3ull;
    }
    return TextFormat("%d parts %016llx", n, (unsigned long long)h);
}

std::string RoomColumns(const s0sites::Site& site) {
    uint64_t h = 0xcbf29ce484222325ull;
    for (int j = 0; j < kRoomN; ++j)
        for (int i = 0; i < kRoomN; ++i) h = (h ^ (uint64_t)site.groundUm(kMid + kRoomX + i, kMid + kRoomY + j)) * 0x100000001b3ull;
    return TextFormat("%016llx", (unsigned long long)h);
}

// No water in the room (inside, or in the walls' columns), and water against the outside of every wall.
void CheckRoom(ScenarioCtx& c, const char* when, const s0sites::Site& site) {
    int loaded = 0;
    int64_t inside = 0, walls = 0, least = INT64_MAX;
    for (int j = 0; j < kRoomN; ++j)
        for (int i = 0; i < kRoomN; ++i) {
            const int x = kMid + kRoomX + i, y = kMid + kRoomY + j;
            loaded += site.loaded(x, y);
            (RoomWall(i, j) ? walls : inside) += std::max<int64_t>(0, site.waterUm(x, y));
        }
    for (int k = 0; k < kRoomN; ++k)
        for (const auto& [x, y] : { std::pair{ kRoomX - 1, kRoomY + k }, std::pair{ kRoomX + kRoomN, kRoomY + k },
                                    std::pair{ kRoomX + k, kRoomY - 1 }, std::pair{ kRoomX + k, kRoomY + kRoomN } }) {
            const int64_t um = site.loaded(kMid + x, kMid + y) ? site.waterUm(kMid + x, kMid + y) : 0;
            least = std::min(least, um);
        }
    std::string off;
    const int offN = RoomOff(site, &off);
    c.check(TextFormat("the room's columns are loaded and stand %s", when), loaded == kRoomN * kRoomN && offN == 0,
            TextFormat("%d of %d loaded, %d off (i,j:ground um)%s", loaded, kRoomN * kRoomN, offN, off.c_str()));
    c.check(TextFormat("water against every wall of the room %s", when), least >= kRoomOutsideUm, TextFormat("least %lld um", (long long)least));
    c.check(TextFormat("no water in the room %s", when), inside == 0 && walls == 0,
            TextFormat("inside %lld um, in the walls' columns %lld um", (long long)inside, (long long)walls));
    c.note(TextFormat("room %s: inside %lld um, walls %lld um, least outside %lld um, %s, columns %s", when, (long long)inside, (long long)walls,
                      (long long)least, RoomParts(c).c_str(), RoomColumns(site).c_str()));
}

// The leg's end: a normal save, then its files and the carry into <chain>/leg<N>/.
void SaveLeg(ScenarioCtx& c, int64_t ticks) {
    namespace fs = std::filesystem;
    s0world::Wait();
    const s0sites::Site& site = *s0world::Active()->site();
    const Stored t = Count(site);
    c.note("at the save: " + Line(site, t));
    CheckWater(c, "at the save", site, t);
    CheckRoom(c, "at the save", site);
    if (!c.check("normal save", SaveWorld(c.world))) return;
    const fs::path out = ChainDir() / ("leg" + std::to_string(Leg())), save = WorldSavePath();
    std::error_code ec;
    fs::remove_all(out, ec);
    fs::create_directories(out, ec);
    for (const char* part : kSaveParts) {
        const fs::path from = save.string() + part;
        if (!ec && fs::exists(from)) fs::copy(from, out / (std::string("world.sav") + part), fs::copy_options::recursive, ec);
    }
    if (!c.check("save copied for the next leg", !ec && fs::exists(out / "world.sav") && fs::exists(out / "world.sav.s0"), out.string() + " " + ec.message())) return;
    std::ofstream f(out / "carry.tmp");
    f << "roomPlot " << gPrev["roomPlot"] << "\nroomParts " << RoomParts(c) << "\nroomColumns " << RoomColumns(site) << "\n";
    f << "water " << t.um << "\ncolumns " << t.columns << "\nhash " << t.hash << "\nsavedHash " << site.savedHash()
      << "\nio " << t.ioUm << "\nsourced " << site.ledger().sourced << "\ndrained " << S.drained << "\nticks " << Num(gPrev, "ticks") + ticks << "\nmoves " << Num(gPrev, "moves") + S.movesSeen
      << "\ntick " << s0world::Active()->view().now->tick << "\nplayerX " << TextFormat("%.9g", S.x)
      << "\npeakSpeed " << TextFormat("%.9g", S.fast) << "\nrssFirstMB " << TextFormat("%.1f", S.rssFirst)
      << "\nrssLastMB " << TextFormat("%.1f", S.rssLast) << "\norigin " << site.originX() << " " << site.originY()
      << "\nanchor " << TextFormat("%.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g", gAnchor.up.x, gAnchor.up.y, gAnchor.up.z,
                                   gAnchor.east.x, gAnchor.east.y, gAnchor.east.z, gAnchor.north.x, gAnchor.north.y, gAnchor.north.z, gAnchor.radius)
      << "\n";
    f.close();
    if (f) fs::rename(out / "carry.tmp", out / "carry.txt", ec); // last: a leg without it did not finish
    c.check("carry file written", f && !ec, out.string());
    c.note(TextFormat("chain after leg %d: %.2f sim min, %lld moves, peak %.2f m/s, RSS first/last minute %.0f/%.0f MB", Leg(),
                      (double)(Num(gPrev, "ticks") + ticks) / 2400.0, (long long)(Num(gPrev, "moves") + S.movesSeen), S.fast, S.rssFirst, S.rssLast));
}

// (#5655) Where the memory is, once per sim minute: resident by kind of mapping, the C heap (in use, free but kept),
// and the sizes of the things that could grow. Linux only beyond the RSS.
std::string Mappings() {
    std::map<std::string, double> mb;
#ifdef __linux__
    std::ifstream f("/proc/self/smaps");
    std::string line, kind = "anon";
    while (std::getline(f, line)) {
        if (line.compare(0, 4, "Rss:") == 0) { mb[kind] += atof(line.c_str() + 4) / 1024.0; continue; }
        const size_t dash = line.find('-'), space = line.find(' ');
        if (dash == std::string::npos || space == std::string::npos || dash > space) continue; // not a mapping's first line
        const size_t at = line.find_first_of("/[", space);
        const std::string name = at == std::string::npos ? "" : line.substr(at);
        kind = name.empty() ? "anon" : name == "[heap]" ? "heap" : name.compare(0, 5, "/dev/") == 0 ? "dev" :
               name.find(".so") != std::string::npos ? "libs" : name[0] == '[' ? "stack-etc" : "files";
    }
#endif
    std::string out;
    for (const auto& kv : mb) out += TextFormat(" %s %.0f", kv.first.c_str(), kv.second);
    return out;
}

std::string CHeap() {
#if defined(__GLIBC__) && __GLIBC_PREREQ(2, 33)
    const struct mallinfo2 m = mallinfo2(); // all arenas
    return TextFormat("in use %.0f MB (of it mmapped %.0f), free kept %.0f MB", (double)(m.uordblks + m.hblkhd) / 1048576.0,
                      (double)m.hblkhd / 1048576.0, (double)m.fordblks / 1048576.0);
#else
    return "n/a";
#endif
}

void MemNote(ScenarioCtx& c, int minute, double meanMB, const s0sites::Site* site) {
    const WorldStats& w = GetWorldStats();
    const ArenaStats a = TerrainArena_Stats();
    long long stored = 0;
    if (site) for (uint8_t v : site->storedColumns()) stored += v;
    c.note(TextFormat("mem minute %d: RSS %.0f MB (mean of the minute %.0f); mappings MB:%s; C heap %s; VRAM %.0f MB; nodes %d (cached %d, preload %d), arena %d/%d vertices %d/%d indices, water caches %.0f MB, world edits %d, s0 stored columns %lld, moves %d",
                      minute, Profiler_RssMB(), meanMB, Mappings().c_str(), CHeap().c_str(), Profiler_VramUsedMB(), w.nodes, w.cachedNodes,
                      w.preloadNodes, a.vertices, a.vertexCapacity, a.indices, a.indexCapacity, (double)w.waterCacheBytes / 1048576.0, w.edits,
                      stored, S.movesSeen));
}

// S0_SOAK_OLD=1: the same walk on the old water (no S0 site), for the memory comparison only.
bool Old() { return Env("S0_SOAK_OLD") == "1"; }

// The previous leg's save over this run's (scratch) save, then the game's own load.
bool LoadLeg(ScenarioCtx& c) {
    namespace fs = std::filesystem;
    const fs::path in = ChainDir() / ("leg" + std::to_string(Leg() - 1)), save = WorldSavePath();
    std::ifstream f(in / "carry.txt");
    std::string key, value;
    while (f >> key && std::getline(f >> std::ws, value)) gPrev[key] = value;
    if (!c.check("the previous leg's carry file is there", gPrev.count("water") && gPrev.count("anchor"), in.string())) return false;
    std::error_code ec;
    for (const char* part : kSaveParts) {
        const fs::path to = save.string() + part;
        fs::remove_all(to, ec);
        const fs::path from = in / (std::string("world.sav") + part);
        if (!ec && fs::exists(from)) fs::copy(from, to, fs::copy_options::recursive, ec);
    }
    if (!c.check("save copied from the previous leg", !ec, ec.message())) return false;
    s0world::Anchor a;
    if (!c.check("anchor in the carry", sscanf(gPrev["anchor"].c_str(), "%f %f %f %f %f %f %f %f %f %f", &a.up.x, &a.up.y, &a.up.z,
                 &a.east.x, &a.east.y, &a.east.z, &a.north.x, &a.north.y, &a.north.z, &a.radius) == 10)) return false;
    gAnchor = a;
    gHaveAnchor = true;
    S.fast = atof(gPrev["peakSpeed"].c_str());
    S.drained = Num(gPrev, "drained");
    S.x = (float)atof(gPrev["playerX"].c_str());
    S.pinned = true;
    const bool ok = c.check("load", LoadWorldSave(c.world), LastLoadError());
    s0world::SetSpeed(0);
    return ok;
}

void SetMaker() {
    s0world::SetMaker([](const Planetoid& body, const s0world::Anchor& a) -> s0world::Job {
        const auto pf = std::dynamic_pointer_cast<const PlanetField>(body.field);
        const float floor = a.radius + pf->elevation(a.up) - 5.0f;
        if (!gHaveAnchor) gAnchor = a; // first time only: At() is relative to this anchor
        gHaveAnchor = true;
        return [floor](s0world::Region& r, std::string&) {
            r.source = std::make_shared<Channel>();
            r.cfg.regionNx = r.cfg.regionNy = kRegion;
            r.cfg.layers = 16;
            r.floorRadius = floor;
            r.cfg.pinSwap = true; // the swap tick follows from the ticks, not from the build's wall time
            return true;
        };
    });
}

// The fastest water now: 2D columns and the 3D boxes' cells, as in world/s0-spot.
void Speeds(const swe::Hybrid& h) {
    for (int j = 0; j < h.g.ny(); ++j)
        for (int i = 0; i < h.g.nx(); ++i)
            if (h.g.depthUm(i, j) >= kWetUm) S.legFast = std::max(S.legFast, (double)h.g.speedMmS(i, j) * 1e-3);
    for (int b = 0; b < h.boxCount(); ++b) {
        const swe::Cells& cells = *h.cells(b);
        for (int k = 0; k < cells.nz(); ++k)
            for (int j = 0; j < cells.ny(); ++j)
                for (int i = 0; i < cells.nx(); ++i) {
                    if (cells.fillUm(i, j, k) < kWetUm) continue;
                    double v2 = 0.0;
                    for (int a = 0; a < 3; ++a) { const double v = (double)cells.velE9(i, j, k, a) * 1e-9; v2 += v * v; }
                    S.legFast = std::max(S.legFast, std::sqrt(v2));
                }
    }
    S.fast = std::max(S.fast, S.legFast);
}

} // namespace

SCENARIO("world/s0-window-soak") {
    s.tags = { "world", "water" };
    s.world = ScenarioWorld::Planet;
    if (!Old()) s.env = { { "RAYLIBGAME_WATER_S0", "1" } };
    s.record = false;
    if (Undrawn()) {
        s.env.push_back({ "RAYLIBGAME_SCENARIO_NO_RENDER", "1" });
        s.lod = 1.5f;
    }
    const char* soakEnv = getenv("S0_SOAK_MIN");
    const double soakMin = soakEnv ? atof(soakEnv) : 2.0;
    s.timeout = 600.0 + soakMin * 600.0;
    s.step("a source", 10.0, [](ScenarioCtx& c) {
        gHaveAnchor = false;
        S = State{};
        gPrev.clear();
        if (!Env("S0_SOAK_CHAIN").empty() && Env("S0_SOAK_LEG").empty()) {
            c.fail("S0_SOAK_CHAIN is set but S0_SOAK_LEG is not");
            return true;
        }
        // this leg's folder from an earlier run of the chain: a run that dies must not leave it for the next leg
        if (!Old() && !ChainDir().empty()) {
            std::error_code ec;
            std::filesystem::remove_all(ChainDir() / ("leg" + std::to_string(Leg())), ec);
            if (ec) c.fail("this leg's old save could not be removed: " + ec.message());
        }
        if (!Old()) SetMaker();
        return true;
    });
    if (Leg() > 1) {
        s.step("load the previous leg's save", 300.0, [](ScenarioCtx& c) {
            Pin(c);
            if (!WorldIdle() || c.t < 1.0) return false;
            if (!LoadLeg(c)) c.fail("the previous leg could not be loaded");
            return true;
        });
        s.step("the water after the load", 300.0, [](ScenarioCtx& c) {
            s0world::SetSpeed(0);
            if (Undrawn()) s0world::SetDrawn(true);
            Pin(c);
            c.waitingForWall("the S0 window after load");
            const s0world::World* w = s0world::Active();
            if (!w || !w->view().now) return false;
            c.check("no water tick ran after the load", (int64_t)w->view().now->tick == Num(gPrev, "tick"),
                    TextFormat("tick %lld, saved at %lld", (long long)w->view().now->tick, (long long)Num(gPrev, "tick")));
            s0world::Wait();
            const s0sites::Site& site = *w->site();
            const Stored t = Count(site);
            c.note("after the load: " + Line(site, t));
            c.check("water after the load equals water at the save", t.um == Num(gPrev, "water"),
                    TextFormat("%lld um now, %lld um at the save", (long long)t.um, (long long)Num(gPrev, "water")));
            const uint64_t was = strtoull(gPrev["hash"].c_str(), nullptr, 10);
            c.check("every column's water as at the save", t.columns == Num(gPrev, "columns") && t.hash == was,
                    TextFormat("%lld columns %016llx now, %lld columns %016llx at the save", (long long)t.columns, (unsigned long long)t.hash,
                               (long long)Num(gPrev, "columns"), (unsigned long long)was));
            c.check("sources and drains as at the save", t.ioUm == Num(gPrev, "io"), std::to_string(t.ioUm));
            c.check("sources as at the save", site.ledger().sourced == Num(gPrev, "sourced"), std::to_string(site.ledger().sourced));
            CheckWater(c, "after the load", site, t);
            c.check("the room's parts as at the save", RoomParts(c) == gPrev["roomParts"], RoomParts(c) + ", saved " + gPrev["roomParts"]);
            c.check("the room's columns as at the save", RoomColumns(site) == gPrev["roomColumns"], RoomColumns(site) + ", saved " + gPrev["roomColumns"]);
            CheckRoom(c, "after the load", site);
            c.note(TextFormat("site saved hash %s the save's (columns the save leaves out are not in it until a move regenerates them)",
                              site.savedHash() == strtoull(gPrev["savedHash"].c_str(), nullptr, 10) ? "equals" : "differs from"));
            return true; // still at speed 0: the soak's first frame does its work at this tick, then the water runs
        });
    }
    if (Leg() == 1) s.step("the window settles", 200.0, [](ScenarioCtx& c) {
        Pin(c);
        if (Old()) {
            if (!WorldIdle() || c.t < 5.0) return false;
            gAnchor = s0world::AnchorAt(c.body->toLocalD(player.position).toFloat(), c.field->radius);
            return true;
        }
        // no-render: nothing marks the window drawn; as the drawing legs, the old water under it is still handed over
        if (Undrawn()) s0world::SetDrawn(true);
        const s0world::World* w = s0world::Active();
        return w && w->view().now && w->view().now->tick >= 200;
    });
    if (Leg() == 1 && !Old()) {
        s.step("a room in the channel", 300.0, [](ScenarioCtx& c) {
            Pin(c);
            s0world::Wait();
            const s0world::World* w = s0world::Active();
            const s0sites::Site* site = w ? w->site() : nullptr;
            if (!site || !w->view().now) return false;
            if (!S.roomParts) {
                if ((int64_t)w->view().now->tick < kRoomBuildTick) return false;
                if (!BuildRoom(c)) c.fail("the room could not be built");
                return S.roomParts == 0;
            }
            c.waitingFor("the room's blocks in the water");
            if (S.roomTick < 0) {
                // a room that never stands goes on, for CheckRoom to fail with numbers
                if ((int64_t)w->view().now->tick < kRoomTakeTick) return false;
                int64_t took = 0; // what the walls closed in
                s0world::ForSave([&](uint64_t, s0sites::Site& v) {
                    for (int j = 1; j < kRoomN - 1; ++j)
                        for (int i = 1; i < kRoomN - 1; ++i) took += std::max<int64_t>(0, v.takeUm(kMid + kRoomX + i, kMid + kRoomY + j, INT32_MAX));
                });
                S.drained += took;
                S.roomTick = w->view().now->tick;
                c.note(TextFormat("room built: %d blocks, %lld um taken from inside at tick %lld", S.roomParts, (long long)took, (long long)w->view().now->tick));
                return false;
            }
            if (w->view().now->tick - S.roomTick < 400) return false; // 10 s of water round it
            CheckRoom(c, "when built", *site);
            return true;
        });
    }
    s.step("the moving-window soak", 1e9, [soakMin](ScenarioCtx& c) {
        const s0sites::Site* site = nullptr;
        int64_t tick = (int64_t)(SimTime() * 40.0); // old water: sim time in S0's ticks
        if (!Old()) {
            s0world::Wait();
            const s0world::World* w = s0world::Active();
            site = w ? w->site() : nullptr;
            if (!w || !w->view().now || !site || !site->window()) return false;
            tick = w->view().now->tick;
        }
        if (!S.started && Leg() == 1 && !Old() && tick < kSoakTick) { Pin(c); return false; }
        if (!S.started) {
            S.started = true; S.startTick = tick; S.lastMoveTick = tick; S.lastActualMoveTick = tick;
            S.segStart = tick; S.lastTick = tick;
            if (!S.pinned) {
                const Vector3 feet = c.body->toLocalD(player.position).toFloat();
                S.x = Vector3DotProduct(Vector3Normalize(feet), gAnchor.east) * (float)c.field->radius;
                S.pinned = true;
            }
            if (site) { S.lastMoves = site->moves(); S.lastOriginX = site->originX(); S.lastOriginY = site->originY(); }
            if (site) { S.sourcedAtStart = site->ledger().sourced; S.drainTick = tick; }
            MemNote(c, 0, Profiler_RssMB(), site);
            if (site) StateNote(c, "soak start", *site, tick);
        }
        Pin(c);
        S.maxTickStep = std::max(S.maxTickStep, tick - S.lastTick);
        S.lastTick = tick;
        if (site && S.shotFrames > 0) { // the control's picture (#5655): the camera over a wet bank, then one shot
            const float x = (float)(S.shotX - kMid) + 0.5f, y = (float)(S.shotY - kMid) + 0.5f;
            c.camera(OverBank(c, x - 4.0f, y - 4.0f, 1.7f), OverBank(c, x, y, 0.0f), gAnchor.up);
            if (++S.shotFrames < 600) return false;
            c.shot("wet-bank", 100.0);
            s0world::SetMaker(nullptr);
            return true;
        }
        const int64_t boundary = Control() ? (int64_t)(atof(Env("S0_SOAK_CONTROL_LEG_MIN", "8").c_str()) * 2400.0) : 0;
        const int64_t want = std::max<int64_t>(1600, (int64_t)(soakMin * 2400.0));
        if (site && boundary > 0 && !S.boundaryDone && tick - S.startTick >= boundary) {
            // as leg 1's end and leg 2's start: the schedule from here, and the source (not saved) added again
            S.boundaryDone = true;
            S.segStart = tick; S.nextWalk = kWalkFirst;
            if (S.source >= 0) s0world::RemoveSource(S.source);
            S.source = -1;
            StateNote(c, "control: the leg boundary, no save and no load", *site, tick);
            MotionNote(c, "at the leg boundary", *site);
        }
        if (site) { MoveWater(c, *site, tick); Speeds(*site->window()); BankWatch(c, *site, tick); s0world::SetSpeed(1); }
        // wall-clock: the GPU job's cap; the control ends itself with its summary before that
        const bool outOfWall = Control() && GetTime() > atof(Env("S0_SOAK_WALL_S", "1650").c_str()) && !S.pending;
        if (outOfWall) c.note("control: out of wall time, ending early");
        const double rss = Profiler_RssMB(); // means over the leg's first and last minute
        if (tick - S.startTick < 2400) S.rssFirst += (rss - S.rssFirst) / (double)++S.nFirst;
        if (tick - S.startTick >= want - 2400) S.rssLast += (rss - S.rssLast) / (double)++S.nLast;
        S.minuteSum += rss; ++S.minuteN;
        if (tick - S.startTick >= (int64_t)(S.minute + 1) * 2400) {
            ++S.minute;
            MemNote(c, S.minute, S.minuteSum / (double)S.minuteN, site);
            S.minuteSum = 0.0; S.minuteN = 0;
        }
        if (site && (site->moves() != S.lastMoves || site->originX() != S.lastOriginX || site->originY() != S.lastOriginY)) {
            const bool wasPending = S.pending;
            const int prevX = S.lastOriginX, prevY = S.lastOriginY;
            S.movesSeen += std::max(1, site->moves() - S.lastMoves);
            S.lastMoves = site->moves(); S.lastOriginX = site->originX(); S.lastOriginY = site->originY();
            S.pending = false; S.lastMoveTick = tick;
            S.moveTick = tick; S.moveFromX = prevX; S.moveFromY = prevY;
            S.maxGapTicks = std::max(S.maxGapTicks, tick - S.lastActualMoveTick);
            S.lastActualMoveTick = tick;
            const std::string head = TextFormat("move %d (of this leg %d%s)", (int)Num(gPrev, "moves") + S.movesSeen, S.movesSeen, wasPending ? "" : ", unrequested");
            c.note(head + TextFormat(": origin=(%d,%d) from (%d,%d), mass error %lld um, worst move error %lld um", site->originX(), site->originY(), prevX, prevY,
                                     (long long)site->massErrorUm(), (long long)site->worstMoveErrorUm()));
            StripNote(c, head, *site);
            StateNote(c, head, *site, tick);
            c.check("mass exact after a move", site->massErrorUm() == 0, std::to_string(site->massErrorUm()));
            c.check("no move lost mass", site->worstMoveErrorUm() == 0, std::to_string(site->worstMoveErrorUm()));
            c.check("no velocity spike", S.fast < 20.0, std::to_string(S.fast));
            CheckWater(c, "after a move", *site, Count(*site));
            CheckRoom(c, "after a move", *site);
            c.note(TextFormat("moving water: sourced %lld um, drained %lld um, this leg's fastest %.2f m/s, gutter mouth %lld um at up to %.2f m/s, boxes %d",
                              (long long)(site->ledger().sourced - S.sourcedAtStart), (long long)S.legDrained, S.legFast, (long long)S.mouthUm, S.mouthFast, S.boxes));
        }
        const int64_t rel = tick - S.segStart;
        const int64_t segLen = boundary > 0 ? (S.boundaryDone ? want - boundary : boundary) : want;
        if (rel >= S.nextWalk && rel + 800 <= segLen) {
            const float destX = (site ? site->originX() < 464 : S.movesSeen % 2 == 0) ? 160.5f : 0.5f;
            c.note(TextFormat("walk at abs tick %lld (segment %lld, due %lld) to x=%.1f from x=%.1f", (long long)tick, (long long)rel,
                              (long long)S.nextWalk, (double)destX, (double)S.x));
            S.nextWalk += kWalkPeriod;
            S.x = destX;
            Pin(c);
            if (site) {
                S.pending = true;
                S.pendingOrigin = site->originX();
                BookStrip(*site, std::clamp(kMid + (int)destX - 128 + 8, 0, kRegion - 256) / 16 * 16, site->originY());
            } else ++S.movesSeen;
            S.lastMoveTick = tick;
        }
        if (site && !S.gapReported && tick - S.startTick > 4800 && tick - S.lastActualMoveTick > 4800) {
            S.gapReported = true;
            c.check("no gap over 2 sim minutes without a move", false,
                    TextFormat("%lld ticks since the last move, %lld ticks since the start", (long long)(tick - S.lastActualMoveTick), (long long)(tick - S.startTick)));
        }
        if (site && S.pending && tick - S.lastMoveTick > 800) {
            const char* diag = TextFormat("move timeout after %lld ticks: building=%d lastSettleTicks=%d unsteadyBuilds=%d staleBuilds=%d moves=%d origin=(%d,%d) pendingOrigin=%d (steady/late/badX/badY/pending target: no accessor)",
                                          (long long)(tick - S.lastMoveTick), (int)site->building(), site->lastSettleTicks(),
                                          site->unsteadyBuilds(), site->staleBuilds(), site->moves(), site->originX(), site->originY(), S.pendingOrigin);
            c.note(diag);
            c.check("a move completes", false, diag);
            S.pending = false;
        }
        if (tick - S.startTick >= want || outOfWall) {
#ifdef __GLIBC__
            malloc_trim(0); // what of the resident memory was only free heap kept by the allocator
#endif
            c.note(TextFormat("mem after malloc_trim: RSS %.0f MB; mappings MB:%s; C heap %s", Profiler_RssMB(), Mappings().c_str(), CHeap().c_str()));
            if (Old()) {
                c.metric("RSS, first minute", S.rssFirst, "MB");
                c.metric("RSS, last minute", S.rssLast, "MB");
                c.check("walked", S.movesSeen >= 2, std::to_string(S.movesSeen));
                return true;
            }
            c.check("at least two moves", S.movesSeen >= 2, std::to_string(S.movesSeen));
            c.check("at least 0.5 moves per sim minute", (int64_t)S.movesSeen * 4800 >= tick - S.startTick,
                    TextFormat("%d moves in %lld ticks", S.movesSeen, (long long)(tick - S.startTick)));
            c.check("no gap over 2 sim minutes without a move", S.maxGapTicks <= 4800 && tick - S.lastActualMoveTick <= 4800,
                    TextFormat("worst gap %lld ticks, %lld ticks since the last move", (long long)S.maxGapTicks, (long long)(tick - S.lastActualMoveTick)));
            c.check("mass exact at the end", site->massErrorUm() == 0, std::to_string(site->massErrorUm()));
            c.check("no move lost mass at the end", site->worstMoveErrorUm() == 0, std::to_string(site->worstMoveErrorUm()));
            c.check("no velocity spike at the end", S.fast < 20.0, std::to_string(S.fast));
            c.check("no move pending at the end", !S.pending);
            c.check("every water tick was seen", S.maxTickStep <= 1, std::to_string(S.maxTickStep));
            c.check("the player did not die", survival.deaths == 0, std::to_string(survival.deaths));
            StateNote(c, "leg end", *site, tick);
            c.metric("sim minutes run", (float)((double)(tick - S.startTick) / 2400.0), "min");
            c.metric("window moves", (float)S.movesSeen);
            c.metric("fastest water (m/s)", (float)S.fast, "m/s");
            c.metric("RSS, first minute", S.rssFirst, "MB");
            c.metric("RSS, last minute", S.rssLast, "MB");
            const double memBound = atof(Env("S0_SOAK_MEM_MB", "512").c_str());
            if (soakMin >= 2.0) c.check("memory growth, first to last minute", S.rssLast - S.rssFirst <= memBound,
                                        TextFormat("%.0f MB to %.0f MB, bound +%.0f MB", S.rssFirst, S.rssLast, memBound));
            const Stored t = Count(*site);
            CheckWater(c, "at the leg's end", *site, t);
            CheckRoom(c, "at the leg's end", *site);
            const int64_t sourced = site->ledger().sourced - S.sourcedAtStart;
            c.note(TextFormat("moving water this leg: sourced %lld um, drained %lld um, fastest %.2f m/s, gutter mouth %lld um at up to %.2f m/s, boxes %d",
                              (long long)sourced, (long long)S.legDrained, S.legFast, (long long)S.mouthUm, S.mouthFast, S.boxes));
            c.check("the source ran this leg", sourced > 0, std::to_string(sourced));
            c.check("the drain ran this leg", S.legDrained > 0, std::to_string(S.legDrained));
            c.check("water moved this leg", S.legFast >= kFlowMs, std::to_string(S.legFast));
            c.check("the stream reached the fall", S.mouthFast >= kFlowMs,
                    TextFormat("%.2f m/s at the gutter's mouth once %lld um were sourced (this leg sourced %lld)", S.mouthFast,
                               (long long)kFallSourcedUm, (long long)sourced));
            c.metric("sourced this leg", (float)((double)sourced * 1e-6), "m^3");
            c.metric("drained this leg", (float)((double)S.legDrained * 1e-6), "m^3");
            c.metric("this leg's fastest water (m/s)", (float)S.legFast, "m/s");
            if (!ChainDir().empty()) SaveLeg(c, tick - S.startTick);
            if (Control()) {
                c.note("control end: " + Phase(c, *site, tick));
                MotionNote(c, "at the end", *site);
                double best = 1e18; // the loaded wet bank column nearest the player
                const Vector3 feet = c.body->toLocalD(player.position).toFloat();
                const float px = Vector3DotProduct(Vector3Normalize(feet), gAnchor.east) * (float)c.field->radius;
                for (const auto& w : t.wetBank) {
                    const double d = std::hypot((double)(w[0] - kMid) - px, (double)(w[1] - kMid));
                    if (site->loaded((int)w[0], (int)w[1]) && d < best) { best = d; S.shotX = (int)w[0]; S.shotY = (int)w[1]; }
                }
                if (best < 1e18) {
                    c.note(TextFormat("picture: wet bank column (%d,%d)", S.shotX - kMid, S.shotY - kMid));
                    gNoRender = false;
                    S.shotFrames = 1;
                    return false;
                }
            }
            s0world::SetMaker(nullptr);
            return true;
        }
        return false;
    });
}
