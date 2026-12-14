#include "fluidkernel.h"
#include "jobsystem.h"
#include "world.h"
#include "utils/cputhreads.h"
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <thread>

// A line-by-line port of resources/compute/fluid_step.comp (#654). Comments on the rules live there.
namespace FluidKernel {

constexpr float kMatchPlan = 3.0f; // column pairs planning fewer units a substep carry only the momentum they moved (#855)
constexpr int kCarryOne = 16384; // #2762: one fill unit in the carry's fixed point (2^14)
static const bool advectQ = EnvFlag("FLUID_ADVECT_Q"); // #680 A/B: the discharge blend (colPair)
static const bool quarter = EnvFlag("FLUID_COL_QUARTER"); // #680 A/B: the old quarter limit (colPair)

void Grid::resize(int slots) {
    a.assign((size_t)slots * 4096, 0u); b.assign((size_t)slots * 4096, 0u);
    faceP.assign((size_t)slots * 4096, Vec4{}); faceN.assign((size_t)slots * 4096 * 2, Vec4{});
    nbr.assign((size_t)slots * 6, -1); processed.assign(slots, 0); flags.assign(slots, 0u); delta.assign((size_t)slots * 4096, 0); sinkOut.assign(slots, 0u);
    dem.assign((size_t)slots * 4096, 0u); cap.assign((size_t)slots * 4096, 0u);
    pairCode.assign((size_t)slots * 4096 * 4, (uint16_t)0);
    carry.assign((size_t)slots * 4096 * 4, (int16_t)0);
    pr.assign((size_t)slots * 4096, 0); prN.assign((size_t)slots * 4096, 0);
    gmask.assign((size_t)slots * 6, 0u); gon.assign(slots, ~0ull); groupsFull = true;
    gRoot.assign(slots, 1.0f);
    watchOf.assign(slots, -1); flux.clear();
}

namespace {

constexpr uint32_t SOLID = 1u, SOURCE = 2u, DUG = 8u, SINK = 16u;
constexpr float G = 9.81f;
bool gApplyFast = true; // (#747) apply early-outs; RAYLIBGAME_FLUID_APPLY_FAST=0 restores the old path
bool gFlagFixup = false; // (#747 cheap win 3) flag fix-up split; RAYLIBGAME_FLUID_FLAG_FIXUP=1 turns it on
bool gFallVec = false; // (#747) branch-free downFlux in the fall pass; RAYLIBGAME_FLUID_FALL_VEC=1 turns it on (default off)
bool gPressOpen = false; // (#747) open-water head shortcut; RAYLIBGAME_FLUID_PRESSURE_OPEN=1 turns it on (default off)
inline uint32_t F(uint32_t c) { return c & 255u; }
inline uint32_t FL(uint32_t c) { return (c >> 8) & 255u; }
inline uint32_t TG(uint32_t c) { return (c >> 16) & 255u; }
inline uint32_t KIND(uint32_t c) { return (FL(c) >> 5) & 7u; }
inline uint32_t SH(uint32_t c) { return c >> 24; }
inline uint32_t CAP(uint32_t c) { return 255u - SH(c); }
inline uint32_t Pack(uint32_t f, uint32_t fl, uint32_t c) { return (f & 255u) | ((fl & 255u) << 8) | (c & 0xFFFF0000u); }
inline float Sign(float v) { return v > 0.0f ? 1.0f : v < 0.0f ? -1.0f : 0.0f; }
// A float rounded through IEEE half precision (nearest even), as the shader stores its face flows (#675: packHalf2x16).
inline float H(float f) {
    if (std::fabs(f) < 6.103515625e-05f) return std::nearbyint(f * 16777216.0f) / 16777216.0f; // half subnormals: 2^-24 steps
    if (std::fabs(f) > 65504.0f) return std::copysign(INFINITY, f);
    uint32_t x; std::memcpy(&x, &f, 4);
    x += 0x0FFFu + ((x >> 13) & 1u); x &= ~0x1FFFu; // 23 -> 10 mantissa bits
    std::memcpy(&f, &x, 4);
    return f;
}
inline Vec4 H(Vec4 v) { return { H(v.x), H(v.y), H(v.z), H(v.w) }; }

// (#747 cheap win 3) Flag fix-up split: entry (local << 3) | tag; tag 0 = changed (g.flags |= 1u), 1 = wet
// (markWet's gmask bit), 2 + face = wake edge (g.flags |= 1u << (1 + face)). One thread per slot (RunPass's
// i += parts split), so thread_local is race-free.
thread_local std::vector<uint16_t> tFlagFixup;
inline void pushFlagFixup(int local, int tag) { tFlagFixup.push_back((uint16_t)((local << 3) | (uint32_t)tag)); }
void FlushFlagFixup(Grid& g, int slot) {
    for (const uint16_t e : tFlagFixup) {
        const int local = e >> 3, tag = e & 7;
        if (tag == 0) g.flags[slot] |= 1u;
        else if (tag == 1) g.gmask[(size_t)slot * 6 + g.gcur * 2 + (local >> 11)] |= 1u << ((local >> 6) & 31);
        else g.flags[slot] |= 1u << (1 + (tag - 2));
    }
    tFlagFixup.clear();
}

struct Pass {
    Grid& g;
    const Params& p;
    int pass;
    const uint32_t* inC;
    uint32_t* outC;

    int neighbour(int slot, int x, int y, int z, int dx, int dy, int dz, bool& processed, int& face) const {
        x += dx; y += dy; z += dz;
        face = -1;
        if (x < 0) { face = 0; x += 16; } else if (x >= 16) { face = 1; x -= 16; }
        else if (y < 0) { face = 2; y += 16; } else if (y >= 16) { face = 3; y -= 16; }
        else if (z < 0) { face = 4; z += 16; } else if (z >= 16) { face = 5; z -= 16; }
        int s = slot;
        if (face >= 0) { s = g.nbr[(size_t)slot * 6 + face]; if (s < 0) { processed = false; return -1; } }
        processed = g.processed[s] != 0;
        return s * 4096 + x + 16 * y + 256 * z;
    }
    static void cellPos(int gi, int& slot, int& x, int& y, int& z) {
        slot = gi / 4096; const int l = gi % 4096;
        x = l % 16; y = (l / 16) % 16; z = l / 256;
    }
    uint32_t readCell(int gi, bool processed) const { return (pass >= 1 && !processed) ? outC[gi] : inC[gi]; }
    // G on this cell's body (#1942): G k k, k = the slot's gravity root (1 on Terra: G itself).
    float gAt(int gi) const { const float r = g.gRoot[(size_t)gi / 4096]; return G * (r * r); }

    static uint32_t downFlux(uint32_t u, uint32_t l, bool lProc, bool lExists) {
        if (!lExists || !lProc) return 0u;
        if ((FL(u) & SOLID) || (FL(l) & SOLID)) return 0u;
        if ((FL(l) & (SOURCE | SINK)) == SOURCE) return 0u;
        if ((FL(u) & SOURCE) && !(FL(l) & DUG)) return 0u;
        if (F(l) > 0u && F(u) > 0u && KIND(l) != KIND(u)) return 0u;
        return std::min(F(u), CAP(l) > F(l) ? CAP(l) - F(l) : 0u);
    }
    // (#747) Branch-free twin of downFlux: same integer arithmetic, masks instead of early returns.
    static uint32_t downFluxVec(uint32_t u, uint32_t l, bool lProc, bool lExists) {
        const uint32_t fu = F(u), fl = F(l), capl = CAP(l);
        const uint32_t cand = std::min(fu, capl > fl ? capl - fl : 0u);
        const int blocked = (!lExists) | (!lProc)
            | (((FL(u) | FL(l)) & SOLID) != 0)
            | (((FL(l) & (SOURCE | SINK)) == SOURCE) ? 1 : 0)
            | ((((FL(u) & SOURCE) != 0) & ((FL(l) & DUG) == 0)) ? 1 : 0)
            | ((fl > 0u) & (fu > 0u) & (KIND(l) != KIND(u)) ? 1 : 0);
        return blocked ? 0u : cand;
    }
    // ---- The pressure pass (#1168), run in the vertical pass (0) from A and the last substep's heads (g.pr). ----
    // A neighbour's head: its last substep's if its slot runs this tick; a read-only ring slot (a sleeping brick) holds the
    // heads it went to sleep with (the host copies every slot's); with none stored, its own surface.
    // (#2037) A head carries kConfined when real confinement (a capped cell's sideways head) stands behind it. In open water a
    // full cell's head comes only from the cell above, and the one-substep-old heads the pass reads then show a false excess
    // wherever a surface drains sideways: the push and the fall hold-back acted on that lag, more on Terra (faster surface
    // drop) than on Luna, so Terra's dam break ran 0.60 of Luna's scaled flow instead of ~0.41. Only a marked head pushes
    // water up or holds a fall back. The mark rides with the head: it passes through full cells above and below.
    static constexpr int32_t kConfined = 1 << 30;
    static int32_t headValue(int32_t pr) { return pr & ~kConfined; }
    int32_t headPrev(int gi, bool proc) const {
        const uint32_t c = inC[gi];
        if (proc || g.pr[gi] > 0) return headValue(g.pr[gi]);
        return F(c) >= CAP(c) ? 255 : (int32_t)(SH(c) + F(c));
    }
    bool confinedPrev(int gi, bool proc) const { return (proc || g.pr[gi] > 0) && (g.pr[gi] & kConfined) != 0; }
    // This cell's head now: a part-filled cell's is its surface; a full one's is the highest of its own surface, the cell
    // above's head + a row, a side neighbour's - 1 and the cell below's - a row - 1. Every loop of neighbours passes a side
    // or an upward step, so a head with no surface behind it decays a unit a step instead of circulating; the cost is a
    // unit (~1 mm) per cell of path.
    // A cell under solid (a tunnel's or a pipe's top row): where water is confined. Heads cross sideways only into or out of
    // such a cell (see headNow).
    bool capped(int gi) const {
        int s, x, y, z;
        cellPos(gi, s, x, y, z);
        bool pa; int fa;
        const int ga = neighbour(s, x, y, z, 0, 0, 1, pa, fa);
        return ga >= 0 && (FL(inC[ga]) & SOLID);
    }
    int32_t headNow(int slot, int x, int y, int z, uint32_t c) const {
        if ((FL(c) & SOLID) || F(c) == 0u) return 0;
        if (F(c) < CAP(c)) return (int32_t)(SH(c) + F(c));
        const uint32_t kind = KIND(c);
        int32_t h = 255, hc = INT32_MIN / 2; // h: the open maximum (unmarked sources), hc: the confined one
        const bool meCapped = capped(slot * 4096 + x + 16 * y + 256 * z);
        auto take = [&](int32_t v, bool marked) { (marked ? hc : h) = std::max(marked ? hc : h, v); };
        int gnOf[6]; bool pnOf[6]; int faceOf[6]; // (#747) Bit-identical reuse: neighbour() is pure, so the wake loop reads the head loop's lookups instead of refetching them.
        for (int k = 0; k < 6; ++k) {
            const int dx = k == 0 ? -1 : k == 1 ? 1 : 0, dy = k == 2 ? -1 : k == 3 ? 1 : 0, dz = k == 4 ? -1 : k == 5 ? 1 : 0;
            gnOf[k] = neighbour(slot, x, y, z, dx, dy, dz, pnOf[k], faceOf[k]);
            const int gn = gnOf[k];
            if (gn < 0 || !sameWater(inC[gn], kind)) continue;
            const int32_t hn = headPrev(gn, pnOf[k]);
            if (dz > 0) take(hn + 255, confinedPrev(gn, pnOf[k]));
            else if (dz < 0) { if (F(inC[gn]) >= CAP(inC[gn])) take(hn - 256, confinedPrev(gn, pnOf[k])); }
            // Sideways only through confined water: into or out of a capped cell. Between two open cells (a channel, a pond)
            // the ordinary flow levels the water; a head carried along an open channel at 1 unit a cell, while its bed drops
            // a row at a time, pushed water up and held falls in moving streams (the leak drained slow, a spring's trench
            // carried 0.42 of its 1 m^3/s, a flow never slept: runner 44914459334 with the pass on).
            else if (meCapped || capped(gn)) take(hn - 1, true);
        }
        const bool confined = hc > h; // strictly higher: a tie is open water's own head
        h = std::max(h, hc);
        // A sleeping neighbour (a ring slot) whose stored head this one would raise is asked to wake (a face request, as the
        // column pairs ask): resting water used to sleep before the pressure crossed it, and a covered tunnel never passed it.
        for (int k = 0; k < 6; ++k) {
            const int dx = k == 0 ? -1 : k == 1 ? 1 : 0, dy = k == 2 ? -1 : k == 3 ? 1 : 0, dz = k == 4 ? -1 : k == 5 ? 1 : 0;
            const int gn = gnOf[k];
            if (gn < 0 || pnOf[k] || !sameWater(inC[gn], kind)) continue;
            if (dz == 0 && !meCapped && !capped(gn)) continue; // (no sideways head between open cells)
            const bool nFull = F(inC[gn]) >= CAP(inC[gn]);
            const int32_t want = dz > 0 ? h - 256 : dz < 0 ? h + 255 : h - 1; // what this cell would give it
            if (nFull && want > headPrev(gn, false) + p.wakeUnits) g.flags[slot] |= 1u << (1 + faceOf[k]);
        }
        return confined ? (h | kConfined) : h;
    }
    // (#747) A full cell whose column above holds no solid is open water: its head is just its depth, 255 per
    // full cell up to the surface. INT32_MIN means "not open" (a solid above, or not a full cell): the caller
    // runs headNow. A pure function of the sim state (g.a, g.pr, g.processed, g.nbr).
    int32_t headOpen(int slot, int x, int y, int z, uint32_t c) const {
        if ((FL(c) & SOLID) || F(c) == 0u || F(c) < CAP(c)) return INT32_MIN;
        const uint32_t kind = KIND(c);
        int32_t h = 255; // the cell's own surface, as headNow starts
        int s = slot, zz = z, gi = slot * 4096 + x + 16 * y + 256 * z;
        for (;;) {
            bool proc = g.processed[s] != 0;
            int ga = gi + 256;
            if (zz == 15) {
                int face;
                ga = neighbour(s, x, y, 15, 0, 0, 1, proc, face);
                if (ga < 0) return h; // open to the brick ceiling
                cellPos(ga, s, x, y, zz);
            }
            const uint32_t a = inC[ga];
            if (FL(a) & SOLID) return INT32_MIN; // a ceiling above: not open water
            if (!sameWater(a, kind)) return h;   // air or another fluid: the surface ends here
            if (F(a) < CAP(a)) return h + headPrev(ga, g.processed[s] != 0 && g.pr[ga] > 0); // a part-filled cell tops the column at its surface
            h += 255; gi = ga; ++zz;
        }
    }
    // Units a full cell gc pushes up into the cell over it this substep: half the excess of its head over that cell's
    // surface (from gc's bottom), at most that cell's room after what falls into it from above, and what gc keeps after its
    // own fall. The giver and the taker both call this with gc, from the same A and heads: the same number, no atomics.
    int upMove(int gc) const {
        if (!p.pressure) return 0;
        const uint32_t c = inC[gc];
        if ((FL(c) & SOLID) || F(c) == 0u || F(c) < CAP(c)) return 0;
        int s, x, y, z;
        cellPos(gc, s, x, y, z);
        bool pa, pb; int fa, fb;
        const int ga = neighbour(s, x, y, z, 0, 0, 1, pa, fa);
        if (ga < 0 || !pa) return 0;
        const uint32_t a = inC[ga];
        if (FL(a) & SOLID) return 0;
        if (F(a) > 0u && (KIND(a) != KIND(c) || F(a) >= CAP(a))) return 0;
        if ((FL(a) & (SOURCE | SINK)) == SOURCE) return 0;
        if ((FL(c) & SOURCE) && !(FL(a) & DUG)) return 0;
        if (!(g.pr[gc] & kConfined)) return 0; // open water's head is no pressure (#2037)
        const int excess = headValue(g.pr[gc]) - (255 + (int)(SH(a) + F(a)));
        if (excess < 4) return 0; // (the settle tolerance: a few mm, as wakeUnits)
        int as, ax, ay, az;
        cellPos(ga, as, ax, ay, az);
        bool paa; int faa;
        const int gaa = neighbour(as, ax, ay, az, 0, 0, 1, paa, faa);
        const int fallIn = gaa >= 0 ? (int)(fall(inC[gaa], ga, a, true, true) * (uint32_t)paa) : 0; // as the vertical pass's inF
        const int room = (int)CAP(a) - (int)F(a) - fallIn;
        const int gb = neighbour(s, x, y, z, 0, 0, -1, pb, fb);
        const int keep = (int)F(c) - (int)fall(c, gb, gb >= 0 ? inC[gb] : 0u, pb, gb >= 0); // as the vertical pass's outF
        // At most kPushMax a substep: the giver stays nearly full and is refilled from below the next substep, so the column
        // rises as a whole (a whole cell lifted at once left a hole under it, and the lifted water fell straight back).
        return std::max(0, std::min({ excess / 2, room, keep, kPushMax }));
    }
    static constexpr int kPushMax = 32; // fill units (1/8 of a row) a substep
    // The vertical pass's fall (downFlux), except into a cell held up by pressure (#1168): water does not fall into a cell
    // whose head stands at or above its own surface (measured from that cell's bottom). The push and the fall cancelled
    // otherwise: what a full cell lifted fell back into it the next substep, and the column never rose.
    uint32_t fall(uint32_t u, int gl, uint32_t l, bool lProc, bool lExists) const {
        const uint32_t f = gFallVec ? downFluxVec(u, l, lProc, lExists) : downFlux(u, l, lProc, lExists);
        if (f == 0u || !p.pressure || gl < 0) return f;
        return (g.pr[gl] & kConfined) && headValue(g.pr[gl]) >= 255 + (int32_t)(SH(u) + F(u)) ? 0u : f;
    }
    bool rests(int slot, int x, int y, int z, uint32_t c) const {
        bool proc; int face;
        const int gi = neighbour(slot, x, y, z, 0, 0, -1, proc, face);
        if (gi < 0) return false;
        const uint32_t b = readCell(gi, proc);
        if (FL(b) & SOLID) return true;
        return F(b) >= CAP(b) || (F(b) > 0u && KIND(b) != KIND(c));
    }
    bool onGround(int slot, int x, int y, int z) const {
        bool proc; int face;
        const int gi = neighbour(slot, x, y, z, 0, 0, -1, proc, face);
        return gi >= 0 && (FL(readCell(gi, proc)) & SOLID);
    }
    uint32_t kindFor(int slot, int x, int y, int z) const {
        uint32_t best = 0u, kind = 0u;
        for (int k = 0; k < 4; ++k) {
            const int dx = k == 0 ? -1 : k == 1 ? 1 : 0, dy = k == 2 ? -1 : k == 3 ? 1 : 0;
            bool proc; int face;
            const int gi = neighbour(slot, x, y, z, dx, dy, 0, proc, face);
            if (gi < 0) continue;
            const uint32_t c = readCell(gi, proc);
            if ((FL(c) & SOLID) || F(c) <= best) continue;
            best = F(c); kind = KIND(c);
        }
        return kind;
    }
    // The column flow's version (#3437 / #2762 carry): a pair's taker can lie a row above or below its giver (a dry floor higher
    // than the giver's bed), so no side neighbour at the taker's own row may hold the water. Then the rows above and below
    // the side neighbours are asked (the lava puddle's cell turned water in ViscousKindKeepsItsVolumeUnderColumnFlow once the
    // carry let thin pairs move). Same-row neighbours win, as in kindFor.
    uint32_t kindForColumn(int slot, int x, int y, int z) const {
        uint32_t best = 0u, kind = 0u;
        for (int pass = 0; pass < 3 && best == 0u; ++pass) { // same row, then below, then above
            for (int k = 0; k < 4; ++k) {
                const int dx = k == 0 ? -1 : k == 1 ? 1 : 0, dy = k == 2 ? -1 : k == 3 ? 1 : 0;
                bool proc; int face;
                int gi = neighbour(slot, x, y, z, dx, dy, 0, proc, face);
                if (gi >= 0 && pass > 0) gi = stepZ(gi, pass == 1 ? -1 : 1, proc);
                if (gi < 0) continue;
                const uint32_t c = readCell(gi, proc);
                if ((FL(c) & SOLID) || F(c) <= best) continue;
                best = F(c); kind = KIND(c);
            }
        }
        return kind;
    }
    static bool sameWater(uint32_t c, uint32_t kind) { return !(FL(c) & SOLID) && F(c) > 0u && KIND(c) == kind; }
    int headOf(int gi, uint32_t c) const {
        int h = (int)(SH(c) + F(c));
        if (F(c) < CAP(c) || F(c) == 0u) return h;
        const uint32_t kind = KIND(c);
        int s, x, y, z;
        cellPos(gi, s, x, y, z);
        for (int k = 0; k < p.columnCells; ++k) {
            bool pr; int face;
            const int ga = neighbour(s, x, y, z, 0, 0, 1, pr, face);
            if (ga < 0) break;
            const uint32_t a = readCell(ga, pr);
            if (!sameWater(a, kind)) break;
            h += (int)(SH(a) + F(a));
            if (F(a) < CAP(a)) break;
            cellPos(ga, s, x, y, z);
        }
        return h;
    }
    bool submerged(int gi, uint32_t c) const {
        int s, x, y, z;
        cellPos(gi, s, x, y, z);
        bool pr; int face;
        const int ga = neighbour(s, x, y, z, 0, 0, 1, pr, face);
        return ga >= 0 && sameWater(readCell(ga, pr), KIND(c));
    }
    float columnDepth(int gi, uint32_t c) const {
        float d = (float)F(c) / p.hu;
        const uint32_t kind = KIND(c);
        int s, x, y, z;
        cellPos(gi, s, x, y, z);
        for (int k = 0; k < p.columnCells; ++k) {
            bool pr; int face;
            const int gb = neighbour(s, x, y, z, 0, 0, -1, pr, face);
            if (gb < 0) break;
            const uint32_t b = readCell(gb, pr);
            if (!sameWater(b, kind) || F(b) < CAP(b)) break;
            d += (float)F(b) / p.hu;
            cellPos(gb, s, x, y, z);
        }
        return d;
    }
    void faceFlow(int ga, uint32_t a, int gb, uint32_t b, float qp, float& qTot, float& qMom) const {
        qTot = 0.0f; qMom = 0.0f;
        if ((FL(a) & SOLID) || (FL(b) & SOLID)) return;
        if (F(a) >= CAP(a) && F(b) >= CAP(b)) return; // both full: the taker has no room either way (before the head walks)
        const int ha = headOf(ga, a), hb = headOf(gb, b);
        if (ha == hb) return;
        const bool aGives = ha > hb;
        const uint32_t d = aGives ? a : b, r = aGives ? b : a;
        const int gd = aGives ? ga : gb, gr = aGives ? gb : ga;
        if ((FL(r) & (SOURCE | SINK)) == SOURCE) return;
        if ((FL(d) & SOURCE) && !(FL(r) & DUG)) return;
        const uint32_t kd = KIND(d);
        const bool under = submerged(gd, d);
        const float colDepth = under ? (float)F(d) / p.hu : columnDepth(gd, d);
        if (colDepth * p.hu < (float)p.minSpread[kd]) return;
        int ds, dx, dy, dz, rs, rx, ry, rz;
        cellPos(gd, ds, dx, dy, dz); cellPos(gr, rs, rx, ry, rz);
        if (F(r) > 0u) { if (KIND(r) != kd) return; }
        else if (kindFor(rs, rx, ry, rz) != kd) return;
        if (!rests(ds, dx, dy, dz, d)) return;
        if (F(r) >= CAP(r)) return;
        const float sgn = aGives ? 1.0f : -1.0f;
        const int localDiff = (int)(SH(d) + F(d)) - (int)(SH(r) + F(r));
        float share = 0.0f;
        if (F(r) == 0u && !rests(rs, rx, ry, rz, r)) share = (float)F(d) * g.gRoot[(size_t)ga / 4096];
        else if (localDiff >= p.visc[kd]) share = (p.shareFloat ? (float)localDiff / (float)p.visc[kd] : (float)(localDiff / p.visc[kd])) * g.gRoot[(size_t)ga / 4096]; // #1041; at sqrt(g) (#1942)
        const float depth = colDepth;
        const float dh = (float)std::abs(ha - hb) / p.hu;
        float q = std::max(qp * sgn, 0.0f);
        const float speed = q / (p.cellSize * std::max(depth, 0.02f)); // m/s through the face (a cell wide)
        const int gate = colDepth < 0.05f ? p.visc[kd] : 2; // films hold a slight slope; deeper water levels on 2 units (#680)
        const float accel = std::abs(ha - hb) >= gate ? p.dt * gAt(ga) * depth * dh : 0.0f;
        q = (q + accel) / (1.0f + p.dt * (p.frictionLin[kd] + p.frictionQuad[kd] * speed / std::max(depth, 0.02f)));
        if (accel == 0.0f && q * p.dt * p.units < 0.05f) q = 0.0f;
        qMom = q * sgn;
        qTot = std::max(q, share / (p.dt * p.units)) * sgn;
    }
    void outward(int gi, float amt[4]) const {
        int s, x, y, z;
        cellPos(gi, s, x, y, z);
        const Vec4& own = g.faceN[(size_t)2 * gi];
        amt[1] = own.x * p.dt * p.units + own.z;
        amt[3] = own.y * p.dt * p.units + own.w;
        bool pr; int face;
        const int gx = neighbour(s, x, y, z, -1, 0, 0, pr, face);
        amt[0] = (gx >= 0 && pr) ? -(g.faceN[(size_t)2 * gx].x * p.dt * p.units + g.faceN[(size_t)2 * gx].z) : 0.0f;
        const int gy = neighbour(s, x, y, z, 0, -1, 0, pr, face);
        amt[2] = (gy >= 0 && pr) ? -(g.faceN[(size_t)2 * gy].y * p.dt * p.units + g.faceN[(size_t)2 * gy].w) : 0.0f;
    }
    float giveScale(int gi, uint32_t c) const {
        float a[4]; outward(gi, a);
        const float total = std::max(a[0], 0.0f) + std::max(a[1], 0.0f) + std::max(a[2], 0.0f) + std::max(a[3], 0.0f);
        return total > (float)F(c) ? (float)F(c) / total : 1.0f;
    }
    uint32_t roomShare(int gi, uint32_t c) const {
        float a[4]; outward(gi, a);
        const uint32_t n = (uint32_t)(a[0] < 0.0f) + (uint32_t)(a[1] < 0.0f) + (uint32_t)(a[2] < 0.0f) + (uint32_t)(a[3] < 0.0f);
        const uint32_t room = CAP(c) > F(c) ? CAP(c) - F(c) : 0u;
        return n > 0u ? room / n : room;
    }

    // ---- Column-pair flow (#680, FLUID_COLUMNS) ----------------------------------------------------------------------
    // Water moves sideways between columns, not cells: a run of water cells resting on support has a bed and a surface;
    // each pair of neighbouring runs carries one discharge Q (m^3/s, kept on the owning run's bottom cell) driven by the
    // difference of their surfaces over the whole wetted depth. Its units leave the giver's top cell and arrive at the
    // taker's head (atomically, into g.delta); the apply pass spills a head's overflow into the cell above and covers a
    // top's shortfall from the cell below. Per cell faces passed water only through the one layer at the downstream
    // surface (#680): a quarter of the depth at 0.25 m cells.
    bool waterOf(uint32_t c, uint32_t kind) const { return !(FL(c) & SOLID) && F(c) > 0u && KIND(c) == kind; }
    int stepZ(int gi, int dz, bool& proc) const {
        // Inside the brick (#747: the column passes step up and down constantly): the cell 256 on, the slot's own flag.
        const int zl = (gi & 4095) >> 8;
        if ((dz == 1 && zl < 15) || (dz == -1 && zl > 0)) { proc = g.processed[gi >> 12] != 0; return gi + dz * 256; }
        int s, x, y, z; cellPos(gi, s, x, y, z);
        int face;
        return neighbour(s, x, y, z, 0, 0, dz, proc, face);
    }
    // A run from its bottom cell up: its top cell, its surface (units over the reference row's floor), the cell under the
    // top and the head (where arriving water goes: the top if it has room, else the open cell over it; headRoom counts the
    // room over it too), with their rows; ok when the cells it changes are in processed slots (the apply pass runs only there).
    // topRow / headRow: their rows over the reference row (the move pass walks back to them, #680 GPU layout).
    struct ColRun { int bottom = -1, top = -1, below = -1, head = -1; int bed = 0, surf = 0; int topRow = 0, headRow = 0; bool ok = false; };
    struct Side { int cell = -1; bool proc = false; int face = -1; }; // one side's neighbour (#747)
    Side sideOf(int s, int x, int y, int z, int dx, int dy) const {
        Side sd;
        sd.cell = neighbour(s, x, y, z, dx, dy, 0, sd.proc, sd.face);
        return sd;
    }
    ColRun runUp(int bottom, int rowOffset) const {
        ColRun r;
        const uint32_t kind = KIND(inC[bottom]);
        r.bottom = bottom; r.bed = rowOffset * 255 + (int)SH(inC[bottom]);
        int cur = bottom, dz = 0;
        bool proc = true;
        for (int k = 0; k < 64; ++k) {
            bool pr;
            const int up = stepZ(cur, 1, pr);
            if (F(inC[cur]) >= CAP(inC[cur]) && up >= 0 && waterOf(inC[up], kind)) { cur = up; ++dz; proc = proc && pr; continue; }
            break;
        }
        r.top = cur;
        r.topRow = r.headRow = rowOffset + dz;
        r.surf = (rowOffset + dz) * 255 + (int)(SH(inC[cur]) + F(inC[cur]));
        bool pb = true, ph = true;
        r.below = cur == bottom ? -1 : stepZ(cur, -1, pb);
        if (r.below >= 0 && !pb) r.below = -1; // its apply must run to give the shortfall: only in a processed slot
        r.head = cur;
        if (F(inC[cur]) >= CAP(inC[cur])) {
            const int up = stepZ(cur, 1, ph); // a missing or sleeping brick over it: no head (askAbove, when water comes)
            r.head = (up >= 0 && ph && !(FL(inC[up]) & SOLID) && (F(inC[up]) == 0u || KIND(inC[up]) == kind)) ? up : -1;
            r.headRow = r.topRow + 1;
        }
        int s, x, y, z;
        cellPos(cur, s, x, y, z);
        r.ok = proc && g.processed[s];
        return r;
    }
    // What a run can give this substep (its top cell and the full cell under it) and take (its head and the cell above).
    int runAvail(const ColRun& r) const { return (int)F(inC[r.top]) + (r.below >= 0 ? (int)F(inC[r.below]) : 0); }
    // What a taker cell can take this substep: its room and the room of the open cell over it (the apply lifts its
    // overflow there). One value a cell, whoever asks - a run's head, a dry floor, a spill (#680 GPU layout: the room is
    // OR-ed into one word a cell; a spill once counted only its own cell's room).
    int headRoom(int cell, uint32_t kind) const {
        if (cell < 0) return 0;
        int room = (int)(CAP(inC[cell]) - F(inC[cell]));
        bool pa;
        const int up = stepZ(cell, 1, pa);
        if (up >= 0 && pa && !(FL(inC[up]) & SOLID) && (F(inC[up]) == 0u || KIND(inC[up]) == kind)) room += (int)(CAP(inC[up]) - F(inC[up]));
        return room;
    }
    int runRoom(const ColRun& r, uint32_t kind) const { return r.head < 0 ? 0 : headRoom(r.head, kind); }
    // A cell `row` rows over (under, if negative) a column cell, or -1 (the move pass, from a pair's code).
    int cellAtRow(int cell, int row) const {
        bool pr;
        for (; row > 0 && cell >= 0; --row) cell = stepZ(cell, 1, pr);
        for (; row < 0 && cell >= 0; ++row) cell = stepZ(cell, -1, pr);
        return cell;
    }
    // Whether water would move between run A and a sleeping neighbour's column B (#855): a spill over A's edge (A as deep as
    // a film that spreads), or surfaces apart by wakeUnits or more over the higher bed.
    bool wakesNeighbour(const ColRun& A, const ColRun& B, bool spill, uint32_t kind) const {
        if (spill) return A.surf - A.bed >= p.minSpread[kind];
        if (B.bottom < 0) return false;
        const int bedMax = std::max(A.bed, B.bed);
        const int surfU = std::max(A.surf, B.surf), surfD = std::min(A.surf, B.surf);
        return surfU - bedMax >= p.minSpread[kind] && surfU - std::max(surfD, bedMax) >= p.wakeUnits;
    }
    // A run whose top is full and has no head (the brick over it is missing or asleep) asks for that brick when a pair wants
    // to put water in (#680: a run could not rise past its brick's top - the dam-break's channel held 0.3 m past x = 5 m while
    // a 1.7 m bore stood behind it). Only then (#855: asking from every full top kept the brick over a still pond awake).
    // Atomic: the run may lie in a slot another thread is planning.
    void askAbove(const ColRun& r) const {
        if (r.top < 0 || F(inC[r.top]) < CAP(inC[r.top])) return;
        int s2, x2, y2, z2; cellPos(r.top, s2, x2, y2, z2);
        bool pu; int fu;
        neighbour(s2, x2, y2, z2, 0, 0, 1, pu, fu);
        if (fu >= 0 && !pu) __atomic_fetch_or(&g.flags[s2], 1u << (1 + fu), __ATOMIC_RELAXED);
    }
    // Plans the pair between this run (bottom cell gi) and the neighbour column on side (dx, dy): moves its units into
    // g.delta and returns the new Q (+: from this run toward the neighbour). A wet pair belongs to the -x / -y side's run.
    // k: the pair's slot in the run's record (0 +x, 1 +y, 2 -x, 3 -y); planned: the units it plans to move (0: none).
    // A: this run (runUp(gi, 0)), walked once for its four pairs (#747: each pair walked it again).
    // side / opp: this side's and the far side's neighbour, looked up once per bottom cell by cell() (#747).
    float colPair(int gi, const ColRun& A, int s, const Side& side, const Side& opp, int dx, int dy, float qPrev, bool owner, int k, float& planned) const {
        planned = 0.0f;
        const size_t ci = (size_t)4 * gi + k; // #2762: this pair's carry, cleared here so every early return below leaves it 0
        int carryIn = 0;
        if (p.carry) { carryIn = g.carry[ci]; g.carry[ci] = 0; }
        const uint32_t c = inC[gi];
        const uint32_t kind = KIND(c);
        if (!A.ok) return 0.0f;
        const int minSp = p.minSpread[kind]; // #747: hoisted; read four times below
        const int nb = side.cell; // #747: hoisted to cell()
        if (nb < 0) { if (side.face >= 0 && F(c) >= (uint32_t)minSp) g.flags[s] |= 1u << (1 + side.face); return 0.0f; }
        // A sleeping neighbour brick (its cells are packed, read only): woken when water would move between the two (without
        // that a hole cut into a wall or a channel beyond it stayed asleep and the outflow started late, #680), not by resting
        // water beside it - asking every substep woke every neighbour of an awake brick and no pond ever slept (#855).
        const bool sleepNb = !side.proc;
        const int topRows = (A.surf + 254) / 255; // rows A's water reaches over its bottom row
        ColRun B;
        bool wet = false, spill = false;
        int takerSpill = -1;
        const uint32_t n0 = inC[nb];
        // #747: a wet pair belongs to the -x / -y side's run: the -side pair (owner false) returns 0 at "wet && !owner"
        // below, and the wet walk and its runUp between here and there are pure reads - return 0 now, without the walk.
        if (!owner && !sleepNb && waterOf(n0, kind)) return 0.0f;
        if (FL(n0) & SOLID) {
            int cur = nb, k = 0;
            bool pr = true;
            while (k < topRows) {
                const int up = stepZ(cur, 1, pr);
                if (up < 0 || (!pr && !sleepNb)) return 0.0f;
                cur = up; ++k;
                if (!(FL(inC[cur]) & SOLID)) break;
            }
            if (FL(inC[cur]) & SOLID) { return 0.0f; } // a wall over A's water
            if (waterOf(inC[cur], kind)) { wet = true; if (owner || sleepNb) B = runUp(cur, k); } // #747: the -side pair returns 0 at wet && !owner with B never read
            else if (F(inC[cur]) > 0u) return 0.0f;          // another fluid
            else {                                           // a dry floor higher than A's bed
                B.bottom = B.top = B.head = cur;
                B.bed = B.surf = k * 255 + (int)SH(inC[cur]);
                B.topRow = B.headRow = k;
                B.ok = true;
            }
        } else if (waterOf(n0, kind)) {
            int cur = nb, k = 0;
            bool pr = true;
            while (k > -64) {                                // down to the run's bottom
                const int dn = stepZ(cur, -1, pr);
                if (dn < 0 || (!pr && !sleepNb) || !waterOf(inC[dn], kind) || F(inC[dn]) < CAP(inC[dn])) break;
                cur = dn; --k;
            }
            B = runUp(cur, k); wet = true;
        } else if (F(n0) > 0u) {
            return 0.0f;                                     // another fluid
        } else if (SH(n0) > 0u) {
            // An empty cell with ground in it (a wall's or a floor's partly solid cell): a dry floor at its ground's height, not a
            // drop - spilling into it ignored the ground, and water chained through a wall's partial cells (#680: the dam-break's
            // wall leaked 1.1 m^3 and the leak test's 2.3 m^3 during the fill).
            B.bottom = B.top = B.head = nb;
            B.bed = B.surf = (int)SH(n0);
            B.topRow = B.headRow = 0;
            B.ok = true;
        } else {
            spill = true; takerSpill = nb;                   // air beside A's bottom: over the edge (it falls from there)
        }
        if (sleepNb) {
            if (side.face >= 0 && wakesNeighbour(A, B, spill, kind)) g.flags[s] |= 1u << (1 + side.face);
            return 0.0f;
        }
        if (wet && !owner) { return 0.0f; }
        // A pair that just turned wet was the other run's while this side was dry (a spill toward -x / -y, kept in its z / w):
        // its momentum carries over (that side stores nothing now), or every front moving toward -x restarted from rest.
        if (wet && owner) qPrev -= dx == 1 ? g.faceP[B.bottom].z : g.faceP[B.bottom].w;
        if (!spill && !B.ok) { return 0.0f; }
        // Surfaces and the flow (+: from A toward the neighbour).
        const int bedMax = spill ? A.bed : std::max(A.bed, B.bed);
        const int surfB = spill ? A.bed : B.surf;
        const bool aUp = A.surf >= surfB;
        const int surfU = aUp ? A.surf : surfB, surfD = aUp ? surfB : A.surf;
        const int h = surfU - bedMax, dH = surfU - std::max(surfD, bedMax);
        const float hm = (float)h / p.hu, dHm = (float)dH / p.hu;
        const float hmS = std::max(hm, 0.02f); // #747: hoisted; computed three times below
        float q = qPrev;
        if (h >= minSp && dH >= 2) q += p.dt * gAt(gi) * hm * dHm * (aUp ? 1.0f : -1.0f);
        if (!wet && q < 0.0f) q = 0.0f;                      // a dry or lower neighbour never gives back
        if (h < minSp) q = 0.0f;                 // films rest
        // Momentum is carried with the water (upwind advection, -u dQ/dx): a pair's flow eases toward the flow of the pair
        // upstream of it at u / cs a second. Without it water arriving in a column brought no momentum into the next pair,
        // which had to be pushed from rest by a rising surface: the front piled into a mound and crawled (#680).
        if (p.advect && h >= minSp) { // also from rest: a front is pushed by the water behind it
            const int k = dx != 0 ? 0 : 1, dir = dx + dy;  // axis; +1 toward +x / +y
            float qUp = 0.0f; bool have = false;
            const float way = q != 0.0f ? q : (aUp ? 1.0f : -1.0f); // the flow's direction (+: A gives)
            if (way > 0.0f) {                                // A gives: the pair behind A (on its far side)
                int lb = opp.cell; // #747: far side (pl, fl2 never read)
                if (dir > 0) {
                    if (lb >= 0 && waterOf(inC[lb], kind)) {
                        for (int i = 0; i < 64; ++i) { bool pd; const int dn = stepZ(lb, -1, pd); if (dn < 0 || !waterOf(inC[dn], kind) || F(inC[dn]) < CAP(inC[dn])) break; lb = dn; }
                        qUp = k == 0 ? g.faceP[lb].x : g.faceP[lb].y; have = true;
                    } else { qUp = -(k == 0 ? g.faceP[gi].z : g.faceP[gi].w); have = qUp != 0.0f; }
                } else { qUp = -(k == 0 ? g.faceP[gi].x : g.faceP[gi].y); have = true; } // toward -x: A's own +x pair, reversed
            } else if (wet && dir > 0) {                      // the neighbour gives: the pair beyond it
                qUp = k == 0 ? g.faceP[B.bottom].x : g.faceP[B.bottom].y; have = true;
            }
            if (have && qUp * way > 0.0f) {
                // The water carries its velocity, not its discharge (#680): blending a thin pair toward the deep upstream
                // pair's discharge gave the front u = Q / (cs h) -> huge as h -> 0 (a dam break's sheet ran 16-20 m/s, ~2x
                // Ritter's 2 sqrt(g h0), the frictionless maximum). The target is the upstream velocity at this pair's depth,
                // never more than its discharge, the giver run's depth standing in for the upstream pair's (its true depth,
                // the deeper of its two runs, left a thin tip no target: the front crawled). With one substep scale the
                // dam-break's front runs 0.86x Ritter. FLUID_ADVECT_Q=1: the discharge blend (A/B).
                float qT = qUp;
                if (!advectQ) {
                    const int gDepth = way > 0.0f ? A.surf - A.bed : B.surf - B.bed; // the giver run's depth (units)
                    qT *= std::min(1.0f, hm / std::max((float)gDepth / p.hu, 0.02f));
                }
                const float u = 0.5f * (std::fabs(q) + std::fabs(qT)) / (p.cellSize * hmS);
                q += std::min(1.0f, p.dt * u / p.cellSize) * (qT - q);
            }
        }
        // #747: a zero flow finishes as it started: fricDiv >= 1 leaves q at 0 with its sign of zero, and both
        // returns below (carry: q == 0.0f; no carry: plan < 1.0f) return q unchanged.
        if (q == 0.0f) return q;
        const float speed = std::fabs(q) / (p.cellSize * hmS);
        const float damp = (p.dampLin > 0.0f && (q * (aUp ? 1.0f : -1.0f) < 0.0f)) ? p.dampLin : 0.0f; // #3437
        const float fricDiv = 1.0f + p.dt * (p.frictionLin[kind] + damp + p.frictionQuad[kind] * speed / hmS);
        q /= fricDiv;
        const float plan = std::fabs(q) * p.dt * p.units;
        int want = 0, acc = 0; // #2762: with the carry, the whole units due: carry + plan in 1/16384 unit, toward zero
        if (p.carry) {
            if (q == 0.0f) return q;
            const int planFx = (int)std::floor(std::min(plan, 32767.0f) * 16384.0f);
            acc = carryIn + (q > 0.0f ? planFx : -planFx);
            want = std::abs(acc) >> 14;
            if (want == 0) { g.carry[ci] = (int16_t)acc; return q; } // less than a unit: keep the fraction
        } else if (plan < 1.0f) { return q; }
        const bool aGives = q > 0.0f;
        const int giverTop = aGives ? A.top : B.top;
        const int avail = aGives ? runAvail(A) : runAvail(B);
        int taker = -1, room = 0, giverRow = aGives ? A.topRow : B.topRow, takerRow = 0;
        if (aGives) {
            if (spill) { taker = takerSpill; room = headRoom(taker, kind); takerRow = 0; }
            else { taker = B.head; room = runRoom(B, kind); takerRow = B.headRow; }
        } else { taker = A.head; room = runRoom(A, kind); takerRow = A.headRow; }
        if (taker < 0) { askAbove(aGives ? B : A); return 0.0f; }
        // Sources (generated water, held at their level each step) as in the per-face rules: one never takes, and gives
        // only into dug cells (infinite water reaches a dig, not the open ground); a sink takes.
        if ((FL(inC[taker]) & (SOURCE | SINK)) == SOURCE) return 0.0f;
        if ((FL(inC[giverTop]) & SOURCE) && !(FL(inC[taker]) & DUG)) return 0.0f;
        // How much this pair may move. Each of a run's up to four pairs once took at most a quarter of what the run could
        // give or take, so none could overdraw it - but a thin run's quarter (one partial cell: ~33 units a substep) was a
        // third of a dam break's discharge, and a bore stood behind the choke and backed upstream (#680). Now a pair plans
        // up to the whole avail / room, adds it to its giver's and taker's demand, and the move pass scales every pair by
        // min(1, avail / out, room / in): exact conservation, any order (integer atomics), no choke.
        // FLUID_COL_QUARTER=1: the old quarter limit, moved here (A/B).
        const int units = (int)std::floor(std::min({ p.carry ? (float)want : plan, (float)avail / (quarter ? 4.0f : 1.0f), (float)room / (quarter ? 4.0f : 1.0f) }));
        if (units <= 0) { return q * 0.5f; }
        // A slow, nearly level pair's momentum is what it moved (#855): below kMatchPlan units a substep and 2 x wakeUnits of
        // head (3 cm), keeping the fraction floor() left behind carried momentum the water never had - it stuck, then slipped
        // a unit too far - and a basin at rest rocked by a few cm for good (no pond slept). Other pairs keep it: a thin front
        // moves a few units a substep (dropping up to one every substep stalled the dam-break's front at 5 m), and a stream on
        // a slope plans as few (dropping it there, the flow meter read a 1 m^3/s stream as 1.4).
        // With the carry the fraction is not lost: only a choked pair (fewer units than due) takes what moved; the slow-and-level clause is off.
        if (p.carry ? units < want : ((float)units < std::floor(plan) || ((float)units < plan && plan < kMatchPlan && dH < 2 * p.wakeUnits))) q = (aGives ? 1.0f : -1.0f) * (float)units / (p.dt * p.units);
        if (quarter) {
            __atomic_fetch_sub(&g.delta[giverTop], units, __ATOMIC_RELAXED);
            __atomic_fetch_add(&g.delta[taker], units, __ATOMIC_RELAXED);
            return q;
        }
        const int rowDiff = takerRow - giverRow;
        if (giverRow < -64 || giverRow > 191 || rowDiff < -110 || rowDiff > 17) return q; // out of the 16-bit code's reach: no move
        if (p.carry && units == want) { const int rem = std::abs(acc) & (kCarryOne - 1); g.carry[ci] = (int16_t)(acc < 0 ? -rem : rem); } // #2762: the remainder; a choked pair keeps none
        planned = (float)units;
        g.pairCode[(size_t)4 * gi + k] = (uint16_t)((aGives ? 1u : 0u) | ((uint32_t)(giverRow + 64) << 1) | ((uint32_t)(rowDiff + 110) << 9));
        __atomic_fetch_add(&g.dem[giverTop], (uint32_t)units << 16, __ATOMIC_RELAXED); // out
        __atomic_fetch_add(&g.dem[taker], (uint32_t)units, __ATOMIC_RELAXED);         // in
        __atomic_fetch_or(&g.cap[giverTop], (uint32_t)avail << 16, __ATOMIC_RELAXED);  // one avail a cell (its run's)
        __atomic_fetch_or(&g.cap[taker], (uint32_t)room, __ATOMIC_RELAXED);            // one room a cell (headRoom)
        return q;
    }
    // A cell's new fill from the column flows: its own delta (clamped), a head's overflow from the cell below, a top's
    // shortfall taken from it when it lies under one.
    int colApply(int gi, uint32_t c, uint32_t& kindOut, int bl, bool pb, int ab, bool pa) const {
        // A cell holding more than its room before this substep keeps it (the GPU twin can find one: a CPU change placed by
        // a mirror a tick old; clamping it deleted the excess). The overflow passed up counts only what this substep's flows
        // push past that bound. On the CPU no cell is over its room, so this changes nothing here.
        const int f = (int)F(c), cap = std::max((int)CAP(c), (int)F(c));
        int nf = std::clamp(f + g.delta[gi], 0, cap);
        // Only processed cells move water (an unprocessed brick's scratch holds whatever it last had: on the GPU slots persist).
        if (bl >= 0 && pb) {
            const uint32_t b = inC[bl];
            const int over = (int)F(b) + g.delta[bl] - std::max((int)CAP(b), (int)F(b));
            if (over > 0 && !(FL(b) & SOLID)) { if (nf == 0) kindOut = KIND(b); nf += over; }
        }
        if (ab >= 0 && pa) {
            const uint32_t a = inC[ab];
            const int under = (int)F(a) + g.delta[ab];
            if (under < 0 && !(FL(a) & SOLID)) nf += under;
        }
        return std::clamp(nf, 0, cap);
    }
    void cell(int slot, int local) const {
        const int x = local % 16, y = (local / 16) % 16, z = local / 256;
        const int gi = slot * 4096 + local;
        const uint32_t c = inC[gi];
        const uint32_t fl = FL(c);
        if (pass == 1 && p.columns) {
            // Column-pair flow (#680): a run's bottom cell plans its pairs (+x, +y always; -x, -y only toward a dry or lower
            // column: a wet pair belongs to the -side run); Q per side in the face record (x +x, y +y, z -x, w -y).
            Vec4 Q{}, U{}; // U: the units each pair plans (the move pass scales and moves them)
            // (#747) Bit-identical hoist: neighbour() is pure and pb/fb are never read here, so the below
            // lookup and its load run only for a cell that could plan at all (not solid, holding water).
            // A cell that plans nothing stores the zero flows directly: H(0.0f) is exactly 0.0f.
            bool pb = false; int fb = -1;
            int gb = -1;
            const bool mayPlan = !(fl & SOLID) && F(c) > 0u;
            if (mayPlan) gb = neighbour(slot, x, y, z, 0, 0, -1, pb, fb);
            bool bottom = false;
            if (mayPlan && gb >= 0) {
                const uint32_t bc = inC[gb]; // one load: FL, F and KIND read the same word
                bottom = (FL(bc) & SOLID) || (F(bc) > 0u && KIND(bc) != KIND(c));
            }
            // A source's run plans its pairs too (#982: a column of generated water never gave sideways, so a cave dug out to a
            // river stayed dry); the pair's source rules keep it to giving into dug cells only, and it holds its level.
            if (bottom) {
                const Vec4 P = g.faceP[gi];
                const Side sides[4] = { sideOf(slot, x, y, z, 1, 0), sideOf(slot, x, y, z, 0, 1),
                                        sideOf(slot, x, y, z, -1, 0), sideOf(slot, x, y, z, 0, -1) };
                const ColRun A = runUp(gi, 0);
                Q.x = colPair(gi, A, slot, sides[0], sides[2], 1, 0, P.x, true, 0, U.x);
                Q.y = colPair(gi, A, slot, sides[1], sides[3], 0, 1, P.y, true, 1, U.y);
                Q.z = colPair(gi, A, slot, sides[2], sides[0], -1, 0, P.z, false, 2, U.z);
                Q.w = colPair(gi, A, slot, sides[3], sides[1], 0, -1, P.w, false, 3, U.w);
                if (Q.x != 0.0f || Q.y != 0.0f || Q.z != 0.0f || Q.w != 0.0f) g.flags[slot] |= 1u;
            }
            if (!bottom && p.carry) std::fill_n(&g.carry[(size_t)4 * gi], 4, (int16_t)0); // #2762: no run, no carry
            g.faceN[(size_t)2 * gi] = bottom ? H(Q) : Vec4{}; // in half precision, as the GPU stores it (#680 GPU layout)
            g.faceN[(size_t)2 * gi + 1] = U;
            return;
        }
        if (pass == 3) {
            // The column pairs' move (#680): each planned pair moves its units scaled by its giver's and taker's demand, and
            // its flow follows what moved. Floors keep every cell's sum within its avail / room.
            const Vec4 U = g.faceN[(size_t)2 * gi + 1];
            if (U.x == 0.0f && U.y == 0.0f && U.z == 0.0f && U.w == 0.0f) return;
            Vec4& Q = g.faceN[(size_t)2 * gi];
            const float u4[4] = { U.x, U.y, U.z, U.w };
            float* q4[4] = { &Q.x, &Q.y, &Q.z, &Q.w };
            for (int k = 0; k < 4; ++k) {
                const int planned = (int)u4[k];
                if (planned <= 0) continue;
                // Back to the cells from the pair's code: rows from this run's bottom, in A's column or the neighbour's.
                const uint32_t code = g.pairCode[(size_t)4 * gi + k];
                const bool aGives = (code & 1u) != 0u;
                const int giverRow = (int)((code >> 1) & 255u) - 64, takerRow = giverRow + (int)((code >> 9) & 127u) - 110;
                bool pn; int face;
                const int nb = neighbour(slot, x, y, z, k == 0 ? 1 : k == 2 ? -1 : 0, k == 1 ? 1 : k == 3 ? -1 : 0, 0, pn, face);
                const int giver = cellAtRow(aGives ? gi : nb, giverRow), taker = cellAtRow(aGives ? nb : gi, takerRow);
                if (giver < 0 || taker < 0) continue; // can't happen: the plan walked these cells
                const uint32_t demG = g.dem[giver], demT = g.dem[taker], capG = g.cap[giver], capT = g.cap[taker];
                const int out = (int)(demG >> 16), in = (int)(demT & 0xFFFFu), av = (int)(capG >> 16), rm = (int)(capT & 0xFFFFu);
                int units = planned;
                if (out > av) units = std::min(units, planned * av / out);
                if (in > rm) units = std::min(units, planned * rm / in);
                if (units < planned) *q4[k] = H(*q4[k] * ((float)units / (float)planned));
                if (p.carry && units < planned) g.carry[(size_t)4 * gi + k] = 0; // #2762: a pair the limiter scaled keeps no fraction
                if (units <= 0) continue;
                __atomic_fetch_sub(&g.delta[giver], units, __ATOMIC_RELAXED);
                __atomic_fetch_add(&g.delta[taker], units, __ATOMIC_RELAXED);
                // The flow readout (#392): both cells, as the GPU twin does; a cell may sit in another slot than the planner.
                const int along = (aGives ? units : -units) * (k < 2 ? 1 : -1);
                for (const int cell : { giver, taker }) {
                    if (const int w = g.watchOf[cell / 4096]; w >= 0) __atomic_fetch_add(&g.flux[((size_t)w * 4096 + cell % 4096) * 4 + (k & 1)], along, __ATOMIC_RELAXED);
                }
            }
            return;
        }
        if (pass == 1) {
            const Vec4 P = g.faceP[gi];
            Vec4 N{}, M{};
            for (int k = 0; k < 2; ++k) {
                bool pN; int face;
                const int gn = neighbour(slot, x, y, z, k == 0 ? 1 : 0, k == 1 ? 1 : 0, 0, pN, face);
                if (gn < 0 || !pN) continue;
                if (F(c) == 0u && F(inC[gn]) == 0u) continue; // two dry cells: nothing flows (#669)
                float q, qm;
                faceFlow(gi, c, gn, inC[gn], k == 0 ? P.x : P.y, q, qm);
                if (q == 0.0f) continue;
                if (k == 0) { N.x = q; N.z = Sign(P.z) == Sign(q) ? P.z : 0.0f; M.x = qm; }
                else { N.y = q; N.w = Sign(P.w) == Sign(q) ? P.w : 0.0f; M.y = qm; }
            }
            g.faceN[(size_t)2 * gi] = H(N);
            g.faceN[(size_t)2 * gi + 1] = H(M);
            return;
        }
        // (#747) Dropped bit-identically: the per-substep re-zero of a solid cell's faceP was redundant -
        // nothing writes a non-zero faceP to a solid cell (the apply stores below run only for non-solid
        // cells), solidity never changes and Grid::resize starts at zero. Pinned by the test below.
        if (fl & SOLID) { outC[gi] = c; return; }
        const int f = (int)F(c);
        uint32_t kind = KIND(c);
        // (#1168) This substep's head becomes the one the next substep reads. Per cell in the apply pass (only the vertical
        // pass reads heads), not a buffer swap: a slot keeps its latest heads while it sleeps, as the GPU's persistent slots do.
        if (pass == 2 && p.pressure) g.pr[gi] = g.prN[gi];
        if (pass == 0) {
            g.delta[gi] = 0; // the column flows planned next (#680), and their limiter's demand
            g.dem[gi] = 0u; g.cap[gi] = 0u;
            bool pB, pA; int fB, fA;
            const int gb = neighbour(slot, x, y, z, 0, 0, -1, pB, fB);
            const int ga = neighbour(slot, x, y, z, 0, 0, 1, pA, fA);
            const uint32_t below = gb >= 0 ? inC[gb] : 0u, above = ga >= 0 ? inC[ga] : 0u;
            const uint32_t outF = f > 0 ? fall(c, gb, below, pB, gb >= 0) : 0u;
            const uint32_t inF = ga >= 0 ? fall(above, gi, c, true, true) * (uint32_t)pA : 0u;
            if (const int w = g.watchOf[slot]; w >= 0) g.flux[((size_t)w * 4096 + local) * 4 + 2] -= (int)inF + (int)outF;
            if (gb < 0 && f > 0 && !(fl & SOURCE)) g.flags[slot] |= 1u << (1 + fB);
            // The pressure pass (#1168): this substep's head, and the water a full cell pushes up (out of this one, into
            // this one from below; the below cell's push only when its slot runs: a ring slot's heads are stale).
            int upOut = 0, upIn = 0;
            if (p.pressure) {
                const int32_t ho = gPressOpen ? headOpen(slot, x, y, z, c) : headNow(slot, x, y, z, c);
                if (ho == INT32_MIN) g.prN[gi] = headNow(slot, x, y, z, c);
                else g.prN[gi] = ho;
                if (std::abs(headValue(g.prN[gi]) - headValue(g.pr[gi])) > p.wakeUnits || ((g.prN[gi] ^ g.pr[gi]) & kConfined) != 0) g.flags[slot] |= 1u; // a moving head keeps its brick awake
                upOut = upMove(gi);
                upIn = (gb >= 0 && pB) ? upMove(gb) : 0;
            }
            const int nf = f - (int)outF + (int)inF - upOut + upIn;
            if (f == 0 && inF > 0u) kind = KIND(above);
            else if (f == 0 && upIn > 0) kind = KIND(below);
            outC[gi] = Pack((uint32_t)std::clamp(nf, 0, 255), (fl & 31u) | (kind << 5), c);
            return;
        }
        if (p.columns) {
            // Column-pair flow (#680): the planned units, a head's overflow and a top's shortfall.
            g.faceP[gi] = H(g.faceN[(size_t)2 * gi]);
            uint32_t inKind = kind;
            bool pb, pa;
            const int bl = stepZ(gi, -1, pb), ab = stepZ(gi, 1, pa);
            // (#747) Bit-identical: delta[gi]==0 keeps nf==f, outC[gi]==c makes the writes no-ops; markWet still runs.
            const bool quiet = gApplyFast && outC[gi] == c && g.delta[gi] == 0
                && !(fl & (SOURCE | SINK))
                && (bl < 0 || !pb || g.delta[bl] <= 0) && (ab < 0 || !pa || g.delta[ab] >= 0)
                && (!p.evaporate || f == 0 || f >= p.minSpread[kind])
                && (!p.filmEvap || f == 0 || f >= p.filmEvapUnits); // film evaporation (#3681) reaches past minSpread
            if (quiet) {
                if (f > 0) { if (gFlagFixup) pushFlagFixup(local, 1); else markWet(slot, local); }
                return;
            }
            int nf = colApply(gi, c, inKind, bl, pb, ab, pa);
            // A dry cell that takes water sideways (no fall from above or below named a kind) is the kind its fullest side
            // neighbour holds, as in the face rules: left at its own stale kind it turned lava into water (#2291).
            if (f == 0 && nf > 0) kind = inKind != kind ? inKind : kindForColumn(slot, x, y, z);
            if ((fl & (SOURCE | SINK)) == (SOURCE | SINK)) g.sinkOut[slot] += (uint32_t)(nf - (int)TG(c)); // a sink's net intake (#656, #875: the columns counted none)
            if (fl & SOURCE) nf = (int)TG(c);
            else if (p.filmEvap && nf > 0 && nf < p.filmEvapUnits && g.delta[gi] == 0 && onGround(slot, x, y, z)) nf = 0; // films below the depth evaporate (#3681)
            else if (p.evaporate && nf > 0 && nf < p.minSpread[kind] && g.delta[gi] == 0 && onGround(slot, x, y, z)) nf = nf <= 2 ? 0 : nf - 1; // resting films dry up (#454)
            // Changed against the cell before this substep (A, as the face rules compare), not after the vertical pass: water
            // that only fell inside a brick left it unflagged, so the unpack skipped it and the fall was lost (#680: the leak
            // test's sim volume fell 103 -> 55 m^3 in 60 s with nothing reaching the channel).
            if (F(outC[gi]) != (uint32_t)nf) { if (gFlagFixup) pushFlagFixup(local, 0); else g.flags[slot] |= 1u; }
            outC[gi] = Pack((uint32_t)nf, (fl & 31u) | (kind << 5), c);
            if (nf > 0) { if (gFlagFixup) pushFlagFixup(local, 1); else markWet(slot, local); }
            return;
        }
        float mine[4];
        outward(gi, mine);
        // (#747) Bit-identical: mine all zero -> applied stays empty (H(0.0f)==0.0f, #968), nf stays f.
        const bool quiet = gApplyFast && outC[gi] == c && !(fl & (SOURCE | SINK))
            && f < p.minSpread[kind] && (!p.evaporate || f == 0) && (!p.filmEvap || f == 0)
            && mine[0] == 0.0f && mine[1] == 0.0f && mine[2] == 0.0f && mine[3] == 0.0f;
        if (quiet) {
            g.faceP[gi] = Vec4{};
            if (f > 0) { if (gFlagFixup) pushFlagFixup(local, 1); else markWet(slot, local); }
            return;
        }
        float myScale = -1.0f; // computed when a face first needs them (#669)
        int myRoom = -1;
        int net = 0;
        uint32_t moving = 0u, inKind = kind;
        int best = 0;
        Vec4 applied{};
        for (int k = 0; k < 4; ++k) {
            const int dx = k == 0 ? -1 : k == 1 ? 1 : 0, dy = k == 2 ? -1 : k == 3 ? 1 : 0;
            bool pN; int face;
            const int gn = neighbour(slot, x, y, z, dx, dy, 0, pN, face);
            if (gn < 0) {
                if (f >= p.minSpread[kind] && !(fl & SOURCE) && rests(slot, x, y, z, c)) { if (gFlagFixup) pushFlagFixup(local, 2 + face); else g.flags[slot] |= 1u << (1 + face); }
                continue;
            }
            const float a = mine[k];
            if (!pN || a == 0.0f) continue;
            const uint32_t n = readCell(gn, pN);
            if (a > 0.0f && myScale < 0.0f) myScale = giveScale(gi, c);
            if (a < 0.0f && myRoom < 0) myRoom = (int)roomShare(gi, c);
            const float sc = a > 0.0f ? myScale : giveScale(gn, n);
            const uint32_t share = a > 0.0f ? roomShare(gn, n) : (uint32_t)myRoom;
            const float mag = std::fabs(a) * sc;
            const int units = (int)std::min(std::floor(mag), (float)share);
            const bool clipped = (float)units < std::floor(mag);
            const float carry = clipped ? 0.0f : mag - std::floor(mag);
            const int signedUnits = a > 0.0f ? -units : units;
            net += signedUnits;
            moving += (uint32_t)units;
            if (signedUnits > best) { best = signedUnits; inKind = KIND(n); }
            const float dirAxis = (a > 0.0f ? 1.0f : -1.0f) * ((k == 1 || k == 3) ? 1.0f : -1.0f);
            if (k == 1 || k == 3) {
                const Vec4& M = g.faceN[(size_t)2 * gi + 1];
                const float qMom = k == 1 ? M.x : M.y;
                float flowAxis = qMom * sc;
                if (clipped) flowAxis = Sign(flowAxis) * std::min(std::fabs(flowAxis), (float)units / (p.dt * p.units));
                if (k == 1) { applied.x = flowAxis; applied.z = dirAxis * carry; }
                else { applied.y = flowAxis; applied.w = dirAxis * carry; }
            }
        }
        g.faceP[gi] = H(applied);
        int nf = std::clamp(f + net, 0, 255);
        if (f == 0 && nf > 0) kind = inKind;
        // What a released reach's sink takes in (#656), net (#875): a sink is a source held at the natural level, so once the
        // reach drains below it, it gives into the reach beside it and takes the same water back - counting only the intake read
        // that loop as outflow, and a cut upstream never reached the springs downstream. Signed (two's complement): what it gives
        // counts against.
        if ((fl & (SOURCE | SINK)) == (SOURCE | SINK)) g.sinkOut[slot] += (uint32_t)(nf - (int)TG(c));
        if (fl & SOURCE) nf = (int)TG(c);
        else if (p.filmEvap && nf > 0 && nf < p.filmEvapUnits && moving == 0u && onGround(slot, x, y, z)) nf = 0; // films below the depth evaporate (#3681)
        else if (p.evaporate && nf > 0 && nf < p.minSpread[kind] && moving == 0u && onGround(slot, x, y, z)) nf = nf <= 2 ? 0 : nf - 1; // resting films dry up (#454)
        const uint32_t old = outC[gi];
        const uint32_t res = Pack((uint32_t)nf, (fl & 31u) | (kind << 5), c);
        if (F(old) != (uint32_t)nf) { if (gFlagFixup) pushFlagFixup(local, 0); else g.flags[slot] |= 1u; }
        outC[gi] = res;
        if (nf > 0) { if (gFlagFixup) pushFlagFixup(local, 1); else markWet(slot, local); }
    }
    // The dry-cell skip (#747): this substep's groups that hold water. A slot's cells run on one thread: no atomics.
    void markWet(int slot, int local) const { g.gmask[(size_t)slot * 6 + g.gcur * 2 + (local >> 11)] |= 1u << ((local >> 6) & 31); }
};

bool gPassTiming = false;
double gPassMs[4] = { 0.0, 0.0, 0.0, 0.0 };
double gPassBusyMs[4] = { 0.0, 0.0, 0.0, 0.0 }; // #747 census: summed per-slot busy ms per pass, only while gPassTiming

// One pass over every listed slot, the slots split across the job system's workers (this thread takes the first share).
void RunPass(Grid& g, const Params& p, const std::vector<int>& list, int pass) {
    const uint32_t* in = pass == 0 ? g.a.data() : g.b.data();
    uint32_t* out = pass == 0 ? g.b.data() : g.a.data();
    const Pass ps{ g, p, pass, in, out };
    const int n = (int)list.size();
    if (n == 0) return;
    const int parts = std::max(1, std::min(n, CpuThreads()));
    std::vector<double> busy; // #747 census: per-slot busy ms while gPassTiming, empty otherwise
    auto run = [&ps, &list, &g, &busy, n, parts](int part) {
        const bool t = !busy.empty(); // each list position i is owned by exactly one part (the i += parts split), so busy[i] writes never race
        for (int i = part; i < n; i += parts) {
            const int slot = list[i];
            const uint64_t on = g.gon[slot];
            const long long b0 = t ? std::chrono::steady_clock::now().time_since_epoch().count() : 0; // ns, for the busy time (ms)
            if (on == ~0ull) { for (int local = 0; local < 4096; ++local) ps.cell(slot, local); }
            else {
                for (int grp = 0; grp < 64; ++grp) // the dry-cell skip (#747): only the groups near water
                    if ((on >> grp) & 1ull)
                        for (int local = grp * 64; local < grp * 64 + 64; ++local) ps.cell(slot, local);
            }
            if (gFlagFixup) FlushFlagFixup(g, slot); // (#747 cheap win 3) this slot's deferred writes; its cells ran on this thread
            if (t) busy[i] += (std::chrono::steady_clock::now().time_since_epoch().count() - b0) / 1000000.0; // ns -> ms
        }
    };
    if (!gPassTiming) { ParallelParts(WorldJobs(), parts, run, -3.0f, JobTag::Fluid); return; } // (#1671) no hang with one worker
    busy.assign((size_t)n, 0.0);
    const auto t0 = std::chrono::steady_clock::now();
    ParallelParts(WorldJobs(), parts, run, -3.0f, JobTag::Fluid);
    gPassMs[pass] += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    double sum = 0.0;
    for (double v : busy) sum += v;
    gPassBusyMs[pass] += sum;
}

} // namespace

// (#747 step 1) Claim-based phase barrier, the design note's section 2 with the drain its section 3 needs:
// participants claim units of phase ph until nextUnit[ph] is exhausted, run them, raise done[ph], then wait
// on done[ph] alone. Claims run inside part bodies, so residents finish every claimed unit; one claim per
// participant deadlocks a capped pool (queued helpers are the only claimants left).
struct PhaseBarrier {
    static constexpr int kMaxPhases = 24; // step 2: one begin + 4 substeps x 5 phases = 21; max index 20 < 24
    explicit PhaseBarrier(int w) : W(w) { for (int k = 0; k < kMaxPhases; ++k) { nextUnit[k].store(0); done[k].store(0); } }
    // runUnit(ph, u) must not block outside the pool (the note's rule); never sleeps (#747).
    template <class RunUnit> void runPhase(int ph, RunUnit runUnit) {
        for (int u; (u = nextUnit[ph].fetch_add(1, std::memory_order_relaxed)) < W;) {
            runUnit(ph, u);
            done[ph].fetch_add(1, std::memory_order_release);
        }
        SpinWaitBackoff([this, ph] { return done[ph].load(std::memory_order_acquire) >= W; });
    }
    int W;
    std::atomic<int> nextUnit[kMaxPhases], done[kMaxPhases];
};

void SetPassTiming(bool on) { gPassTiming = on; if (on) for (int k = 0; k < 4; ++k) { gPassMs[k] = 0.0; gPassBusyMs[k] = 0.0; } }
void PassTimingMs(double out[4]) { for (int k = 0; k < 4; ++k) out[k] = gPassMs[k]; }
void PassBusyMs(double out[4]) { for (int k = 0; k < 4; ++k) out[k] = gPassBusyMs[k]; }

void BeginTick(Grid& g, const std::vector<int>& list, int slots) {
    // Every slot's deltas (a ring slot's could still hold last tick's: colApply reads the cells over and under a head
    // without asking whether they are processed), then per processed slot its face records and its wet groups.
    const int n = (int)list.size();
    if (n == 0) { std::fill(g.delta.begin(), g.delta.begin() + (size_t)slots * 4096, 0); g.groupsFull = false; return; }
    const int parts = std::max(1, std::min(n, CpuThreads()));
    auto run = [&g, &list, n, parts, slots](int part) {
        const size_t lo = (size_t)slots * (size_t)part / (size_t)parts * 4096;       // (#747) the delta zero-fill rides
        const size_t hi = (size_t)slots * (size_t)(part + 1) / (size_t)parts * 4096; // the fan-out: one contiguous
        std::fill(g.delta.begin() + lo, g.delta.begin() + hi, 0);                    // slot slice (4096 cells each) per part
        for (int i = part; i < n; i += parts) {
            const int s = list[i];
            std::fill(g.faceN.begin() + (size_t)s * 4096 * 2, g.faceN.begin() + (size_t)(s + 1) * 4096 * 2, Vec4{});
            uint32_t w[2] = { 0u, 0u };
            const uint32_t* c = &g.a[(size_t)s * 4096];
            for (int grp = 0; grp < 64; ++grp) {
                uint32_t any = 0u;
                for (int k = grp * 64; k < grp * 64 + 64; ++k) any |= c[k] & 255u;
                if (any) w[grp >> 5] |= 1u << (grp & 31);
            }
            uint32_t* m = &g.gmask[(size_t)s * 6]; // the host put the brick's history in 0 (last substep) and 2 (the one before)
            m[0] |= w[0]; m[1] |= w[1];            // and the groups wet now: the first substep lists them and their borders
        }
    };
    ParallelParts(WorldJobs(), parts, run, -3.0f, JobTag::Fluid); // (#1671) no hang with one worker
    g.gcur = 0;
    g.groupsFull = false;
}

void Substep(Grid& g, const Params& p, const std::vector<int>& list) {
    // The dry-cell skip (#747, the CPU twin of fluid_groups.comp, #675): run only the 64-cell groups that held water in
    // either of the last two substeps or border one (in the brick, or across a face to a processed brick). Water moves at
    // most a cell a pass, so a skipped group can't change: the result is the same as running every cell. BeginTick seeds a
    // tick's first substep (slots are new each tick); FLUID_CPU_FULLFIRST=1 runs that one over every cell instead.
    // RAYLIBGAME_FLUID_GROUPS=0: off (A/B), as on the GPU.
    static const bool groupsOn = !(getenv("RAYLIBGAME_FLUID_GROUPS") && atoi(getenv("RAYLIBGAME_FLUID_GROUPS")) == 0);
    if (!groupsOn || g.groupsFull) {
        for (int s : list) { g.gon[s] = ~0ull; for (int w = 0; w < 6; ++w) g.gmask[(size_t)s * 6 + w] = 0u; }
        g.gcur = 0;
        g.groupsFull = false;
    } else {
        const int p1 = g.gcur, p2 = (g.gcur + 2) % 3; // the last two substeps' masks
        g.gcur = (g.gcur + 1) % 3;
        auto wet = [&](int s) -> uint64_t {
            const uint32_t* m = &g.gmask[(size_t)s * 6];
            return ((uint64_t)(m[p1 * 2 + 1] | m[p2 * 2 + 1]) << 32) | (uint64_t)(m[p1 * 2] | m[p2 * 2]);
        };
        auto wetNb = [&](int s, int face) -> uint64_t { const int o = g.nbr[(size_t)s * 6 + face]; return (o >= 0 && g.processed[o]) ? wet(o) : 0ull; };
        constexpr uint64_t q0 = 0x1111111111111111ull, q3 = q0 << 3;          // groups at y / 4 = 0 / 3 in every layer
        constexpr uint64_t z0 = 0xFull, z15 = 0xFull << 60;                    // the bottom / top layer's groups
        for (int s : list) {
            const uint64_t w = wet(s);
            uint64_t on = w | ((w << 1) & ~q0) | ((w >> 1) & ~q3) | (w << 4) | (w >> 4); // in the brick: y +-1 group, z +-1 layer
            on |= wetNb(s, 0) | wetNb(s, 1);                                    // across x: the same groups
            const uint64_t ym = wetNb(s, 2), yp = wetNb(s, 3);                  // across y: a layer's last / first group
            on |= ((ym & q3) >> 3) | ((yp & q0) << 3);
            const uint64_t zm = wetNb(s, 4), zp = wetNb(s, 5);                  // across z: the top / bottom layer
            on |= ((zm & z15) >> 60) | ((zp & z0) << 60);
            g.gon[s] = on;
            g.gmask[(size_t)s * 6 + g.gcur * 2] = 0u; g.gmask[(size_t)s * 6 + g.gcur * 2 + 1] = 0u; // the apply pass marks it
        }
    }
    static const bool quarter = EnvFlag("FLUID_COL_QUARTER");
    gApplyFast = !(getenv("RAYLIBGAME_FLUID_APPLY_FAST") && atoi(getenv("RAYLIBGAME_FLUID_APPLY_FAST")) == 0);
    gFlagFixup = getenv("RAYLIBGAME_FLUID_FLAG_FIXUP") != nullptr && atoi(getenv("RAYLIBGAME_FLUID_FLAG_FIXUP")) != 0; // (#747 cheap win 3) default off: the old path is the reference
    gFallVec = EnvFlag("RAYLIBGAME_FLUID_FALL_VEC"); // per substep like gApplyFast, so tests can flip it
    gPressOpen = EnvFlag("RAYLIBGAME_FLUID_PRESSURE_OPEN"); // per substep like gFallVec, so tests can flip it
    RunPass(g, p, list, 0);
    RunPass(g, p, list, 1);
    if (p.columns && !quarter) RunPass(g, p, list, 3); // the column pairs' scaled move (#680)
    RunPass(g, p, list, 2);
}

// (#747 step 2) Fused tick: n substeps in one fan-out per group of at most 4.
void TickFused(Grid& g, const std::vector<int>& list, int slots, int n, bool fullFirst, const Params& p0, const std::function<void(int, Params&)>& beforeSubstep) {
    const int listN = (int)list.size();
    const int W = std::max(1, std::min(listN, CpuThreads()));
    static const bool groupsOn = !(getenv("RAYLIBGAME_FLUID_GROUPS") && atoi(getenv("RAYLIBGAME_FLUID_GROUPS")) == 0);
    static const bool quarterLocal = EnvFlag("FLUID_COL_QUARTER");
    const bool t = gPassTiming;
    if (fullFirst) g.groupsFull = true;

    for (int k0 = 0; k0 < n; k0 += 4) {
        const int m = std::min(4, n - k0);
        Params grp[4];
        for (int j = 0; j < m; ++j) { grp[j] = p0; beforeSubstep(k0 + j, grp[j]); }
        gApplyFast = !(getenv("RAYLIBGAME_FLUID_APPLY_FAST") && atoi(getenv("RAYLIBGAME_FLUID_APPLY_FAST")) == 0);
        gFlagFixup = getenv("RAYLIBGAME_FLUID_FLAG_FIXUP") != nullptr && atoi(getenv("RAYLIBGAME_FLUID_FLAG_FIXUP")) != 0; // (#747 cheap win 3) read per group like gApplyFast
        gFallVec = EnvFlag("RAYLIBGAME_FLUID_FALL_VEC"); // per group like gApplyFast: Pass::fall reads it
        gPressOpen = EnvFlag("RAYLIBGAME_FLUID_PRESSURE_OPEN"); // per substep like gFallVec, so tests can flip it
        PhaseBarrier bar(W);

        // Phase layout: begin at 0 (if !fullFirst && k0 == 0), substeps start at ph=1, 5 phases each.
        const int highestPh = 1 + m * 5 - 1;
        std::vector<double> busy;
        if (t) busy.assign((size_t)((highestPh + 1) * listN), 0.0);

        auto body = [&](int) {
            int ph = (!fullFirst && k0 == 0) ? 0 : 1;
            // Begin phase at 0 only if !fullFirst && k0 == 0: BeginTick's run lambda
            if (ph == 0) {
                bar.runPhase(0, [&](int, int u) {
                    if (u == 0) { g.groupsFull = false; if (listN > 0) g.gcur = 0; }
                    const size_t lo = (size_t)slots * (size_t)u / (size_t)W * 4096;
                    const size_t hi = (size_t)slots * (size_t)(u + 1) / (size_t)W * 4096;
                    std::fill(g.delta.begin() + lo, g.delta.begin() + hi, 0);
                    for (int i = u; i < listN; i += W) {
                        const int s = list[i];
                        std::fill(g.faceN.begin() + (size_t)s * 4096 * 2, g.faceN.begin() + (size_t)(s + 1) * 4096 * 2, Vec4{});
                        uint32_t w[2] = { 0u, 0u };
                        const uint32_t* c = &g.a[(size_t)s * 4096];
                        for (int grp2 = 0; grp2 < 64; ++grp2) {
                            uint32_t any = 0u;
                            for (int k = grp2 * 64; k < grp2 * 64 + 64; ++k) any |= c[k] & 255u;
                            if (any) w[grp2 >> 5] |= 1u << (grp2 & 31);
                        }
                        uint32_t* msk = &g.gmask[(size_t)s * 6];
                        msk[0] |= w[0]; msk[1] |= w[1];
                    }
                });
                ph = 1;
            }

            // Per substep in this group
            for (int j = 0; j < m; ++j) {
                // Gon (solo) at ph
                bar.runPhase(ph, [&](int, int u) {
                    if (u == 0) {
                        if (!groupsOn || g.groupsFull) {
                            for (int s : list) { g.gon[s] = ~0ull; for (int w = 0; w < 6; ++w) g.gmask[(size_t)s * 6 + w] = 0u; }
                            g.gcur = 0;
                            g.groupsFull = false;
                        } else {
                            const int p1 = g.gcur, p2 = (g.gcur + 2) % 3;
                            g.gcur = (g.gcur + 1) % 3;
                            auto wet = [&](int s) -> uint64_t {
                                const uint32_t* m = &g.gmask[(size_t)s * 6];
                                return ((uint64_t)(m[p1 * 2 + 1] | m[p2 * 2 + 1]) << 32) | (uint64_t)(m[p1 * 2] | m[p2 * 2]);
                            };
                            auto wetNb = [&](int s, int face) -> uint64_t { const int o = g.nbr[(size_t)s * 6 + face]; return (o >= 0 && g.processed[o]) ? wet(o) : 0ull; };
                            constexpr uint64_t q0 = 0x1111111111111111ull, q3 = q0 << 3;
                            constexpr uint64_t z0 = 0xFull, z15 = 0xFull << 60;
                            for (int s : list) {
                                const uint64_t w = wet(s);
                                uint64_t on = w | ((w << 1) & ~q0) | ((w >> 1) & ~q3) | (w << 4) | (w >> 4);
                                on |= wetNb(s, 0) | wetNb(s, 1);
                                const uint64_t ym = wetNb(s, 2), yp = wetNb(s, 3);
                                on |= ((ym & q3) >> 3) | ((yp & q0) << 3);
                                const uint64_t zm = wetNb(s, 4), zp = wetNb(s, 5);
                                on |= ((zm & z15) >> 60) | ((zp & z0) << 60);
                                g.gon[s] = on;
                                g.gmask[(size_t)s * 6 + g.gcur * 2] = 0u; g.gmask[(size_t)s * 6 + g.gcur * 2 + 1] = 0u;
                            }
                        }
                    }
                });

                // Pass 0 (vertical/fall) at ph+1
                bar.runPhase(ph + 1, [&](int, int u) {
                    const uint32_t* in = g.a.data();
                    uint32_t* out = g.b.data();
                    const Pass ps{ g, grp[j], 0, in, out };
                    if (listN == 0) return;
                    for (int i = u; i < listN; i += W) {
                        const long long b0 = t ? std::chrono::steady_clock::now().time_since_epoch().count() : 0;
                        const int slot = list[i];
                        const uint64_t on = g.gon[slot];
                        if (on == ~0ull) { for (int local = 0; local < 4096; ++local) ps.cell(slot, local); }
                        else {
                            for (int grp2 = 0; grp2 < 64; ++grp2)
                                if ((on >> grp2) & 1ull)
                                    for (int local = grp2 * 64; local < grp2 * 64 + 64; ++local) ps.cell(slot, local);
                        }
                        if (t) busy[(size_t)(ph + 1) * listN + i] += (std::chrono::steady_clock::now().time_since_epoch().count() - b0) / 1000000.0;
                    }
                });

                // Pass 1 (plan) at ph+2
                bar.runPhase(ph + 2, [&](int, int u) {
                    const uint32_t* in = g.b.data();
                    uint32_t* out = g.a.data();
                    const Pass ps{ g, grp[j], 1, in, out };
                    if (listN == 0) return;
                    for (int i = u; i < listN; i += W) {
                        const long long b0 = t ? std::chrono::steady_clock::now().time_since_epoch().count() : 0;
                        const int slot = list[i];
                        const uint64_t on = g.gon[slot];
                        if (on == ~0ull) { for (int local = 0; local < 4096; ++local) ps.cell(slot, local); }
                        else {
                            for (int grp2 = 0; grp2 < 64; ++grp2)
                                if ((on >> grp2) & 1ull)
                                    for (int local = grp2 * 64; local < grp2 * 64 + 64; ++local) ps.cell(slot, local);
                        }
                        if (t) busy[(size_t)(ph + 2) * listN + i] += (std::chrono::steady_clock::now().time_since_epoch().count() - b0) / 1000000.0;
                    }
                });

                // Pass 3 (column move) at ph+3, only if columns && !quarter
                if (grp[j].columns && !quarterLocal) {
                    bar.runPhase(ph + 3, [&](int, int u) {
                        const uint32_t* in = g.b.data();
                        uint32_t* out = g.a.data();
                        const Pass ps{ g, grp[j], 3, in, out };
                        if (listN == 0) return;
                        for (int i = u; i < listN; i += W) {
                            const long long b0 = t ? std::chrono::steady_clock::now().time_since_epoch().count() : 0;
                            const int slot = list[i];
                            const uint64_t on = g.gon[slot];
                            if (on == ~0ull) { for (int local = 0; local < 4096; ++local) ps.cell(slot, local); }
                            else {
                                for (int grp2 = 0; grp2 < 64; ++grp2)
                                    if ((on >> grp2) & 1ull)
                                        for (int local = grp2 * 64; local < grp2 * 64 + 64; ++local) ps.cell(slot, local);
                            }
                            if (t) busy[(size_t)(ph + 3) * listN + i] += (std::chrono::steady_clock::now().time_since_epoch().count() - b0) / 1000000.0;
                        }
                    });
                }

                // Pass 2 (apply) at ph+4
                bar.runPhase(ph + 4, [&](int, int u) {
                    const uint32_t* in = g.b.data();
                    uint32_t* out = g.a.data();
                    const Pass ps{ g, grp[j], 2, in, out };
                    if (listN == 0) return;
                    for (int i = u; i < listN; i += W) {
                        const long long b0 = t ? std::chrono::steady_clock::now().time_since_epoch().count() : 0;
                        const int slot = list[i];
                        const uint64_t on = g.gon[slot];
                        if (on == ~0ull) { for (int local = 0; local < 4096; ++local) ps.cell(slot, local); }
                        else {
                            for (int grp2 = 0; grp2 < 64; ++grp2)
                                if ((on >> grp2) & 1ull)
                                    for (int local = grp2 * 64; local < grp2 * 64 + 64; ++local) ps.cell(slot, local);
                        }
                        if (gFlagFixup) FlushFlagFixup(g, slot); // (#747 cheap win 3) the fused runner's apply pass owns its slot on this thread too
                        if (t) busy[(size_t)(ph + 4) * listN + i] += (std::chrono::steady_clock::now().time_since_epoch().count() - b0) / 1000000.0;
                    }
                });

                ph += 5;
            }
        };
        ParallelParts(WorldJobs(), W, body, -3.0f, JobTag::Fluid);

        // Timing: sum each parallel phase's slice into gPassBusyMs[pass]
        if (t) {
            for (int j = 0; j < m; ++j) {
                int sp = 1 + j * 5; // substeps always start at ph=1
                double s0 = 0, s1 = 0, s3 = 0, s2 = 0;
                for (int i = 0; i < listN; ++i) {
                    s0 += busy[(size_t)(sp + 1) * listN + i];
                    s1 += busy[(size_t)(sp + 2) * listN + i];
                    s3 += busy[(size_t)(sp + 3) * listN + i];
                    s2 += busy[(size_t)(sp + 4) * listN + i];
                }
                gPassBusyMs[0] += s0;
                gPassBusyMs[1] += s1;
                gPassBusyMs[3] += s3;
                gPassBusyMs[2] += s2;
            }
        }
    }
}

float HalfRound(float f) { return H(f); } // tests (#968): the half rounding the shader's packHalf2x16 must match

// The drawn current (#677, #3418): the CPU twin of fluid_flowpack.comp's column branch. The column kernel stores a run's pair
// flows (Q, and the units each pair planned) in the run's BOTTOM cell and nothing in the cells above, so the current is read
// there and spread over the run's wetted depth, not from the surface cell (which is empty: deep water drew no current).
void ColumnCurrent(const Grid& g, const Params& p, int slot, int16_t* out) {
    const float cs = p.cellSize, unitFlow = 1.0f / (p.dt * p.units); // unitFlow: m^3/s for one unit moved a substep
    for (int col = 0; col < 256; ++col) {
        float depth = 0.0f, vx = 0.0f, vy = 0.0f; // m, m/s
        int bottom = -1;
        for (int z = 0; z < 16; ++z) {
            const int gi = slot * 4096 + col + 256 * z;
            const uint32_t c = g.a[gi];
            if ((c & 255u) == 0u || (((c >> 8) & 255u) & 1u)) { depth = 0.0f; bottom = -1; continue; }
            if (bottom < 0) bottom = gi;
            depth += (float)(c & 255u) / 255.0f * cs;
            bool top = true;
            if (z + 1 < 16) { const uint32_t a = g.a[gi + 256]; top = (a & 255u) == 0u || (((a >> 8) & 255u) & 1u); }
            if (!top) continue;
            const Vec4 Q = g.faceN[(size_t)2 * bottom], U = g.faceN[(size_t)2 * bottom + 1];
            const auto sgn = [](float v) { return v > 0.0f ? 1.0f : v < 0.0f ? -1.0f : 0.0f; };
            const float area = cs * std::max(depth, 0.02f);
            vx = (sgn(Q.x) * U.x - sgn(Q.z) * U.z) * unitFlow / area;
            vy = (sgn(Q.y) * U.y - sgn(Q.w) * U.w) * unitFlow / area;
        }
        out[2 * col] = (int16_t)std::clamp(std::round(vx * 100.0f), -32000.0f, 32000.0f);
        out[2 * col + 1] = (int16_t)std::clamp(std::round(vy * 100.0f), -32000.0f, 32000.0f);
    }
}

// The column record (#3450; layout and classes in fluidkernel.h). Keep it line for line with columnRecord() in
// resources/compute/fluid_flowpack.comp: the two must return equal words.
uint32_t ColumnRecord(const uint32_t col[16], uint32_t above, uint32_t below, int filmMin) {
    constexpr uint32_t SOLID = 1u, STATIC = 4u, DUG = 8u; // WaterField::kSolid, kStatic, kDug
    const auto flags = [](uint32_t c) { return (c >> 8) & 255u; };
    const auto solid = [&](uint32_t c) { return c != kNoCell && (flags(c) & SOLID) != 0u; };
    const auto wet = [&](uint32_t c) { return c != kNoCell && (c & 255u) != 0u && (flags(c) & SOLID) == 0u; };
    int runs = 0, zb = -1, zt = -1; // zb, zt: the highest run's bottom and top rows
    bool inRun = false, mixed = false, held = true, dug = false; // held: every wet cell is generated water at its level
    uint32_t kind0 = 8u;
    for (int z = 0; z < 16; ++z) {
        const uint32_t c = col[z], fl = flags(c);
        if ((fl & SOLID) == 0u && (fl & DUG) != 0u) dug = true;
        if (!wet(c)) { inRun = false; continue; }
        if (!inRun) { ++runs; zb = z; inRun = true; }
        zt = z;
        const uint32_t k = fl >> 5;
        if (kind0 == 8u) kind0 = k; else if (k != kind0) mixed = true;
        if ((fl & STATIC) == 0u || k != 0u) held = false;
    }
    if (runs == 0) return 0u;
    const uint32_t top = col[zt], bot = col[zb];
    const uint32_t kind = flags(top) >> 5;
    const uint32_t surface = (uint32_t)zt * 255u + std::min(255u, (top >> 24) + (top & 255u));
    const uint32_t bed = (uint32_t)zb * 255u + (bot >> 24);
    const bool joinsAbove = zt == 15 && wet(above);
    const bool joinsBelow = zb == 0 && (bot >> 24) == 0u && wet(below);
    if (joinsAbove && (flags(above) >> 5) != kind) mixed = true;
    if (joinsBelow && (flags(below) >> 5) != (flags(bot) >> 5)) mixed = true;
    uint32_t cls;
    if (held && !dug) cls = kColGenerated;
    else if (runs > 1 || mixed) cls = kColComplex;
    else if (joinsAbove) cls = kColNone;
    else if (zt < 15 ? solid(col[zt + 1]) : solid(above)) cls = kColComplex; // a roof on the run
    else {
        const bool supported = (bot >> 24) != 0u || (zb > 0 ? solid(col[zb - 1]) : (below == kNoCell || solid(below) || wet(below)));
        if (!supported) cls = kColComplex; // hanging: falling water
        else if (!joinsBelow && (int)(surface - bed) < filmMin) cls = kColNone; // a film too thin to draw
        else cls = kColSimple;
    }
    return surface | (bed << 12) | (kind << 24) | (cls << 27) | ((joinsBelow ? 1u : 0u) << 29) | ((joinsAbove ? 1u : 0u) << 30);
}

} // namespace FluidKernel

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#869): the CPU fluid kernel on a few bricks: exact conservation, determinism, the 255 clamp ----
#include "unit_helpers.h"

namespace {
using namespace FluidKernel;
constexpr uint32_t kSolidFlag = 1u; // flags bit 0 (fluid_step.comp's SOLID)
inline uint32_t Cell(uint32_t fill, uint32_t flags = 0u) { return (fill & 255u) | (flags << 8); }
inline int Idx(int x, int y, int z) { return x + 16 * y + 256 * z; }

// Params as the game sets them for water (fluid.cpp: kindVisc 5, kindMinSpread 10, KindFriction) on 0.25 m cells.
Params WaterParams() {
    Params p;
    for (int k = 0; k < 8; ++k) { p.minSpread[k] = 10; p.visc[k] = 5; p.frictionLin[k] = 0.05f; p.frictionQuad[k] = 0.005f; }
    p.dt = 1.0f / 120.0f;
    p.setCell(0.25f, 32);
    p.evaporate = false;
    return p;
}

// `n` bricks in a row along x (each one's +x face to the next), every one processed; a solid floor at z = 0 and a dam
// of solid cells at x = 8 of brick 0 (rows y 0..15) holding a block of water behind it, which `removeDam` takes away.
Grid DamBreak(int n, bool removeDam) {
    Grid g;
    g.resize(n);
    for (int s = 0; s < n; ++s) {
        g.processed[s] = 1;
        if (s > 0) g.nbr[(size_t)s * 6 + 0] = s - 1;
        if (s + 1 < n) g.nbr[(size_t)s * 6 + 1] = s + 1;
        for (int y = 0; y < 16; ++y) for (int x = 0; x < 16; ++x) g.a[(size_t)s * 4096 + Idx(x, y, 0)] = Cell(0, kSolidFlag);
    }
    for (int z = 1; z < 12; ++z) for (int y = 0; y < 16; ++y) for (int x = 0; x < 8; ++x) g.a[Idx(x, y, z)] = Cell(255);
    if (!removeDam) for (int z = 1; z < 16; ++z) for (int y = 0; y < 16; ++y) g.a[Idx(8, y, z)] = Cell(0, kSolidFlag);
    g.b = g.a;
    return g;
}
uint64_t TotalFill(const Grid& g) { uint64_t t = 0; for (uint32_t c : g.a) t += c & 255u; return t; }
std::vector<int> AllSlots(int n) { std::vector<int> l(n); for (int i = 0; i < n; ++i) l[i] = i; return l; }
void RunSubsteps(Grid& g, const Params& p, int substeps) {
    const std::vector<int> list = AllSlots((int)g.processed.size());
    BeginTick(g, list, (int)g.processed.size());
    for (int k = 0; k < substeps; ++k) Substep(g, p, list);
}
}

// Water moves but is neither made nor lost: the total fill is the same to the unit after every substep (#840).
TEST(FluidKernel, DamBreakConservesWaterExactly) {
    const Params p = WaterParams();
    Grid g = DamBreak(3, true);
    const uint64_t before = TotalFill(g);
    ASSERT_EQ(before, 11ull * 16 * 8 * 255);
    const std::vector<int> list = AllSlots(3);
    BeginTick(g, list, 3);
    int moved = 0;
    for (int k = 0; k < 600; ++k) { // 5 s
        Substep(g, p, list);
        ASSERT_EQ(TotalFill(g), before) << "substep " << k;
    }
    for (int x = 9; x < 16; ++x) moved += (int)(g.a[Idx(x, 8, 1)] & 255u);
    uint64_t inLater = 0;
    for (size_t i = 4096; i < g.a.size(); ++i) inLater += g.a[i] & 255u;
    EXPECT_GT(moved, 0) << "the water left the dam";
    EXPECT_GT(inLater, 0u) << "and crossed into the next brick";
}

TEST(FluidKernel, DryCellSkipIsBitIdentical) {
    // The same mixed wet / dry / solid fixture run twice: once with the dry-cell skip (#747, the default path), once
    // over every cell (groupsFull = true before every Substep). The result must be bit-identical (#747).
    const Params p = WaterParams();
    Grid skip = DamBreak(2, true);
    Grid full = DamBreak(2, true);
    const std::vector<int> list = AllSlots(2);
    BeginTick(skip, list, 2);
    BeginTick(full, list, 2);
    for (int k = 0; k < 40; ++k) {
        Substep(skip, p, list);
        if (k == 0) EXPECT_NE(skip.gon[1], ~0ull) << "brick 1 has dry groups: the skip is active";
        full.groupsFull = true; // BeginTick and every Substep clear it; the full path needs it every substep
        Substep(full, p, list);
    }
    for (size_t i = 0; i < skip.a.size(); ++i)
        ASSERT_EQ(skip.a[i], full.a[i]) << "cell " << i << " after 40 substeps";
    for (size_t i = 0; i < skip.pr.size(); ++i) ASSERT_EQ(skip.pr[i], full.pr[i]) << "pr " << i;
    for (size_t i = 0; i < skip.prN.size(); ++i) ASSERT_EQ(skip.prN[i], full.prN[i]) << "prN " << i;
    EXPECT_EQ(skip.flags[0], full.flags[0]);
    EXPECT_EQ(skip.flags[1], full.flags[1]);
}

// (#747) apply fast path identity: identical grids after 60 substeps, RAYLIBGAME_FLUID_APPLY_FAST=0 vs unset, column and face modes, DamBreak rig.
TEST(FluidKernel, ApplyFastIsBitIdentical) {
    // w64devkit has no POSIX setenv/unsetenv. Always a value: an empty one would read as =0 (off).
    auto setApplyFast = [](const char* n, const char* v) {
#ifdef _WIN32
        _putenv_s(n, v);
#else
        setenv(n, v, 1);
#endif
    };
    const char* name = "RAYLIBGAME_FLUID_APPLY_FAST";
    const std::string saved = getenv(name) ? getenv(name) : "1"; // a copy: putenv may move the environment's strings
    auto runRig = [name, &setApplyFast](bool fast, bool columns) -> Grid {
        setApplyFast(name, fast ? "1" : "0");
        Params p = WaterParams();
        p.evaporate = true;
        p.filmEvap = true; // films of 10..19 units (past minSpread, under filmEvapUnits) must still evaporate
        p.columns = columns;
        Grid g = DamBreak(3, true);
        for (int z = 12; z < 16; ++z) for (int y = 4; y < 12; ++y) for (int x = 2; x < 6; ++x) g.a[Idx(x, y, z)] = Cell(255);
        for (int z = 1; z < 3; ++z) for (int y = 0; y < 16; ++y) for (int x = 0; x < 16; ++x) g.a[(size_t)1 * 4096 + Idx(x, y, z)] = Cell(255);
        for (int z = 1; z < 16; ++z) for (int y = 0; y < 16; ++y) for (int x = 0; x < 4; ++x) g.a[(size_t)2 * 4096 + Idx(x, y, z)] = Cell(0, kSolidFlag);
        for (int y = 0; y < 16; ++y) for (int x = 4; x < 16; ++x) g.a[(size_t)2 * 4096 + Idx(x, y, 1)] = Cell(12); // a uniform film at rest (a lone film would spread first)
        g.b = g.a;
        RunSubsteps(g, p, 60);
        return g;
    };
    for (int mode = 0; mode < 2; ++mode) {
        const bool columns = mode == 0;
        const Grid off = runRig(false, columns);
        const Grid on = runRig(true, columns);
        setApplyFast(name, saved.c_str()); // "1" is the default (on)
        const char* m = columns ? "col." : "face.";
        ASSERT_EQ(off.a[(size_t)2 * 4096 + Idx(10, 8, 1)] & 255u, 0u) << m << "the seeded film evaporated (else the rig is vacuous)";
        ASSERT_EQ(on.a, off.a) << m << "a";
        ASSERT_EQ(on.b, off.b) << m << "b";
        ASSERT_EQ(on.pr, off.pr) << m << "pr";
        ASSERT_EQ(on.carry, off.carry) << m << "carry";
        ASSERT_EQ(on.flags, off.flags) << m << "flags";
        ASSERT_EQ(on.gmask, off.gmask) << m << "gmask";
        for (size_t i = 0; i < off.faceP.size(); ++i) {
            ASSERT_EQ(on.faceP[i].x, off.faceP[i].x) << m << "faceP[" << i << "].x";
            ASSERT_EQ(on.faceP[i].y, off.faceP[i].y) << m << "faceP[" << i << "].y";
            ASSERT_EQ(on.faceP[i].z, off.faceP[i].z) << m << "faceP[" << i << "].z";
            ASSERT_EQ(on.faceP[i].w, off.faceP[i].w) << m << "faceP[" << i << "].w";
        }
    }
}

// (#747 cheap win 3) flag fix-up split identity: identical grids after 60 substeps, RAYLIBGAME_FLUID_FLAG_FIXUP=0 vs =1, column and face modes, DamBreak rig.
TEST(FluidKernel, FlagFixupSplitIsBitIdentical) {
    // w64devkit has no POSIX setenv/unsetenv. Always a value: an empty one would read as =0 (off).
    auto setApplyFast = [](const char* n, const char* v) {
#ifdef _WIN32
        _putenv_s(n, v);
#else
        setenv(n, v, 1);
#endif
    };
    const char* name = "RAYLIBGAME_FLUID_FLAG_FIXUP";
    const std::string saved = getenv(name) ? getenv(name) : "0"; // the default is off: the old path is the reference
    auto runRig = [name, &setApplyFast](bool fast, bool columns) -> Grid {
        setApplyFast(name, fast ? "1" : "0");
        Params p = WaterParams();
        p.evaporate = true;
        p.filmEvap = true; // films of 10..19 units (past minSpread, under filmEvapUnits) must still evaporate
        p.columns = columns;
        Grid g = DamBreak(3, true);
        for (int z = 12; z < 16; ++z) for (int y = 4; y < 12; ++y) for (int x = 2; x < 6; ++x) g.a[Idx(x, y, z)] = Cell(255);
        for (int z = 1; z < 3; ++z) for (int y = 0; y < 16; ++y) for (int x = 0; x < 16; ++x) g.a[(size_t)1 * 4096 + Idx(x, y, z)] = Cell(255);
        for (int z = 1; z < 16; ++z) for (int y = 0; y < 16; ++y) for (int x = 0; x < 4; ++x) g.a[(size_t)2 * 4096 + Idx(x, y, z)] = Cell(0, kSolidFlag);
        for (int y = 0; y < 16; ++y) for (int x = 4; x < 16; ++x) g.a[(size_t)2 * 4096 + Idx(x, y, 1)] = Cell(12); // a uniform film at rest (a lone film would spread first)
        g.b = g.a;
        RunSubsteps(g, p, 60);
        return g;
    };
    for (int mode = 0; mode < 2; ++mode) {
        const bool columns = mode == 0;
        const Grid off = runRig(false, columns);
        const Grid on = runRig(true, columns);
        setApplyFast(name, saved.c_str()); // off is the default
        const char* m = columns ? "col." : "face.";
        ASSERT_EQ(off.a[(size_t)2 * 4096 + Idx(10, 8, 1)] & 255u, 0u) << m << "the seeded film evaporated (else the rig is vacuous)";
        bool anyWet = false; for (uint32_t w : off.gmask) anyWet |= w != 0u; // brick 0 is a full lake: every substep marks its groups
        EXPECT_TRUE(anyWet) << m << "the wet mask was written (else the rig is vacuous)";
        ASSERT_EQ(on.a, off.a) << m << "a";
        ASSERT_EQ(on.b, off.b) << m << "b";
        ASSERT_EQ(on.pr, off.pr) << m << "pr";
        ASSERT_EQ(on.carry, off.carry) << m << "carry";
        ASSERT_EQ(on.flags, off.flags) << m << "flags";
        ASSERT_EQ(on.gmask, off.gmask) << m << "gmask";
        for (size_t i = 0; i < off.faceP.size(); ++i) {
            ASSERT_EQ(on.faceP[i].x, off.faceP[i].x) << m << "faceP[" << i << "].x";
            ASSERT_EQ(on.faceP[i].y, off.faceP[i].y) << m << "faceP[" << i << "].y";
            ASSERT_EQ(on.faceP[i].z, off.faceP[i].z) << m << "faceP[" << i << "].z";
            ASSERT_EQ(on.faceP[i].w, off.faceP[i].w) << m << "faceP[" << i << "].w";
        }
    }
}

TEST(FluidKernel, FlagFixupDeferralMatchesDirectWrites) {
    // (#747 cheap win 3) deferred writes flush to exactly the bits the old direct writes set: every local
    // 0..4095, every tag (0 changed, 1 wet, 2..7 = faces 0..5), every gcur.
    Grid g; g.resize(1);
    for (int gcur = 0; gcur < 3; ++gcur) {
        g.gcur = gcur;
        for (int tag = 0; tag < 8; ++tag) {
            uint32_t ef = 0u, ew[2] = { 0u, 0u };
            for (int local = 0; local < 4096; ++local) {
                if (tag == 0) ef = 1u;
                else if (tag == 1) ew[local >> 11] |= 1u << ((local >> 6) & 31);
                else ef |= 1u << (1 + (tag - 2));
            }
            g.flags[0] = 0u; g.gmask[(size_t)gcur * 2] = 0u; g.gmask[(size_t)gcur * 2 + 1] = 0u;
            tFlagFixup.clear();
            for (int local = 0; local < 4096; ++local) pushFlagFixup(local, tag);
            FlushFlagFixup(g, 0);
            ASSERT_EQ(g.flags[0], ef) << "gcur " << gcur << " tag " << tag;
            ASSERT_EQ(g.gmask[(size_t)gcur * 2], ew[0]) << "tag " << tag;
            ASSERT_EQ(g.gmask[(size_t)gcur * 2 + 1], ew[1]) << "tag " << tag;
        }
    }
}

// A 5 % sloped bed over 3 bricks with `waterUnits` of water on the first two bricks.
static Grid SlopedSheet(int waterUnits) {
    Grid g = DamBreak(3, true);
    // Bed falls 5 %: b(X) = 650 - (int)(12.75*X + 0.5) (12.75 units/cell), X = 0..47 (3 bricks)
    for (int s = 0; s < 3; ++s) {
        for (int x = 0; x < 16; ++x) {
            const int X = s * 16 + x;
            const int b = 650 - (int)(12.75 * X + 0.5);
            const int q = b / 255;
            const int r = b % 255;
            for (int y = 0; y < 16; ++y) {
                // rows z=0..q-1 solid
                for (int z = 0; z < q; ++z) g.a[(size_t)s * 4096 + Idx(x, y, z)] = Cell(0, kSolidFlag);
                // bed cell z=q: r>240 -> solid (snap to a full row), else ground share r
                if (r > 240) {
                    g.a[(size_t)s * 4096 + Idx(x, y, q)] = Cell(0, kSolidFlag);
                } else {
                    g.a[(size_t)s * 4096 + Idx(x, y, q)] = Cell(0) | ((uint32_t)r << 24);
                }
                // above: Cell(0)
                for (int z = q + 1; z < 16; ++z) g.a[(size_t)s * 4096 + Idx(x, y, z)] = Cell(0);
            }
        }
    }
    // Water columns X=0..31: waterUnits (r>240 -> Cell(waterUnits) at z=q+1, else fill in the bed cell); dry X=32..47: none
    for (int s = 0; s < 2; ++s) { // X=0..31 covers bricks 0 and 1
        for (int x = 0; x < 16; ++x) {
            const int X = s * 16 + x;
            const int b = 650 - (int)(12.75 * X + 0.5);
            const int q = b / 255;
            const int r = b % 255;
            for (int y = 0; y < 16; ++y) {
                if (r > 240) {
                    g.a[(size_t)s * 4096 + Idx(x, y, q + 1)] = Cell((uint32_t)waterUnits);
                } else {
                    // Guard for room: keep the ground share r and split waterUnits over the bed cell and the one above it.
                    const int inBed = (r + waterUnits > 255) ? (255 - r) : waterUnits;
                    const int remainder = waterUnits - inBed;
                    g.a[(size_t)s * 4096 + Idx(x, y, q)] = Cell((uint32_t)inBed) | ((uint32_t)r << 24);
                    if (remainder > 0) {
                        g.a[(size_t)s * 4096 + Idx(x, y, q + 1)] = Cell((uint32_t)remainder);
                    }
                }
            }
        }
    }
    // The wall at x=0 is the domain edge (nbr = -1); add no wall cells.
    g.b = g.a;
    return g;
}

// (#747) The branch-free twin downFluxVec must match downFlux on the early-out and boundary combinations.
TEST(FluidKernel, FallVecDownFluxSpotMatchesOld) {
    const std::vector<std::tuple<uint32_t, uint32_t, bool, bool>> cases = {
        { 255u, 255u, true, true },
        { 200u, 100u | (255u << 24), true, true },
        { 30u, 10u | (200u << 24), true, true },
        { 0u, 255u, true, true },
        { 255u | (1u << 8), 255u, true, true },
        { 255u, 255u | (1u << 8), true, true },
        { 255u, 255u | (2u << 8), true, true },
        { 200u, 100u | ((2u | 16u) << 8), true, true },
        { 200u | (2u << 8), 100u, true, true },
        { 200u | (2u << 8), 100u | (8u << 8), true, true },
        { 60u | (3u << 13), 60u | (5u << 13), true, true },
        { 60u | (3u << 13), 60u | (3u << 13), true, true },
        { 255u, 255u, false, true },
        { 255u, 255u, true, false },
    };
    for (const auto& [u, l, lProc, lExists] : cases) {
        EXPECT_EQ(FluidKernel::Pass::downFluxVec(u, l, lProc, lExists), FluidKernel::Pass::downFlux(u, l, lProc, lExists))
            << "u=" << u << " l=" << l << " lProc=" << lProc << " lExists=" << lExists;
    }
}

TEST(FluidKernel, FallVecDownFluxExhaustive) {
    // Loop A: fu, fl, shut each 0..255
    for (int fu = 0; fu <= 255; ++fu) {
        for (int fl = 0; fl <= 255; ++fl) {
            for (int shut = 0; shut <= 255; ++shut) {
                uint32_t u = (uint32_t)fu;
                uint32_t l = (uint32_t)fl | ((uint32_t)shut << 24);
                bool lProc = true, lExists = true;
                ASSERT_EQ(FluidKernel::Pass::downFluxVec(u, l, lProc, lExists), FluidKernel::Pass::downFlux(u, l, lProc, lExists))
                    << "fu=" << fu << " fl=" << fl << " shut=" << shut;
            }
        }
    }
    // Loop B: fu, fl in {0,1,254,255}; uf 0..3 (SOLID=1, SOURCE=2); lf 0..15 (SOLID=1, SOURCE=2, DUG=8, SINK=16);
    //         pe 0..3 (bit0 = lProc, bit1 = lExists); shut in {0,255}; same in {0,1} (ku = 0, kl = same ? 0 : 7)
    const int fu_vals[] = {0, 1, 254, 255};
    const int fl_vals[] = {0, 1, 254, 255};
    for (int fi = 0; fi < 4; ++fi) {
        int fu = fu_vals[fi];
        for (int fj = 0; fj < 4; ++fj) {
            int fl = fl_vals[fj];
            for (int uf = 0; uf < 4; ++uf) {
                for (int lf = 0; lf < 16; ++lf) {
                    for (int pe = 0; pe < 4; ++pe) {
                        for (int shut = 0; shut <= 255; shut += 255) {
                            for (int same = 0; same <= 1; ++same) {
                                int ku = 0;
                                int kl = same ? 0 : 7;
                                uint32_t u = (uint32_t)fu | (((uint32_t)uf | ((uint32_t)ku << 5)) << 8);
                                uint32_t l = (uint32_t)fl | (((uint32_t)lf | ((uint32_t)kl << 5)) << 8) | ((uint32_t)shut << 24);
                                bool lProc = (pe & 1) != 0;
                                bool lExists = (pe & 2) != 0;
                                ASSERT_EQ(FluidKernel::Pass::downFluxVec(u, l, lProc, lExists), FluidKernel::Pass::downFlux(u, l, lProc, lExists))
                                    << "fu=" << fu << " fl=" << fl << " uf=" << uf << " lf=" << lf << " pe=" << pe << " shut=" << shut << " same=" << same;
                            }
                        }
                    }
                }
            }
        }
    }
}

// Characterises #2762 without the carry (FLUID_CARRY=0, the old behaviour): a pair planning under 1 unit a substep moves nothing.
// The carry, on by default since 2026-12-10, drains the same sheet (the twin test below).
TEST(FluidKernel, ThinSheetOnASlopeStalls) {
    Params p = WaterParams();
    p.columns = true;
    p.carry = false;
    Grid g = SlopedSheet(18);
    const std::vector<uint32_t> start = g.a;
    RunSubsteps(g, p, 600); // 5 s
    // (1) the fill sum over brick 2 (X>=32, all y, z) of g.a[2*4096+Idx(x,y,z)] & 255u is 0
    uint64_t fillBrick2 = 0;
    for (int x = 0; x < 16; ++x) for (int y = 0; y < 16; ++y) for (int z = 0; z < 16; ++z)
        fillBrick2 += g.a[2 * 4096 + Idx(x, y, z)] & 255u;
    EXPECT_EQ(fillBrick2, 0u) << "water reached brick 2";
    // (2) every fill (c & 255u) equals its start value (flags may change)
    for (size_t i = 0; i < g.a.size(); ++i) {
        EXPECT_EQ(g.a[i] & 255u, start[i] & 255u) << "cell " << i << " changed fill";
    }
}

// Control for ThinSheetOnASlopeStalls (#2762): the same 5 % slope with a 60-unit (5.9 cm) sheet plans over 1 unit a substep and drains.
TEST(FluidKernel, ThickSheetOnTheSameSlopeDrains) {
    Params p = WaterParams();
    p.columns = true;
    Grid g = SlopedSheet(60);
    const uint64_t before = TotalFill(g);
    RunSubsteps(g, p, 600); // 5 s
    uint64_t fillBrick2 = 0;
    for (int x = 0; x < 16; ++x) for (int y = 0; y < 16; ++y) for (int z = 0; z < 16; ++z)
        fillBrick2 += g.a[2 * 4096 + Idx(x, y, z)] & 255u;
    EXPECT_GT(fillBrick2, 1000u) << "a 60-unit sheet should run down the slope into brick 2";
    EXPECT_EQ(TotalFill(g), before) << "and no water is created or lost";
    printf("thick sheet: units in brick 2 after 5 s: %llu\n", (unsigned long long)fillBrick2);
}

// #3418: the drawn current of a deep column that moves. The column kernel stores the pair flows in the run's bottom cell, the
// surface cell's record is empty: reading it drew 0 in water deeper than one cell. A pool held by a dam draws ~0.
TEST(FluidKernel, DeepMovingColumnPublishesItsCurrent) {
    Params p = WaterParams();
    p.columns = true;
    int16_t cur[512];
    // The dam taken away: 11 cells of water spread east over the floor.
    Grid g = DamBreak(3, true);
    RunSubsteps(g, p, 40);
    ColumnCurrent(g, p, 0, cur);
    int fastest = 0;
    for (int x = 4; x < 8; ++x) {
        const int east = cur[2 * (x + 16 * 8)];
        EXPECT_GE(east, 0) << "column " << x << " runs towards +x";
        fastest = std::max(fastest, east);
        EXPECT_LT(std::abs(cur[2 * (x + 16 * 8) + 1]), 5) << "and not sideways";
    }
    EXPECT_GT(fastest, 10) << "a moving 11-cell column draws over 10 cm/s east";
    // The same water behind its dam stands still.
    Grid still = DamBreak(3, false);
    RunSubsteps(still, p, 40);
    ColumnCurrent(still, p, 0, cur);
    int worst = 0;
    for (int i = 0; i < 512; ++i) worst = std::max(worst, (int)std::abs(cur[i]));
    EXPECT_LT(worst, 5) << "a pool behind its dam draws under 5 cm/s";
}

// ---- The water surface's column record (#3450): the C++ rule on hand-made columns ----
namespace {
constexpr int kFilmMin = 5; // WaterField::FilmMinFill() at 0.25 m cells
constexpr uint32_t kStaticFlag = 4u, kDugFlag = 8u;
inline uint32_t Shut(uint32_t cell, uint32_t share) { return cell | (share << 24); } // with a ground share
struct Column {
    uint32_t c[16] = {};
    uint32_t above = kNoCell, below = kNoCell;
    Column& floor(int rows) { for (int z = 0; z < rows; ++z) c[z] = Cell(0, kSolidFlag); return *this; }
    Column& set(int z, uint32_t cell) { c[z] = cell; return *this; }
    uint32_t rec() const { return ColumnRecord(c, above, below, kFilmMin); }
};
}

TEST(FluidColumnRecord, AnEmptyColumnIsZero) {
    EXPECT_EQ(Column().rec(), 0u);
    EXPECT_EQ(Column().floor(16).rec(), 0u) << "solid rock";
    EXPECT_EQ(Column().floor(3).set(8, Cell(200, kSolidFlag)).rec(), 0u) << "a solid cell's fill is not water";
}

TEST(FluidColumnRecord, OneRunOnAFloorIsSimple) {
    // Rows 0-1 rock, rows 2-3 full, row 4 holds 100: the surface stands at 4 * 255 + 100, the bed at 2 * 255.
    const uint32_t r = Column().floor(2).set(2, Cell(255)).set(3, Cell(255)).set(4, Cell(100)).rec();
    EXPECT_EQ(ColClass(r), kColSimple);
    EXPECT_EQ(ColSurface(r), 4 * 255 + 100);
    EXPECT_EQ(ColBed(r), 2 * 255);
    EXPECT_EQ(ColKind(r), 0);
    EXPECT_FALSE(ColJoinsBelow(r));
    EXPECT_FALSE(ColJoinsAbove(r));
    // A kind rides along (flags bits 5-7), and a ground share lifts bed and surface alike.
    const uint32_t oil = Column().floor(2).set(2, Shut(Cell(90, 2u << 5), 60)).rec();
    EXPECT_EQ(ColClass(oil), kColSimple);
    EXPECT_EQ(ColKind(oil), 2);
    EXPECT_EQ(ColBed(oil), 2 * 255 + 60);
    EXPECT_EQ(ColSurface(oil), 2 * 255 + 150);
    // A cell resting on its own ground share needs no solid cell under it.
    EXPECT_EQ(ColClass(Column().set(6, Shut(Cell(80), 40)).rec()), kColSimple);
}

TEST(FluidColumnRecord, TwoRunsOrTwoKindsAreComplex) {
    // A pool on the floor and a second layer on a ledge above it.
    const uint32_t two = Column().floor(1).set(1, Cell(255)).set(2, Cell(40)).set(6, Cell(0, kSolidFlag)).set(7, Cell(120)).rec();
    EXPECT_EQ(ColClass(two), kColComplex);
    EXPECT_EQ(ColSurface(two), 7 * 255 + 120) << "the record still names the highest run";
    EXPECT_EQ(ColBed(two), 7 * 255);
    // Oil resting on water: one run, two kinds.
    EXPECT_EQ(ColClass(Column().floor(1).set(1, Cell(255)).set(2, Cell(60, 1u << 5)).rec()), kColComplex);
}

TEST(FluidColumnRecord, RoofedAndHangingWaterAreComplex) {
    // A full cell under rock, and a part-filled one: both are under a roof.
    EXPECT_EQ(ColClass(Column().floor(2).set(2, Cell(255)).set(3, Cell(0, kSolidFlag)).rec()), kColComplex);
    EXPECT_EQ(ColClass(Column().floor(2).set(2, Cell(130)).set(3, Cell(0, kSolidFlag)).rec()), kColComplex);
    // Water over an open dry cell is falling.
    EXPECT_EQ(ColClass(Column().floor(2).set(5, Cell(90)).rec()), kColComplex);
}

TEST(FluidColumnRecord, AFilmUnderFilmMinFillIsNotDrawn) {
    const uint32_t thin = Column().floor(3).set(3, Cell(kFilmMin - 1)).rec();
    EXPECT_EQ(ColClass(thin), kColNone);
    EXPECT_EQ(ColSurface(thin), 3 * 255 + kFilmMin - 1) << "its heights stay in the record";
    EXPECT_EQ(ColClass(Column().floor(3).set(3, Cell(kFilmMin)).rec()), kColSimple) << "at the limit it is drawn";
    EXPECT_EQ(ColClass(Column().set(3, Shut(Cell(kFilmMin - 1), 200)).rec()), kColNone) << "the same on a ground share";
}

TEST(FluidColumnRecord, GeneratedWaterIsGeneratedUnlessDug) {
    const uint32_t sea = Cell(255, 2u | kStaticFlag); // a source held at the generated level
    EXPECT_EQ(ColClass(Column().floor(2).set(2, sea).set(3, sea).rec()), kColGenerated);
    EXPECT_EQ(ColClass(Column().floor(2).set(2, sea).set(3, Cell(0, kDugFlag)).rec()), kColSimple) << "an edit opened the column: the simulation's";
    EXPECT_EQ(ColClass(Column().floor(2).set(2, sea).set(3, Cell(200)).rec()), kColSimple) << "poured water on top: the simulation's";
}

TEST(FluidColumnRecord, ARunAtTheBricksBorderReadsTheNeighbourBricks) {
    Column top = Column().floor(14);
    top.set(14, Cell(255)).set(15, Cell(255));
    // No brick above, or a dry open cell there: open, the surface is the brick's top.
    EXPECT_EQ(ColClass(top.rec()), kColSimple);
    EXPECT_EQ(ColSurface(top.rec()), 16 * 255);
    top.above = Cell(0);
    EXPECT_EQ(ColClass(top.rec()), kColSimple);
    // Water above: the run goes on up, the surface is the upper brick's.
    top.above = Cell(30);
    EXPECT_EQ(ColClass(top.rec()), kColNone);
    EXPECT_TRUE(ColJoinsAbove(top.rec()));
    // Rock above: a roof. Another fluid above: two kinds.
    top.above = Cell(0, kSolidFlag);
    EXPECT_EQ(ColClass(top.rec()), kColComplex);
    top.above = Cell(30, 1u << 5);
    EXPECT_EQ(ColClass(top.rec()), kColComplex);

    Column bottom;
    bottom.set(0, Cell(255)).set(1, Cell(70));
    // No brick below: the kernels' wall. Rock below: the bed. Both simple, the bed at the brick's floor.
    EXPECT_EQ(ColClass(bottom.rec()), kColSimple);
    bottom.below = Cell(0, kSolidFlag);
    EXPECT_EQ(ColClass(bottom.rec()), kColSimple);
    EXPECT_FALSE(ColJoinsBelow(bottom.rec()));
    // Water below: the run goes on down; even a thin layer here is part of that water, not a film.
    bottom.below = Cell(255);
    EXPECT_EQ(ColClass(bottom.rec()), kColSimple);
    EXPECT_TRUE(ColJoinsBelow(bottom.rec()));
    EXPECT_EQ(ColBed(bottom.rec()), 0);
    Column skin;
    skin.set(0, Cell(2));
    skin.below = Cell(255);
    EXPECT_EQ(ColClass(skin.rec()), kColSimple);
    // An open dry cell below: falling.
    bottom.below = Cell(0);
    EXPECT_EQ(ColClass(bottom.rec()), kColComplex);
    // On its own ground share the bottom cell rests on ground, whatever the brick below holds.
    Column shelf;
    shelf.set(0, Shut(Cell(100), 50));
    shelf.below = Cell(255);
    EXPECT_EQ(ColClass(shelf.rec()), kColSimple);
    EXPECT_FALSE(ColJoinsBelow(shelf.rec()));
}

// Measures, does not gate (#2762): a 0.2 % bed's per-pair head difference is 0 or 1 unit, under the dH >= 2 gate, so nothing is planned.
TEST(FluidKernel, GentleChannelDischarge) {
    Params p = WaterParams();
    p.columns = true;
    Grid g = DamBreak(4, true);
    // Bed falls 0.2 %: b(X) = 1052 - (int)(0.51*X + 0.5) (0.51 units/cell), X = 0..63 (4 bricks)
    // b is 1020..1052: q=4, r = b-1020 in 0..32 (no snap)
    for (int s = 0; s < 4; ++s) {
        for (int x = 0; x < 16; ++x) {
            const int X = s * 16 + x;
            const int b = 1052 - (int)(0.51 * X + 0.5);
            const int q = b / 255; // always 4
            const int r = b - 1020; // 0..32
            for (int y = 0; y < 16; ++y) {
                // rows z=0..q-1 solid
                for (int z = 0; z < q; ++z) g.a[(size_t)s * 4096 + Idx(x, y, z)] = Cell(0, kSolidFlag);
                // bed cell z=q with ground share r
                g.a[(size_t)s * 4096 + Idx(x, y, q)] = Cell(0) | ((uint32_t)r << 24);
                // Water 1 m = 1,020 units on every column: z=4 fill 255-r, z=5..7 fill 255, z=8 fill r (r=0 -> Cell(0))
                g.a[(size_t)s * 4096 + Idx(x, y, 4)] = Cell((uint32_t)(255 - r));
                for (int z = 5; z < 8; ++z) g.a[(size_t)s * 4096 + Idx(x, y, z)] = Cell(255);
                if (r == 0) {
                    g.a[(size_t)s * 4096 + Idx(x, y, 8)] = Cell(0);
                } else {
                    g.a[(size_t)s * 4096 + Idx(x, y, 8)] = Cell((uint32_t)r);
                }
                // above: Cell(0)
                for (int z = 9; z < 16; ++z) g.a[(size_t)s * 4096 + Idx(x, y, z)] = Cell(0);
            }
        }
    }
    g.b = g.a;
    const uint64_t before = TotalFill(g);
    // Save the slot-3 fill sum
    uint64_t slot3Before = 0;
    for (size_t i = 3 * 4096; i < 4 * 4096; ++i) slot3Before += g.a[i] & 255u;
    RunSubsteps(g, p, 1200); // 10 s
    // units_crossed = slot-3 sum after - before (brick 3's only lateral exchange is the brick-2/3 plane)
    uint64_t slot3After = 0;
    for (size_t i = 3 * 4096; i < 4 * 4096; ++i) slot3After += g.a[i] & 255u;
    const long long units_crossed = (long long)slot3After - (long long)slot3Before;
    RecordProperty("units_crossed", units_crossed);
    printf("units crossed brick 2 -> brick 3: %lld\n", units_crossed);
    // Assert only EXPECT_EQ(TotalFill(g), before); — conservation (closed ends)
    EXPECT_EQ(TotalFill(g), before);
}

// #2762: the same 18-unit sheet as ThinSheetOnASlopeStalls, with the carry on, drains: the fraction a pair plans is kept. The 1000 units are a GUESS (the 60-unit control moves 4,272); tune it from the printed number.
TEST(FluidKernel, ThinSheetOnASlopeDrainsWithCarry) {
    Params p = WaterParams();
    p.columns = true;
    p.carry = true;
    Grid g = SlopedSheet(18);
    const uint64_t before = TotalFill(g);
    RunSubsteps(g, p, 600); // 5 s
    uint64_t fillBrick2 = 0;
    for (int x = 0; x < 16; ++x) for (int y = 0; y < 16; ++y) for (int z = 0; z < 16; ++z)
        fillBrick2 += g.a[2 * 4096 + Idx(x, y, z)] & 255u;
    printf("thin sheet with carry: units in brick 2 after 5 s: %llu\n", (unsigned long long)fillBrick2);
    EXPECT_GT(fillBrick2, 1000u) << "a sheet the carry lets run down the slope into brick 2";
    EXPECT_EQ(TotalFill(g), before) << "and no water is created or lost";
}

// Every unit kept with the carry on, after every substep, and no carry reaches a whole unit.
TEST(FluidKernel, CarryKeepsEveryUnit) {
    Params p = WaterParams();
    p.columns = true;
    p.carry = true;
    Grid g = DamBreak(3, true);
    const uint64_t before = TotalFill(g);
    const std::vector<int> list = AllSlots(3);
    BeginTick(g, list, 3);
    for (int k = 0; k < 300; ++k) {
        Substep(g, p, list);
        ASSERT_EQ(TotalFill(g), before) << "substep " << k;
    }
    for (size_t i = 0; i < g.carry.size(); ++i) ASSERT_LT(std::abs((int)g.carry[i]), 16384) << "carry " << i;
}

// The same state stepped twice with the carry on gives the same bits: cells, face flows and carries.
TEST(FluidKernel, IsDeterministicWithCarry) {
    Params p = WaterParams();
    p.columns = true;
    p.carry = true;
    Grid g1 = SlopedSheet(18), g2 = SlopedSheet(18);
    RunSubsteps(g1, p, 240);
    RunSubsteps(g2, p, 240);
    EXPECT_TRUE(g1.a == g2.a) << "cells differ";
    EXPECT_TRUE(g1.carry == g2.carry) << "carries differ";
    bool facesSame = g1.faceP.size() == g2.faceP.size();
    for (size_t i = 0; facesSame && i < g1.faceP.size(); ++i)
        facesSame = memcmp(&g1.faceP[i], &g2.faceP[i], sizeof(Vec4)) == 0;
    EXPECT_TRUE(facesSame) << "face momenta differ";
    bool any = false;
    for (int16_t v : g1.carry) any = any || v != 0;
    EXPECT_TRUE(any) << "the sheet should hold some carry (the test would prove nothing otherwise)";
}

// Water flows by its body's gravity (#1942): the same dam break at Luna's scale (0.98 / 5.9 m/s^2) moves less water past the
// dam in the first half second, about sqrt(scale) as much (a gravity wave's flux goes as sqrt(g)), and keeps every unit.
TEST(FluidKernel, FlowScalesWithBodyGravity) {
    Params p = WaterParams();
    const float luna = 0.98f / 5.886f;
    auto past = [](const Grid& g) { // fill units past the dam (x > 8 of brick 0, and the later bricks)
        uint64_t t = 0;
        for (int s = 0; s < 3; ++s)
            for (int z = 0; z < 16; ++z)
                for (int y = 0; y < 16; ++y)
                    for (int x = 0; x < 16; ++x)
                        if (s > 0 || x > 8) t += g.a[(size_t)s * 4096 + Idx(x, y, z)] & 255u;
        return t;
    };
    Grid terra = DamBreak(3, true), moon = DamBreak(3, true);
    std::fill(moon.gRoot.begin(), moon.gRoot.end(), std::sqrt(luna));
    const uint64_t before = TotalFill(moon);
    RunSubsteps(terra, p, 60); // 0.5 s
    RunSubsteps(moon, p, 60);
    const double ratio = (double)past(moon) / (double)std::max<uint64_t>(1, past(terra));
    EXPECT_EQ(TotalFill(moon), before);
    EXPECT_GT(past(terra), 0u);
    EXPECT_NEAR(ratio, std::sqrt((double)luna), 0.15) << "Terra " << past(terra) << " units past the dam, Luna " << past(moon);
}

// The same state stepped twice gives the same bits (the kernel splits slots across threads; the order must not matter).
TEST(FluidKernel, IsDeterministic) {
    const Params p = WaterParams();
    Grid g1 = DamBreak(3, true), g2 = DamBreak(3, true);
    RunSubsteps(g1, p, 240);
    RunSubsteps(g2, p, 240);
    EXPECT_TRUE(g1.a == g2.a) << "cells differ";
    bool facesSame = g1.faceP.size() == g2.faceP.size();
    for (size_t i = 0; facesSame && i < g1.faceP.size(); ++i)
        facesSame = memcmp(&g1.faceP[i], &g2.faceP[i], sizeof(Vec4)) == 0;
    EXPECT_TRUE(facesSame) << "face momenta differ";
}

// Water held by a dam stays put: still water at rest doesn't creep through solid cells or drift.
TEST(FluidKernel, DammedWaterStaysBehindTheDam) {
    const Params p = WaterParams();
    Grid g = DamBreak(2, false);
    const uint64_t before = TotalFill(g);
    RunSubsteps(g, p, 360);
    EXPECT_EQ(TotalFill(g), before);
    uint64_t past = 0;
    for (int s = 0; s < 2; ++s) for (int z = 0; z < 16; ++z) for (int y = 0; y < 16; ++y) for (int x = 0; x < 16; ++x)
        if (s == 1 || x >= 8) past += g.a[(size_t)s * 4096 + Idx(x, y, z)] & 255u;
    EXPECT_EQ(past, 0u);
}

// A viscous kind (lava: viscosity 50, spread limit 40, kind 3) keeps every unit and its kind through the column flow (#2291:
// a dry cell that took lava sideways kept its old kind, water, and the lava + water crust rule then ate the puddle).
TEST(FluidKernel, ViscousKindKeepsItsVolumeUnderColumnFlow) {
    Params p = WaterParams();
    p.columns = true;
    p.minSpread[3] = 40; p.visc[3] = 50; p.frictionLin[3] = 0.5f; p.frictionQuad[3] = 0.5f;
    Grid g = DamBreak(2, true);
    for (int z = 1; z < 12; ++z) for (int y = 0; y < 16; ++y) for (int x = 0; x < 8; ++x) g.a[Idx(x, y, z)] = Cell(0);
    // The pour's shape (a 5 x 5 footprint, bottoms full or capped at 192 by ground, a second layer over the capped ones).
    auto put = [&](int s, int x, int y) { const bool part = (x + y) % 3 == 0; g.a[(size_t)s * 4096 + Idx(x, y, 1)] = part ? (Cell(192, 3u << 5) | (63u << 24)) : Cell(255, 3u << 5); if (part) g.a[(size_t)s * 4096 + Idx(x, y, 2)] = Cell(50, 3u << 5); };
    for (int y = 6; y < 11; ++y) { for (int x = 14; x < 16; ++x) put(0, x, y); for (int x = 0; x < 3; ++x) put(1, x, y); }
    g.b = g.a;
    const uint64_t before = TotalFill(g);
    ASSERT_GT(before, 0ull);
    const std::vector<int> list = AllSlots(2);
    BeginTick(g, list, 2);
    for (int k = 0; k < 240; ++k) {
        Substep(g, p, list);
        ASSERT_EQ(TotalFill(g), before) << "substep " << k;
    }
    // Every wet cell is still lava: a dry cell that took lava sideways kept its old (water) kind once (#2291).
    int wrongKind = 0;
    for (uint32_t c : g.a) if ((c & 255u) > 0u && !((c >> 8) & 1u) && ((c >> 13) & 7u) != 3u) ++wrongKind;
    EXPECT_EQ(wrongKind, 0) << "cells of lava that turned into another fluid";
}

// No cell ever holds more than its capacity (255 less its ground share), even under a tall column's pressure.
TEST(FluidKernel, CellsNeverOverfill) {
    const Params p = WaterParams();
    Grid g = DamBreak(1, true);
    for (int z = 1; z < 16; ++z) for (int y = 6; y < 10; ++y) for (int x = 10; x < 14; ++x) g.a[Idx(x, y, z)] = Cell(255);
    g.b = g.a;
    const uint64_t before = TotalFill(g);
    const std::vector<int> list = AllSlots(1);
    BeginTick(g, list, 1);
    for (int k = 0; k < 300; ++k) {
        Substep(g, p, list);
        for (uint32_t c : g.a) {
            const uint32_t fill = c & 255u, share = c >> 24;
            ASSERT_LE(fill, 255u - share);
            if ((c >> 8) & kSolidFlag) ASSERT_EQ(fill, 0u) << "water inside a solid cell";
        }
    }
    EXPECT_EQ(TotalFill(g), before);
}

TEST(FluidKernel, SolidCellFacePStaysZero) {
    // (#747) Pins the invariant the dropped re-zero relies on. Passes on the base too by design
    // (the old re-zero only kept an already-zero entry zero): a guard, not a fix-failing test.
    const Params p = WaterParams();
    Grid g = SlopedSheet(18);
    std::vector<uint32_t> solidMask(g.a.size(), 0u);
    for (size_t i = 0; i < g.a.size(); ++i) solidMask[i] = (FL(g.a[i]) & SOLID) ? 1u : 0u;
    RunSubsteps(g, p, 3);
    const Vec4 zero{};
    int solidSeen = 0;
    for (size_t i = 0; i < g.faceP.size(); ++i) {
        if (!solidMask[i]) continue;
        ++solidSeen;
        EXPECT_EQ(0, memcmp(&g.faceP[i], &zero, sizeof(Vec4))) << "solid cell " << i << " carries face momentum";
    }
    EXPECT_GT(solidSeen, 0) << "fixture has no solid cells; the check would be vacuous";
}

// (#747) The headNow reuse is bit-identical: a falling column over the dam pool, 60 substeps, and the FNV-1a 64
// hash of every cell (g.a) and head (g.pr) equals the hash the unchanged kernel recorded. A guard: it passes
// on the base too by design (precedent: SolidCellFacePStaysZero).
TEST(FluidKernel, HeadNowReuseKeepsTheSimHash) {
    Params p = WaterParams();
    p.columns = true; p.pressure = true; p.carry = true; p.advect = true; p.shareFloat = true; p.dampLin = 12.0f; // Params defaults, pinned so the hash does not depend on the env
    Grid g = DamBreak(2, true); // pool in brick 0 (x 0..7, z 1..11), solid floor per brick, no dam
    for (int z = 8; z < 16; ++z) g.a[(size_t)1 * 4096 + Idx(12, 8, z)] = Cell(255); // falling column, brick 1
    g.b = g.a;
    RunSubsteps(g, p, 60);
    uint64_t h = 1469598103934665603ull; // the trace hash's basis, as fluid.cpp:2021
    for (uint32_t c : g.a) h = (h ^ c) * 1099511628211ull;
    for (int32_t v : g.pr) h = (h ^ (uint32_t)v) * 1099511628211ull;
    EXPECT_EQ(h, 6802247196709212768ull) << "hash of g.a and g.pr after 60 substeps";
}

// (#747) RAYLIBGAME_FLUID_PRESSURE_OPEN=0 (the default): the head shortcut is off, the sim hash is unchanged.
TEST(FluidKernel, PressureOpenOffKeepsTheSimHash) {
    // w64devkit has no POSIX setenv/unsetenv. Always a value: an empty one would read as =0 (off).
    auto setEnv = [](const char* n, const char* v) {
#ifdef _WIN32
        _putenv_s(n, v);
#else
        setenv(n, v, 1);
#endif
    };
    const char* name = "RAYLIBGAME_FLUID_PRESSURE_OPEN";
    const std::string saved = getenv(name) ? getenv(name) : "0"; // the default is off
    setEnv(name, "0");
    Params p = WaterParams();
    p.columns = true; p.pressure = true; p.carry = true; p.advect = true; p.shareFloat = true; p.dampLin = 12.0f; // Params defaults, pinned so the hash does not depend on the env
    Grid g = DamBreak(2, true); // pool in brick 0 (x 0..7, z 1..11), solid floor per brick, no dam
    for (int z = 8; z < 16; ++z) g.a[(size_t)1 * 4096 + Idx(12, 8, z)] = Cell(255); // falling column, brick 1
    g.b = g.a;
    RunSubsteps(g, p, 60);
    setEnv(name, saved.c_str());
    uint64_t h = 1469598103934665603ull; // the trace hash's basis, as fluid.cpp:2021
    for (uint32_t c : g.a) h = (h ^ c) * 1099511628211ull;
    for (int32_t v : g.pr) h = (h ^ (uint32_t)v) * 1099511628211ull;
    EXPECT_EQ(h, 6802247196709212768ull) << "hash of g.a and g.pr after 60 substeps";
}

// (#747) RAYLIBGAME_FLUID_PRESSURE_OPEN=1 over the dam rig: the open-water head shortcut conserves mass, and the
// water still crosses into brick 1.
TEST(FluidKernel, PressureOpenDamRigConservesMass) {
    // w64devkit has no POSIX setenv/unsetenv. Always a value: an empty one would read as =0 (off).
    auto setEnv = [](const char* n, const char* v) {
#ifdef _WIN32
        _putenv_s(n, v);
#else
        setenv(n, v, 1);
#endif
    };
    const char* name = "RAYLIBGAME_FLUID_PRESSURE_OPEN";
    const std::string saved = getenv(name) ? getenv(name) : "0"; // the default is off
    setEnv(name, "1");
    Params p = WaterParams();
    Grid g = DamBreak(3, true);
    for (int y = 0; y < 16; ++y) for (int x = 0; x < 4; ++x) g.a[Idx(x, y, 12)] = Cell(0, kSolidFlag); // ceiling over the pool
    g.b = g.a;
    const uint64_t before = TotalFill(g);
    RunSubsteps(g, p, 600);
    setEnv(name, saved.c_str());
    EXPECT_EQ(TotalFill(g), before);
    uint64_t inBrick1 = 0;
    for (size_t i = (size_t)1 * 4096; i < (size_t)2 * 4096; ++i) inBrick1 += g.a[i] & 255u;
    EXPECT_GT(inBrick1, 0u);
}

// (#747) headOpen semantics: plain depth up the open column, the surface ending it, a solid above vetoing it.
TEST(FluidKernel, PressureOpenHeadOpenSemantics) {
    Params p = WaterParams();
    Grid g = DamBreak(2, true);
    const Pass ps{ g, p, 0, g.a.data(), g.b.data() };
    EXPECT_EQ(ps.headOpen(0, 5, 8, 5, g.a[Idx(5, 8, 5)]), 1785); // 7 full rows z 5..11, air at z 12
    EXPECT_EQ(ps.headOpen(0, 5, 8, 11, g.a[Idx(5, 8, 11)]), 255);
    g.a[Idx(5, 8, 12)] = Cell(100); // a part-filled cell tops the column at its surface
    EXPECT_EQ(ps.headOpen(0, 5, 8, 11, g.a[Idx(5, 8, 11)]), 355);
    g.a[Idx(2, 8, 12)] = Cell(0, kSolidFlag); // a solid above: not open water
    EXPECT_EQ(ps.headOpen(0, 2, 8, 11, g.a[Idx(2, 8, 11)]), INT32_MIN);
}
// (#747) The delta zero-fill moved into BeginTick's fan-out is bit-identical: after BeginTick every delta cell in
// [0, slots * 4096) is zero, including slots the list does not name; then one tick (3 substeps) over a 4-brick
// DamBreak scene and the FNV-1a hash of every cell (g.a) and head (g.pr). A guard: the pinned hash passes on the
// base too by design (precedent: HeadNowReuseKeepsTheSimHash, SolidCellFacePStaysZero) - the change moves no bit.
TEST(FluidKernel, BeginTickDeltaFillIsBitIdentical) {
    Params p = WaterParams();
    p.columns = true; p.pressure = true; p.carry = true; p.advect = true; p.shareFloat = true; p.dampLin = 12.0f; // Params defaults, pinned so the hash does not depend on the env
    Grid g = DamBreak(4, false);
    const std::vector<int> list = AllSlots(4);
    std::fill(g.delta.begin(), g.delta.begin() + (size_t)4 * 4096, 7); // dirty first: the slices must cover every cell
    BeginTick(g, list, 4);
    for (size_t i = 0; i < (size_t)4 * 4096; ++i) ASSERT_EQ(0, g.delta[i]) << "delta cell " << i << " not zeroed";
    for (int k = 0; k < 3; ++k) Substep(g, p, list);
    uint64_t h = 1469598103934665603ull; // the trace hash's basis, as fluid.cpp:2021
    for (uint32_t c : g.a) h = (h ^ c) * 1099511628211ull;
    for (int32_t v : g.pr) h = (h ^ (uint32_t)v) * 1099511628211ull;
    EXPECT_EQ(h, 665546769507321091ull) << "hash of g.a and g.pr after one tick";
}
// Film evaporation (#3681): a uniform 10-unit film rests on the floor.
static Grid FilmGrid(int fill) {
    Grid g;
    g.resize(1);
    g.processed[0] = 1;
    for (int x = 0; x < 16; ++x) for (int y = 0; y < 16; ++y) g.a[Idx(x, y, 0)] = Cell(0, kSolidFlag);
    for (int x = 0; x < 16; ++x) for (int y = 0; y < 16; ++y) g.a[Idx(x, y, 1)] = Cell((uint32_t)fill);
    g.b = g.a;
    return g;
}

TEST(FluidKernel, FilmBelowTheDepthEvaporatesAndTheSwitchKeepsIt) {
    Params p = WaterParams();
    EXPECT_EQ(p.filmEvapUnits, 20);
    p.filmEvap = false;
    Grid g = FilmGrid(10);
    RunSubsteps(g, p, 30); // the uniform film rests; old rule: 10 is not < minSpread 10
    for (int x = 0; x < 16; ++x) for (int y = 0; y < 16; ++y)
        EXPECT_EQ(g.a[Idx(x, y, 1)] & 255u, 10u) << "cell " << x << ", " << y;
    p.filmEvap = true;
    g = FilmGrid(10);
    RunSubsteps(g, p, 30);
    for (int x = 0; x < 16; ++x) for (int y = 0; y < 16; ++y)
        EXPECT_EQ(g.a[Idx(x, y, 1)] & 255u, 0u) << "cell " << x << ", " << y;
    g = FilmGrid(25); // the depth gates it
    RunSubsteps(g, p, 30);
    for (int x = 0; x < 16; ++x) for (int y = 0; y < 16; ++y)
        EXPECT_EQ(g.a[Idx(x, y, 1)] & 255u, 25u) << "cell " << x << ", " << y;
}

TEST(FluidKernel, PhaseBarrierCompletesWithOneWorker) {
    // #747 step 1: 1 worker, 4 parts, 3 phases x 4 units: each unit once, phases monotonic, done < 5 s.
    // One claim per participant deadlocks here; the drain terminates it.
    JobSystem js(1);
    constexpr int kW = 4, kPhases = 3;
    PhaseBarrier bar(kW);
    std::atomic<int> runs[kPhases * kW]{};
    std::atomic<int> seq{ 0 };
    int order[kPhases * kW]{};
    auto body = [&](int) {
        for (int ph = 0; ph < kPhases; ++ph)
            bar.runPhase(ph, [&](int p, int u) {
                runs[p * kW + u].fetch_add(1);
                order[seq.fetch_add(1)] = p * kW + u;
            });
    };
    const auto t0 = std::chrono::steady_clock::now();
    ParallelParts(js, kW, body, -3.0f, JobTag::Fluid);
    EXPECT_LT((std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0)).count(), 5000.0);
    for (int k = 0; k < kPhases * kW; ++k) EXPECT_EQ(runs[k].load(), 1) << "unit " << k;
    for (int i = 1; i < kPhases * kW; ++i) EXPECT_GE(order[i] / kW, order[i - 1] / kW) << "order@" << i; // phases only: units of one phase finish in any order
}

TEST(FluidKernel, PhaseBarrierResultsMatchSerialAcrossCaps) {
    // Determinism gate (note §4): the claim loop changes who runs a unit, not what it computes.
    constexpr int kW = 4, kPhases = 4;
    std::vector<int64_t> serial(kW, 0);
    for (int ph = 0; ph < kPhases; ++ph) for (int u = 0; u < kW; ++u) serial[u] = serial[u] * 31 + ph * 131 + u;
    for (unsigned workers : { 1u, 2u, 4u }) { // == RAYLIBGAME_JOB_THREADS caps (read only at threadCount 0)
        JobSystem js(workers);
        PhaseBarrier bar(kW);
        std::vector<int64_t> state(kW, 0);
        auto body = [&](int) {
            for (int ph = 0; ph < kPhases; ++ph)
                bar.runPhase(ph, [&](int p, int u) { state[u] = state[u] * 31 + p * 131 + u; });
        };
        ParallelParts(js, kW, body, -3.0f, JobTag::Fluid);
        EXPECT_EQ(state, serial) << "at " << workers << " workers";
    }
}
TEST(FluidKernel, TickFusedIsBitIdenticalToBeginSubstep) {
    // (#747 step 2) TickFused must produce bit-identical results to BeginTick + n x Substep.
    Params p = WaterParams();
    p.columns = true; p.pressure = true; p.carry = true; p.advect = true; p.shareFloat = true; p.dampLin = 12.0f;
    const std::vector<int> list = AllSlots(2);
    auto cb = [&](int k, FluidKernel::Params& q) { q.evaporate = (k % 5) == 2; q.filmEvap = false; };
    struct Case { int n; bool fullFirst; };
    const Case cases[] = { { 3, false }, { 6, false }, { 3, true } };
    for (const Case& c : cases) {
        Grid oldg = DamBreak(2, true);
        Grid fusedg = DamBreak(2, true);
        // Old path
        Params q = p;
        if (c.fullFirst) oldg.groupsFull = true;
        else BeginTick(oldg, list, 2);
        for (int k = 0; k < c.n; ++k) { cb(k, q); Substep(oldg, q, list); }
        // Fused path
        TickFused(fusedg, list, 2, c.n, c.fullFirst, p, cb);
        // Compare
        const char* tag = c.fullFirst ? "fullFirst=true" : "fullFirst=false";
        for (size_t i = 0; i < oldg.a.size(); ++i) ASSERT_EQ(oldg.a[i], fusedg.a[i]) << tag << " cell " << i << " n=" << c.n;
        ASSERT_EQ(oldg.b, fusedg.b) << tag << " b";
        ASSERT_EQ(oldg.pr, fusedg.pr) << tag << " pr";
        ASSERT_EQ(oldg.prN, fusedg.prN) << tag << " prN";
        ASSERT_EQ(oldg.flags, fusedg.flags) << tag << " flags";
        ASSERT_EQ(oldg.delta, fusedg.delta) << tag << " delta";
        ASSERT_EQ(oldg.carry, fusedg.carry) << tag << " carry";
        ASSERT_EQ(oldg.dem, fusedg.dem) << tag << " dem";
        ASSERT_EQ(oldg.cap, fusedg.cap) << tag << " cap";
        ASSERT_EQ(oldg.pairCode, fusedg.pairCode) << tag << " pairCode";
        ASSERT_EQ(oldg.gon, fusedg.gon) << tag << " gon";
        ASSERT_EQ(oldg.gmask, fusedg.gmask) << tag << " gmask";
        ASSERT_EQ(oldg.gcur, fusedg.gcur) << tag << " gcur";
        ASSERT_EQ(oldg.groupsFull, fusedg.groupsFull) << tag << " groupsFull";
    }
}
#endif
