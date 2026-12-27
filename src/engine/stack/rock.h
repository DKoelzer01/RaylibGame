#ifndef STACK_ROCK_H
#define STACK_ROCK_H

// (#2516 new stack, board 11499 step 1) The one rock function of the stack: what rock stands at (column, height), how hard
// and how soluble it is. River cut, sideways wear and slopes read it; 3D rock and caves are meant to read the same one.
//
// A COLUMN is five integers that layer 1 writes and every finer layer reads resampled: the bed offset (mm) and four smooth
// fields. They are smooth so that bilinear resampling keeps their meaning: a province is a threshold on a field, never a
// stored number. granite: above GRANITE_AT a granite core; the band under it is the core's contact belt, marble. basalt
// and karst: above their thresholds. Elsewhere layered sediment, whose sequence is picked by `seq` (0..65535).
//
// From the game's strata.h and rockseq.h, in integers: the same types and hardness, the provinces, the 80 m cycle of five
// slots and the four sequences' thickness tables. CHANGED: silt counts as shale (no "soft" type); marble is the belt round
// the granite cores (the game: thin bands and ~200 m of baking); no lenses, interbeds, pinch-outs, caprock or fault throw;
// bed thicknesses vary by cycle but not sideways within a sequence, and the cycles repeat every 8 (640 m); half of the
// sandstone and limestone members are weak (rockseq's cemented caps); no float maths, no value noise.
//
// COARSE AND FINE: a layer of cell size c reads the mean hardness of the c / 5 m of beds round its height (200 m: 40 m,
// 25 m: 5 m, 10 m and finer: the bed itself). The mean is a continuous function of height, and hardness only scales how
// fast a node is worn, never sets a height, so levels cannot snap a river to different beds.
#include "layer.h"

namespace stack {

enum Rock : uint8_t { kGranite = 0, kBasalt, kSandstone, kLimestone, kMarble, kShale, kRockCount };
constexpr const char* kRockName[kRockCount] = { "granite", "basalt", "sandstone", "limestone", "marble", "shale" };
constexpr int32_t kRockHard[kRockCount] = { 1000, 900, 650, 550, 850, 150 };   // permille, Strata_Hardness
constexpr int32_t kRockSoluble[kRockCount] = { 0, 0, 50, 1000, 700, 0 };       // permille (new: the game has none)
constexpr int32_t WEAK_HARD = 350;

// Thresholds on the province fields (about +-32768, TurnedNoise).
constexpr int32_t GRANITE_AT = 9000, MARBLE_AT = 5500, BASALT_AT = 9500, KARST_AT = 9500;

// fault, faultw (board 11579): signed distance in m to the nearest fault line, and that fault's strength in permille. A
// signed distance keeps a zone narrower than layer 1's cells; the strength is 0 where the nearest fault changes.
struct Column { int32_t bed, granite, basalt, karst, seq, fault = 0, faultw = 0; };
constexpr int kColumnFields = 7;
constexpr const char* kColumnName[kColumnFields] = { "bed", "granite", "basalt", "karst", "seq", "fault", "faultw" };
// The fields as buffers, in kColumnName's order.
struct Columns {
    const int32_t* f[kColumnFields] = {};
    Column at(size_t c) const { return { f[0][c], f[1][c], f[2][c], f[3][c], f[4][c], f[5][c], f[6][c] }; }
};
// Broken rock along a fault: at full strength 0.35 of the hardness within 75 m of the line, the whole again from 225 m.
inline int32_t Broken(const Column& c, int32_t hard) {
    if (c.faultw <= 0) return hard;
    const int32_t d = std::abs(c.fault);
    return d >= 225 ? hard : std::max(120, hard - hard * (std::min(c.faultw, 1000) * std::min(150, 225 - d) / 150) / 1000 * 65 / 100);
}

// The sediment of every sequence, metre by metre over 8 cycles, with running sums of hardness.
struct Sequences {
    static constexpr int STEPS = 64, CYCLE = 80, CYCLES = 8, TALL = CYCLE * CYCLES;
    uint8_t type[STEPS][TALL];
    int16_t hard[STEPS][TALL];
    int32_t sum[STEPS][TALL + 1];
    Sequences() {
        // bottom to top, m, rockseq's table; sequences in the order of their place on the `seq` field
        static const int table[4][5] = { { 40, 13, 9, 9, 8 }, { 27, 16, 16, 9, 12 }, { 9, 15, 40, 8, 8 }, { 7, 4, 4, 5, 60 } }; // deep, coastal, redbed, carbonate
        static const uint8_t slot[5] = { kShale, kShale, kSandstone, kShale, kLimestone };
        for (int s = 0; s < STEPS; ++s) {
            const int at = s * 3 * 256 / (STEPS - 1), a = std::min(2, at / 256), w = at - a * 256; // between table[a] and [a+1]
            for (int cyc = 0; cyc < CYCLES; ++cyc) {
                int th[5], total = 0;
                for (int k = 0; k < 5; ++k) { // skewed per cycle: most thinner than the table, now and then twice it
                    const int u = (int)(Hash32(0x5ED5ull + cyc * 8 + k) >> 22); // 0..1023
                    th[k] = (table[a][k] * (256 - w) + table[a + 1][k] * w) * (461 + (int)(((int64_t)u * u * u * 2253) >> 30)) >> 8;
                    total += th[k];
                }
                int y = 0, run = 0;
                for (int k = 0; k < 5; ++k) {
                    run += th[k];
                    const int top = k == 4 ? CYCLE : (int)((int64_t)run * CYCLE / std::max(1, total));
                    const bool weak = kRockHard[slot[k]] >= 500 && (Hash32(0xCE3ull + cyc * 8 + k) & 1);
                    for (; y < top; ++y) { type[s][cyc * CYCLE + y] = slot[k]; hard[s][cyc * CYCLE + y] = (int16_t)(weak ? WEAK_HARD : kRockHard[slot[k]]); }
                }
            }
            sum[s][0] = 0;
            for (int y = 0; y < TALL; ++y) sum[s][y + 1] = sum[s][y] + hard[s][y];
        }
    }
    static int Step(int32_t seq) { return std::clamp(seq, 0, 65535) >> 10; }
    // hardness summed from 0 to z mm, in permille x mm
    int64_t Below(int s, int64_t z) const {
        const int64_t tall = (int64_t)TALL * 1000, n = FloorDiv(z, tall), r = z - n * tall;
        const int m = (int)(r / 1000);
        return (n * sum[s][TALL] + sum[s][m]) * 1000 + (int64_t)hard[s][m] * (r - (int64_t)m * 1000);
    }
};
inline const Sequences& Beds() { static const Sequences s; return s; }

// THE EDGE OF A PROVINCE (board 12168). The fields have 400 m cells, so where one crosses its threshold is a smooth line,
// near enough straight for a kilometre; with the hardness jumping there from one node to the next it stood in the ground as a
// ruled line with a dotted seam. Real contacts lean and are baked or broken some way in. So: granite and its belt widen
// downwards (GRANITE_LEAN of the field per 100 m of height, about 45 to 60 degrees where the field rises 2 a metre), which
// bends the line with every valley it crosses; and the hardness goes over from one rock to the other within CONTACT either
// side of the threshold, about 100 m on the ground. The type of the rock (RockAt) still changes at the threshold.
constexpr int32_t GRANITE_LEAN = 200, LEAN_LEVEL = 300000, CONTACT = 250; // mm: where it stands as the field says
inline int32_t GraniteAt(const Column& c, int32_t h) { return c.granite - (int32_t)((int64_t)std::clamp(h - LEAN_LEVEL, -1000000, 1000000) * GRANITE_LEAN / 100000); }

// The massive rock of a column's province at height h, or -1: layered sediment.
inline int Massive(const Column& c, int32_t h) {
    if (c.basalt > BASALT_AT) return kBasalt;
    const int32_t g = GraniteAt(c, h);
    if (g > MARBLE_AT) return g > GRANITE_AT ? kGranite : kMarble;
    if (c.karst > KARST_AT) return kLimestone;
    return -1;
}
// From hardness a to b as the field v passes `at`.
inline int32_t Contact(int32_t v, int32_t at, int32_t a, int32_t b) {
    const int64_t t = std::clamp(v - at + CONTACT, 0, 2 * CONTACT) * 1024 / (2 * CONTACT);
    return a + (int32_t)((b - a) * (t * t * (3 * 1024 - 2 * t) >> 20) / 1024);
}
inline Rock RockAt(const Column& c, int32_t h) {
    const int m = Massive(c, h);
    if (m >= 0) return (Rock)m;
    const int64_t z = (int64_t)h - c.bed, tall = (int64_t)Sequences::TALL * 1000;
    return (Rock)Beds().type[Sequences::Step(c.seq)][(z - FloorDiv(z, tall) * tall) / 1000];
}
inline int32_t RockSoluble(const Column& c, int32_t h) { return kRockSoluble[RockAt(c, h)]; }

// Hardness 150 (soft) to 1000 at height h, mm, as a layer of this cell size (m) sees it.
inline int32_t RockHard(const Column& c, int32_t h, int cell) {
    const int32_t g = GraniteAt(c, h);
    if (c.basalt >= BASALT_AT + CONTACT) return Broken(c, kRockHard[kBasalt]);
    const Sequences& b = Beds();
    const int s = Sequences::Step(c.seq);
    const int64_t z = (int64_t)h - c.bed, span = cell > 10 ? cell * 200 : 0; // mm
    int32_t hard;
    if (g >= MARBLE_AT + CONTACT || (g <= MARBLE_AT - CONTACT && c.karst >= KARST_AT + CONTACT)) hard = kRockHard[kLimestone]; // no beds needed
    else if (!span) { const int64_t tall = (int64_t)Sequences::TALL * 1000; hard = b.hard[s][(z - FloorDiv(z, tall) * tall) / 1000]; }
    else hard = (int32_t)((b.Below(s, z + span / 2) - b.Below(s, z - span / 2)) / span);
    hard = Contact(c.karst, KARST_AT, hard, kRockHard[kLimestone]);
    hard = Contact(g, MARBLE_AT, hard, kRockHard[kMarble]);
    hard = Contact(g, GRANITE_AT, hard, kRockHard[kGranite]);
    return Broken(c, Contact(c.basalt, BASALT_AT, hard, kRockHard[kBasalt]));
}

// How fast the rock at height h wears, as `top` - hardness (the cut's top is 1300, creep's 1200), with the difference between
// BEDS made larger (board 13104, a trial). wear, permille: how many times as fast shale (150) wears as whole sandstone (650);
// 0: off, just top - hard. A straight line in hardness that meets the old one at the mean of the column's own 640 m of beds, so
// the mean over the beds stays what it was, also where a node looks over several of them. hard: what RockHard says there.
// Massive rock keeps its rate: the change fades out over its contacts, and in broken rock along faults it is less.
// The 4 times of the trial are a TUNING VALUE. That real rock differs by far more than the 2 times of the old line: Stock and
// Montgomery 1999, doi 10.1029/98JB02139 (from memory, not looked up).
inline int64_t WearRate(const Column& c, int32_t h, int cell, int32_t hard, int32_t top, int32_t wear) {
    if (!wear) return top - hard;
    int32_t share = Contact(c.karst, KARST_AT, 1000, 0); // of beds in the rock here, permille
    const int32_t g = GraniteAt(c, h);
    share = Contact(g, MARBLE_AT, share, 0);
    share = Contact(c.basalt, BASALT_AT, share, 0);
    if (share <= 0) return top - hard;
    share = share * Broken(c, 1000) / 1000;
    const Sequences& b = Beds();
    const int s = Sequences::Step(c.seq);
    const int64_t z = (int64_t)h - c.bed, span = std::max(1000, cell > 10 ? cell * 200 : 0), more = wear - 1000; // mm
    const int64_t bed = (b.Below(s, z + span / 2) - b.Below(s, z - span / 2)) / span, mean = b.sum[s][Sequences::TALL] / Sequences::TALL;
    const int64_t rate = (top - mean) * (500000 + more * (650 - bed)) / (500000 + more * (650 - mean));
    return top - hard + (rate - (top - bed)) * share / 1000;
}

} // namespace stack

#endif // STACK_ROCK_H
