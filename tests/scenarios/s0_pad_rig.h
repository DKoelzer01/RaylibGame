// (#5854) The flat ground of the S0 variants of the sandbox drying scenarios. S0 owns no sandbox body, so a level pad is carved
// into flat dry land of a planet world: its floor is at one distance from the planet's centre, which is level to S0. The water
// is read from the site's columns and its account, never from a query that may not answer.
#pragma once
#include "s0_pit_rig.h"
#include <algorithm>
#include <string>
#include <vector>

namespace s0pad {

constexpr float kHalf = 12.0f;  // the pad's half size, m: far past where 0.5 m^3 spreads
constexpr int kReadHalf = 14;   // the columns read, m from the middle: the pad and its walls
constexpr int kReadN = 2 * kReadHalf + 1;
constexpr double kThinS = 60.0; // s of water time between the two samples an unfed film is compared over
// Depths are whole um, so the only noise is rounding (1 um). The slowest loss, kPuddleLossUm, takes 200 um in kThinS.
constexpr int64_t kThinUm = 10;

struct Pad {
    Vector3 dir{};          // body-local direction of the middle
    float floorR = 0.0f;    // the floor's distance from the centre
    bool found = false;
    Vector3 pt(const Planetoid&, float x, float y, float h) const {
        const s0terrain::Frame fr = s0terrain::FrameAt(dir);
        const Vector3 p = Vector3Add(Vector3Scale(dir, floorR), Vector3Add(Vector3Scale(fr.east, x), Vector3Scale(fr.north, y)));
        return Vector3Scale(Vector3Normalize(p), floorR + h);
    }
};

// The step before the carve: find the ground and stand over it.
inline bool Find(ScenarioCtx& c, Pad& pad) {
    pad = Pad{};
    pad.found = s0rig::FlatDry(c, pad.dir);
    if (!c.check("flat dry land found", pad.found)) return false;
    s0rig::Stand(c, pad.dir);
    return true;
}

// Carved in 2 m boxes, each level where it stands: one 24 m box would be a plane, 2 cm higher at its rim than at its middle.
inline void Carve(ScenarioCtx& c, Pad& pad) {
    const PlanetField& f = *c.field;
    const s0terrain::Frame fr = s0terrain::FrameAt(pad.dir);
    float lo = 1e9f, hi = -1e9f;
    for (float x = -kHalf; x <= kHalf; x += 1.0f)
        for (float y = -kHalf; y <= kHalf; y += 1.0f) {
            const float h = f.elevation(Vector3Normalize(Vector3Add(pad.dir, Vector3Scale(Vector3Add(Vector3Scale(fr.east, x), Vector3Scale(fr.north, y)), 1.0f / f.radius))));
            lo = std::min(lo, h); hi = std::max(hi, h);
        }
    pad.floorR = f.radius + lo - 0.25f;
    const float halfUp = 0.5f * (hi - lo + 1.0f); // open to the sky
    std::vector<TerrainEdit> edits;
    for (float x = -kHalf + 1.0f; x < kHalf; x += 2.0f)
        for (float y = -kHalf + 1.0f; y < kHalf; y += 2.0f) {
            TerrainEdit e{};
            e.center = pad.pt(*c.body, x, y, halfUp);
            e.carve = true; e.box = true; e.half = { 1.0f, 1.0f, halfUp };
            e.az = Vector3Normalize(e.center);
            e.ax = Vector3Normalize(Vector3Subtract(fr.east, Vector3Scale(e.az, Vector3DotProduct(fr.east, e.az))));
            e.ay = Vector3Normalize(Vector3Subtract(fr.north, Vector3Scale(e.az, Vector3DotProduct(fr.north, e.az))));
            e.radius = Vector3Length(e.half);
            edits.push_back(e);
        }
    ApplyTerrainEdits(*c.body, edits.data(), edits.size(), EditCause::Test);
    c.note(TextFormat("pad carved %.2f m over the sea (ground over it: %.2f to %.2f m above the floor)",
                      pad.floorR - f.seaLevelRadius(), f.radius + lo - pad.floorR, f.radius + hi - pad.floorR));
}

struct Water {
    bool read = false;            // the window answered and every column of the pad was read
    int unread = 0;
    int64_t tick = 0;             // the window's tick
    int64_t um = 0, maxUm = 0;    // held by the pad's columns (1 um over a 1 m^2 column = 1 ml), and the deepest column
    int wet = 0, deep = 0;        // columns holding any water, and those holding at least `filmUm`
    int64_t poured = 0, dried = 0, other = 0, errorUm = 0; // the site's account; other: made or unmade by neither
    // What is left against the puddle rule (#6307; meaningless unless `read`): films no water feeds, and fed films on
    // ground above the level of the pool feeding them.
    int unfed = 0, above = 0;
    int rim = 0;                  // films of kPuddleUm or more that no water feeds but the engine keeps: not among the unfed
    std::vector<int> unfedK;     // the unfed columns, as indices into h
    std::vector<int64_t> h;       // every column read, um (0 where unread: see `read`)
    std::string unfedAt;          // the first few unfed: metres east and north of the middle, and their depth
};

// (#6307, swe.h "Puddles") Fed: reached from water of kFilmDryUm or more, column to wet 4-neighbour, over a face the water
// stands above, each step rising at most kPuddleRiseUm. After the pour no source or edit touches the pad, so deep water is
// the only supply. No placed parts stand on the pad, so a face's sill is the higher of the two beds.
// (swe.cpp dryFilms) The rim: a film beside a column of kFilmDryUm or more standing over its bed, or beside a wet column that
// was fed, does not dry as a film left alone; under kPuddleUm the puddle rule still takes it, from kPuddleUm on nothing does.
// `moved`: a face carries kFilmFedUmPerS or more in this sample (the engine marks that over its whole 10 s window).
inline void Fed(const std::vector<int64_t>& h, const std::vector<int64_t>& bed, const std::vector<uint8_t>& moved, int n, Water& m) {
    std::vector<int> deep;
    for (int k = 0; k < n * n; ++k)
        if (h[k] >= swe::kFilmDryUm) deep.push_back(k);
    std::sort(deep.begin(), deep.end(), [&](int a, int b) { return bed[a] + h[a] > bed[b] + h[b]; }); // highest pool first
    std::vector<uint8_t> fed(h.size(), 0);
    for (int s : deep) {
        const int64_t pool = bed[s] + h[s];
        fed[s] = 1;
        std::vector<int> walk{ s };
        while (!walk.empty()) {
            const int k = walk.back(), i = k % n, j = k / n;
            walk.pop_back();
            const int64_t level = bed[k] + h[k];
            const int next[4] = { i > 0 ? k - 1 : -1, i + 1 < n ? k + 1 : -1, j > 0 ? k - n : -1, j + 1 < n ? k + n : -1 };
            for (int q : next) {
                if (q < 0 || fed[q] || h[q] <= 0 || h[q] >= swe::kFilmDryUm) continue;
                if (bed[q] + h[q] > level + swe::kPuddleRiseUm || level <= std::max(bed[k], bed[q])) continue;
                fed[q] = 1;
                if (bed[q] > pool) ++m.above;
                walk.push_back(q);
            }
        }
    }
    for (int k = 0; k < n * n; ++k) {
        if (h[k] <= 0 || h[k] >= swe::kFilmDryUm || fed[k]) continue;
        const int i = k % n, j = k / n;
        bool kept = false;
        for (int q : { i > 0 ? k - 1 : -1, i + 1 < n ? k + 1 : -1, j > 0 ? k - n : -1, j + 1 < n ? k + n : -1 })
            if (q >= 0) kept |= (h[q] >= swe::kFilmDryUm && bed[q] + h[q] > std::max(bed[k], bed[q])) || (h[q] > 0 && moved[q]);
        if (kept && h[k] >= swe::kPuddleUm) { ++m.rim; continue; }
        m.unfedK.push_back(k);
        if (m.unfed++ < 8) m.unfedAt += TextFormat(" (%d,%d) %.3f mm;", k % n - n / 2, k / n - n / 2, (double)h[k] * 1e-3);
    }
}

// half: the columns read, m from the middle.
inline Water Measure(const Pad& pad, int64_t filmUm, int half = kReadHalf) {
    Water m;
    if (!s0world::Active()) return m;
    s0world::Wait();
    const s0world::World& w = *s0world::Active();
    const s0sites::Site* site = w.site();
    const s0world::View v = w.view();
    if (!site || !v.now) return m;
    const s0sites::Ledger l = site->ledger();
    m.tick = v.now->tick;
    m.poured = l.edits;
    m.dried = l.evaporated;
    m.other = l.generated + l.sourced - l.sunk - l.leftEdges;
    m.errorUm = site->massErrorUm();
    const float up = Vector3DotProduct(pad.dir, v.anchor.up);
    const int ci = (int)(Vector3DotProduct(pad.dir, v.anchor.east) / up * v.anchor.radius + 0.5f * (float)v.regionNx);
    const int cj = (int)(Vector3DotProduct(pad.dir, v.anchor.north) / up * v.anchor.radius + 0.5f * (float)v.regionNy);
    const int n = 2 * half + 1;
    std::vector<int64_t> h(n * n, 0), bed(n * n, 0);
    std::vector<uint8_t> moved(n * n, 0);
    constexpr int64_t qFed = swe::kFilmFedUmPerS * 1000; // 1e-9 m^2/s on 1 m columns
    for (int j = cj - half; j <= cj + half; ++j)
        for (int i = ci - half; i <= ci + half; ++i) {
            const bool inside = i >= 0 && j >= 0 && i < v.regionNx && j < v.regionNy;
            const int64_t um = inside && site->loaded(i, j) ? site->waterUm(i, j) : -1; // -1: never visited, or not simulated
            if (um < 0) { ++m.unread; continue; }
            const int k = (j - cj + half) * n + (i - ci + half);
            h[k] = um;
            const int x = i - site->originX(), y = j - site->originY();
            bed[k] = site->window()->bedUm(x, y);
            const swe::Grid& g = site->window()->g;
            moved[k] = std::max({ std::llabs(g.qxE9(x, y)), std::llabs(g.qxE9(x + 1, y)), std::llabs(g.qyE9(x, y)),
                                  std::llabs(g.qyE9(x, y + 1)) }) >= qFed;
            m.um += um;
            m.maxUm = std::max(m.maxUm, um);
            if (um > 0) ++m.wet;
            if (um >= filmUm) ++m.deep;
        }
    m.read = m.unread == 0;
    Fed(h, bed, moved, n, m);
    m.h = std::move(h);
    return m;
}

// The columns of `ks` as "(east,north) depth in each sample", mm.
inline std::string Depths(const std::vector<int>& ks, std::initializer_list<const Water*> samples) {
    std::string out;
    int n = kReadN; // the samples' side
    for (const Water* m : samples)
        if (!m->h.empty()) n = (int)std::lround(std::sqrt((double)m->h.size()));
    for (int k : ks) {
        out += TextFormat(" (%d,%d)", k % n - n / 2, k / n - n / 2);
        const char* sep = " ";
        for (const Water* m : samples) {
            out += m->read ? std::string(TextFormat("%s%.3f", sep, (double)m->h[k] * 1e-3)) : std::string(sep) + "unread";
            sep = " -> ";
        }
        out += ";";
    }
    return out;
}

// The columns unfed in either sample.
inline std::vector<int> UnfedIn(const Water& a, const Water& b) {
    std::vector<int> ks = a.unfedK;
    ks.insert(ks.end(), b.unfedK.begin(), b.unfedK.end());
    std::sort(ks.begin(), ks.end());
    ks.erase(std::unique(ks.begin(), ks.end()), ks.end());
    return ks;
}

// The S0 rule on what a pour leaves (#6307), in place of the old water's drying limits. S0 has no soaking into soil, so the
// account is poured = left + evaporated. The puddle rule dries unfed films under 2 mm (swe.h kPuddleUm); films of 2 to 5 mm dry
// only by the older film rule (#4903), unless moved or kept (the rim, see Fed). `b` is the measure before the pour, `w` the last one and `e` one kThinS of water
// time before it: a film no water feeds need not be gone yet, but it must be drying.
inline void CheckLeft(ScenarioCtx& c, const Water& b, const Water& e, const Water& w) {
    if (!c.check("every column answers at the end", w.read, std::to_string(w.unread) + " unread")) return;
    const double apart = (double)(w.tick - e.tick) * 0.025;
    if (c.check("the earlier sample answers, 60 s of water time before the end", e.read && apart >= kThinS,
                TextFormat("%.1f s before, %d unread", apart, e.unread))) {
        std::vector<int> still;
        for (int k : w.unfedK)
            if (e.h[k] - w.h[k] < kThinUm) still.push_back(k);
        c.note(std::string(TextFormat("unfed films, mm, %.1f s apart:", apart)) + Depths(UnfedIn(e, w), { &e, &w }));
        c.note(TextFormat("unfed films checked for thinning: %d (rim films kept by the engine, not checked: %d)", w.unfed, w.rim));
        c.check("every film under 5 mm that no water feeds is thinner than 60 s before, or gone", still.empty(),
                TextFormat("%d of %d unfed columns did not thin by %lld um:%s", (int)still.size(), w.unfed, (long long)kThinUm,
                           Depths(still, { &e, &w }).c_str()));
    }
    c.check("no fed film stands above its pool's level", w.above == 0, TextFormat("%d columns", w.above));
    const int64_t gap = (w.poured - b.poured) + (w.other - b.other) - (w.dried - b.dried) - w.um;
    c.check("poured = left + evaporated (within 1 L)", std::llabs(gap) <= 1000,
            TextFormat("poured %lld, left %lld, evaporated %lld, other %lld ml", (long long)(w.poured - b.poured), (long long)w.um,
                       (long long)(w.dried - b.dried), (long long)(w.other - b.other)));
    c.check("the site's account closes", w.errorUm == 0, TextFormat("%lld um", (long long)w.errorUm));
}

// The pad's floor as S0 has it, under the wet columns it answers for (a dry window answers nothing): lowest to highest, m.
inline bool BedRange(const Planetoid& body, const Pad& pad, float& lo, float& hi, int& answered) {
    lo = 1e9f; hi = -1e9f; answered = 0;
    for (float x = -kHalf + 1.5f; x < kHalf - 1.0f; x += 1.0f)
        for (float y = -kHalf + 1.5f; y < kHalf - 1.0f; y += 1.0f) {
            s0spot::Sample s;
            if (!s0world::Query(body, pad.pt(body, x, y, 0.3f), s)) continue;
            const float bed = 0.3f + s.bedM - s.heightM;
            lo = std::min(lo, bed); hi = std::max(hi, bed);
            ++answered;
        }
    return answered > 0;
}

// The first three steps of an S0 variant: stand on flat dry land, carve the pad, and wait until it is in S0 and dry.
inline void Steps(ScenarioDef& s, Pad& pad) {
    s.step("stand on flat dry land", 120.0, [&pad](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        Find(c, pad);
        return true;
    });
    s.step("the window is in; carve the pad", 300.0, [&pad](ScenarioCtx& c) {
        if (!pad.found) return true;
        c.waitingForWall("the S0 window round the player");
        if (!s0rig::WindowOver(*c.body, Vector3Scale(pad.dir, c.field->radius + c.field->elevation(pad.dir) + 0.5f))) return false;
        Carve(c, pad);
        const Vector3 up = pad.dir, north = s0terrain::FrameAt(pad.dir).north;
        c.camera(Vector3Add(pad.pt(*c.body, 0.0f, 0.0f, 9.0f), Vector3Scale(north, -9.0f)), pad.pt(*c.body, 0.0f, 0.0f, 0.0f), up);
        return true;
    });
    s.step("the pad reaches S0", 120.0, [&pad](ScenarioCtx& c) {
        if (!pad.found) return true;
        c.waitingFor("the carved columns in the window");
        if (c.t < 3.0 || !WorldIdle() || s0world::Active()->waitingBlocks() != 0) return false;
        const Water w = Measure(pad, 1);
        c.check("the pad is dry before the pour", w.read && w.um == 0, TextFormat("%lld ml, %d columns unread", (long long)w.um, w.unread));
        return true;
    });
}

} // namespace s0pad
