#include "fallfoam.h"

#include <algorithm>
#include <cmath>

namespace fallfoam {
namespace {

constexpr float kMaxDtS = 0.5f;    // the flow is followed this far back after a gap; the fading takes all of it
constexpr float kMaxCells = 4.0f;  // and no further than this many columns
constexpr int kReach = 5;          // columns foam can spread by in a step: kMaxCells and the sample beside it
constexpr float kNone = 1.0f / 255.0f;

float Finite(float v) { return std::isfinite(v) ? v : 0.0f; }

} // namespace

float BoreAt(const s0snap::Snapshot& s, int i, int j, float risePerS) {
    if (i < 0 || j < 0 || i >= s.nx || j >= s.ny || !(risePerS >= kBoreRiseMps)) return 0.0f;
    if (!(s.at(i, j).depthM > 0.05f)) return 0.0f;
    float best = 0.0f;
    for (int axis = 0; axis < 2; ++axis) {
        const int di = axis == 0 ? 1 : 0, dj = 1 - di;
        if (i - di < 0 || j - dj < 0 || i + di >= s.nx || j + dj >= s.ny) continue;
        const s0snap::Column& a = s.at(i - di, j - dj);
        const s0snap::Column& b = s.at(i + di, j + dj);
        if (!(a.depthM > 0.05f && b.depthM > 0.05f)) continue; // a bank or a dry front is no bore
        const float closing = axis == 0 ? a.velX - b.velX : a.velY - b.velY;
        if (!(closing >= kBoreConvMps)) continue;
        const float jump = std::fabs(a.surfM - b.surfM);
        const float share = jump / (0.5f * (a.depthM + b.depthM));
        if (!(jump >= kBoreJumpM && share >= kBoreShare)) continue;
        // a wave coming back: the high water behind it is the slower. A dam's own surge (the faster) stays as it was
        const s0snap::Column& high = a.surfM > b.surfM ? a : b;
        const s0snap::Column& low = a.surfM > b.surfM ? b : a;
        if (!(std::hypot(high.velX, high.velY) < std::hypot(low.velX, low.velY))) continue;
        best = std::max(best, std::clamp(0.5f + (share - kBoreShare) / (2.0f * kBoreShare), 0.5f, 1.0f));
    }
    return best;
}

bool Field::stepBore(const s0snap::Snapshot& s, int nx, int ny, float dt) {
    bool changed = false;
    boreShown = false;
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            const size_t q = (size_t)j * kSide + i;
            const s0snap::Column& c = s.at(i, j);
            // NaN (dry, or no level kept): no rise, no front
            const float v = BoreAt(s, i, j, (c.surfM - was[q]) / dt);
            was[q] = c.surfM;
            wave[q] = std::max(std::max(wave[q] - dt / kBoreFadeS, 0.0f), v);
            const uint8_t b = (uint8_t)std::lround(wave[q] * 255.0f);
            changed |= b != bore[q];
            bore[q] = b;
            boreShown |= b != 0;
        }
    return changed;
}

bool Field::dropBore() {
    const bool changed = boreShown;
    std::fill(was.begin(), was.end(), NAN);
    std::fill(wave.begin(), wave.end(), 0.0f);
    std::fill(bore.begin(), bore.end(), (uint8_t)0);
    boreShown = false;
    return changed;
}

void Field::Rect::add(int i, int j) {
    if (empty()) { *this = { i, j, i + 1, j + 1 }; return; }
    x0 = std::min(x0, i); y0 = std::min(y0, j);
    x1 = std::max(x1, i + 1); y1 = std::max(y1, j + 1);
}

Field::Field()
    : cur((size_t)kSide * kSide, 0.0f), next((size_t)kSide * kSide, 0.0f), power((size_t)kSide * kSide, 0.0f),
      out((size_t)kSide * kSide, 0), fall((size_t)kSide * kSide * 3, 0), bore((size_t)kSide * kSide, 0),
      fresh((size_t)kSide * kSide, 0.0f),
      tail((size_t)kSide * kSide, 0.0f), freshNext((size_t)kSide * kSide, 0.0f), tailNext((size_t)kSide * kSide, 0.0f),
      was((size_t)kSide * kSide, NAN), wave((size_t)kSide * kSide, 0.0f) {}

void Field::Clear() {
    std::fill(cur.begin(), cur.end(), 0.0f);
    std::fill(out.begin(), out.end(), (uint8_t)0);
    std::fill(fall.begin(), fall.end(), (uint8_t)0);
    dropBore(); // the upload it needs is Clear()'s own
    std::fill(fresh.begin(), fresh.end(), 0.0f);
    std::fill(tail.begin(), tail.end(), 0.0f);
    live = {};
    started = false;
    cleared = true;
}

void Field::set(int i, int j, float v) {
    const size_t q = (size_t)j * kSide + i;
    if (v < kNone) v = 0.0f;
    cur[q] = v;
    out[q] = (uint8_t)(std::min(v, 1.0f) * 255.0f + 0.5f);
    if (v > 0.0f) live.add(i, j);
}

// Column (i, j) of the new box is column (i + dx, j + dy) of the old one.
void Field::shift(int dx, int dy, int nx, int ny) {
    const Rect was = live;
    std::copy(cur.begin(), cur.end(), next.begin());
    std::fill(cur.begin(), cur.end(), 0.0f);
    std::fill(out.begin(), out.end(), (uint8_t)0);
    std::fill(fall.begin(), fall.end(), (uint8_t)0);
    freshNext = fresh;
    tailNext = tail;
    std::fill(fresh.begin(), fresh.end(), 0.0f);
    std::fill(tail.begin(), tail.end(), 0.0f);
    live = {};
    for (int oj = was.y0; oj < was.y1; ++oj)
        for (int oi = was.x0; oi < was.x1; ++oi) {
            const int i = oi - dx, j = oj - dy;
            if (i >= 0 && j >= 0 && i < nx && j < ny) {
                const size_t q = (size_t)j * kSide + i, o = (size_t)oj * kSide + oi;
                set(i, j, next[o]);
                fresh[q] = freshNext[o];
                tail[q] = tailNext[o];
                fall[q * 3 + 1] = (uint8_t)(fresh[q] * 255.0f + 0.5f);
                fall[q * 3 + 2] = (uint8_t)(tail[q] * 255.0f + 0.5f);
            }
        }
}

// Semi-Lagrangian: each wet column takes the foam found dt upstream of it, between the four columns round that point, so
// no value can overshoot or alternate. Dry columns there are left out of the mean; past the box there is no foam.
void Field::carry(const s0snap::Snapshot& s, int nx, int ny, float dt) {
    if (live.empty()) return;
    const Rect r{ std::max(live.x0 - kReach, 0), std::max(live.y0 - kReach, 0), std::min(live.x1 + kReach, nx),
                  std::min(live.y1 + kReach, ny) };
    const float back = std::min(dt, kMaxDtS) / s.cellM, fade = dt / kFadeS;
    for (int j = r.y0; j < r.y1; ++j)
        for (int i = r.x0; i < r.x1; ++i) {
            const s0snap::Column& c = s.at(i, j);
            float v = 0.0f, f = 0.0f, t = 0.0f;
            if (c.depthM > 0.0f) {
                const float x = (float)i - std::clamp(Finite(c.velX) * back, -kMaxCells, kMaxCells);
                const float y = (float)j - std::clamp(Finite(c.velY) * back, -kMaxCells, kMaxCells);
                const int x0 = (int)std::floor(x), y0 = (int)std::floor(y);
                const float fx = x - (float)x0, fy = y - (float)y0;
                float sum = 0.0f, weight = 0.0f;
                for (int n = 0; n < 4; ++n) {
                    const int a = x0 + (n & 1), b = y0 + (n >> 1);
                    const float w = ((n & 1) ? fx : 1.0f - fx) * ((n >> 1) ? fy : 1.0f - fy);
                    const bool in = a >= 0 && b >= 0 && a < nx && b < ny;
                    if (in && !(s.at(a, b).depthM > 0.0f)) continue;
                    weight += w;
                    if (in) {
                        const size_t p = (size_t)b * kSide + a;
                        sum += w * cur[p];
                        f += w * fresh[p];
                        t += w * tail[p];
                    }
                }
                if (weight > 0.0f) {
                    v = std::max(sum / weight - fade, 0.0f);
                    t = std::max(t / weight - fade, 0.0f);
                    f = std::max(f / weight - dt / kFreshS, 0.0f);
                } else f = t = 0.0f;
            }
            freshNext[(size_t)j * kSide + i] = f;
            tailNext[(size_t)j * kSide + i] = t;
            next[(size_t)j * kSide + i] = v;
        }
    live = {}; // all foam was inside it, so all that is left is in r
    for (int j = r.y0; j < r.y1; ++j)
        for (int i = r.x0; i < r.x1; ++i) {
            const size_t q = (size_t)j * kSide + i;
            set(i, j, next[q]);
            fresh[q] = freshNext[q];
            tail[q] = tailNext[q];
            fall[q * 3 + 1] = (uint8_t)(fresh[q] * 255.0f + 0.5f);
            fall[q * 3 + 2] = (uint8_t)(tail[q] * 255.0f + 0.5f);
        }
}

// Every landing column gets at least kFeedMin, more with the q x drop of all the faces that land in it.
bool Field::feed(const s0snap::Snapshot& s, int nx, int ny) {
    const auto lands = [&](const s0snap::Drop& d) { return d.li < nx && d.lj < ny; };
    for (const s0snap::Drop& d : s.drop)
        if (lands(d))
            power[(size_t)d.lj * kSide + d.li] += std::max(d.q, 0.0f) * std::max(d.lipBedM + d.lipDepthM - d.landM, 0.0f);
    // (#6036 experiment) a tall fall well inside the box: the drop where water leaves the box's edge is not one
    const auto tall = [&](const s0snap::Drop& d) {
        constexpr int kEdge = 4; // columns (GUESS)
        return d.li >= kEdge && d.lj >= kEdge && d.li < nx - kEdge && d.lj < ny - kEdge &&
               d.lipBedM + d.lipDepthM - d.landM > kTallM;
    };
    bool fed = false;
    for (const s0snap::Drop& d : s.drop) {
        if (!lands(d)) continue;
        const size_t q = (size_t)d.lj * kSide + d.li;
        const float v = kFeedMin + (1.0f - kFeedMin) * std::min(power[q] / kFullPower, 1.0f);
        set(d.li, d.lj, std::max(cur[q], v));
        if (tall(d)) {
            fresh[q] = std::max(fresh[q], std::min(v, 1.0f));
            tail[q] = std::max(tail[q], std::min(v, 1.0f));
            fall[q * 3 + 1] = (uint8_t)(fresh[q] * 255.0f + 0.5f);
            fall[q * 3 + 2] = (uint8_t)(tail[q] * 255.0f + 0.5f);
        }
        fed = true;
    }
    // (#6036 experiment) tall falls' lips and the column before each: water there speeds up but has lost no height yet
    for (size_t q = 0; q < (size_t)kSide * kSide; ++q) fall[q * 3] = 0;
    for (const s0snap::Drop& d : s.drop) {
        if (d.i >= nx || d.j >= ny || !tall(d)) continue;
        uint8_t& lip = fall[((size_t)d.j * kSide + d.i) * 3];
        lip = 255;
        // and the two before it: the drawn surface bends down over the last 2 m (fallstrands::kBendM)
        for (int k = 1; k <= 2; ++k) {
            const int a = d.i - k * ((int)d.li - (int)d.i), b = d.j - k * ((int)d.lj - (int)d.j);
            if (a < 0 || b < 0 || a >= nx || b >= ny) break;
            uint8_t& before = fall[((size_t)b * kSide + a) * 3];
            before = std::max(before, (uint8_t)(k == 1 ? 255 : 150));
        }
        fed = true;
    }
    for (const s0snap::Drop& d : s.drop)
        if (lands(d)) power[(size_t)d.lj * kSide + d.li] = 0.0f;
    // (#6036 foam experiment) Also where running water loses height: a breach's edges, the drop under a gap, a front, a bed
    // step, and where it runs into a bank. At most 0.45 here, so only landings (over that) get water.fs's patches. All GUESS.
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            const s0snap::Column& c = s.at(i, j);
            if (!(c.depthM > 0.05f)) continue;
            const float speed = std::sqrt(c.velX * c.velX + c.velY * c.velY);
            if (!(speed > 0.8f)) continue;
            const int di = (int)std::lround(c.velX / speed), dj = (int)std::lround(c.velY / speed);
            const int a = i + di, b = j + dj;
            if (a < 0 || b < 0 || a >= nx || b >= ny) continue;
            const s0snap::Column& d = s.at(a, b);
            const bool wet = d.depthM > 0.0f;
            float lost;
            if (!wet && d.bedM >= c.surfM) lost = speed * std::min(c.depthM, 4.0f) * 0.08f; // into a bank
            else lost = speed * std::min(c.depthM, 4.0f) *
                        std::max((c.surfM - (wet ? d.surfM : d.bedM)) / (s.cellM * std::sqrt((float)(di * di + dj * dj))) - 0.05f, 0.0f);
            const float t = std::clamp((lost - 0.08f) / 0.7f, 0.0f, 1.0f);
            const float v = 0.45f * t * t * (3.0f - 2.0f * t);
            if (v > 0.08f) { set(i, j, std::max(cur[(size_t)j * kSide + i], v)); fed = true; }
        }
    return fed;
}

bool Field::Update(const s0surface::Source& src) {
    if (!src.snap) return false;
    const s0snap::Snapshot& s = *src.snap;
    const int nx = std::min(s.nx, kSide), ny = std::min(s.ny, kSide);
    const int ox = (int)std::lround(src.originX / s.cellM), oy = (int)std::lround(src.originY / s.cellM);
    const auto same = [](Vector3 a, Vector3 b) { return a.x == b.x && a.y == b.y && a.z == b.z; };
    // Not on every new src.generation: a move of the box changes it too.
    if (started && (src.tick < tick || s.cellM != cellM || !same(src.east, east) || !same(src.up, up))) Clear();
    bool changed = cleared;
    cleared = false;
    if (!started) {
        started = true;
        tick = src.tick - kStepTicks; // the first snapshot is fed at once
    } else if (ox != originX || oy != originY || nx != boxNx || ny != boxNy) {
        changed |= !live.empty();
        shift(ox - originX, oy - originY, nx, ny);
        changed |= dropBore(); // a crest lasts a second: not worth moving
    }
    originX = ox; originY = oy; boxNx = nx; boxNy = ny;
    cellM = s.cellM; east = src.east; up = src.up;

    if (src.tick - tick < kStepTicks) return changed;
    const float dt = (float)(src.tick - tick) * s0snap::kTickS;
    tick = src.tick;
    changed |= !live.empty();
    carry(s, nx, ny, dt);
    changed |= feed(s, nx, ny);
    changed |= stepBore(s, nx, ny, dt);
    return changed;
}

} // namespace fallfoam

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {

// 32 x 32 columns of still water, 1 m deep.
s0snap::Snapshot Pool() {
    s0snap::Snapshot s;
    s.nx = s.ny = 32;
    s0snap::Column c;
    c.surfM = c.depthM = 1.0f;
    s.col.assign((size_t)32 * 32, c);
    return s;
}

void Land(s0snap::Snapshot& s, int i, int j, float q = 1.0f) {
    s0snap::Drop d;
    d.li = (uint16_t)i; d.lj = (uint16_t)j;
    d.lipBedM = 4.0f; d.lipDepthM = 0.5f; d.landM = 1.0f;
    d.q = q;
    s.drop.push_back(d);
}

s0surface::Source From(const s0snap::Snapshot& s) {
    s0surface::Source src;
    src.snap = &s;
    src.up = { 0, 1, 0 };
    src.east = { 1, 0, 0 };
    return src;
}

bool Step(fallfoam::Field& f, s0surface::Source& src) {
    src.tick += fallfoam::kStepTicks;
    return f.Update(src);
}

} // namespace

TEST(FallFoam, EveryLandingColumnShowsFoam) {
    s0snap::Snapshot s = s0snap::BuildMockSnapshot();
    ASSERT_FALSE(s.drop.empty());
    for (size_t n = 0; n < s.drop.size(); n += 2) s.drop[n].q = 1e-4f; // a trickle counts too
    s0surface::Source src = From(s);
    fallfoam::Field f;
    for (int n = 0; n < 60; ++n) {
        Step(f, src);
        for (const s0snap::Drop& d : s.drop) {
            ASSERT_GE(f.at(d.li, d.lj), fallfoam::kShown) << n << ": " << d.li << "," << d.lj;
            ASSERT_GE(f.bytes()[(size_t)d.lj * fallfoam::kSide + d.li], (int)(fallfoam::kShown * 255));
        }
    }
}

TEST(FallFoam, MoreWaterAndMoreFacesGiveMoreFoam) {
    s0snap::Snapshot s = Pool();
    Land(s, 10, 10, 0.1f); // q x drop 0.35, under kFullPower with a second face too
    s0surface::Source src = From(s);
    fallfoam::Field one;
    one.Update(src);
    EXPECT_GT(one.at(10, 10), fallfoam::kFeedMin);
    EXPECT_LT(one.at(10, 10), 1.0f);
    Land(s, 10, 10, 0.1f);
    fallfoam::Field two;
    two.Update(src);
    EXPECT_GT(two.at(10, 10), one.at(10, 10));
    EXPECT_LT(two.at(10, 10), 1.0f);
}

TEST(FallFoam, AnEarlierTickStartsEmpty) {
    s0snap::Snapshot s = Pool();
    Land(s, 10, 10);
    s0surface::Source src = From(s);
    src.tick = 100;
    fallfoam::Field f;
    f.Update(src);
    s.drop.clear();
    src.tick = 20;
    EXPECT_TRUE(f.Update(src));
    EXPECT_EQ(f.at(10, 10), 0.0f);
    EXPECT_EQ(f.bytes()[10 * fallfoam::kSide + 10], 0);
}

TEST(FallFoam, TheFirstUpdateAfterAClearSaysUpload) {
    s0snap::Snapshot s = Pool();
    s0surface::Source src = From(s);
    fallfoam::Field f;
    f.Update(src);
    f.Clear();
    EXPECT_FALSE(f.Update(s0surface::Source{}));
    EXPECT_TRUE(f.Update(src));
    EXPECT_FALSE(f.Update(src));
}

TEST(FallFoam, FadesInAboutThreeSeconds) {
    s0snap::Snapshot s = Pool();
    Land(s, 10, 10);
    s0surface::Source src = From(s);
    fallfoam::Field f;
    ASSERT_TRUE(f.Update(src));
    EXPECT_FLOAT_EQ(f.at(10, 10), 1.0f);
    s.drop.clear();
    for (int n = 0; n < 20; ++n) Step(f, src); // 2.0 s: value 1 - 2/3, still clearly present
    EXPECT_GT(f.at(10, 10), 0.2f);
    for (int n = 0; n < 12; ++n) Step(f, src); // 3.2 s: soon after the 3 s fade, gone
    for (int q = 0; q < fallfoam::kSide * fallfoam::kSide; ++q) ASSERT_EQ(f.bytes()[q], 0) << q;
}

TEST(FallFoam, GoesWithTheFlowWithoutAlternating) {
    for (int axis = 0; axis < 2; ++axis) {
        s0snap::Snapshot s = Pool();
        for (s0snap::Column& c : s.col) (axis ? c.velY : c.velX) = 2.0f;
        Land(s, axis ? 16 : 8, axis ? 8 : 16);
        s0surface::Source src = From(s);
        fallfoam::Field f;
        for (int n = 0; n < 80; ++n) Step(f, src);
        const auto along = [&](int k) { return axis ? f.at(16, k) : f.at(k, 16); };
        EXPECT_GT(along(12), 0.3f) << axis;
        EXPECT_EQ(along(7), 0.0f) << axis; // nothing upstream
        for (int k = 8; k < 31; ++k) EXPECT_LE(along(k + 1), along(k)) << axis << " " << k;
    }
}

TEST(FallFoam, AMovedBoxKeepsItsFoamInPlace) {
    s0snap::Snapshot s = Pool();
    Land(s, 10, 10);
    s0surface::Source src = From(s);
    fallfoam::Field f;
    f.Update(src);
    s.drop.clear();
    src.originX += 3;
    src.originY -= 2;
    EXPECT_TRUE(f.Update(src)); // the same tick: moved, not faded
    EXPECT_FLOAT_EQ(f.at(7, 12), 1.0f);
    EXPECT_EQ(f.at(10, 10), 0.0f);
    EXPECT_EQ(f.bytes()[12 * fallfoam::kSide + 7], 255);
    EXPECT_EQ(f.bytes()[10 * fallfoam::kSide + 10], 0);
    src.up = { 0, 0, 1 }; // another frame
    EXPECT_TRUE(f.Update(src));
    EXPECT_EQ(f.at(7, 12), 0.0f);
}

// A step in a 1 m deep pool: still higher water at x < front, the water ahead running into it (a wave coming back).
void Front(s0snap::Snapshot& s, int front, float jump = 0.4f, float u = 1.0f) {
    for (int j = 0; j < 32; ++j)
        for (int i = 0; i < 32; ++i) {
            s0snap::Column& c = s.col[(size_t)j * 32 + i];
            c.surfM = c.depthM = i < front ? 1.0f + jump : 1.0f;
            c.velX = i < front ? 0.0f : -u;
        }
}

TEST(FallFoam, BoreNeedsRiseJumpAndClosingFlow) {
    s0snap::Snapshot s = Pool();
    EXPECT_EQ(fallfoam::BoreAt(s, 10, 5, 1.0f), 0.0f); // calm, however the level moves
    Front(s, 10);
    EXPECT_GT(fallfoam::BoreAt(s, 10, 5, 1.0f), 0.5f);
    EXPECT_EQ(fallfoam::BoreAt(s, 10, 5, 0.0f), 0.0f); // a steady step
    EXPECT_EQ(fallfoam::BoreAt(s, 5, 5, 1.0f), 0.0f);  // away from the front
    Front(s, 10, 0.08f);                               // a low jump
    EXPECT_EQ(fallfoam::BoreAt(s, 10, 5, 1.0f), 0.0f);
    Front(s, 10, 0.4f, 0.0f);                          // nothing closes
    EXPECT_EQ(fallfoam::BoreAt(s, 10, 5, 1.0f), 0.0f);
    Front(s, 10);
    for (s0snap::Column& col : s.col) col.velX += 1.0f; // a surge: the high water runs, the water ahead stands
    EXPECT_EQ(fallfoam::BoreAt(s, 10, 5, 1.0f), 0.0f);
}

TEST(FallFoam, BoreOnAMovingFrontIsGoneASecondLater) {
    s0snap::Snapshot s = Pool();
    Front(s, 10);
    s0surface::Source src = From(s);
    fallfoam::Field f;
    const auto at = [&](int i) { return f.boreBytes()[5 * fallfoam::kSide + i]; };
    f.Update(src);
    EXPECT_EQ(at(10), 0); // no level before this one
    Front(s, 11);
    EXPECT_TRUE(Step(f, src));
    EXPECT_GT(at(10), 127);
    EXPECT_EQ(at(5), 0);
    for (int n = 0; n < 11; ++n) Step(f, src); // the front stands
    for (int q = 0; q < fallfoam::kSide * fallfoam::kSide; ++q) ASSERT_EQ(f.boreBytes()[q], 0) << q;
}

TEST(FallFoam, CalmWaterHasNoBore) {
    s0snap::Snapshot s = Pool();
    s0surface::Source src = From(s);
    fallfoam::Field f;
    for (int n = 0; n < 40; ++n) {
        for (int q = 0; q < 32 * 32; ++q) { // 2 cm ripples
            s0snap::Column& c = s.col[(size_t)q];
            c.surfM = c.depthM = 1.0f + 0.02f * ((q % 32 + n) % 4 < 2 ? 1.0f : -1.0f);
            c.velX = (q % 2 == n % 2) ? 0.15f : -0.15f;
        }
        Step(f, src);
        for (int q = 0; q < fallfoam::kSide * fallfoam::kSide; ++q) ASSERT_EQ(f.boreBytes()[q], 0) << q;
    }
}

TEST(FallFoam, NothingFedStaysNothing) {
    s0snap::Snapshot s = Pool();
    for (s0snap::Column& c : s.col) c.velX = 3.0f;
    s0surface::Source src = From(s);
    fallfoam::Field f;
    for (int n = 0; n < 20; ++n) EXPECT_FALSE(Step(f, src));
    for (int q = 0; q < fallfoam::kSide * fallfoam::kSide; ++q) ASSERT_EQ(f.bytes()[q], 0) << q;
    EXPECT_FALSE(f.Update(s0surface::Source{}));
}
#endif
