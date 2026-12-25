#include "s0far.h"
#include "jobsystem.h"

#include <algorithm>
#include <atomic>
#include <cmath>

namespace s0far {

struct Level::Job {
    std::vector<Key> keys;
    std::vector<Tile> out;
    std::atomic<bool> done{ false };
};

namespace {
std::atomic<uint64_t> gChanges{ 0 };
int Down(int v) { return v >= 0 ? v / kTile : -((-v + kTile - 1) / kTile); }
struct Sample { float x, y, delta; }; // S0's level less the generated one at a wet column of the window's edge

// The correction of a column outside the window: of the edge's columns nearest it, fading with the way to the nearest.
float Far(const std::vector<Sample>& edge, float x, float y) {
    float near2 = kFadeM * kFadeM;
    for (const Sample& s : edge) near2 = std::min(near2, (s.x - x) * (s.x - x) + (s.y - y) * (s.y - y));
    if (near2 >= kFadeM * kFadeM) return 0.0f;
    const float near = sqrtf(near2), reach = (near + 4.0f) * (near + 4.0f);
    float sum = 0.0f, weight = 0.0f;
    for (const Sample& s : edge) {
        const float d2 = (s.x - x) * (s.x - x) + (s.y - y) * (s.y - y);
        if (d2 > reach) continue;
        const float w = 1.0f / (d2 * d2 + 0.01f);
        sum += w * s.delta;
        weight += w;
    }
    return sum / weight * std::clamp(1.0f - (near - 1.0f) / (kFadeM - 1.0f), 0.0f, 1.0f);
}
} // namespace

Level::Level(Source s, JobSystem* js) : src(std::make_shared<const Source>(std::move(s))), jobs(js), changes(++gChanges) {}

Level::Tile Level::Read(const Source& src, int tx, int ty) {
    Tile t;
    const int x0 = tx * kTile, y0 = ty * kTile;
    if (!src.near(x0 + kTile / 2, y0 + kTile / 2)) return t;
    constexpr int A = kTile + 2 * kShoreM;
    std::vector<Gen> raw((size_t)A * A);
    bool any = false;
    for (int j = 0; j < A; ++j)
        for (int i = 0; i < A; ++i) {
            Gen& g = raw[(size_t)j * A + i];
            g = src.at(x0 + i - kShoreM, y0 + j - kShoreM);
            any |= g.kind == Kind::Wet;
        }
    if (!any) return t;
    t.river = true;
    t.col.resize((size_t)kTile * kTile);
    for (int j = 0; j < kTile; ++j)
        for (int i = 0; i < kTile; ++i) {
            Gen& g = t.col[(size_t)j * kTile + i].gen;
            g = raw[(size_t)(j + kShoreM) * A + i + kShoreM];
            if (g.kind == Kind::Wet) continue;
            int best = kShoreM * kShoreM + 1;
            for (int b = -kShoreM; b <= kShoreM; ++b)
                for (int a = -kShoreM; a <= kShoreM; ++a) {
                    const Gen& n = raw[(size_t)(j + kShoreM + b) * A + i + kShoreM + a];
                    if (n.kind != Kind::Wet || a * a + b * b >= best) continue;
                    best = a * a + b * b;
                    g = { n.level, 0.0f, Kind::Shore };
                }
        }
    return t;
}

const Level::Col* Level::find(int x, int y) const {
    const int tx = Down(x), ty = Down(y);
    const auto it = tiles.find({ ty, tx });
    if (it == tiles.end() || !it->second.river) return nullptr;
    const Col& c = it->second.col[(size_t)(y - ty * kTile) * kTile + (x - tx * kTile)];
    return c.gen.kind == Kind::None ? nullptr : &c;
}

float Level::lift(int x, int y) const {
    const Col* c = find(x, y);
    return c && c->gen.kind == Kind::Wet ? c->lift : 0.0f;
}

float Level::drawn(int x, int y, float surf) const {
    const Col* c = find(x, y);
    return !c || c->live ? surf : c->gen.level + c->lift;
}

bool Level::ready(int cx, int cy, int half) const {
    const int r = half + (int)kFadeM;
    for (int ty = Down(cy - r); ty <= Down(cy + r); ++ty)
        for (int tx = Down(cx - r); tx <= Down(cx + r); ++tx)
            if (!tiles.count({ ty, tx })) return false;
    return true;
}

void Level::request(int x0, int y0, int x1, int y1) {
    if (job) {
        if (job->done.load(std::memory_order_acquire)) {
            for (size_t k = 0; k < job->keys.size(); ++k) tiles[job->keys[k]] = std::move(job->out[k]);
            job.reset();
        } else if (job.use_count() == 1) {
            job.reset(); // the queue was cleared: again
        } else {
            return;
        }
    }
    auto next = std::make_shared<Job>();
    for (int ty = Down(y0); ty <= Down(y1); ++ty)
        for (int tx = Down(x0); tx <= Down(x1); ++tx)
            if (!tiles.count({ ty, tx })) next->keys.push_back({ ty, tx });
    if (next->keys.empty()) return;
    next->out.resize(next->keys.size());
    const auto run = [source = src](Job& j) {
        for (size_t k = 0; k < j.keys.size(); ++k) j.out[k] = Read(*source, j.keys[k].second, j.keys[k].first);
        j.done.store(true, std::memory_order_release);
    };
    if (!jobs) {
        run(*next);
        for (size_t k = 0; k < next->keys.size(); ++k) tiles[next->keys[k]] = std::move(next->out[k]);
        return;
    }
    job = next;
    jobs->submit(-1.0f, [next, run] { run(*next); }, true, JobTag::WaterRebuild);
}

void Level::step(int cx, int cy, int half, const Window* w, double simS) {
    const int r = half + (int)kFadeM;
    request(cx - r, cy - r, cx + r, cy + r);
    owed += simS;
    if (owed < kStepS - 1e-6) return;
    const float dt = (float)std::min(owed, 0.1);
    owed = 0;
    std::vector<Sample> edge;
    aimed += dt;
    const bool aim = aimed >= kAimS || (w && (w->x0 != bx0 || w->y0 != by0 || w->x1 != bx1 || w->y1 != by1));
    if (aim) aimed = 0;
    if (w) {
        bx0 = w->x0, by0 = w->y0, bx1 = w->x1, by1 = w->y1;
        const auto add = [&](int x, int y) {
            const Col* c = find(x, y);
            if (!c || c->gen.kind != Kind::Wet) return;
            const float s = w->surf(x, y);
            if (std::isfinite(s)) edge.push_back({ (float)x, (float)y, s - c->gen.level });
        };
        for (int x = w->x0; x < w->x1; ++x) add(x, w->y0), add(x, w->y1 - 1);
        for (int y = w->y0 + 1; y < w->y1 - 1; ++y) add(w->x0, y), add(w->x1 - 1, y);
    } else {
        bx0 = by0 = bx1 = by1 = 0;
    }
    const float most = kRateMps * dt;
    bool changed = false;
    for (auto it = tiles.begin(); it != tiles.end();) {
        const int x0 = it->first.second * kTile, y0 = it->first.first * kTile;
        const bool far = std::abs(x0 - cx) > 2 * r || std::abs(y0 - cy) > 2 * r;
        bool still = true; // nothing lifted
        if (it->second.river) {
            for (int j = 0; j < kTile; ++j)
                for (int i = 0; i < kTile; ++i) {
                    Col& c = it->second.col[(size_t)j * kTile + i];
                    if (c.gen.kind == Kind::None) continue;
                    const int x = x0 + i, y = y0 + j;
                    const bool inside = w && x >= w->x0 && x < w->x1 && y >= w->y0 && y < w->y1;
                    const float was = c.lift;
                    if (inside) {
                        const float s = w->surf(x, y);
                        const float to = std::isfinite(s) ? s - c.gen.level : 0.0f;
                        c.live = c.live || std::fabs(to - c.lift) > kOtherM;
                        c.lift = c.live ? to : c.lift + std::clamp(to - c.lift, -most, most);
                        c.live = c.live || std::fabs(to - c.lift) < kLiveM;
                    } else {
                        c.live = false;
                        if (aim) c.to = 0.0f;
                        if (aim && c.gen.kind == Kind::Wet && !edge.empty() && x >= bx0 - (int)kFadeM && x < bx1 + (int)kFadeM &&
                            y >= by0 - (int)kFadeM && y < by1 + (int)kFadeM)
                            c.to = std::min(Far(edge, (float)x, (float)y), c.gen.bank);
                        c.lift += std::clamp(c.to - c.lift, -most, most);
                    }
                    changed |= c.lift != was;
                    still &= c.lift == 0.0f;
                }
        }
        it = far && still ? tiles.erase(it) : std::next(it);
    }
    if (changed) changes = ++gChanges;
}

bool Level::texels(int ox, int oy, std::vector<float>& out) const {
    out.assign((size_t)kTex * kTex * 3, 0.0f);
    bool any = false;
    for (int ty = Down(oy); ty <= Down(oy + kTex - 1); ++ty)
        for (int tx = Down(ox); tx <= Down(ox + kTex - 1); ++tx) {
            const auto it = tiles.find({ ty, tx });
            if (it == tiles.end() || !it->second.river) continue;
            for (int j = 0; j < kTile; ++j)
                for (int i = 0; i < kTile; ++i) {
                    const Col& c = it->second.col[(size_t)j * kTile + i];
                    const int u = tx * kTile + i - ox, v = ty * kTile + j - oy;
                    if (c.gen.kind == Kind::None || u < 0 || v < 0 || u >= kTex || v >= kTex) continue;
                    float* p = &out[((size_t)v * kTex + u) * 3];
                    // only a wet column is lifted (the far mesh is cut at its generated shore)
                    p[0] = c.gen.kind == Kind::Wet ? c.lift : 0.0f;
                    p[1] = c.gen.level;
                    p[2] = c.gen.kind == Kind::Wet ? 1.0f : 0.0f;
                    any |= p[0] != 0.0f;
                }
        }
    return any;
}

std::vector<float> Level::edgeSteps(std::vector<float>* raw) const {
    std::vector<float> out;
    const auto add = [&](int x, int y, int ox, int oy) {
        const Col *in = find(x, y), *past = find(ox, oy);
        if (!in || !past || in->gen.kind != Kind::Wet || past->gen.kind != Kind::Wet) return;
        out.push_back(std::fabs(in->lift - past->lift));
        if (raw) raw->push_back(std::fabs(in->lift));
    };
    for (int x = bx0; x < bx1; ++x) add(x, by0, x, by0 - 1), add(x, by1 - 1, x, by1);
    for (int y = by0; y < by1; ++y) add(bx0, y, bx0 - 1, y), add(bx1 - 1, y, bx1, y);
    return out;
}

} // namespace s0far

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {

// A river 8 columns wide (rows 100..107) along x, its generated level 10 m; S0 stands `high` m over it in the window.
struct River {
    float high = 0.4f, bank = 1.0f;
    s0far::Level level{ { [this](int, int y) { return y >= 100 && y < 108 ? s0far::Gen{ 10.0f, bank, s0far::Kind::Wet } : s0far::Gen{}; },
                          [](int, int) { return true; } },
                        nullptr };
    s0far::Window window(int x0, int x1) const {
        return { x0, 40, x1, 170, [this](int, int y) { return y >= 100 && y < 108 ? 10.0f + high : NAN; } };
    }
    void run(int x0, int x1, double seconds) {
        const s0far::Window w = window(x0, x1);
        for (double t = 0; t < seconds; t += 0.05) level.step((x0 + x1) / 2, 104, (x1 - x0) / 2, &w, 0.05);
    }
};

TEST(S0Far, EasesInAndMeetsTheWindowAtItsEdge) {
    River r;
    r.level.step(105, 104, 65, nullptr, 0.0); // the river is read before the window is in
    float was = r.level.drawn(100, 104, 10.4f);
    EXPECT_FLOAT_EQ(was, 10.0f) << "a first window is drawn at the generated level";
    const s0far::Window w = r.window(40, 170);
    for (int k = 0; k < 80; ++k) {
        r.level.step(105, 104, 65, &w, 0.05);
        const float now = r.level.drawn(100, 104, 10.4f);
        EXPECT_LE(now - was, s0far::kRateMps * 0.05f + 1e-4f) << k;
        was = now;
    }
    EXPECT_FLOAT_EQ(was, 10.4f);
    EXPECT_NEAR(r.level.lift(170, 104), 0.4f, 0.01f) << "the first column outside";
    EXPECT_NEAR(r.level.lift(200, 104), 0.2f, 0.02f);
    EXPECT_EQ(r.level.lift(231, 104), 0.0f) << "gone at 60 m";
    EXPECT_EQ(r.level.lift(170, 120), 0.0f) << "a dry column does not rise";
    for (float s : r.level.edgeSteps()) EXPECT_LT(s, 0.05f);
}

TEST(S0Far, AWindowMoveMakesNoStep) {
    River r;
    r.run(40, 170, 4.0);
    const s0far::Window w = r.window(96, 226);
    std::vector<float> was;
    const auto shown = [&](int x) { return x >= 96 && x < 226 ? r.level.drawn(x, 104, 10.4f) - 10.0f : r.level.lift(x, 104); };
    const auto before = [&](int x) { return x >= 40 && x < 170 ? r.level.drawn(x, 104, 10.4f) - 10.0f : r.level.lift(x, 104); };
    for (int x = 0; x < 300; ++x) was.push_back(before(x));
    for (int k = 0; k < 100; ++k) {
        for (int x = 0; x < 300; ++x) {
            const float now = shown(x);
            EXPECT_LE(std::fabs(now - was[(size_t)x]), s0far::kRateMps * 0.1f + 1e-4f) << "column " << x << ", step " << k;
            was[(size_t)x] = now;
        }
        r.level.step(161, 104, 65, &w, 0.05);
    }
    for (float s : r.level.edgeSteps()) EXPECT_LT(s, 0.05f);
}

TEST(S0Far, NeverOverTheBank) {
    River r;
    r.bank = 0.3f;
    r.run(40, 170, 4.0);
    EXPECT_FLOAT_EQ(r.level.lift(170, 104), 0.3f);
}

} // namespace
#endif
