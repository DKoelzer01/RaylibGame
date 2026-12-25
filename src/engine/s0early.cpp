// (#5854) s0early.h
#include "s0early.h"

#include "voxel.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>

namespace s0world {

namespace {
constexpr float kSamePlaceM = 0.5f;
}

void EarlyBook::add(uint64_t body, Vector3 at, int64_t um, uint64_t tried) {
    if (um == 0) return;
    used = true;
    for (size_t k = 0; k < list.size(); ++k) {
        Entry& e = list[k];
        if (e.body != body || Vector3Distance(e.at, at) > kSamePlaceM) continue;
        e.um += um;
        e.tried = tried;
        if (e.um == 0) list.erase(list.begin() + (ptrdiff_t)k);
        return;
    }
    list.push_back({ body, at, um, tried });
}

int64_t EarlyBook::near(uint64_t body, Vector3 at, float rangeM) const {
    int64_t um = 0;
    for (const Entry& e : list)
        if (e.body == body && Vector3Distance(e.at, at) <= rangeM) um += e.um;
    return um;
}

int64_t EarlyBook::sum() const {
    int64_t um = 0;
    for (const Entry& e : list) um += e.um;
    return um;
}

int64_t GeneratedUm(const Planetoid& body, Vector3 local, float reachM) {
    const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
    const float d = Vector3Length(local);
    if (!pf || d < 1.0f || pf->seaLevelRadius() <= 0.0f) return 0;
    const float sea = pf->seaLevelRadius();
    const Vector3 up = Vector3Scale(local, 1.0f / d);
    const Vector3 east = Vector3Normalize(Vector3CrossProduct(fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }, up));
    const Vector3 north = Vector3CrossProduct(up, east);
    const int n = (int)reachM;
    int64_t um = 0;
    for (int j = -n; j <= n; ++j)
        for (int i = -n; i <= n; ++i) {
            if ((float)(i * i + j * j) > reachM * reachM) continue;
            const Vector3 dir = Vector3Normalize(Vector3Add(local, Vector3Add(Vector3Scale(east, (float)i), Vector3Scale(north, (float)j))));
            float surface = sea; // as IsUnderwaterAt
            if (pf->inlandWaterNear(dir, 0.0f)) {
                const float w = pf->waterElevation(dir);
                if (w != PlanetField::kNoWater) surface = std::max(surface, sea + w);
            }
            const float bed = pf->radius + pf->elevation(dir);
            if (surface <= bed || surface < d - reachM || bed > d + reachM) continue; // dry, or out of reach
            um += (int64_t)((double)(surface - bed) * 1e6);
        }
    return um;
}

} // namespace s0world

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "envflag.h"
#include "fluid.h"
#include "s0world.h"
#include "world.h"
#include <cstdlib>
#include <string>

namespace {

constexpr float kR = 60000.0f, kFloor = 60000.0f;
constexpr int kRegion = 512, kMid = kRegion / 2;
constexpr int64_t kM3 = 1'000'000;

struct S0Only { // the switch, put back afterwards
    std::string was;
    explicit S0Only(bool on = true) {
        const char* e = std::getenv("RAYLIBGAME_WATER_S0_ONLY");
        was = e ? e : "";
        Set(on ? "1" : "");
    }
    ~S0Only() { Set(was.c_str()); }
    static void Set(const char* v) {
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_WATER_S0_ONLY", v);
#else
        if (*v) setenv("RAYLIBGAME_WATER_S0_ONLY", v, 1);
        else unsetenv("RAYLIBGAME_WATER_S0_ONLY");
#endif
    }
};

struct LakeSource : s0sites::ColumnSource { // flat ground at 5 m, a 40 x 40 lake 3 m deep in the middle
    void chunk(int cx, int cy, s0sites::Column* out) const override {
        for (int j = 0; j < s0sites::kChunk; ++j)
            for (int i = 0; i < s0sites::kChunk; ++i) {
                const int x = cx * s0sites::kChunk + i, y = cy * s0sites::kChunk + j;
                const bool lake = x >= kMid - 20 && x < kMid + 20 && y >= kMid - 20 && y < kMid + 20;
                s0sites::Column c;
                c.bedUm = lake ? 2'000'000 : 5'000'000;
                c.depthUm = lake ? 3'000'000 : 0;
                out[j * s0sites::kChunk + i] = c;
            }
    }
};

s0world::Maker LakeMaker(bool builds = true) {
    return [builds](const Planetoid&, const s0world::Anchor&) -> s0world::Job {
        return [builds](s0world::Region& r, std::string& why) {
            if (!builds) { why = "test: no ground"; return false; }
            r.source = std::make_shared<LakeSource>();
            r.cfg.regionNx = r.cfg.regionNy = kRegion;
            r.cfg.layers = 16;
            r.cfg.window = 64;
            r.cfg.moveAt = 16;
            r.cfg.swapTicks = 0;
            r.floorRadius = kFloor;
            return true;
        };
    };
}

Vector3 Over(int i, int j, float z) {
    const s0world::Anchor a = s0world::AnchorAt({ 0, 1, 0 }, kR);
    const Vector3 d = Vector3Add(Vector3Scale(a.up, kR), Vector3Add(Vector3Scale(a.east, (float)(i - kMid) + 0.5f),
                                                                    Vector3Scale(a.north, (float)(j - kMid) + 0.5f)));
    return Vector3Scale(Vector3Normalize(d), kFloor + z);
}
Vector3 Player(int i = kMid) { return i == kMid ? Vector3{ 0, kFloor + 6.0f, 0 } : Over(i, kMid, 6.0f); }

struct Home {
    Planetoid p{ "s0early", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 42u, kR };
    Home() { p.field = std::make_shared<PlanetField>(42u, kR, false); }
};

int64_t gThere = 0; // the generated water the takes see
int64_t There(const Planetoid&, Vector3, float) { return gThere; }

void Steps(s0world::World& w, const Planetoid& a, Vector3 player, int n = 4) {
    for (int k = 0; k < n; ++k) {
        w.Step(a, player, 0.025);
        w.Wait();
    }
}
// the water of a world nobody took from or poured into
int64_t Untouched(const Planetoid& a) {
    s0world::World w(LakeMaker());
    Steps(w, a, Player());
    return w.site()->totalUm();
}

// (#6205) Ground with no water and no river: 5 m flat, or the given bed.
using BedUm = int64_t (*)(int x, int y);
int64_t FlatBed(int, int) { return 5'000'000; }
int64_t PitBed(int x, int y) { return x >= kMid + 2 && x <= kMid + 4 && y >= kMid - 1 && y <= kMid + 1 ? 3'000'000 : 5'000'000; }
int64_t SlopeBed(int x, int) { return std::clamp<int64_t>(8'000'000 - 100'000 * (int64_t)(x - kMid), 2'000'000, 12'000'000); }

struct DrySource : s0sites::ColumnSource {
    BedUm bed;
    explicit DrySource(BedUm b) : bed(b) {}
    void chunk(int cx, int cy, s0sites::Column* out) const override {
        for (int j = 0; j < s0sites::kChunk; ++j)
            for (int i = 0; i < s0sites::kChunk; ++i) {
                s0sites::Column c;
                c.bedUm = (int32_t)bed(cx * s0sites::kChunk + i, cy * s0sites::kChunk + j);
                out[j * s0sites::kChunk + i] = c;
            }
    }
};

s0world::Maker DryMaker(BedUm bed) {
    return [bed](const Planetoid& p, const s0world::Anchor& a) -> s0world::Job {
        return [bed, job = LakeMaker()(p, a)](s0world::Region& r, std::string& why) {
            if (!job(r, why)) return false;
            r.source = std::make_shared<DrySource>(bed);
            return true;
        };
    };
}

// window + store + evaporated = poured, to the micrometre, with nothing left on its way
void ExpectAll(const s0world::World& w, int64_t poured) {
    ASSERT_NE(w.site(), nullptr);
    EXPECT_EQ(w.heldUm(), 0);
    EXPECT_EQ(w.site()->totalUm() + w.site()->ledger().evaporated, poured);
    EXPECT_EQ(w.site()->massErrorUm(), 0);
}

void PourIntoPit(s0world::World& w, const Planetoid& a, int buckets) {
    for (int k = 0; k < buckets; ++k) {
        ASSERT_EQ(w.Pour(a, Over(kMid + 3, kMid, 5.6f), kM3, 1), kM3) << "bucket " << k;
        Steps(w, a, Player(), 1);
    }
    Steps(w, a, Player());
}

// a bucket scooped out of the pit
void ScoopFromPit(s0world::World& w, const Planetoid& a) {
    const Vector3 at = Over(kMid + 3, kMid, 3.2f);
    ASSERT_EQ(w.Scoop(a, at, 1.5f, kM3, 1), s0world::kPending);
    Steps(w, a, Player());
    EXPECT_EQ(w.Scoop(a, at, 1.5f, kM3, 1), kM3);
}

} // namespace

TEST(S0Early, ABucketPouredIntoADryWindowIsKept) {
    S0Only only;
    Home home;
    s0world::World w(DryMaker(FlatBed));
    Steps(w, home.p, Player());
    ASSERT_NE(w.site(), nullptr);
    ASSERT_EQ(w.site()->totalUm(), 0);
    const Vector3 at = Over(kMid + 3, kMid, 5.6f);
    ASSERT_EQ(w.Pour(home.p, at, kM3, 1), kM3) << "refused: kNotS0, the player sees 'no S0 water'";
    Steps(w, home.p, Player(), 1);
    ExpectAll(w, kM3);
    s0spot::Sample s;
    EXPECT_TRUE(w.Query(home.p, at, s));
    Steps(w, home.p, Player(), 400); // 10 s: it spreads; what dries is counted
    ExpectAll(w, kM3);
}

TEST(S0Early, TenBucketsInADryPitAreKeptThroughAWalkAndASaveAndComeBackOut) {
    S0Only only;
    Home home;
    s0world::World w(DryMaker(PitBed));
    Steps(w, home.p, Player());
    PourIntoPit(w, home.p, 10);
    ExpectAll(w, 10 * kM3);
    for (int x = kMid; x <= kMid + 200; x += 4) Steps(w, home.p, Player(x), 1);
    Steps(w, home.p, Player(kMid + 200));
    ExpectAll(w, 10 * kM3);
    for (int x = kMid + 200; x >= kMid; x -= 4) Steps(w, home.p, Player(x), 1);
    Steps(w, home.p, Player());
    ExpectAll(w, 10 * kM3);
    s0spot::Sample s;
    ASSERT_TRUE(w.Query(home.p, Over(kMid + 3, kMid, 3.2f), s));
    EXPECT_TRUE(s.underwater);

    s0world::Saved saved;
    w.Save(saved);
    s0world::World again(DryMaker(PitBed));
    again.Restore(std::move(saved));
    Steps(again, home.p, Player());
    ExpectAll(again, 10 * kM3);
    ScoopFromPit(again, home.p);
    ASSERT_NE(again.site(), nullptr);
    EXPECT_EQ(again.site()->totalUm() + again.site()->ledger().evaporated, 9 * kM3) << "one bucket is in the hand";
    EXPECT_EQ(again.site()->massErrorUm(), 0);
}

TEST(S0Early, ABucketOnADrySlopeRunsDownhill) {
    S0Only only;
    Home home;
    s0world::World w(DryMaker(SlopeBed));
    Steps(w, home.p, Player());
    ASSERT_EQ(w.Pour(home.p, Over(kMid + 3, kMid, (float)SlopeBed(kMid + 3, 0) * 1e-6f + 0.6f), kM3, 1), kM3);
    Steps(w, home.p, Player(), 200);
    ExpectAll(w, kM3);
    int64_t up = 0, down = 0;
    for (int j = kMid - 20; j <= kMid + 20; ++j)
        for (int i = kMid - 28; i <= kMid + 28; ++i)
            (i > kMid + 3 ? down : up) += std::max<int64_t>(0, w.site()->waterUm(i, j));
    EXPECT_GT(down, up);
}

TEST(S0Early, WaterGivenBackOrTakenOverIntoADryWindowAnswersAtOnce) {
    S0Only only;
    Home home;
    s0world::World w(DryMaker(PitBed));
    Steps(w, home.p, Player());
    s0world::Cover cover;
    ASSERT_FALSE(w.Covering(home.p, cover)) << "dry: nothing answers";
    ASSERT_TRUE(w.GiveBack(home.p.id, Over(kMid + 3, kMid, 5.6f), kM3)); // Command::Return
    Steps(w, home.p, Player());
    EXPECT_TRUE(w.Covering(home.p, cover));
    ExpectAll(w, kM3);
    ScoopFromPit(w, home.p);

    // Command::Receive: the tag of a covered window, then a column of the dry window further on
    uint64_t tag = 0;
    ASSERT_TRUE((bool)w.NewColumns(home.p, tag));
    for (int x = kMid; x <= kMid + 200; x += 4) Steps(w, home.p, Player(x), 1);
    Steps(w, home.p, Player(kMid + 200));
    ASSERT_FALSE(w.Covering(home.p, cover));
    const int64_t had = w.site()->totalUm() + w.site()->ledger().evaporated;
    ASSERT_EQ(w.Receive(tag, kMid * kRegion + kMid + 200, (double)kM3), kM3);
    Steps(w, home.p, Player(kMid + 200));
    EXPECT_TRUE(w.Covering(home.p, cover));
    s0spot::Sample s;
    EXPECT_TRUE(w.Query(home.p, Over(kMid + 200, kMid, 5.0f), s));
    EXPECT_EQ(w.site()->totalUm() + w.site()->ledger().evaporated, had + kM3);
}

TEST(S0Early, APourAboveTheLayersOrUnderTheFloorIsStillRefused) {
    S0Only only;
    Home home;
    s0world::World w(DryMaker(FlatBed));
    Steps(w, home.p, Player());
    for (const float z : { 20.0f, -1.0f }) {
        EXPECT_EQ(w.Pour(home.p, Over(kMid + 3, kMid, z), kM3, 1), s0spot::kNotS0) << z;
        EXPECT_EQ(w.Tip(home.p, Over(kMid + 3, kMid, z), kM3, 1), s0spot::kNotS0) << z;
    }
    Steps(w, home.p, Player());
    ExpectAll(w, 0);
}

TEST(S0Early, WithoutTheSwitchADryWindowStillRefuses) {
    S0Only only(false);
    Home home;
    s0world::World w(DryMaker(FlatBed));
    Steps(w, home.p, Player());
    EXPECT_EQ(w.Pour(home.p, Over(kMid + 3, kMid, 5.6f), kM3, 1), s0spot::kNotS0);
    EXPECT_EQ(w.Tip(home.p, Over(kMid + 3, kMid, 5.6f), kM3, 1), s0spot::kNotS0);
}

TEST(S0Early, BeforeTheWindowBucketsAndPumpsAreBookedAndTheWindowGetsThemExactly) {
    S0Only only;
    Home home;
    const int64_t had = Untouched(home.p);
    s0world::World w(LakeMaker());
    w.generated = There;
    gThere = 10 * kM3;
    const Vector3 at = Over(kMid, kMid, 4.5f);
    EXPECT_EQ(w.Scoop(home.p, at, 1.5f, kM3, 1), kM3);
    EXPECT_EQ(w.Take(home.p, at, 2.5f, 3 * kM3, 2), 3 * kM3);
    EXPECT_EQ(w.Take(home.p, at, 2.5f, 100 * kM3, 2), 6 * kM3) << "what is there, less what is taken";
    EXPECT_EQ(w.Scoop(home.p, at, 1.5f, kM3, 1), 0) << "nothing left: all or nothing";
    EXPECT_EQ(w.Tip(home.p, at, kM3, 1), kM3);
    EXPECT_EQ(w.Pour(home.p, Over(kMid + 30, kMid, 5.5f), 2 * kM3, 3), 2 * kM3) << "on dry ground too";
    EXPECT_EQ(w.heldUm(), -7 * kM3);
    Steps(w, home.p, Player());
    EXPECT_EQ(w.heldUm(), 0) << "all of it is in the window";
    EXPECT_EQ(w.site()->totalUm(), had - 7 * kM3);
    EXPECT_EQ(w.site()->massErrorUm(), 0);
    EXPECT_TRUE(w.earlyBook().list.empty());
}

TEST(S0Early, AWindowThatFailsToBuildStillAnswersAndAPourCanBeScoopedBack) {
    S0Only only;
    Home home;
    s0world::World w(LakeMaker(false));
    w.generated = There;
    gThere = 0; // dry ground
    Steps(w, home.p, Player());
    ASSERT_EQ(w.site(), nullptr);
    const Vector3 at = Over(kMid + 30, kMid, 5.5f);
    EXPECT_EQ(w.Scoop(home.p, at, 1.5f, kM3, 1), 0);
    EXPECT_EQ(w.Tip(home.p, at, kM3, 1), kM3);
    EXPECT_EQ(w.Scoop(home.p, at, 1.5f, kM3, 1), kM3);
    EXPECT_EQ(w.Scoop(home.p, at, 1.5f, kM3, 1), 0);
    EXPECT_EQ(w.heldUm(), 0);
}

TEST(S0Early, TheBookIsSavedAndPaidAfterALoad) {
    S0Only only;
    Home home;
    const int64_t had = Untouched(home.p);
    s0world::Saved out;
    {
        s0world::World w(LakeMaker());
        w.generated = There;
        gThere = 10 * kM3;
        ASSERT_EQ(w.Scoop(home.p, Over(kMid, kMid, 4.5f), 1.5f, kM3, 1), kM3);
        w.Save(out);
    }
    EXPECT_EQ(out.totalUm(), -kM3);
    std::vector<uint8_t> bytes;
    s0save::Io write(bytes);
    out.io(write);
    s0world::Saved in;
    s0save::Io read(bytes.data(), bytes.size());
    in.io(read);
    ASSERT_TRUE(read.ok());
    s0world::World w(LakeMaker());
    w.Restore(std::move(in));
    EXPECT_EQ(w.heldUm(), -kM3);
    Steps(w, home.p, Player());
    EXPECT_EQ(w.heldUm(), 0);
    EXPECT_EQ(w.site()->totalUm(), had - kM3);
}

TEST(S0Early, BeyondTheWindowIsBookedUntilAWindowGetsThere) {
    S0Only only;
    Home home;
    s0world::World w(LakeMaker());
    w.generated = There;
    Steps(w, home.p, Player());
    const int64_t had = w.site()->totalUm();
    ASSERT_EQ(w.Pour(home.p, Over(kMid + 150, kMid, 5.5f), 2 * kM3, 3), 2 * kM3);
    Steps(w, home.p, Player());
    EXPECT_EQ(w.heldUm(), 2 * kM3) << "the window is not there yet";
    for (int x = kMid; x <= kMid + 150; x += 4) Steps(w, home.p, Player(x), 1);
    Steps(w, home.p, Player(kMid + 150));
    EXPECT_EQ(w.heldUm(), 0);
    EXPECT_EQ(w.site()->massErrorUm(), 0);
    // (ground visited on the way was dry: the only new water is the pour)
    EXPECT_EQ(w.site()->totalUm(), had + 2 * kM3);
}

TEST(S0Early, ABigPourIsPaidAtMostAMetreAColumnAndTheRestStaysBooked) {
    S0Only only;
    Home home;
    const int64_t had = Untouched(home.p);
    s0world::World w(LakeMaker());
    w.generated = There;
    const int64_t poured = 10000 * kM3; // more than 1 m on all 64 x 64 columns of the window
    ASSERT_EQ(w.Pour(home.p, Over(kMid, kMid, 5.5f), poured, 3), poured);
    Steps(w, home.p, Player(), 8);
    ASSERT_NE(w.site(), nullptr);
    EXPECT_EQ(w.heldUm(), poured - 64 * 64 * kM3) << "one metre on every column, once";
    EXPECT_EQ(w.earlyBook().sum(), w.heldUm());
    EXPECT_EQ(w.site()->totalUm() + w.heldUm(), had + poured);
    EXPECT_EQ(w.site()->massErrorUm(), 0);
}

TEST(S0Early, WithoutTheSwitchTheOldWaterDecides) {
    S0Only only(false);
    Home home;
    s0world::World w(LakeMaker());
    EXPECT_EQ(w.Scoop(home.p, Over(kMid, kMid, 4.5f), 1.5f, kM3, 1), s0spot::kNotS0);
    EXPECT_EQ(w.Pour(home.p, Over(kMid, kMid, 4.5f), kM3, 1), s0spot::kNotS0);
    EXPECT_EQ(w.heldUm(), 0);
}

TEST(S0Early, WithNoWindowTheGeneratedSeaAnswers) {
    S0Only only;
    Home home;
    const PlanetField& f = *static_cast<const PlanetField*>(home.p.field.get());
    Vector3 sea{}, land{};
    bool hasSea = false, hasLand = false;
    for (int k = 0; k < 4000 && !(hasSea && hasLand); ++k) { // a fixed spiral over the planet
        const float y = 1.0f - 2.0f * ((float)k + 0.5f) / 4000.0f, a = 2.39996f * (float)k, r = sqrtf(1.0f - y * y);
        const Vector3 d{ r * cosf(a), y, r * sinf(a) };
        const float e = f.elevation(d);
        if (!hasSea && e < -5.0f) { sea = d; hasSea = true; }
        if (!hasLand && e > 20.0f && !f.inlandWaterNear(d, 50.0f)) { land = d; hasLand = true; }
    }
    ASSERT_TRUE(hasSea && hasLand);
    const Vector3 under = Vector3Scale(sea, f.seaLevelRadius() - 2.0f);
    const Vector3 dry = Vector3Scale(land, f.radius + f.elevation(land) + 1.0f);
    EXPECT_TRUE(IsUnderwaterAt(home.p, under));
    EXPECT_FALSE(IsUnderwaterAt(home.p, dry));
    EXPECT_GT(Fluid::PressureAt(home.p, under), 0.0f);
    EXPECT_GT(Fluid::WaterAt(home.p, under, 1.0f), 0.0f);
    EXPECT_TRUE(Fluid::AnyWaterNear(home.p, under, 1.0f, 0.5f));
    EXPECT_GT(s0world::GeneratedUm(home.p, under, 2.5f), 20 * kM3) << "over 1 m in every column in reach";
    EXPECT_EQ(s0world::GeneratedUm(home.p, dry, 2.5f), 0);
}

namespace {
TEST(S0Early, DiagPuddle) {
    S0Only only;
    Home home;
    s0world::World w(DryMaker(FlatBed));
    Steps(w, home.p, Player());
    ASSERT_NE(w.site(), nullptr);
    ASSERT_EQ(w.Pour(home.p, Over(kMid + 3, kMid, 5.6f), kM3, 1), kM3);
    std::vector<int64_t> prev((size_t)kRegion * kRegion, 0);
    for (int t = 1; t <= 48000; ++t) {
        Steps(w, home.p, Player(), 1);
        const bool mark = t == 400 || t % 2400 == 0 || t == 46800;
        if (!mark) continue;
        const s0sites::Site* s = w.site();
        int wet = 0, film = 0, over1 = 0, comps = 0;
        int64_t sum = 0, mx = 0, deepSum = 0, moved = 0, in5 = 0;
        int x0 = kRegion, x1 = 0, y0 = kRegion, y1 = 0;
        for (int j = 0; j < kRegion; ++j)
            for (int i = 0; i < kRegion; ++i) {
                const int64_t d = std::max<int64_t>(0, s->waterUm(i, j));
                moved += std::llabs(d - prev[(size_t)j * kRegion + i]);
                prev[(size_t)j * kRegion + i] = d;
                if (d <= 0) continue;
                ++wet; sum += d; mx = std::max(mx, d);
                if (d > 1000) ++over1;
                if (d >= 5000) { ++film; in5 += d; }
                x0 = std::min(x0, i); x1 = std::max(x1, i); y0 = std::min(y0, j); y1 = std::max(y1, j);
            }
        const swe::Grid& g = s->window()->g;
        int64_t q = 0;
        for (int j = 0; j < g.ny(); ++j)
            for (int i = 0; i < g.nx(); ++i) q = std::max({ q, (int64_t)std::llabs(g.qxE9(i, j)), (int64_t)std::llabs(g.qyE9(i, j)) });
        printf("PUD t=%.0fs total=%.3fL evap=%.3fL wet=%d gt1mm=%d ge5mm=%d (%.1fL) mean=%.3fmm max=%.3fmm box=%dx%d maxq=%.3g m2/s moved=%.3fL awake=%d/%d boxes=%d\n",
               t * 0.025, sum / 1000.0, s->ledger().evaporated / 1000.0, wet, over1, film, in5 / 1000.0,
               wet ? sum / 1000.0 / wet : 0.0, mx / 1000.0, x1 - x0 + 1, y1 - y0 + 1, q * 1e-9, moved / 1000.0,
               g.awakeTiles(), g.tileCount(), s->window()->boxCount());
    }
}
} // namespace
#endif
