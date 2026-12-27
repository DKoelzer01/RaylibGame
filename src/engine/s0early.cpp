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

float LevelDistance(Vector3 a, Vector3 b) {
    return Vector3Distance(Vector3Scale(Vector3Normalize(a), Vector3Length(b)), b);
}

int64_t EarlyBook::near(uint64_t body, Vector3 at, float rangeM) const {
    int64_t um = 0;
    for (const Entry& e : list)
        if (e.body == body && LevelDistance(e.at, at) <= rangeM) um += e.um;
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
#include "jobsystem.h"
#include "s0world.h"
#include "world.h"
#include <atomic>
#include <chrono>
#include <cstdlib>
#include <string>
#include <thread>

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

TEST(S0Early, ABucketPouredOnFlatGroundAndScoopedAtOnceFillsAgain) { // (#6427)
    S0Only only;
    Home home;
    s0world::World w(DryMaker(FlatBed));
    Steps(w, home.p, Player());
    const Vector3 at = Over(kMid + 3, kMid, 5.6f);
    ASSERT_EQ(w.Pour(home.p, at, kM3, 1), kM3);
    Steps(w, home.p, Player(), 10); // a quarter second: some has run out of reach
    ASSERT_EQ(w.Scoop(home.p, at, 1.5f, kM3, 1), s0world::kPending);
    Steps(w, home.p, Player(), 1);
    EXPECT_EQ(w.Scoop(home.p, at, 1.5f, kM3, 1), kM3);
    const int64_t topped = w.toppedUpUm(), left = w.site()->totalUm() + w.site()->ledger().evaporated;
    EXPECT_GT(topped, 0);
    EXPECT_LE(topped, kM3 / 2);
    EXPECT_EQ(left, topped) << "one poured, one in the hand: what stayed out of reach is what was made up";
    EXPECT_EQ(w.site()->massErrorUm(), 0);
}

TEST(S0Early, UnderHalfABucketTheWaterStays) { // (#6427)
    S0Only only;
    Home home;
    s0world::World w(DryMaker(PitBed));
    Steps(w, home.p, Player());
    const Vector3 at = Over(kMid + 3, kMid, 3.2f);
    ASSERT_EQ(w.Pour(home.p, Over(kMid + 3, kMid, 5.6f), kM3 * 4 / 10, 1), kM3 * 4 / 10);
    Steps(w, home.p, Player());
    ASSERT_EQ(w.Scoop(home.p, at, 1.5f, kM3, 1), s0world::kPending);
    Steps(w, home.p, Player());
    EXPECT_EQ(w.Scoop(home.p, at, 1.5f, kM3, 1), 0);
    EXPECT_EQ(w.toppedUpUm(), 0);
    ExpectAll(w, kM3 * 4 / 10);
}

TEST(S0Early, AScoopASaveCatchesUncollectedGivesBackOnlyWhatWasThere) { // (#6427)
    S0Only only;
    Home home;
    s0world::World w(DryMaker(PitBed));
    Steps(w, home.p, Player());
    const Vector3 at = Over(kMid + 3, kMid, 3.2f);
    ASSERT_EQ(w.Pour(home.p, Over(kMid + 3, kMid, 5.6f), kM3 * 7 / 10, 1), kM3 * 7 / 10);
    Steps(w, home.p, Player());
    ASSERT_EQ(w.Scoop(home.p, at, 1.5f, kM3, 1), s0world::kPending);
    Steps(w, home.p, Player());
    s0world::Saved out;
    w.Save(out);
    EXPECT_EQ(out.totalUm(), kM3 * 7 / 10);
    EXPECT_EQ(out.toppedUpUm, 0);
    ExpectAll(w, kM3 * 7 / 10);
}

TEST(S0Early, ACollectedScoopWithNoBucketComesOffTheTally) { // (#6427)
    S0Only only;
    Home home;
    s0world::World w(DryMaker(PitBed));
    Steps(w, home.p, Player());
    const Vector3 at = Over(kMid + 3, kMid, 3.2f);
    ASSERT_EQ(w.Pour(home.p, Over(kMid + 3, kMid, 5.6f), kM3 * 7 / 10, 1), kM3 * 7 / 10);
    Steps(w, home.p, Player());
    ASSERT_EQ(w.Scoop(home.p, at, 1.5f, kM3, 1), s0world::kPending);
    Steps(w, home.p, Player());
    ASSERT_EQ(w.Scoop(home.p, at, 1.5f, kM3, 1), kM3);
    EXPECT_EQ(w.toppedUpUm(), kM3 * 3 / 10);
    EXPECT_EQ(w.DropTopUp(), kM3 * 3 / 10);
    EXPECT_EQ(w.DropTopUp(), 0) << "once";
    EXPECT_EQ(w.toppedUpUm(), 0);
}

TEST(S0Early, ABookedScoopIsToppedUpAndTheTallyIsSaved) { // (#6427)
    S0Only only;
    Home home;
    s0world::World w(LakeMaker());
    w.generated = There;
    const Vector3 at = Over(kMid, kMid, 4.5f);
    gThere = kM3 * 4 / 10;
    EXPECT_EQ(w.Scoop(home.p, at, 1.5f, kM3, 1), 0);
    EXPECT_EQ(w.toppedUpUm(), 0);
    gThere = kM3 * 7 / 10;
    EXPECT_EQ(w.Scoop(home.p, at, 1.5f, kM3, 1), kM3);
    EXPECT_EQ(w.toppedUpUm(), kM3 * 3 / 10);
    EXPECT_EQ(w.heldUm(), -kM3 * 7 / 10) << "only what was there is booked";

    s0world::Saved out, in;
    w.Save(out);
    std::vector<uint8_t> bytes;
    s0save::Io write(bytes);
    out.io(write);
    s0save::Io read(bytes.data(), bytes.size());
    in.io(read);
    ASSERT_TRUE(read.ok());
    s0world::World again(LakeMaker());
    again.Restore(std::move(in));
    EXPECT_EQ(again.toppedUpUm(), kM3 * 3 / 10);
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

// (#5991) The far take and the far read over what the windows stored. The lake: 40 x 40, 3 m deep, surface at 5 m.
namespace {

constexpr int kAway = kMid + 120; // a 64-column window there holds none of the lake
constexpr float kPumpM = 2.5f;

void Walk(s0world::World& w, const Planetoid& a, int& x, int to) {
    while (x != to) {
        x += to > x ? 4 : -4;
        Steps(w, a, Player(x), 1);
    }
    Steps(w, a, Player(x));
}
// (#5991) A far take in a built region, as a pump calls it: what is already held for `who`, else asked, answered at the next
// step and collected. Every call asks on for the next, as in the window
int64_t FarTake(s0world::World& w, const Planetoid& a, int x, Vector3 at, float reachM, int64_t want, uint64_t who) {
    if (const int64_t held = w.Take(a, at, reachM, want, who)) return held;
    Steps(w, a, Player(x), 1);
    return w.Take(a, at, reachM, want, who);
}
int64_t FarScoop(s0world::World& w, const Planetoid& a, int x, Vector3 at, int64_t um, uint64_t who) {
    EXPECT_EQ(w.Scoop(a, at, 1.5f, um, who), s0world::kPending);
    Steps(w, a, Player(x), 1);
    return w.Scoop(a, at, 1.5f, um, who);
}

// What the window has taken from columns [kMid - half, kMid + half)^2, up to um from each (reach 0.9 from 2.9 m: the whole
// column and no other)
int64_t WindowDrain(s0world::World& w, const Planetoid& a, int half, int64_t um) {
    for (int j = kMid - half; j < kMid + half; ++j)
        for (int i = kMid - half; i < kMid + half; ++i) w.Take(a, Over(i, j, 2.9f), 0.9f, um, (uint64_t)j * kRegion + i);
    Steps(w, a, Player(), 1);
    int64_t got = 0;
    for (int j = kMid - half; j < kMid + half; ++j)
        for (int i = kMid - half; i < kMid + half; ++i)
            got += w.Take(a, Over(i, j, 2.9f), 0.9f, um, (uint64_t)j * kRegion + i);
    return got;
}
// the far read of column (i, kMid), um above the floor; NaN: dry
float FarSurf(s0world::World& w, const Planetoid& a, int i) {
    float surf = 0, bed = 0;
    EXPECT_TRUE(w.FarLevel(a, Over(i, kMid, 4.5f), surf, bed)) << i;
    return surf - kFloor;
}

// The lake's level, m above the floor: the mean over its columns (the water keeps small waves), as the window or the far
// read has it
double LakeLevel(s0world::World& w, const Planetoid& a, bool far) {
    double sum = 0;
    for (int j = kMid - 20; j < kMid + 20; ++j)
        for (int i = kMid - 20; i < kMid + 20; ++i) {
            float surf = 0, bed = 0;
            s0spot::Sample smp;
            if (far) {
                EXPECT_TRUE(w.FarLevel(a, Over(i, j, 4.5f), surf, bed)) << i << " " << j;
                sum += surf - kFloor;
            } else {
                EXPECT_TRUE(w.Query(a, Over(i, j, 4.5f), smp)) << i << " " << j;
                sum += smp.surfM;
            }
        }
    return sum / 1600.0;
}

} // namespace

TEST(S0Early, AFarScoopInABuiltRegionIsToppedUp) { // (#6427)
    S0Only only;
    Home home;
    s0world::World w(DryMaker(FlatBed));
    Steps(w, home.p, Player());
    int x = kMid;
    Walk(w, home.p, x, kAway);
    const Vector3 at = Over(kMid, kMid, 5.5f);
    ASSERT_EQ(w.Pour(home.p, at, kM3 * 7 / 10, 3), kM3 * 7 / 10); // booked
    EXPECT_EQ(FarScoop(w, home.p, x, at, kM3, 1), kM3);
    EXPECT_EQ(w.toppedUpUm(), kM3 * 3 / 10);
    EXPECT_EQ(w.earlyBook().sum(), 0);
}

TEST(S0Early, AFarScoopASaveCatchesUncollectedGivesBackOnlyWhatWasThere) { // (#6427)
    S0Only only;
    Home home;
    s0world::World w(DryMaker(FlatBed));
    Steps(w, home.p, Player());
    int x = kMid;
    Walk(w, home.p, x, kAway);
    const Vector3 at = Over(kMid, kMid, 5.5f);
    ASSERT_EQ(w.Pour(home.p, at, kM3 * 7 / 10, 3), kM3 * 7 / 10);
    ASSERT_EQ(w.Scoop(home.p, at, 1.5f, kM3, 1), s0world::kPending);
    Steps(w, home.p, Player(x), 1); // ServeFar answers
    s0world::Saved out;
    w.Save(out);
    EXPECT_EQ(out.totalUm(), kM3 * 7 / 10);
    EXPECT_EQ(out.toppedUpUm, 0);
}

TEST(S0Early, ALakeTheWindowDrainedGivesAFarPumpNothingAlsoAfterALoad) {
    S0Only only;
    Home home;
    s0world::World w(LakeMaker());
    w.generated = There;
    gThere = 100 * kM3; // the lake as generated: still full
    Steps(w, home.p, Player());
    const int64_t start = w.site()->totalUm();
    const int64_t taken = WindowDrain(w, home.p, 20, 10 * kM3);
    ASSERT_EQ(taken, start);
    int x = kMid;
    Walk(w, home.p, x, kAway);
    for (const int i : { kMid, kMid + 7, kMid - 7 }) {
        EXPECT_EQ(FarTake(w, home.p, x, Over(i, kMid, 4.5f), kPumpM, 100 * kM3, 900), 0) << i;
        EXPECT_EQ(FarScoop(w, home.p, x, Over(i, kMid, 4.5f), kM3, 1), 0) << i;
        EXPECT_TRUE(std::isnan(FarSurf(w, home.p, i))) << i;
    }
    EXPECT_EQ(w.earlyBook().sum(), 0);

    s0world::Saved saved;
    w.Save(saved);
    s0world::World again(LakeMaker());
    again.generated = There;
    again.Restore(std::move(saved)); // no region built: read from the saved words
    for (const int i : { kMid, kMid + 7, kMid - 7 }) {
        EXPECT_EQ(again.Take(home.p, Over(i, kMid, 4.5f), kPumpM, 100 * kM3, 900), 0) << i;
        EXPECT_TRUE(std::isnan(FarSurf(again, home.p, i))) << i;
    }
    EXPECT_EQ(again.earlyBook().sum(), 0);
}

TEST(S0Early, ADrainedLakeWhoseSavedRegionCannotBeBuiltGivesAFarPumpNothing) {
    S0Only only;
    Home home;
    s0world::Saved saved;
    {
        s0world::World w(LakeMaker());
        w.generated = There;
        Steps(w, home.p, Player());
        ASSERT_EQ(WindowDrain(w, home.p, 20, 10 * kM3), w.earlyBook().sum() + 40 * 40 * 3 * kM3);
        w.Save(saved);
    }
    s0world::World w([](const Planetoid&, const s0world::Anchor&) -> s0world::Job {
        return [](s0world::Region&, std::string& why) { why = "broken"; return false; };
    });
    w.generated = There;
    gThere = 100 * kM3; // the lake as generated: still full
    w.Restore(std::move(saved));
    testing::internal::CaptureStdout();
    for (const int i : { kMid, kMid + 7, kMid - 7 }) {
        EXPECT_EQ(w.Take(home.p, Over(i, kMid, 4.5f), kPumpM, 100 * kM3, 900), 0) << i;
        EXPECT_EQ(w.Scoop(home.p, Over(i, kMid, 4.5f), 1.5f, kM3, 1), 0) << i;
        EXPECT_TRUE(std::isnan(FarSurf(w, home.p, i))) << i;
    }
    const std::string log = testing::internal::GetCapturedStdout();
    const size_t first = log.find("saved region cannot be read");
    EXPECT_NE(first, std::string::npos) << log;
    EXPECT_EQ(log.find("saved region cannot be read", first + 1), std::string::npos) << "once: " << log;
    EXPECT_EQ(w.earlyBook().sum(), 0);
}

TEST(S0Early, APumpAtAFarLakeWithTheWindowComingAndGoingThreeTimesKeepsEveryDrop) {
    S0Only only;
    Home home;
    s0world::World w(LakeMaker());
    w.generated = There;
    gThere = 100 * kM3;
    Steps(w, home.p, Player());
    const int64_t start = w.site()->totalUm();
    int64_t taken = 0;
    int x = kMid;
    for (int round = 0; round < 3; ++round) {
        const double near = LakeLevel(w, home.p, false);
        Walk(w, home.p, x, kAway);
        s0spot::Sample smp;
        ASSERT_FALSE(w.Query(home.p, Over(kMid, kMid, 4.5f), smp));
        EXPECT_NEAR(LakeLevel(w, home.p, true), near, 0.01) << "round " << round;
        const int64_t got = FarTake(w, home.p, x, Over(kMid, kMid, 4.5f), kPumpM, 5 * kM3, 900);
        EXPECT_EQ(got, 5 * kM3);
        taken += got;
        EXPECT_EQ(taken + w.site()->totalUm() + w.heldUm(), start) << "far, round " << round;
        Walk(w, home.p, x, kMid);
        EXPECT_EQ(w.earlyBook().sum(), 0) << "repaid";
        EXPECT_EQ(taken + w.site()->totalUm() + w.heldUm(), start) << "back, round " << round;
        EXPECT_NEAR(LakeLevel(w, home.p, false), near - 5.0 / 1600.0, 0.01) << "round " << round;
    }
    EXPECT_EQ(w.site()->massErrorUm(), 0);
}

TEST(S0Early, FarDebtIsNeverMoreThanTheWaterThereAlsoAcrossASave) {
    S0Only only;
    Home home;
    s0world::World w(LakeMaker());
    w.generated = There;
    gThere = 100 * kM3;
    Steps(w, home.p, Player());
    const int64_t start = w.site()->totalUm();
    int64_t taken = WindowDrain(w, home.p, 20, 5 * kM3 / 2); // 0.5 m left everywhere
    int x = kMid;
    Walk(w, home.p, x, kAway);
    s0world::Saved saved;
    w.Save(saved);

    const Vector3 at = Over(kMid, kMid, 2.3f);
    const int64_t got = FarTake(w, home.p, x, at, kPumpM, 100 * kM3, 900);
    EXPECT_GT(got, 0);
    EXPECT_LE(got, 21 * kM3 * 6 / 10) << "21 columns of half a metre";
    Steps(w, home.p, Player(x), 1);
    EXPECT_EQ(w.Take(home.p, at, kPumpM, 100 * kM3, 900), 0);
    Steps(w, home.p, Player(x), 1);
    EXPECT_EQ(FarTake(w, home.p, x, at, kPumpM, 100 * kM3, 903), 0) << "the same columns: dry";
    EXPECT_EQ(FarTake(w, home.p, x, Over(kMid, kMid, 9.0f), kPumpM, kM3, 902), 0) << "out of the pump's reach above";

    s0world::World again(LakeMaker());
    again.generated = There;
    again.Restore(std::move(saved));
    EXPECT_EQ(again.Take(home.p, at, kPumpM, 100 * kM3, 900), got) << "no region built: the same answer from the saved words, at once";

    taken += got;
    Walk(w, home.p, x, kMid);
    EXPECT_EQ(w.earlyBook().sum(), 0);
    EXPECT_EQ(taken + w.site()->totalUm() + w.heldUm(), start);
}

TEST(S0Early, FarTakesWhileTheWindowLeavesAndArrivesBookNothingTwice) {
    S0Only only;
    Home home;
    JobSystem js(2);
    s0world::World w(LakeMaker(), &js);
    w.generated = There;
    gThere = 0;
    for (int k = 0; k < 4000 && !(w.view().now); ++k) { // the region is made on the pool
        Steps(w, home.p, Player(), 1);
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }
    ASSERT_NE(w.site(), nullptr);
    const int64_t start = w.site()->totalUm();
    int64_t taken = 0;
    int x = kMid;
    for (const int to : { kAway, kMid, kAway, kMid }) {
        while (x != to) {
            x += to > x ? 4 : -4;
            w.Step(home.p, Player(x), 0.025); // not waited for: the take comes with a step or a build in flight
            const int64_t got = w.Take(home.p, Over(kMid, kMid, 4.5f), kPumpM, kM3, 900);
            if (got != s0spot::kNotS0) taken += got;
        }
        Steps(w, home.p, Player(x));
    }
    for (int k = 0; k < 4000 && !w.earlyBook().list.empty(); ++k) { // the window is built on the pool: until it is back
        Steps(w, home.p, Player(), 1);
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }
    EXPECT_GT(taken, 0);
    EXPECT_EQ(w.earlyBook().sum(), 0);
    EXPECT_EQ(taken + w.site()->totalUm() + w.heldUm(), start);
    EXPECT_EQ(w.site()->massErrorUm(), 0);
}

TEST(S0Early, FarReadersOfTheGameSeeADrainedLakeDry) {
    S0Only only;
    Home home;
    s0world::Reset();
    s0world::SetMaker(LakeMaker());
    auto run = [&](int x) { // until the window round x is in: it is built on the job pool
        for (int k = 0; k < 4000; ++k) {
            s0world::Frame(&home.p, Player(x), 0.025);
            s0world::Wait();
            const s0world::World* w = s0world::Active();
            if (w && w->view().now && std::abs(w->view().originX + 32 - x) < 16) return;
            std::this_thread::sleep_for(std::chrono::milliseconds(1));
        }
        FAIL() << "no window round " << x;
    };
    auto walk = [&](int from, int to) {
        for (int x = from; x != to; x += to > from ? 4 : -4) run(x);
        run(to);
    };
    const Vector3 at = Over(kMid, kMid, 4.5f);
    run(kMid);
    walk(kMid, kAway);
    float surf = 0, bed = 0;
    ASSERT_TRUE(s0world::FarLevel(home.p, at, surf, bed));
    EXPECT_TRUE(IsUnderwaterAt(home.p, at));
    EXPECT_GT(Fluid::PressureAt(home.p, at), 0.0f);
    EXPECT_TRUE(Fluid::StandingWaterNear(home.p, at, 2.0f));
    EXPECT_TRUE(Fluid::GeneratedWaterValid(home.p.id, at));
    walk(kAway, kMid);
    for (int j = kMid - 20; j < kMid + 20; ++j) // the window pumps the lake dry
        for (int i = kMid - 20; i < kMid + 20; ++i) s0world::Take(home.p, Over(i, j, 2.9f), 0.9f, 10 * kM3, (uint64_t)j * kRegion + i);
    run(kMid);
    walk(kMid, kAway);
    ASSERT_TRUE(s0world::FarLevel(home.p, at, surf, bed));
    EXPECT_FALSE(IsUnderwaterAt(home.p, at));
    EXPECT_EQ(Fluid::PressureAt(home.p, at), 0.0f);
    EXPECT_FALSE(Fluid::StandingWaterNear(home.p, at, 2.0f));
    EXPECT_FALSE(Fluid::GeneratedWaterValid(home.p.id, at));
    s0world::SetMaker(nullptr);
}

struct DeepSource : s0sites::ColumnSource { // LakeSource's lake, 10 m deep
    void chunk(int cx, int cy, s0sites::Column* out) const override {
        LakeSource().chunk(cx, cy, out);
        for (int k = 0; k < s0sites::kChunk * s0sites::kChunk; ++k) {
            const bool lake = out[k].depthUm > 0;
            out[k].bedUm = lake ? 2'000'000 : 13'000'000;
            out[k].depthUm = lake ? 10'000'000 : 0;
        }
    }
};

TEST(S0Early, ADeepFarLakeIsNotTakenAgainFromAnotherDepth) {
    S0Only only;
    Home home;
    s0world::World w([](const Planetoid& p, const s0world::Anchor& a) -> s0world::Job {
        return [job = LakeMaker()(p, a)](s0world::Region& r, std::string& why) {
            if (!job(r, why)) return false;
            r.source = std::make_shared<DeepSource>();
            return true;
        };
    });
    w.generated = There;
    gThere = 0;
    Steps(w, home.p, Player());
    int x = kMid;
    Walk(w, home.p, x, kAway);
    const Vector3 low = Over(kMid, kMid, 3.0f), high = Over(kMid, kMid, 11.0f); // 8 m apart
    EXPECT_GT(FarTake(w, home.p, x, low, kPumpM, 1000 * kM3, 900), 200 * kM3);
    EXPECT_EQ(FarTake(w, home.p, x, high, kPumpM, 1000 * kM3, 901), 0);
    EXPECT_EQ(FarScoop(w, home.p, x, high, kM3, 1), 0);
    for (const float z : { 3.0f, 11.0f }) {
        float surf = 0, bed = 0;
        ASSERT_TRUE(w.FarLevel(home.p, Over(kMid, kMid, z), surf, bed)) << z;
        EXPECT_TRUE(std::isnan(surf)) << z;
    }
}

TEST(S0Early, TheFarReadIsLoweredByWhatIsBooked) {
    S0Only only;
    Home home;
    s0world::World w(LakeMaker());
    w.generated = There;
    gThere = 0;
    Steps(w, home.p, Player());
    int x = kMid;
    Walk(w, home.p, x, kAway);
    const Vector3 at = Over(kMid, kMid, 4.5f);
    const float full = FarSurf(w, home.p, kMid);
    const int64_t half = 21 * 3 * kM3 / 2; // the pump's 21 columns, 3 m each
    ASSERT_EQ(FarTake(w, home.p, x, at, kPumpM, half, 900), half);
    for (const float z : { 2.3f, 4.5f, 9.0f }) {
        float surf = 0, bed = 0;
        ASSERT_TRUE(w.FarLevel(home.p, Over(kMid, kMid, z), surf, bed)) << z;
        EXPECT_NEAR(surf - bed, 0.5f * (full - 2.0f), 0.05f) << z;
    }
    ASSERT_EQ(FarTake(w, home.p, x, at, kPumpM, half - 1, 900), half - 1);
    EXPECT_TRUE(std::isnan(FarSurf(w, home.p, kMid))) << "1 um left";
}

TEST(S0Early, APondTheWindowDrainedToTheLastColumnAnswersDryNotNotS0) {
    S0Only only;
    Home home;
    s0world::World w(LakeMaker()); // one pond, dry ground round it
    Steps(w, home.p, Player());
    const int64_t start = w.site()->totalUm();
    ASSERT_GT(start, 0);
    ASSERT_EQ(WindowDrain(w, home.p, 20, 10 * kM3), start);
    Steps(w, home.p, Player());
    ASSERT_EQ(w.site()->totalUm(), 0);
    for (int j = kMid - 20; j < kMid + 20; ++j)
        for (int i = kMid - 20; i < kMid + 20; ++i) {
            s0spot::Sample smp;
            ASSERT_TRUE(w.Query(home.p, Over(i, j, 2.5f), smp)) << i << " " << j;
            EXPECT_TRUE(std::isnan(smp.surfM)) << i << " " << j;
            EXPECT_FALSE(smp.underwater) << i << " " << j;
        }
    const Vector3 at = Over(kMid, kMid, 2.5f);
    ASSERT_EQ(w.Scoop(home.p, at, 1.5f, kM3, 7001), s0world::kPending);
    Steps(w, home.p, Player());
    EXPECT_EQ(w.Scoop(home.p, at, 1.5f, kM3, 7001), 0);
    EXPECT_EQ(w.earlyBook().sum(), 0);
}

TEST(S0Early, AColumnTheStoreDoesNotHoldAnswersAsItsGeneratedWater) { // (#6244)
    s0sites::Config cfg;
    cfg.regionNx = cfg.regionNy = kRegion;
    cfg.layers = 16;
    s0sites::Site never(cfg, std::make_shared<LakeSource>());
    int64_t um = 0, bed = 0;
    EXPECT_FALSE(never.columnWater(kMid, kMid, um, bed));
    EXPECT_EQ(um, 3 * kM3);
    EXPECT_EQ(bed, 2 * kM3);
    EXPECT_FALSE(never.columnWater(kMid + 30, kMid, um, bed));
    EXPECT_EQ(um, 0);

    S0Only only;
    Home home;
    s0world::World w(LakeMaker());
    w.generated = There;
    gThere = 0; // the planet's own water plays no part where a region is
    Steps(w, home.p, Player());
    int x = kMid;
    Walk(w, home.p, x, kAway);
    const Vector3 at = Over(kMid, kMid, 4.5f);
    EXPECT_EQ(FarTake(w, home.p, x, at, kPumpM, 1000 * kM3, 900), 21 * 3 * kM3) << "stored, untouched";
}

// (#5991) Far takes answered from the step's copy.
namespace {

constexpr int64_t kDiscUm = 21 * 3 * kM3; // a pump's columns of the lake, full

// The lake stored and the window away from it
struct FarLake {
    S0Only only;
    Home home;
    s0world::World w{ LakeMaker() };
    int64_t start = 0;
    int x = kMid;
    FarLake() {
        w.generated = There;
        gThere = 0;
        Steps(w, home.p, Player());
        start = w.site()->totalUm();
        Walk(w, home.p, x, kAway);
    }
    Vector3 at = Over(kMid, kMid, 4.5f);
};

struct DoNotFinish { // the pool's one worker is busy until this goes: a step submitted meanwhile stays in flight
    std::atomic<bool> go{ false }, on{ false };
    JobSystem& js;
    explicit DoNotFinish(JobSystem& js) : js(js) {
        js.submit(0.0f, [this] {
            on = true;
            while (!go) std::this_thread::sleep_for(std::chrono::milliseconds(1));
        }, true);
        while (!on) std::this_thread::yield();
    }
    ~DoNotFinish() {
        go = true;
        while (!js.idle()) std::this_thread::yield();
    }
};

} // namespace

TEST(S0Early, AFarCallDoesNotWaitForTheStepInFlight) {
    S0Only only;
    Home home;
    JobSystem js(1);
    s0world::World w(LakeMaker(), &js);
    w.generated = There;
    gThere = 0;
    for (int k = 0; k < 4000 && !(w.view().now); ++k) {
        Steps(w, home.p, Player(), 1);
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }
    ASSERT_NE(w.site(), nullptr);
    const int64_t start = w.site()->totalUm();
    int x = kMid;
    Walk(w, home.p, x, kAway);
    for (int k = 0; k < 20; ++k) Steps(w, home.p, Player(x), 1);
    while (!js.idle()) std::this_thread::yield();
    const Vector3 at = Over(kMid, kMid, 4.5f);
    float surf = 0, bed = 0, surf2 = 0, bed2 = 0;
    ASSERT_TRUE(w.FarLevel(home.p, at, surf, bed));
    {
        DoNotFinish busy(js);
        ASSERT_GT(w.Step(home.p, Player(x), 0.025), 0);
        ASSERT_EQ(w.site(), nullptr) << "a step is in flight";
        EXPECT_EQ(w.Take(home.p, at, kPumpM, 5 * kM3, 900), 0);
        EXPECT_TRUE(w.FarLevel(home.p, at, surf2, bed2)) << "from the copy";
        EXPECT_EQ(surf2, surf);
        EXPECT_EQ(bed2, bed);
        EXPECT_EQ(w.site(), nullptr) << "the far calls did not wait for it";
        w.Step(home.p, Player(x), 0.025);
        EXPECT_EQ(w.Take(home.p, at, kPumpM, 5 * kM3, 900), 0) << "not answered while the step runs";
    }
    Steps(w, home.p, Player(x), 2);
    EXPECT_EQ(w.Take(home.p, at, kPumpM, 5 * kM3, 900), 5 * kM3);
    Steps(w, home.p, Player(x), 2);
    EXPECT_EQ(5 * kM3 + w.site()->totalUm() + w.heldUm(), start);
}

// A saved region takes seconds to build, so the first far calls after a load leave it to a job
TEST(S0Early, FarCallsAfterALoadKnowNothingUntilTheSavedRegionIsBuilt) {
    FarLake f;
    s0world::Saved saved;
    f.w.Save(saved);
    JobSystem js(1);
    s0world::World again(LakeMaker(), &js);
    again.generated = There;
    gThere = 100 * kM3; // the generated lake must not answer
    again.Restore(std::move(saved));
    {
        DoNotFinish busy(js);
        for (int k = 0; k < 2; ++k) {
            float surf = 0, bed = 0;
            EXPECT_EQ(again.Take(f.home.p, f.at, kPumpM, 5 * kM3, 900), 0);
            EXPECT_EQ(again.Scoop(f.home.p, f.at, 1.5f, kM3, 1), 0);
            ASSERT_TRUE(again.FarLevel(f.home.p, f.at, surf, bed));
            EXPECT_TRUE(std::isnan(surf));
        }
        EXPECT_EQ(again.earlyBook().sum(), 0);
    }
    again.Wait(); // the region is built; its pond was as generated, so it is not in the save
    EXPECT_EQ(again.Take(f.home.p, f.at, kPumpM, 5 * kM3, 900), 0);
    again.Wait(); // the source is sampled
    EXPECT_EQ(again.Take(f.home.p, f.at, kPumpM, 5 * kM3, 900), 5 * kM3); // no region yet: booked
    s0world::Saved second;
    again.Save(second);
    s0world::World last(LakeMaker());
    last.generated = There;
    last.Restore(std::move(second));
    Steps(last, f.home.p, Player(), 8);
    EXPECT_EQ(5 * kM3 + last.site()->totalUm() + last.heldUm(), f.start);
}

// The same for the source's water of columns no window has held: its chunk is sampled on a job
struct TwoLakeSource : LakeSource { // and the same pond 200 m north, which no window here reaches
    void chunk(int cx, int cy, s0sites::Column* out) const override {
        LakeSource::chunk(cx, cy, out);
        for (int j = 0; j < s0sites::kChunk; ++j)
            for (int i = 0; i < s0sites::kChunk; ++i) {
                const int x = cx * s0sites::kChunk + i, y = cy * s0sites::kChunk + j;
                if (std::abs(x - kMid) < 20 && std::abs(y - kMid - 200) < 20) {
                    out[j * s0sites::kChunk + i].bedUm = 2'000'000;
                    out[j * s0sites::kChunk + i].depthUm = 3'000'000;
                }
            }
    }
};

TEST(S0Early, AFarTakeOfColumnsNeverStoredWaitsForTheSourceToBeSampled) {
    S0Only only;
    Home home;
    JobSystem js(1);
    s0world::World w([](const Planetoid& p, const s0world::Anchor& a) -> s0world::Job {
        return [job = LakeMaker()(p, a)](s0world::Region& r, std::string& why) {
            if (!job(r, why)) return false;
            r.source = std::make_shared<TwoLakeSource>();
            return true;
        };
    }, &js);
    w.generated = There;
    gThere = 0;
    for (int k = 0; k < 4000 && !(w.view().now); ++k) {
        Steps(w, home.p, Player(), 1);
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }
    ASSERT_NE(w.site(), nullptr);
    while (!js.idle()) std::this_thread::yield();
    const Vector3 at = Over(kMid, kMid + 200, 4.5f);
    float surf = 0, bed = 0;
    {
        DoNotFinish busy(js);
        EXPECT_EQ(w.Take(home.p, at, kPumpM, 5 * kM3, 900), 0);
        w.Step(home.p, Player(), 0.025); // the ask is answered: nothing known
        EXPECT_EQ(w.Take(home.p, at, kPumpM, 5 * kM3, 900), 0);
        EXPECT_FALSE(w.FarLevel(home.p, at, surf, bed)) << "no debt there: the generated water, without the source";
    }
    Steps(w, home.p, Player(), 2);
    EXPECT_EQ(w.Take(home.p, at, kPumpM, 5 * kM3, 900), 5 * kM3);
    Steps(w, home.p, Player(), 2);
    EXPECT_EQ(w.site()->massErrorUm(), 0);
}

TEST(S0Early, AFarTakeGetsNoMoreThanIsLeft) {
    FarLake f;
    EXPECT_EQ(FarTake(f.w, f.home.p, f.x, f.at, kPumpM, 1000 * kM3, 900), kDiscUm);
    Steps(f.w, f.home.p, Player(f.x));
    EXPECT_EQ(FarTake(f.w, f.home.p, f.x, f.at, kPumpM, 1000 * kM3, 901), 0);
    EXPECT_EQ(kDiscUm + f.w.site()->totalUm() + f.w.heldUm(), f.start);
    EXPECT_EQ(f.w.site()->massErrorUm(), 0);
}

TEST(S0Early, TwoFarTakersOfOnePondShareWhatIsThere) {
    int64_t first[2] = {}, second[2] = {};
    for (const bool other : { false, true }) { // whatever order the calls come in
        FarLake f;
        const uint64_t a = other ? 901 : 900, b = other ? 900 : 901;
        EXPECT_EQ(f.w.Take(f.home.p, f.at, kPumpM, 40 * kM3, a), 0);
        EXPECT_EQ(f.w.Take(f.home.p, f.at, kPumpM, 40 * kM3, b), 0);
        Steps(f.w, f.home.p, Player(f.x), 1);
        first[other] = f.w.Take(f.home.p, f.at, kPumpM, 40 * kM3, 900);
        second[other] = f.w.Take(f.home.p, f.at, kPumpM, 40 * kM3, 901);
        EXPECT_EQ(first[other] + second[other], kDiscUm) << "no more than the pond has there";
        Steps(f.w, f.home.p, Player(f.x));
        EXPECT_EQ(first[other] + second[other] + f.w.site()->totalUm() + f.w.heldUm(), f.start);
    }
    EXPECT_EQ(first[0], 40 * kM3);
    EXPECT_EQ(first[1], first[0]);
    EXPECT_EQ(second[1], second[0]);
}

TEST(S0Early, AFarTakeInTheStepThatMovesTheWindowOverThePond) {
    FarLake f;
    EXPECT_EQ(f.w.Take(f.home.p, f.at, kPumpM, 5 * kM3, 900), 0);
    Steps(f.w, f.home.p, Player(), 1); // the player is at the pond: this step builds the window over it
    s0spot::Sample smp;
    ASSERT_TRUE(f.w.Query(f.home.p, f.at, smp)) << "the window holds the pond";
    EXPECT_EQ(f.w.site()->totalUm() + 5 * kM3, f.start) << "removed before the window took the pond over";
    EXPECT_EQ(f.w.Take(f.home.p, f.at, kPumpM, 5 * kM3, 900), 5 * kM3);
    Steps(f.w, f.home.p, Player());
    EXPECT_EQ(5 * kM3 + f.w.site()->totalUm() + f.w.heldUm(), f.start);
    EXPECT_EQ(f.w.site()->massErrorUm(), 0);
}

TEST(S0Early, ASaveWithAFarTakeOpenGivesNothingOutTwice) {
    for (const bool answered : { false, true }) { // asked only; removed for the pump and not collected
        FarLake f;
        EXPECT_EQ(f.w.Take(f.home.p, f.at, kPumpM, 5 * kM3, 900), 0);
        if (answered) Steps(f.w, f.home.p, Player(f.x), 1);
        s0world::Saved saved;
        f.w.Save(saved);
        EXPECT_EQ(f.w.heldUm(), 0) << answered;
        EXPECT_EQ(f.w.site()->totalUm(), f.start) << "all of it is in the save: " << answered;
        Steps(f.w, f.home.p, Player(f.x));
        EXPECT_EQ(f.w.Take(f.home.p, f.at, kPumpM, 0, 900), 0) << "the pump's side agrees: " << answered;

        s0world::World again(LakeMaker());
        again.generated = There;
        again.Restore(std::move(saved));
        Steps(again, f.home.p, Player());
        EXPECT_EQ(again.site()->totalUm() + again.heldUm(), f.start) << answered;
        EXPECT_EQ(again.earlyBook().sum(), 0) << answered;
    }
}

TEST(S0Early, ATakeBookedBeforeItsRegionIsBuiltIsSavedOnce) {
    FarLake f;
    s0world::Saved saved;
    f.w.Save(saved);
    s0world::World again(LakeMaker());
    again.generated = There;
    again.Restore(std::move(saved));
    ASSERT_EQ(again.Take(f.home.p, f.at, kPumpM, 5 * kM3, 900), 5 * kM3); // no region yet: booked
    s0world::Saved second;
    again.Save(second);
    s0world::World last(LakeMaker());
    last.generated = There;
    last.Restore(std::move(second));
    Steps(last, f.home.p, Player(), 8);
    EXPECT_EQ(last.earlyBook().sum(), 0);
    EXPECT_EQ(5 * kM3 + last.site()->totalUm() + last.heldUm(), f.start);
}

TEST(S0Early, FarTakesAndReadsAreTheSameWithOneAndEightThreads) {
    auto run = [](int threads) {
        S0Only only;
        Home home;
        JobSystem js(threads);
        s0world::World w([](const Planetoid& p, const s0world::Anchor& a) -> s0world::Job {
            return [job = LakeMaker()(p, a)](s0world::Region& r, std::string& why) {
                if (!job(r, why)) return false;
                r.cfg.pinSwap = true; // a window swaps at a tick, not when its build is done
                return true;
            };
        }, &js);
        w.generated = There;
        gThere = 0;
        for (int k = 0; k < 4000 && !(w.view().now); ++k) {
            Steps(w, home.p, Player(), 1);
            std::this_thread::sleep_for(std::chrono::milliseconds(1));
        }
        std::vector<int64_t> out;
        int x = kMid;
        auto step = [&] { // and any window build it asked for: a late one would cost a window tick on a slow pool only
            Steps(w, home.p, Player(x), 1);
            while (!js.idle()) std::this_thread::yield();
        };
        for (const int to : { kAway, kMid, kAway }) {
            while (x != to) {
                x += to > x ? 4 : -4;
                step();
                out.push_back(w.Take(home.p, Over(kMid, kMid, 4.5f), kPumpM, kM3, 900));
                out.push_back(w.Take(home.p, Over(kMid + 2, kMid, 4.5f), kPumpM, 2 * kM3, 901));
                float surf = 0, bed = 0;
                const bool known = w.FarLevel(home.p, Over(kMid, kMid, 4.5f), surf, bed);
                out.push_back(known && !std::isnan(surf) ? std::llround((double)(surf - kFloor) * 1e4) : -2);
            }
        }
        for (int k = 0; k < 8; ++k) step();
        out.push_back(w.site() ? w.site()->totalUm() + w.heldUm() : -1);
        return out;
    };
    const std::vector<int64_t> one = run(1);
    EXPECT_GT(one.back(), 0);
    const std::vector<int64_t> eight = run(8);
    ASSERT_EQ(one.size(), eight.size());
    for (size_t k = 0; k < one.size(); ++k) ASSERT_EQ(one[k], eight[k]) << "answer " << k;
}

// The far reads' copy, fed only what changed, against the site itself.
TEST(S0Early, TheFarCopyIsTheSiteAfterMovesAndTakes) {
    s0sites::Config cfg;
    cfg.regionNx = cfg.regionNy = kRegion;
    cfg.layers = 16;
    cfg.window = 64;
    cfg.moveAt = 16;
    cfg.swapTicks = 0;
    auto source = std::make_shared<LakeSource>();
    s0sites::Site site(cfg, source);
    s0sites::FarCopy copy;
    copy.source = source;
    copy.layers = cfg.layers;
    s0sites::FarTiles tiles;
    auto check = [&](int step) {
        site.farDelta(tiles);
        copy.put(tiles);
        for (int j = 0; j < kRegion; ++j)
            for (int i = 0; i < kRegion; ++i) {
                int64_t um = 0, bed = 0, um2 = 0, bed2 = 0;
                const bool has = site.columnWater(i, j, um, bed), has2 = copy.columnWater(i, j, um2, bed2);
                if (has != has2 || um != um2 || bed != bed2)
                    FAIL() << "step " << step << " column " << i << " " << j << ": " << has << " " << um << " " << bed << " / " << has2 << " " << um2 << " " << bed2;
            }
    };
    // walking, a jump with no overlap and back; takes in the window, in the store and far from both
    const int at[] = { kMid, kMid + 20, kMid + 40, kMid + 60, 80, kMid, kMid - 30, 440 };
    int step = 0;
    for (const int x : at)
        for (int k = 0; k < 6; ++k, ++step) {
            site.update(x, kMid);
            site.tick();
            if (k == 2) site.takeUm(x, kMid, kM3);
            if (k == 3) site.takeFar(kMid - 18, kMid + step % 30, kM3 / 3);
            if (k == 4) site.takeFar(8 + step, 8, kM3);
            check(step);
            if (HasFatalFailure()) return;
        }
    EXPECT_EQ(site.massErrorUm(), 0);
}
#endif
