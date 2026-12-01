// (#2594) Unit tests of the spell interpreter (spellrun.h) against a fake world: creatures at distances, a health that effects
// change, and every apply and refund recorded. Spec build/spec-spell-phase1.md section 8.1.
#ifdef RAYLIBGAME_UNIT_TESTS
#include "spellrun.h"

#include "foci.h"
#include "mana.h"
#include "spelltokens.h"

#include <gtest/gtest.h>

#include <algorithm>
#include <fstream>
#include <sstream>

namespace {
struct Fake : SpellWorldApi {
    struct Creature { uint64_t id; float dist; };
    struct Ref { int tenths, reason; long long tick; };
    long long now = 0;
    bool alive = true;
    int health = 100;
    int hitsLeft = -1;   // touches that may still hit; -1 without limit
    // Assigned from a braced list one by one: GCC 13's vector::operator=(initializer_list) trips -Werror=nonnull on a false path.
    struct CreatureList : std::vector<Creature> {
        CreatureList& operator=(std::initializer_list<Creature> l) { clear(); for (const Creature& c : l) push_back(c); return *this; }
    } crs;
    std::vector<std::string> applies;   // "tick token targetKind targetId power"
    std::vector<Ref> refunds;
    // Carriers: a launched one lands `land.ticks` after its launch (when `lands`), reported by Pump like the world's listener.
    struct Land { int ticks; CarrierEnd what; SpellTarget target; } land{ 30, CarrierEnd::Creature, { SpellTarget::Creature, 7 } };
    bool lands = true;
    struct Flying { uint32_t id; long long due; DVec3 at; };
    std::vector<Flying> flying;
    uint32_t nextCid = 0;
    int launches = 0;
    std::vector<std::pair<uint32_t, long long>> ended;   // (carrier, tick) of every EndCarrier
    // Targets a burst may reach: creatures in `crs`, players here (ids and distances in metres); `hostile` answers Hostile.
    struct PlayerList : std::vector<Creature> {
        PlayerList& operator=(std::initializer_list<Creature> l) { clear(); for (const Creature& c : l) push_back(c); return *this; }
    } players;
    bool hostile = false;
    uint32_t Launch(const SpellCtx& from, int, int, uint8_t, uint32_t) override {
        ++launches;
        const uint32_t id = ++nextCid;
        dirs.push_back(from.dir);
        air.push_back(id);
        if (lands) flying.push_back({ id, now + land.ticks, from.origin + Vector3{ 0.0f, 0.0f, 9.0f } });
        return id;
    }
    DVec3 EndCarrier(uint32_t carrier) override {
        ended.push_back({ carrier, now });
        air.erase(std::remove(air.begin(), air.end(), carrier), air.end());
        DVec3 where{};
        for (size_t i = 0; i < flying.size(); ++i) if (flying[i].id == carrier) { where = flying[i].at; flying.erase(flying.begin() + i); break; }
        return where;
    }
    int Burst(const SpellCtx& from, float radiusM, int max, std::vector<SpellTarget>& hits, std::vector<DVec3>& at) override {
        struct Cand { float dist; uint64_t id; SpellTarget::Kind kind; };
        std::vector<Cand> c;
        for (const Creature& x : crs) if (x.dist <= radiusM) c.push_back({ x.dist, x.id, SpellTarget::Creature });
        for (const Creature& x : players) if (x.dist <= radiusM) c.push_back({ x.dist, x.id, SpellTarget::Player });
        std::sort(c.begin(), c.end(), [](const Cand& a, const Cand& b) { return a.dist != b.dist ? a.dist < b.dist : a.id < b.id; });
        hits.clear(); at.clear();
        for (const Cand& x : c) {
            if ((int)hits.size() >= max) break;
            hits.push_back({ x.kind, x.id });
            at.push_back(from.origin + Vector3{ 0.0f, 0.0f, x.dist });
        }
        return (int)hits.size();
    }
    bool Hostile(uint64_t, uint64_t) override { return hostile; }
    struct Look { uint64_t hint; float rangeM; long long tick; };
    std::vector<Look> steers;   // (#2900) every look of a seeking bolt
    bool Steer(uint32_t, uint64_t hint, float rangeM) override { steers.push_back({ hint, rangeM, now }); return true; }
    // (#2898) Every carrier launched and not yet landed or ended is in the air, and says so (a pulse asks); `dirs`: the
    // direction of every launch, in order (a split's fan).
    std::vector<uint32_t> air;
    std::vector<Vector3> dirs;
    bool Where(uint32_t carrier, DVec3& at) override {
        if (std::find(air.begin(), air.end(), carrier) == air.end()) return false;
        at = DVec3{} + Vector3{ 0.0f, 0.0f, (float)now };
        return true;
    }
    // Reports the carriers due by tick `t`, as the projectile listener would.
    void Pump(SpellRun& run, long long t) {
        for (size_t i = 0; i < flying.size();) {
            if (flying[i].due <= t) { const Flying f = flying[i]; flying.erase(flying.begin() + i); air.erase(std::remove(air.begin(), air.end(), f.id), air.end()); SpellRun_OnCarrier(run, f.id, land.what, land.target, f.at, t); }
            else ++i;
        }
    }
    bool Alive(uint64_t) override { return alive; }
    void Aim(uint64_t, DVec3&, Vector3&) override {}
    bool Touch(const SpellCtx& from, float reachM, SpellTarget& hit, DVec3& at) override {
        at = from.origin + Vector3{ 0.0f, 0.0f, reachM };
        if (hitsLeft == 0) return false;
        for (const Creature& c : crs)
            if (c.id == from.hint && c.dist <= reachM) { hit = { SpellTarget::Creature, c.id }; if (hitsLeft > 0) --hitsLeft; return true; }
        return false;
    }
    bool Test(const SpellCtx& ctx, SpellCond cond) override {
        if (cond == SpellCond::Hurt) return health < 100;
        if (cond != SpellCond::Creature) return false;
        // In a payload scope the carrier's target decides; at cast scope the hint must name a creature within 30 m.
        if (ctx.target.kind != SpellTarget::None) return ctx.target.kind == SpellTarget::Creature;
        for (const Creature& c : crs) if (c.id == ctx.hint && c.dist <= 30.0f) return true;
        return false;
    }
    void Apply(const SpellCtx&, const SpellTarget& t, const DVec3&, int token, int power, uint32_t) override {
        applies.push_back(std::to_string(now) + " " + SpellTokens_All()[token].id + " " + std::to_string((int)t.kind) + " " + std::to_string(t.id) + " " + std::to_string(power));
        if (SpellTokens_All()[token].id == "heal") health = 100;
    }
    void Refund(uint64_t, int tenths, float, uint32_t, int reason) override { refunds.push_back({ tenths, reason, now }); }
};

void LoadAll() {
    ASSERT_TRUE(Mana_Load());
    ASSERT_TRUE(SpellTokens_Load());
    ASSERT_TRUE(Foci_Load());
}

std::shared_ptr<const SpellPlan> PlanOf(const char* text, const char* focus = "scepter") {
    SpellGraph g; std::string err;
    EXPECT_TRUE(SpellGraph_Parse(text, g, &err)) << text << ": " << err;
    CompileInput in; in.graph = &g; in.focus = &Foci_Types()[Foci_Find(focus)];
    auto plan = std::make_shared<SpellPlan>();
    std::vector<SpellIssue> issues;
    EXPECT_TRUE(Spell_Compile(in, *plan, issues)) << text << (issues.empty() ? "" : ": " + issues[0].text);
    return plan;
}

SpellCtx Ctx(uint64_t caster = 1, uint64_t hint = 0) { SpellCtx c; c.caster = caster; c.hint = hint; return c; }

// One sim tick: the world reports its landed carriers, then the interpreter runs.
void Step(SpellRun& run, Fake& w, long long t) { w.now = t; w.Pump(run, t); SpellRun_Step(run, t, w); }

// Starts the cast at tick 0 as the host does (decide the cast scope, then start) and steps up to tick `until`.
uint32_t Cast(SpellRun& run, Fake& w, const std::shared_ptr<const SpellPlan>& plan, const SpellCtx& ctx, long long until = 0) {
    const auto decided = SpellRun_Decide(*plan, 0, -1, ctx, w);
    w.now = 0;
    const uint32_t id = SpellRun_Start(run, plan, 0, ctx, decided, 1.0f, 0);
    for (long long t = 0; t <= until; ++t) Step(run, w, t);
    return id;
}

// The two carrier rows of spec 2.1 and On hit open to a bolt: all shipped now (the bolt #2767, the burst #2808), so this only
// loads the shipped table and checks both are in it; same loading as the compiler's tests.
struct BoltAndBurstRows {
    BoltAndBurstRows() {
        std::ifstream f("resources/data/spelltokens.txt");
        std::stringstream ss; ss << f.rdbuf();
        std::string text = ss.str(), err;
        EXPECT_NE(text.find("token bolt"), std::string::npos) << "the bolt ships (#2767)";
        EXPECT_NE(text.find("token burst"), std::string::npos) << "the burst ships (#2808)";
        EXPECT_TRUE(SpellTokens_LoadText(text, err)) << err;
    }
    ~BoltAndBurstRows() { SpellTokens_Load(); }
};

const char* kHit = "g1/rt,pw,to,bu,oh,se,he/0.0-1,1.0-2,2.0-3,2.1-4,4.0-5,5.0-6";   // Power Touch Burn; on hit Self Heal
const char* kIfPayload = "g1/rt,to,bu,oh,ih,se,he,se,li/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5,4.1-7,5.0-6,7.0-8";
const char* kEcho3 = "g1/rt,to,bu,oh,ec:3/0.0-1,1.0-2,1.1-3,3.0-4";

struct Runner {
    SpellRun* r;
    Runner() : r(SpellRun_Create(42)) {}
    ~Runner() { SpellRun_Destroy(r); }
};

std::string TraceOf() {
    Runner run; Fake w; w.crs = { { 7, 1.0f } };
    SpellRun_SetTrace(*run.r, true);
    Cast(*run.r, w, PlanOf(kHit), Ctx(1, 7), 5);
    Cast(*run.r, w, PlanOf("g1/rt,to,bu,af:1,se,he/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5"), Ctx(2, 7), 8);
    return SpellRun_Trace(*run.r);
}

const char* kBoltHit = "g1/rt,bo,bu,oh,se,he/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5";   // Bolt Burn; on hit Self Heal

// Golden trace 2: caster 1 casts kBoltHit (lands on creature 7 at tick 30); caster 2 bursts Chill over creatures 7 and 8
// and 30 ticks later (After 5) sends a bolt Burn. Both start at tick 0 and the world runs to tick 240.
std::string Trace2() {
    Runner run; Fake w; w.crs = { { 7, 1.0f }, { 8, 2.0f } };
    BoltAndBurstRows rows;
    SpellRun_SetTrace(*run.r, true);
    const auto bolt = PlanOf(kBoltHit), burst = PlanOf("g1/rt,br,ch,af:5,bo,bu/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5");
    for (uint64_t caster = 1; caster <= 2; ++caster) {
        const SpellCtx ctx = Ctx(caster);
        const auto& plan = caster == 1 ? bolt : burst;
        SpellRun_Start(*run.r, plan, 0, ctx, SpellRun_Decide(*plan, 0, -1, ctx, w), 1.0f, 0);
    }
    for (long long t = 0; t <= 240; ++t) Step(*run.r, w, t);
    return SpellRun_Trace(*run.r);
}
}

TEST(SpellRunTest, SelfHealApplies) {
    LoadAll();
    Runner run; Fake w;
    Cast(*run.r, w, PlanOf("g1/rt,se,he/0.0-1,1.0-2"), Ctx());
    ASSERT_EQ(w.applies.size(), 1u);
    EXPECT_EQ(w.applies[0], "0 heal 2 1 1000");
    EXPECT_EQ(SpellRun_Live(*run.r, 1), 0) << "nothing queued: the instance is over";
    EXPECT_TRUE(w.refunds.empty());
}

TEST(SpellRunTest, TouchHitsTheHintedCreature) {
    LoadAll();
    Runner run; Fake w; w.crs = { { 7, 2.0f }, { 8, 1.0f } };
    Cast(*run.r, w, PlanOf("g1/rt,to,bu/0.0-1,1.0-2"), Ctx(1, 7));
    ASSERT_EQ(w.applies.size(), 1u);
    EXPECT_EQ(w.applies[0], "0 burn 1 7 1000");
}

TEST(SpellRunTest, TouchMissAppliesNothingButALightStillShines) {
    LoadAll();
    Runner run; Fake w;
    Cast(*run.r, w, PlanOf("g1/rt,to,bu/0.0-1,1.0-2"), Ctx(1, 7));
    EXPECT_TRUE(w.applies.empty());
    Cast(*run.r, w, PlanOf("g1/rt,to,li/0.0-1,1.0-2"), Ctx(1, 7));
    ASSERT_EQ(w.applies.size(), 1u);
    EXPECT_EQ(w.applies[0], "0 light 3 0 1000") << "a Point target";
}

TEST(SpellRunTest, OnHitFiresThePayloadOnTheSameTickInWireOrder) {
    LoadAll();
    Runner run; Fake w; w.crs = { { 7, 2.0f } };
    Cast(*run.r, w, PlanOf(kHit), Ctx(1, 7));
    ASSERT_EQ(w.applies.size(), 2u);
    EXPECT_EQ(w.applies[0], "0 burn 1 7 1500");
    EXPECT_EQ(w.applies[1], "0 heal 2 1 1000");
    EXPECT_TRUE(w.refunds.empty());
}

TEST(SpellRunTest, OnHitMissRefundsThePayload) {
    LoadAll();
    Runner run; Fake w;
    Cast(*run.r, w, PlanOf(kHit), Ctx(1, 7));
    EXPECT_TRUE(w.applies.empty());
    ASSERT_EQ(w.refunds.size(), 1u);
    EXPECT_EQ(w.refunds[0].tenths, 148);
    EXPECT_EQ(w.refunds[0].reason, kRefundMiss);
}

TEST(SpellRunTest, AfterFiresAtItsTick) {
    LoadAll();
    Runner run; Fake w;
    Cast(*run.r, w, PlanOf("g1/rt,to,bu,af:10,se,he/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5"), Ctx(1, 7), 59);
    EXPECT_TRUE(w.applies.empty());
    EXPECT_EQ(SpellRun_Live(*run.r, 1), 1);
    w.now = 60; SpellRun_Step(*run.r, 60, w);
    ASSERT_EQ(w.applies.size(), 1u);
    EXPECT_EQ(w.applies[0], "60 heal 2 1 1000");
    EXPECT_EQ(SpellRun_Live(*run.r, 1), 0);
}

TEST(SpellRunTest, RepeatIsSpacedNineTicks) {
    LoadAll();
    Runner run; Fake w; w.crs = { { 7, 1.0f } };
    Cast(*run.r, w, PlanOf("g1/rt,rp:3,to,ch/0.0-1,1.0-2,2.0-3"), Ctx(1, 7), 20);
    ASSERT_EQ(w.applies.size(), 3u);
    EXPECT_EQ(w.applies[0], "0 chill 1 7 1000");
    EXPECT_EQ(w.applies[1], "9 chill 1 7 1000");
    EXPECT_EQ(w.applies[2], "18 chill 1 7 1000");
}

TEST(SpellRunTest, AnIfIsDecidedOnceWhenAHealChangesIt) {
    LoadAll();
    Runner run; Fake w; w.health = 40; w.crs = { { 7, 1.0f } };
    // Repeat 2 of: if hurt then Self Heal else Touch Burn. The first heal makes the caster whole; the second repeat still heals.
    Cast(*run.r, w, PlanOf("g1/rt,rp:2,ih,se,he,to,bu/0.0-1,1.0-2,2.0-3,2.1-5,3.0-4,5.0-6"), Ctx(1, 7), 20);
    ASSERT_EQ(w.applies.size(), 2u);
    EXPECT_EQ(w.applies[0], "0 heal 2 1 1000");
    EXPECT_EQ(w.applies[1], "9 heal 2 1 1000");
}

const char* kIfCreature = "g1/rt,ic,to,bu,se,he/0.0-1,1.0-2,2.0-3,1.1-4,4.0-5";   // if creature: Touch Burn, else Self Heal

TEST(SpellRunTest, IfCreatureAtCastScopeUsesTheHint) {
    LoadAll();
    {
        Runner run; Fake w; w.crs = { { 7, 1.0f } };
        Cast(*run.r, w, PlanOf(kIfCreature), Ctx(1, 7));
        ASSERT_EQ(w.applies.size(), 1u);
        EXPECT_EQ(w.applies[0], "0 burn 1 7 1000");
    }
    {
        Runner run; Fake w; w.crs = { { 7, 1.0f } };
        Cast(*run.r, w, PlanOf(kIfCreature), Ctx(1, 0));
        ASSERT_EQ(w.applies.size(), 1u) << "no hint: the else side";
        EXPECT_EQ(w.applies[0], "0 heal 2 1 1000");
    }
    {
        Runner run; Fake w; w.crs = { { 7, 31.0f } };
        Cast(*run.r, w, PlanOf(kIfCreature), Ctx(1, 7));
        ASSERT_EQ(w.applies.size(), 1u) << "a hint beyond 30 m is no creature";
        EXPECT_EQ(w.applies[0], "0 heal 2 1 1000");
    }
}

TEST(SpellRunTest, TheThenSideIsPricedAndRunBothWays) {   // (#2719) the price the cast press takes is the side the runtime runs
    LoadAll();
    const auto plan = PlanOf(kIfCreature);
    const auto burnOnly = PlanOf("g1/rt,to,bu/0.0-1,1.0-2");   // pin 0 (then) alone
    const auto healOnly = PlanOf("g1/rt,se,he/0.0-1,1.0-2");   // pin 1 (else) alone
    const int thenPrice = SpellPlan_Price(*plan, 0, -1, std::vector<int8_t>{ 1 });
    const int elsePrice = SpellPlan_Price(*plan, 0, -1, std::vector<int8_t>{ 0 });
    EXPECT_EQ(thenPrice, SpellPlan_Price(*burnOnly, 0, -1, {})) << "decided 1 (true) prices pin 0: Touch Burn";
    EXPECT_EQ(elsePrice, SpellPlan_Price(*healOnly, 0, -1, {})) << "decided 0 (false) prices pin 1: Self Heal";
    EXPECT_NE(thenPrice, elsePrice) << "the two sides must differ for this test to tell them apart";
    for (const bool creature : { true, false }) {
        Runner run; Fake w; w.crs = { { 7, 1.0f } };
        const SpellCtx ctx = Ctx(1, creature ? 7 : 0);
        const auto decided = SpellRun_Decide(*plan, 0, -1, ctx, w);
        ASSERT_EQ(decided.size(), 1u);
        EXPECT_EQ(SpellPlan_Price(*plan, 0, -1, decided), creature ? thenPrice : elsePrice) << "the price at the press follows the decision";
        Cast(*run.r, w, plan, ctx);
        ASSERT_EQ(w.applies.size(), 1u);
        EXPECT_EQ(w.applies[0], creature ? "0 burn 1 7 1000" : "0 heal 2 1 1000") << "and the side that runs is the side priced";
    }
}

TEST(SpellRunTest, IfCreatureInAPayloadUsesItsTarget) {
    LoadAll();
    const char* afterIf = "g1/rt,to,li,af:1,ic,se,he,se,li/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5,4.1-7,5.0-6,7.0-8";   // after a touch: if creature Heal else Light
    {   // on hit: the payload's target is the creature: Heal
        Runner run; Fake w; w.crs = { { 7, 1.0f } };
        Cast(*run.r, w, PlanOf("g1/rt,to,bu,oh,ic,se,he,se,li/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5,4.1-7,5.0-6,7.0-8"), Ctx(1, 7));
        ASSERT_EQ(w.applies.size(), 2u);
        EXPECT_EQ(w.applies[0], "0 burn 1 7 1000");
        EXPECT_EQ(w.applies[1], "0 heal 2 1 1000");
    }
    {   // the touch missed and lit a point: the payload's target is a Point: Light
        Runner run; Fake w;
        Cast(*run.r, w, PlanOf(afterIf), Ctx(1, 7), 6);
        ASSERT_EQ(w.applies.size(), 2u);
        EXPECT_EQ(w.applies[0], "0 light 3 0 1000");
        EXPECT_EQ(w.applies[1], "6 light 2 1 1000") << "else side, on the caster";
    }
}

TEST(SpellRunTest, APayloadIfRefundsTheDifference) {
    LoadAll();
    Runner run; Fake w; w.crs = { { 7, 1.0f } };   // not hurt: the else side, Light, 66 instead of Heal's 148
    Cast(*run.r, w, PlanOf(kIfPayload), Ctx(1, 7));
    ASSERT_EQ(w.refunds.size(), 1u);
    EXPECT_EQ(w.refunds[0].tenths, 82);
    EXPECT_EQ(w.refunds[0].reason, kRefundBranch);
    ASSERT_EQ(w.applies.size(), 2u);
    EXPECT_EQ(w.applies[1], "0 light 2 1 1000") << "Self: the player is a light's target too";
}

TEST(SpellRunTest, EchoThreeOnAWandHitsFourTimesOnOneTick) {
    LoadAll();
    Runner run; Fake w; w.crs = { { 7, 1.0f } };
    Cast(*run.r, w, PlanOf(kEcho3, "wand"), Ctx(1, 7));
    EXPECT_EQ(w.applies.size(), 4u);
    EXPECT_TRUE(w.refunds.empty());
}

TEST(SpellRunTest, AMissAtTheSecondEchoRefundsTheRest) {
    LoadAll();
    Runner run; Fake w; w.crs = { { 7, 1.0f } }; w.hitsLeft = 1;
    Cast(*run.r, w, PlanOf(kEcho3, "wand"), Ctx(1, 7));
    EXPECT_EQ(w.applies.size(), 1u);
    ASSERT_EQ(w.refunds.size(), 1u);
    EXPECT_EQ(w.refunds[0].tenths, 301) << "144 + 157: the echoes that never happened";
    EXPECT_EQ(w.refunds[0].reason, kRefundMiss);
}

TEST(SpellRunTest, PowerScalesTheApply) {
    LoadAll();
    Runner run; Fake w; w.crs = { { 7, 1.0f } };
    Cast(*run.r, w, PlanOf("g1/rt,pw,pw,to,bu/0.0-1,1.0-2,2.0-3,3.0-4"), Ctx(1, 7));
    ASSERT_EQ(w.applies.size(), 1u);
    EXPECT_EQ(w.applies[0], "0 burn 1 7 2250");
}

TEST(SpellRunTest, EffectsApplyInWireOrder) {
    LoadAll();
    Runner run; Fake w; w.crs = { { 7, 1.0f } };
    Cast(*run.r, w, PlanOf("g1/rt,to,li,bu/0.0-1,1.0-2,1.0-3"), Ctx(1, 7));
    ASSERT_EQ(w.applies.size(), 2u);
    EXPECT_EQ(w.applies[0], "0 light 1 7 1000");
    EXPECT_EQ(w.applies[1], "0 burn 1 7 1000");
}

TEST(SpellRunTest, TheCasterDyingEndsTheInstanceAndRefundsTheRest) {
    LoadAll();
    Runner run; Fake w; w.crs = { { 7, 1.0f } };
    const auto plan = PlanOf("g1/rt,rp:3,to,bu/0.0-1,1.0-2,2.0-3");
    const SpellCtx ctx = Ctx(1, 7);
    SpellRun_Start(*run.r, plan, 0, ctx, SpellRun_Decide(*plan, 0, -1, ctx, w), 1.0f, 0);
    w.now = 0; SpellRun_Step(*run.r, 0, w);
    EXPECT_EQ(w.applies.size(), 1u);
    w.alive = false; w.now = 9; SpellRun_Step(*run.r, 9, w);
    EXPECT_EQ(w.applies.size(), 1u);
    EXPECT_EQ(SpellRun_Live(*run.r, 1), 0);
    ASSERT_EQ(w.refunds.size(), 1u);
    EXPECT_EQ(w.refunds[0].tenths, 240) << "the two repeats that never fired";
    EXPECT_EQ(w.refunds[0].reason, kRefundEnded);
}

TEST(SpellRunTest, TheNinthInstanceEndsTheOldest) {
    LoadAll();
    Runner run; Fake w;
    const auto plan = PlanOf("g1/rt,to,bu,af:50,se,he/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5");
    const SpellCtx ctx = Ctx(1, 7);
    for (int i = 0; i < 9; ++i) SpellRun_Start(*run.r, plan, 0, ctx, {}, 1.0f, 0);
    EXPECT_EQ(SpellRun_Live(*run.r, 1), 9) << "until the next step";
    w.now = 0; SpellRun_Step(*run.r, 0, w);
    EXPECT_EQ(SpellRun_Live(*run.r, 1), 8);
    ASSERT_FALSE(w.refunds.empty());
    EXPECT_EQ(w.refunds[0].reason, kRefundEnded);
}

TEST(SpellRunTest, SixtyFourFiringsATickAndTheRestWait) {
    LoadAll();
    Runner run; Fake w;
    const auto plan = PlanOf("g1/rt,se,he/0.0-1,1.0-2");
    for (uint64_t caster = 1; caster <= 70; ++caster) SpellRun_Start(*run.r, plan, 0, Ctx(caster), {}, 1.0f, 0);
    w.now = 0; SpellRun_Step(*run.r, 0, w);
    EXPECT_EQ(w.applies.size(), 64u);
    w.now = 1; SpellRun_Step(*run.r, 1, w);
    EXPECT_EQ(w.applies.size(), 70u);
    EXPECT_EQ(w.applies[64].substr(0, 2), "1 ") << "the waiting six fire on the next tick";
}

TEST(SpellRunTest, TheRollIsAPureFunctionOfSeedCasterTickAndCounter) {
    LoadAll();
    SpellRun* a = SpellRun_Create(42); SpellRun* b = SpellRun_Create(42); SpellRun* c = SpellRun_Create(43);
    EXPECT_EQ(SpellRun_Roll(*a, 1, 100, 0), SpellRun_Roll(*b, 1, 100, 0)) << "the same seed, the same roll";
    EXPECT_NE(SpellRun_Roll(*a, 1, 100, 0), SpellRun_Roll(*a, 1, 101, 0)) << "the tick changes it";
    EXPECT_NE(SpellRun_Roll(*a, 1, 100, 0), SpellRun_Roll(*a, 1, 100, 1)) << "so does the cast counter";
    EXPECT_NE(SpellRun_Roll(*a, 1, 100, 0), SpellRun_Roll(*a, 2, 100, 0)) << "and the caster";
    EXPECT_NE(SpellRun_Roll(*a, 1, 100, 0), SpellRun_Roll(*c, 1, 100, 0)) << "and the world seed";
    for (int t = 0; t < 1000; ++t) { const float x = SpellRun_Roll(*a, 1, t, 0); ASSERT_GE(x, 0.0f); ASSERT_LT(x, 1.0f); }
    SpellRun_Destroy(a); SpellRun_Destroy(b); SpellRun_Destroy(c);
}

TEST(SpellRunTest, TheSameRunGivesTheSameTraceWithoutFloats) {
    LoadAll();
    const std::string a = TraceOf(), b = TraceOf();
    EXPECT_FALSE(a.empty());
    EXPECT_EQ(a, b);
    EXPECT_EQ(a.find('.'), std::string::npos) << "integers only";
    const std::string c = Trace2(), d = Trace2();
    EXPECT_FALSE(c.empty());
    EXPECT_EQ(c, d);
    EXPECT_EQ(c.find('.'), std::string::npos) << "the launch, burst and arrive lines too";
}

TEST(SpellRunTest, GoldenTrace) {
    LoadAll();
    // Windows and Linux must both produce exactly this: integers and the queue order only.
    EXPECT_EQ(TraceOf(),
        "t=0 c=1 start step=0\n"
        "t=0 c=1 fire n=0 hit=1 tk=1 tid=7\n"
        "t=0 c=1 apply n=0 e=3 pw=1500\n"
        "t=0 c=1 release n=0 trig=0 paid=148 actual=148\n"
        "t=0 c=1 fire n=1 hit=0 tk=2 tid=1\n"
        "t=0 c=1 apply n=1 e=5 pw=1000\n"
        "t=0 c=1 end miss=0 other=0\n"
        "t=0 c=2 start step=0\n"
        "t=0 c=2 fire n=0 hit=1 tk=1 tid=7\n"
        "t=0 c=2 apply n=0 e=3 pw=1000\n"
        "t=6 c=2 release n=0 trig=0 paid=148 actual=148\n"
        "t=6 c=2 fire n=1 hit=0 tk=2 tid=2\n"
        "t=6 c=2 apply n=1 e=5 pw=1000\n"
        "t=6 c=2 end miss=0 other=0\n");
}

TEST(SpellRunTest, GoldenTrace2) {
    LoadAll();
    // Hand-derived from spec 4.2; c=1 arrives and releases at 30 before c=2's After releases (order is tick, cast, seq), and
    // c=1 ends after the whole tick's events.
    EXPECT_EQ(Trace2(),
        "t=0 c=1 start step=0\n"
        "t=0 c=2 start step=0\n"
        "t=0 c=1 launch n=0 cid=1 life=180\n"
        "t=0 c=2 burst n=0 hits=2\n"
        "t=0 c=2 apply n=0 e=4 pw=1000\n"
        "t=0 c=2 apply n=0 e=4 pw=1000\n"
        "t=30 c=1 arrive n=0 what=0 tk=1 tid=7\n"
        "t=30 c=1 apply n=0 e=3 pw=1000\n"
        "t=30 c=1 release n=0 trig=0 paid=148 actual=148\n"
        "t=30 c=1 fire n=1 hit=0 tk=2 tid=1\n"
        "t=30 c=1 apply n=1 e=5 pw=1000\n"
        "t=30 c=2 release n=0 trig=0 paid=165 actual=165\n"
        "t=30 c=2 launch n=1 cid=2 life=180\n"
        "t=30 c=1 end miss=0 other=0\n"
        "t=60 c=2 arrive n=1 what=0 tk=1 tid=7\n"
        "t=60 c=2 apply n=1 e=3 pw=1000\n"
        "t=60 c=2 end miss=0 other=0\n");
}

TEST(SpellRunTest, BoltAppliesOnArrivalNotAtLaunch) {
    LoadAll();
    BoltAndBurstRows rows;
    Runner run; Fake w;
    Cast(*run.r, w, PlanOf("g1/rt,bo,bu/0.0-1,1.0-2"), Ctx(), 29);
    EXPECT_TRUE(w.applies.empty());
    EXPECT_EQ(SpellRun_Live(*run.r, 1), 1);
    Step(*run.r, w, 30);
    ASSERT_EQ(w.applies.size(), 1u);
    EXPECT_EQ(w.applies[0], "30 burn 1 7 1000");
    EXPECT_EQ(SpellRun_Live(*run.r, 1), 0);
}

TEST(SpellRunTest, ChainJumpsToTheNextCreaturesNotTheStruckOnes) {   // (#2900)
    LoadAll();
    BoltAndBurstRows rows;
    {
        Runner run; Fake w; w.crs = { { 7, 0.0f }, { 8, 3.0f }, { 9, 5.0f }, { 10, 20.0f } };   // 7 is struck; 10 is out of the 6 m reach
        Cast(*run.r, w, PlanOf("g1/rt,cn,bo,bu/0.0-1,1.0-2,2.0-3"), Ctx(), 30);
        ASSERT_EQ(w.applies.size(), 3u) << "the bolt's creature and two jumps";
        EXPECT_EQ(w.applies[0], "30 burn 1 7 1000");
        EXPECT_EQ(w.applies[1], "30 burn 1 8 1000");
        EXPECT_EQ(w.applies[2], "30 burn 1 9 1000");
    }
    {   // nothing near enough: it does not jump
        Runner run; Fake w; w.crs = { { 7, 0.0f }, { 10, 20.0f } };
        Cast(*run.r, w, PlanOf("g1/rt,cn,bo,bu/0.0-1,1.0-2,2.0-3"), Ctx(), 30);
        EXPECT_EQ(w.applies.size(), 1u);
    }
    {   // without Chain: the one it struck
        Runner run; Fake w; w.crs = { { 7, 0.0f }, { 8, 3.0f } };
        Cast(*run.r, w, PlanOf("g1/rt,bo,bu/0.0-1,1.0-2"), Ctx(), 30);
        EXPECT_EQ(w.applies.size(), 1u);
    }
}

TEST(SpellRunTest, SeekLooksEverySixTicksUntilTheBoltLands) {   // (#2900)
    LoadAll();
    BoltAndBurstRows rows;
    Runner run; Fake w;
    Cast(*run.r, w, PlanOf("g1/rt,sg,bo,bu/0.0-1,1.0-2,2.0-3"), Ctx(1, 42), 40);
    ASSERT_EQ(w.steers.size(), 5u) << "ticks 6, 12, 18, 24 and 30, when it lands";
    for (size_t i = 0; i < w.steers.size(); ++i) {
        EXPECT_EQ(w.steers[i].tick, 6 * (long long)(i + 1));
        EXPECT_EQ(w.steers[i].hint, 42u) << "the caster's hint is preferred";
        EXPECT_EQ(w.steers[i].rangeM, 12.0f);
    }
    EXPECT_EQ(SpellRun_Live(*run.r, 1), 0) << "the pending looks went with the bolt";
    Fake w2; Runner run2;
    Cast(*run2.r, w2, PlanOf("g1/rt,bo,bu/0.0-1,1.0-2"), Ctx(), 40);
    EXPECT_TRUE(w2.steers.empty()) << "a bolt without Seek flies as thrown";
}

TEST(SpellRunTest, BoltOnHitReleasesAtArrival) {
    LoadAll();
    BoltAndBurstRows rows;
    Runner run; Fake w;
    Cast(*run.r, w, PlanOf(kBoltHit), Ctx(), 30);
    ASSERT_EQ(w.applies.size(), 2u);
    EXPECT_EQ(w.applies[0], "30 burn 1 7 1000");
    EXPECT_EQ(w.applies[1], "30 heal 2 1 1000");
    EXPECT_TRUE(w.refunds.empty());
}

TEST(SpellRunTest, BoltIntoGroundRefundsThePayload) {
    LoadAll();
    BoltAndBurstRows rows;
    Runner run; Fake w; w.land = { 12, CarrierEnd::Solid, { SpellTarget::Point, 0 } };
    Cast(*run.r, w, PlanOf(kBoltHit), Ctx(), 12);
    EXPECT_TRUE(w.applies.empty());
    ASSERT_EQ(w.refunds.size(), 1u);
    EXPECT_EQ(w.refunds[0].tenths, 148);
    EXPECT_EQ(w.refunds[0].reason, kRefundMiss);
    EXPECT_EQ(w.refunds[0].tick, 12);
}

TEST(SpellRunTest, BoltExpiresAtItsLife) {
    LoadAll();
    BoltAndBurstRows rows;
    Runner run; Fake w; w.lands = false;
    Cast(*run.r, w, PlanOf(kBoltHit), Ctx(), 179);
    EXPECT_EQ(SpellRun_Live(*run.r, 1), 1);
    EXPECT_TRUE(w.ended.empty());
    Step(*run.r, w, 180);
    ASSERT_EQ(w.ended.size(), 1u);
    EXPECT_EQ(w.ended[0].second, 180);
    ASSERT_EQ(w.refunds.size(), 1u);
    EXPECT_EQ(w.refunds[0].tenths, 148);
    EXPECT_EQ(w.refunds[0].reason, kRefundMiss);
    EXPECT_EQ(w.refunds[0].tick, 180);
    EXPECT_TRUE(w.applies.empty());
}

TEST(SpellRunTest, ArrivalCancelsTheTimeout) {
    LoadAll();
    BoltAndBurstRows rows;
    Runner run; Fake w;
    Cast(*run.r, w, PlanOf("g1/rt,bo,bu/0.0-1,1.0-2"), Ctx(), 30);
    EXPECT_EQ(SpellRun_Live(*run.r, 1), 0) << "the instance does not wait out the bolt's life";
    EXPECT_TRUE(w.ended.empty());
}

TEST(SpellRunTest, BoltLightsWhereItLands) {
    LoadAll();
    BoltAndBurstRows rows;
    Runner run; Fake w; w.land = { 12, CarrierEnd::Solid, { SpellTarget::Point, 0 } };
    Cast(*run.r, w, PlanOf("g1/rt,bo,li/0.0-1,1.0-2"), Ctx(), 12);
    ASSERT_EQ(w.applies.size(), 1u);
    EXPECT_EQ(w.applies[0], "12 light 3 0 1000");
}

TEST(SpellRunTest, AfterOnABoltCountsFromItsEnd) {
    LoadAll();
    BoltAndBurstRows rows;
    Runner run; Fake w;
    Cast(*run.r, w, PlanOf("g1/rt,bo,bu,af:10,se,he/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5"), Ctx(), 89);
    ASSERT_EQ(w.applies.size(), 1u) << "only the burn so far";
    Step(*run.r, w, 90);
    ASSERT_EQ(w.applies.size(), 2u);
    EXPECT_EQ(w.applies[1], "90 heal 2 1 1000") << "30 flight + 10 x 6 ticks";
}

TEST(SpellRunTest, SeventeenthCarrierIsNotLaunched) {
    LoadAll();
    BoltAndBurstRows rows;
    Runner run; Fake w; w.lands = false;
    const auto plan = PlanOf("g1/rt,rp:4,bo,bu/0.0-1,1.0-2,2.0-3");
    for (int i = 0; i < 5; ++i) Cast(*run.r, w, plan, Ctx(), 0);
    for (long long t = 1; t <= 27; ++t) Step(*run.r, w, t);
    EXPECT_EQ(w.launches, kSpellCarriersPerCaster);
}

TEST(SpellRunTest, EndedInstanceEndsItsCarriers) {
    LoadAll();
    BoltAndBurstRows rows;
    Runner run; Fake w; w.lands = false;
    const auto plan = PlanOf("g1/rt,bo,bu/0.0-1,1.0-2");
    for (int i = 0; i < 9; ++i) Cast(*run.r, w, plan, Ctx(), 0);   // each launches its bolt; the ninth start marks the first instance
    ASSERT_FALSE(w.ended.empty());
    EXPECT_EQ(w.ended[0].first, 1u) << "the ninth instance ends the oldest, whose carrier is 1";
}

TEST(SpellRunTest, BurstReachesTheNearestWithinItsRadius) {
    LoadAll();
    BoltAndBurstRows rows;
    Runner run; Fake w; w.crs = { { 4, 5.0f }, { 3, 3.0f }, { 1, 1.0f }, { 2, 2.0f } };
    Cast(*run.r, w, PlanOf("g1/rt,br,bu/0.0-1,1.0-2"), Ctx());
    ASSERT_EQ(w.applies.size(), 3u) << "4 m radius: creature 4 at 5 m is out";
    EXPECT_EQ(w.applies[0], "0 burn 1 1 1000");
    EXPECT_EQ(w.applies[1], "0 burn 1 2 1000");
    EXPECT_EQ(w.applies[2], "0 burn 1 3 1000");
}

TEST(SpellRunTest, BurstCapsAtEight) {
    LoadAll();
    BoltAndBurstRows rows;
    Runner run; Fake w;
    for (uint64_t id = 1; id <= 10; ++id) w.crs.push_back({ id, 1.0f });
    Cast(*run.r, w, PlanOf("g1/rt,br,bu/0.0-1,1.0-2"), Ctx());
    EXPECT_EQ(w.applies.size(), 8u);
}

TEST(SpellRunTest, BurstWithNothingLightsItsCentre) {
    LoadAll();
    BoltAndBurstRows rows;
    Runner run; Fake w;
    Cast(*run.r, w, PlanOf("g1/rt,br,li/0.0-1,1.0-2"), Ctx());
    ASSERT_EQ(w.applies.size(), 1u);
    EXPECT_EQ(w.applies[0], "0 light 3 0 1000");
}

TEST(SpellRunTest, BurstAfterReleases) {
    LoadAll();
    BoltAndBurstRows rows;
    Runner run; Fake w; w.crs = { { 7, 1.0f } };
    Cast(*run.r, w, PlanOf("g1/rt,br,bu,af:5,se,he/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5"), Ctx(), 29);
    ASSERT_EQ(w.applies.size(), 1u);
    EXPECT_EQ(w.applies[0], "0 burn 1 7 1000");
    Step(*run.r, w, 30);
    ASSERT_EQ(w.applies.size(), 2u);
    EXPECT_EQ(w.applies[1], "30 heal 2 1 1000");
}

TEST(SpellRunTest, HealBoltHealsAnotherPlayer) {
    LoadAll();
    BoltAndBurstRows rows;
    Runner run; Fake w; w.land = { 30, CarrierEnd::Player, { SpellTarget::Player, 9 } };
    Cast(*run.r, w, PlanOf("g1/rt,bo,he/0.0-1,1.0-2"), Ctx(), 30);
    ASSERT_EQ(w.applies.size(), 1u);
    EXPECT_EQ(w.applies[0], "30 heal 2 9 1000");
}

TEST(SpellRunTest, DamageSkipsAFriendlyPlayer) {
    LoadAll();
    BoltAndBurstRows rows;
    Runner run; Fake w; w.hostile = false; w.land = { 30, CarrierEnd::Player, { SpellTarget::Player, 9 } };
    Cast(*run.r, w, PlanOf("g1/rt,bo,bu/0.0-1,1.0-2"), Ctx(), 30);
    EXPECT_TRUE(w.applies.empty());
}

TEST(SpellRunTest, DamageReachesAHostilePlayer) {
    LoadAll();
    BoltAndBurstRows rows;
    Runner run; Fake w; w.hostile = true; w.land = { 30, CarrierEnd::Player, { SpellTarget::Player, 9 } };
    Cast(*run.r, w, PlanOf("g1/rt,bo,bu/0.0-1,1.0-2"), Ctx(), 30);
    ASSERT_EQ(w.applies.size(), 1u);
    EXPECT_EQ(w.applies[0], "30 burn 2 9 1000");
}

TEST(SpellRunTest, BurstNeverBurnsItsCaster) {
    LoadAll();
    BoltAndBurstRows rows;
    Runner run; Fake w; w.hostile = true; w.players = { { 1, 1.0f } };
    Cast(*run.r, w, PlanOf("g1/rt,br,bu/0.0-1,1.0-2"), Ctx());
    EXPECT_TRUE(w.applies.empty());
}

TEST(SpellRunTest, IsBigFollowsTheStep) {
    LoadAll();
    BoltAndBurstRows rows;
    Runner run; Fake w;
    const auto big = PlanOf("g1/rt,rp:3,bo,bu,oh,se,he/0.0-1,1.0-2,2.0-3,2.1-4,4.0-5,5.0-6");
    const auto small = PlanOf("g1/rt,bo,bu/0.0-1,1.0-2");
    ASSERT_TRUE(big->steps[0].big);
    ASSERT_FALSE(small->steps[0].big);
    const uint32_t a = SpellRun_Start(*run.r, big, 0, Ctx(), {}, 1.0f, 0);
    const uint32_t b = SpellRun_Start(*run.r, small, 0, Ctx(), {}, 1.0f, 0);
    EXPECT_TRUE(SpellRun_IsBig(*run.r, a));
    EXPECT_FALSE(SpellRun_IsBig(*run.r, b));
    EXPECT_FALSE(SpellRun_IsBig(*run.r, 999)) << "unknown";
}

// ---- (#2898, #2899, #2901; phase 3, PR 3A) pulse, on_end, split ----
namespace {
const char* kOrbPulse = "g1/rt,ob,bu,pu,br,ch/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5";    // Orb Burn; pulse: Burst Chill
const char* kBoltPulse = "g1/rt,bo,bu,pu,br,ch/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5";   // Bolt Burn; pulse: Burst Chill
const char* kBoltEnd = "g1/rt,bo,bu,oe,se,he/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5";     // Bolt Burn; on end: Self Heal
}

TEST(SpellRunTest, PulseReleasesFourTimesWhileItsCarrierFlies) {
    LoadAll();
    Runner run; Fake w; w.lands = false; w.crs = { { 7, 1.0f } };
    SpellRun_SetTrace(*run.r, true);
    Cast(*run.r, w, PlanOf(kOrbPulse), Ctx(), 14);
    EXPECT_TRUE(w.applies.empty()) << "nothing at the launch";
    for (long long t = 15; t <= 60; ++t) Step(*run.r, w, t);
    ASSERT_EQ(w.applies.size(), 4u);
    EXPECT_EQ(w.applies[0], "15 chill 1 7 1000");
    EXPECT_EQ(w.applies[1], "30 chill 1 7 1000");
    EXPECT_EQ(w.applies[2], "45 chill 1 7 1000");
    EXPECT_EQ(w.applies[3], "60 chill 1 7 1000");
    EXPECT_EQ(w.launches, 1) << "a burst does not fly";
    EXPECT_EQ(SpellRun_Live(*run.r, 1), 1) << "the orb flies on";
    EXPECT_NE(SpellRun_Trace(*run.r).find("t=15 c=1 pulse n=0 trig=0 cid=1"), std::string::npos) << SpellRun_Trace(*run.r);
    for (long long t = 61; t <= 360; ++t) Step(*run.r, w, t);
    EXPECT_EQ(SpellRun_Live(*run.r, 1), 0);
    ASSERT_EQ(w.ended.size(), 1u);
    EXPECT_EQ(w.ended[0].second, 360) << "6 s";
    EXPECT_TRUE(w.refunds.empty()) << "every pulse happened";
    EXPECT_EQ(w.applies.size(), 4u) << "a burn does nothing to the point an orb fades at";
}

TEST(SpellRunTest, PulsesCutShortRefundSilentlyOnceTheFirstFired) {
    LoadAll();
    Runner run; Fake w; w.crs = { { 7, 1.0f } };
    w.land = { 40, CarrierEnd::Creature, { SpellTarget::Creature, 7 } };   // the bolt lands on creature 7 at tick 40
    Cast(*run.r, w, PlanOf(kBoltPulse), Ctx(), 40);
    ASSERT_EQ(w.applies.size(), 3u);
    EXPECT_EQ(w.applies[0], "15 chill 1 7 1000");
    EXPECT_EQ(w.applies[1], "30 chill 1 7 1000");
    EXPECT_EQ(w.applies[2], "40 burn 1 7 1000");
    ASSERT_EQ(w.refunds.size(), 1u);
    EXPECT_EQ(w.refunds[0].tenths, 362) << "two bursts at 181";
    EXPECT_EQ(w.refunds[0].reason, kRefundBranch) << "silent: the pulse did happen";
    EXPECT_EQ(w.refunds[0].tick, 40) << "the instance does not wait for pulses that cannot come";
    EXPECT_EQ(SpellRun_Live(*run.r, 1), 0);
}

TEST(SpellRunTest, NoPulseOnTheTickTheCarrierEnds) {
    LoadAll();
    Runner run; Fake w; w.crs = { { 7, 1.0f } };   // the default landing: creature 7 at tick 30, the tick of the second pulse
    Cast(*run.r, w, PlanOf(kBoltPulse), Ctx(), 30);
    ASSERT_EQ(w.applies.size(), 2u);
    EXPECT_EQ(w.applies[0], "15 chill 1 7 1000");
    EXPECT_EQ(w.applies[1], "30 burn 1 7 1000") << "the world reported the arrival first: the carrier is gone";
    ASSERT_EQ(w.refunds.size(), 1u);
    EXPECT_EQ(w.refunds[0].tenths, 543) << "three bursts at 181";
    EXPECT_EQ(w.refunds[0].reason, kRefundBranch);
}

TEST(SpellRunTest, APulseThatNeverFiredRefundsAsEnded) {
    LoadAll();
    Runner run; Fake w; w.crs = { { 7, 1.0f } };
    w.land = { 10, CarrierEnd::Solid, { SpellTarget::Point, 0 } };
    Cast(*run.r, w, PlanOf(kBoltPulse), Ctx(), 10);
    EXPECT_TRUE(w.applies.empty());
    ASSERT_EQ(w.refunds.size(), 1u);
    EXPECT_EQ(w.refunds[0].tenths, 724) << "four bursts at 181";
    EXPECT_EQ(w.refunds[0].reason, kRefundEnded);
    EXPECT_EQ(w.refunds[0].tick, 10);
}

TEST(SpellRunTest, OnEndFiresHoweverTheFlightEnds) {
    LoadAll();
    {   // a hit
        Runner run; Fake w;
        Cast(*run.r, w, PlanOf(kBoltEnd), Ctx(), 30);
        ASSERT_EQ(w.applies.size(), 2u);
        EXPECT_EQ(w.applies[0], "30 burn 1 7 1000");
        EXPECT_EQ(w.applies[1], "30 heal 2 1 1000");
        EXPECT_TRUE(w.refunds.empty());
    }
    {   // the ground
        Runner run; Fake w; w.land = { 12, CarrierEnd::Solid, { SpellTarget::Point, 0 } };
        Cast(*run.r, w, PlanOf(kBoltEnd), Ctx(), 12);
        ASSERT_EQ(w.applies.size(), 1u);
        EXPECT_EQ(w.applies[0], "12 heal 2 1 1000");
        EXPECT_TRUE(w.refunds.empty()) << "unlike on hit, nothing was missed";
        EXPECT_EQ(SpellRun_Live(*run.r, 1), 0);
    }
    {   // the end of its life
        Runner run; Fake w; w.lands = false;
        Cast(*run.r, w, PlanOf(kBoltEnd), Ctx(), 179);
        EXPECT_TRUE(w.applies.empty());
        Step(*run.r, w, 180);
        ASSERT_EQ(w.applies.size(), 1u);
        EXPECT_EQ(w.applies[0], "180 heal 2 1 1000");
        EXPECT_TRUE(w.refunds.empty());
    }
}

TEST(SpellRunTest, SplitLaunchesThreeInAFanAboutTheLocalUp) {
    LoadAll();
    Runner run; Fake w; w.lands = false;
    SpellCtx c = Ctx();
    c.origin = c.origin + Vector3{ 0.0f, 100.0f, 0.0f };   // body-local: up is +y here; the cast looks along +z
    Cast(*run.r, w, PlanOf("g1/rt,sp,bo,bu/0.0-1,1.0-2,2.0-3"), c, 0);
    ASSERT_EQ(w.launches, 3);
    ASSERT_EQ(w.dirs.size(), 3u);
    EXPECT_NEAR(w.dirs[0].x, -0.17365f, 1e-3f) << "10 degrees to one side";
    EXPECT_NEAR(w.dirs[0].z, 0.98481f, 1e-3f);
    EXPECT_NEAR(w.dirs[1].x, 0.0f, 1e-5f) << "the middle one flies straight";
    EXPECT_NEAR(w.dirs[1].z, 1.0f, 1e-5f);
    EXPECT_NEAR(w.dirs[2].x, 0.17365f, 1e-3f) << "and 10 to the other";
    EXPECT_NEAR(w.dirs[2].z, 0.98481f, 1e-3f);
    for (const Vector3& d : w.dirs) EXPECT_NEAR(d.y, 0.0f, 1e-5f);
}

TEST(SpellRunTest, SplitKeepsThePitchAndFansATouchToo) {
    LoadAll();
    {
        Runner run; Fake w; w.lands = false;
        SpellCtx c = Ctx();   // at the body's centre there is no up: +y stands in
        c.dir = Vector3{ 0.0f, 0.6f, 0.8f };
        Cast(*run.r, w, PlanOf("g1/rt,sp,bo,bu/0.0-1,1.0-2,2.0-3"), c, 0);
        ASSERT_EQ(w.dirs.size(), 3u);
        for (const Vector3& d : w.dirs) {
            EXPECT_NEAR(d.y, 0.6f, 1e-4f);
            EXPECT_NEAR(d.x * d.x + d.y * d.y + d.z * d.z, 1.0f, 1e-4f);
        }
        EXPECT_NEAR(w.dirs[2].x, 0.8f * 0.17365f, 1e-3f);
    }
    {
        Runner run; Fake w; w.crs = { { 7, 1.0f } };
        Cast(*run.r, w, PlanOf("g1/rt,sp,to,bu/0.0-1,1.0-2,2.0-3"), Ctx(1, 7), 0);
        EXPECT_EQ(w.applies.size(), 3u) << "three touches on the tick of the cast";
    }
}
#endif
