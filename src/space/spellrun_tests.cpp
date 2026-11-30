// (#2594) Unit tests of the spell interpreter (spellrun.h) against a fake world: creatures at distances, a health that effects
// change, and every apply and refund recorded. Spec build/spec-spell-phase1.md section 8.1.
#ifdef RAYLIBGAME_UNIT_TESTS
#include "spellrun.h"

#include "foci.h"
#include "mana.h"
#include "spelltokens.h"

#include <gtest/gtest.h>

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
    std::vector<std::string> applies;   // "tick token targetKind power"
    std::vector<Ref> refunds;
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
        applies.push_back(std::to_string(now) + " " + SpellTokens_All()[token].id + " " + std::to_string((int)t.kind) + " " + std::to_string(power));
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

// Starts the cast at tick 0 as the host does (decide the cast scope, then start) and steps up to tick `until`.
uint32_t Cast(SpellRun& run, Fake& w, const std::shared_ptr<const SpellPlan>& plan, const SpellCtx& ctx, long long until = 0) {
    const auto decided = SpellRun_Decide(*plan, 0, -1, ctx, w);
    w.now = 0;
    const uint32_t id = SpellRun_Start(run, plan, 0, ctx, decided, 1.0f, 0);
    for (long long t = 0; t <= until; ++t) { w.now = t; SpellRun_Step(run, t, w); }
    return id;
}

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
}

TEST(SpellRunTest, SelfHealApplies) {
    LoadAll();
    Runner run; Fake w;
    Cast(*run.r, w, PlanOf("g1/rt,se,he/0.0-1,1.0-2"), Ctx());
    ASSERT_EQ(w.applies.size(), 1u);
    EXPECT_EQ(w.applies[0], "0 heal 2 1000");
    EXPECT_EQ(SpellRun_Live(*run.r, 1), 0) << "nothing queued: the instance is over";
    EXPECT_TRUE(w.refunds.empty());
}

TEST(SpellRunTest, TouchHitsTheHintedCreature) {
    LoadAll();
    Runner run; Fake w; w.crs = { { 7, 2.0f }, { 8, 1.0f } };
    Cast(*run.r, w, PlanOf("g1/rt,to,bu/0.0-1,1.0-2"), Ctx(1, 7));
    ASSERT_EQ(w.applies.size(), 1u);
    EXPECT_EQ(w.applies[0], "0 burn 1 1000");
}

TEST(SpellRunTest, TouchMissAppliesNothingButALightStillShines) {
    LoadAll();
    Runner run; Fake w;
    Cast(*run.r, w, PlanOf("g1/rt,to,bu/0.0-1,1.0-2"), Ctx(1, 7));
    EXPECT_TRUE(w.applies.empty());
    Cast(*run.r, w, PlanOf("g1/rt,to,li/0.0-1,1.0-2"), Ctx(1, 7));
    ASSERT_EQ(w.applies.size(), 1u);
    EXPECT_EQ(w.applies[0], "0 light 3 1000") << "a Point target";
}

TEST(SpellRunTest, OnHitFiresThePayloadOnTheSameTickInWireOrder) {
    LoadAll();
    Runner run; Fake w; w.crs = { { 7, 2.0f } };
    Cast(*run.r, w, PlanOf(kHit), Ctx(1, 7));
    ASSERT_EQ(w.applies.size(), 2u);
    EXPECT_EQ(w.applies[0], "0 burn 1 1500");
    EXPECT_EQ(w.applies[1], "0 heal 2 1000");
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
    EXPECT_EQ(w.applies[0], "60 heal 2 1000");
    EXPECT_EQ(SpellRun_Live(*run.r, 1), 0);
}

TEST(SpellRunTest, RepeatIsSpacedNineTicks) {
    LoadAll();
    Runner run; Fake w; w.crs = { { 7, 1.0f } };
    Cast(*run.r, w, PlanOf("g1/rt,rp:3,to,ch/0.0-1,1.0-2,2.0-3"), Ctx(1, 7), 20);
    ASSERT_EQ(w.applies.size(), 3u);
    EXPECT_EQ(w.applies[0], "0 chill 1 1000");
    EXPECT_EQ(w.applies[1], "9 chill 1 1000");
    EXPECT_EQ(w.applies[2], "18 chill 1 1000");
}

TEST(SpellRunTest, AnIfIsDecidedOnceWhenAHealChangesIt) {
    LoadAll();
    Runner run; Fake w; w.health = 40; w.crs = { { 7, 1.0f } };
    // Repeat 2 of: if hurt then Self Heal else Touch Burn. The first heal makes the caster whole; the second repeat still heals.
    Cast(*run.r, w, PlanOf("g1/rt,rp:2,ih,se,he,to,bu/0.0-1,1.0-2,2.0-3,2.1-5,3.0-4,5.0-6"), Ctx(1, 7), 20);
    ASSERT_EQ(w.applies.size(), 2u);
    EXPECT_EQ(w.applies[0], "0 heal 2 1000");
    EXPECT_EQ(w.applies[1], "9 heal 2 1000");
}

const char* kIfCreature = "g1/rt,ic,to,bu,se,he/0.0-1,1.0-2,2.0-3,1.1-4,4.0-5";   // if creature: Touch Burn, else Self Heal

TEST(SpellRunTest, IfCreatureAtCastScopeUsesTheHint) {
    LoadAll();
    {
        Runner run; Fake w; w.crs = { { 7, 1.0f } };
        Cast(*run.r, w, PlanOf(kIfCreature), Ctx(1, 7));
        ASSERT_EQ(w.applies.size(), 1u);
        EXPECT_EQ(w.applies[0], "0 burn 1 1000");
    }
    {
        Runner run; Fake w; w.crs = { { 7, 1.0f } };
        Cast(*run.r, w, PlanOf(kIfCreature), Ctx(1, 0));
        ASSERT_EQ(w.applies.size(), 1u) << "no hint: the else side";
        EXPECT_EQ(w.applies[0], "0 heal 2 1000");
    }
    {
        Runner run; Fake w; w.crs = { { 7, 31.0f } };
        Cast(*run.r, w, PlanOf(kIfCreature), Ctx(1, 7));
        ASSERT_EQ(w.applies.size(), 1u) << "a hint beyond 30 m is no creature";
        EXPECT_EQ(w.applies[0], "0 heal 2 1000");
    }
}

TEST(SpellRunTest, IfCreatureInAPayloadUsesItsTarget) {
    LoadAll();
    const char* afterIf = "g1/rt,to,li,af:1,ic,se,he,se,li/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5,4.1-7,5.0-6,7.0-8";   // after a touch: if creature Heal else Light
    {   // on hit: the payload's target is the creature: Heal
        Runner run; Fake w; w.crs = { { 7, 1.0f } };
        Cast(*run.r, w, PlanOf("g1/rt,to,bu,oh,ic,se,he,se,li/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5,4.1-7,5.0-6,7.0-8"), Ctx(1, 7));
        ASSERT_EQ(w.applies.size(), 2u);
        EXPECT_EQ(w.applies[0], "0 burn 1 1000");
        EXPECT_EQ(w.applies[1], "0 heal 2 1000");
    }
    {   // the touch missed and lit a point: the payload's target is a Point: Light
        Runner run; Fake w;
        Cast(*run.r, w, PlanOf(afterIf), Ctx(1, 7), 6);
        ASSERT_EQ(w.applies.size(), 2u);
        EXPECT_EQ(w.applies[0], "0 light 3 1000");
        EXPECT_EQ(w.applies[1], "6 light 2 1000") << "else side, on the caster";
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
    EXPECT_EQ(w.applies[1], "0 light 2 1000") << "Self: the player is a light's target too";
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
    EXPECT_EQ(w.applies[0], "0 burn 1 2250");
}

TEST(SpellRunTest, EffectsApplyInWireOrder) {
    LoadAll();
    Runner run; Fake w; w.crs = { { 7, 1.0f } };
    Cast(*run.r, w, PlanOf("g1/rt,to,li,bu/0.0-1,1.0-2,1.0-3"), Ctx(1, 7));
    ASSERT_EQ(w.applies.size(), 2u);
    EXPECT_EQ(w.applies[0], "0 light 1 1000");
    EXPECT_EQ(w.applies[1], "0 burn 1 1000");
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
#endif
