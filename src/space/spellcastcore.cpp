#include "spellcastcore.h"

#include "foci.h"

#include <algorithm>
#include <cmath>

SpellCastCore::SpellCastCore(uint64_t worldSeed, Lookup lookup) : run_(SpellRun_Create(worldSeed)), lookup_(std::move(lookup)) {}
SpellCastCore::~SpellCastCore() { SpellRun_Destroy(run_); }

bool SpellCastCore::Winding(uint64_t caster) const {
    const auto it = decks_.find(caster);
    return it != decks_.end() && it->second.deck.winding;
}

bool SpellCastCore::Big(uint32_t castId) const {
    const auto it = big_.find(castId);
    return it != big_.end() && it->second;
}

const FocusDeck* SpellCastCore::Deck(uint64_t caster) const {
    const auto it = decks_.find(caster);
    return it == decks_.end() ? nullptr : &it->second.deck;
}

SpellCastAnswer SpellCastCore::Request(long long tick, const SpellCastRequest& r) {
    SpellCastAnswer a;
    SpellCasterView v;
    const bool known = lookup_ && lookup_(r.caster, v);
    Entry& e = decks_[r.caster];
    DeckRequest q;
    q.tick = tick;
    q.alive = known && v.alive;
    q.holdsFocus = known && v.holdsFocus;
    q.slotFilled = r.slotFilled;
    q.planOk = r.plan != nullptr && !r.plan->steps.empty();
    q.book = v.book; q.item = v.item; q.slot = r.slot;
    q.staggersNow = v.staggers;
    // (#3695) the held copy's stored deadline goes into the request, so Deck_Begin checks it
    // (a stale one from an earlier process is ignored there); Deck_Finish still computes the next deadline.
    if (known && !v.hasCell) q.readyTick = e.deck.readyTick; else if (known) q.readyTick = v.readyTick;
    // The deck's position decides which step winds up: a changed slot, item or book starts at 0 (Deck_Begin does that), so look
    // at the step it will use.
    const bool sameSlot = r.slot == e.deck.slot && v.item == e.deck.item && v.book == e.deck.book;
    const int pos = sameSlot ? e.deck.pos : 0;
    if (q.planOk && pos < (int)r.plan->steps.size()) q.windupMs = r.plan->steps[pos].windupMs;
    else if (q.planOk) q.planOk = false;   // the plan has fewer steps than the deck's position: it was edited under the deck
    a.reason = Deck_Begin(e.deck, q);
    if (a.reason != DeckReason::None) { ++refused_; return a; }
    e.plan = r.plan; e.focusType = r.focusType; e.hint = r.hint;
    a.windupMs = q.windupMs;
    return a;
}

void SpellCastCore::Step(long long tick, SpellWorldApi& api, std::vector<SpellCastEvent>& out) {
    for (auto& [caster, e] : decks_) {
        if (!e.deck.winding) continue;
        SpellCasterView v;
        const bool known = lookup_ && lookup_(caster, v);
        const DeckEvent ev = Deck_Tick(e.deck, tick, known && v.alive, known ? v.staggers : e.deck.staggers);
        SpellCastEvent ce;
        ce.caster = caster; ce.step = e.deck.pos;
        ce.steps = e.plan ? (int)e.plan->steps.size() : 0;
        if (ev == DeckEvent::None) continue;
        auto wait = [&] { return (int)(std::max(0LL, e.deck.readyTick - tick) * 1000 / 60); };
        if (ev == DeckEvent::Interrupted) { ce.outcome = SpellCastOutcome::Interrupted; ce.waitMs = wait(); out.push_back(ce); continue; }

        // Fire: the held item must still be this focus.
        if (!v.holdsFocus || v.item != e.deck.item || v.book != e.deck.book || !v.magic) {
            e.deck.winding = false;
            e.deck.readyTick = tick + kDeckRetryTicks;
            e.deck.retryTick = tick + kDeckRetryTicks;
            ce.outcome = SpellCastOutcome::NoFocus;
            ce.waitMs = wait();
            out.push_back(ce);
            continue;
        }
        const SpellPlan& plan = *e.plan;
        const PlanStep& step = plan.steps[e.deck.pos];
        SpellCtx ctx;
        ctx.caster = caster; ctx.hint = e.hint;
        api.Aim(caster, ctx.origin, ctx.dir);
        const std::vector<int8_t> decided = SpellRun_Decide(plan, e.deck.pos, -1, ctx, api);
        const int price = SpellPlan_Price(plan, e.deck.pos, -1, decided);
        const float roll = SpellRun_Roll(*run_, caster, tick, e.deck.casts);
        const CastResult res = Cast_AttemptStep(*v.magic, step, price, roll);
        ce.spent = res.spent; ce.backlash = res.backlash;
        const FocusType& ft = Foci_Types()[e.focusType];
        const bool noMana = res.outcome == CastOutcome::NoMana || res.outcome == CastOutcome::Refused;
        if (res.outcome == CastOutcome::Cast) {
            ce.outcome = SpellCastOutcome::Cast;
            ce.castId = SpellRun_Start(*run_, e.plan, e.deck.pos, ctx, decided, res.costFactor, tick);
            if (big_.size() >= 512) big_.erase(big_.begin());
            big_[ce.castId] = step.big;
            ++casts_;
        } else if (res.outcome == CastOutcome::Fizzled) ce.outcome = SpellCastOutcome::Fizzled;
        else {
            ce.outcome = SpellCastOutcome::NoMana;
            const float plain = (float)price / 10.0f;
            ce.burdenOnly = plain <= v.magic->poolMax && plain * res.costFactor > v.magic->poolMax;
        }
        Deck_Finish(e.deck, tick, noMana, (int)plan.steps.size(), (int)std::lround(ft.delayMs * v.delayScale), (int)std::lround(ft.rechargeMs * v.rechargeScale));
        ce.waitMs = wait();
        out.push_back(ce);
    }
    SpellRun_Step(*run_, tick, api);
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

#include "mana.h"
#include "spellcompile.h"

namespace {
struct FakeWorld : SpellWorldApi {
    int applied = 0;
    bool Alive(uint64_t) override { return true; }
    void Aim(uint64_t, DVec3& eye, Vector3& dir) override { eye = DVec3{}; dir = Vector3{ 0, 0, 1 }; }
    bool Touch(const SpellCtx&, float, SpellTarget&, DVec3&) override { return false; }
    bool Test(const SpellCtx&, SpellCond) override { return false; }
    void Apply(const SpellCtx&, const SpellTarget&, const DVec3&, int, int, uint32_t) override { ++applied; }
    void Refund(uint64_t, int, float, uint32_t, int) override {}
};

struct Rig {
    MagicPlayerState magic;
    SpellCasterView view;
    std::shared_ptr<const SpellPlan> plan;
    int type = -1;
    Rig() {
        EXPECT_TRUE(Mana_Load()); EXPECT_TRUE(SpellTokens_Load()); EXPECT_TRUE(Foci_Load());
        type = Foci_Find("wand");
        SpellGraph g; std::string err;
        EXPECT_TRUE(SpellGraph_Parse("g1/rt@1_4,to@8_4,bu@15_4/0.0-1,1.0-2", g, &err)) << err;
        CompileInput in; in.graph = &g; in.focus = &Foci_Types()[type];
        SpellPlan p; std::vector<SpellIssue> issues;
        EXPECT_TRUE(Spell_Compile(in, p, issues));
        plan = std::make_shared<const SpellPlan>(p);
        view.alive = true; view.holdsFocus = true; view.item = "wand"; view.book = 1; view.hasCell = true; view.magic = &magic;
    }
    SpellCastRequest Req() const {
        SpellCastRequest r; r.caster = 7; r.focusType = type; r.slot = 0; r.plan = plan; r.slotFilled = true;
        return r;
    }
};
}

TEST(SpellCastCore, CastFiresAfterTheWindupAndPays) {
    Rig rig; FakeWorld w;
    SpellCastCore core(42, [&](uint64_t, SpellCasterView& v) { v = rig.view; return true; });
    const SpellCastAnswer a = core.Request(100, rig.Req());
    ASSERT_EQ(a.reason, DeckReason::None);
    ASSERT_GT(a.windupMs, 0);
    std::vector<SpellCastEvent> ev;
    const long long fire = 100 + Deck_Ticks(a.windupMs);
    for (long long t = 100; t < fire; ++t) core.Step(t, w, ev);
    EXPECT_TRUE(ev.empty()) << "nothing before the fire tick";
    core.Step(fire, w, ev);
    ASSERT_EQ(ev.size(), 1u);
    EXPECT_EQ(ev[0].outcome, SpellCastOutcome::Cast);
    EXPECT_GT(ev[0].spent, 0.0f);
    EXPECT_LT(rig.magic.pool, 100.0f);
    EXPECT_EQ(core.Casts(), 1);
    EXPECT_FALSE(core.Winding(7));
}

TEST(SpellCastCore, SecondFocusReadyWhileFirstRecharges) {   // (#3695) A casts, B casts at once, A still waits
    Rig rig; FakeWorld w;
    SpellCastCore core(42, [&](uint64_t, SpellCasterView& v) { v = rig.view; return true; });
    const SpellCastAnswer a = core.Request(100, rig.Req());
    ASSERT_EQ(a.reason, DeckReason::None);
    std::vector<SpellCastEvent> ev;
    const long long fire = 100 + Deck_Ticks(a.windupMs);
    core.Step(fire, w, ev);
    ASSERT_EQ(ev.size(), 1u);
    const long long ready = core.Deck(7)->readyTick;
    ASSERT_GT(ready, fire);
    rig.view.readyTick = ready;   // the host stored A's deadline on A's copy
    EXPECT_EQ(core.Request(ready - 1, rig.Req()).reason, DeckReason::Busy) << "A still waits";
    rig.view.readyTick = 0;       // B: a different copy, no deadline
    EXPECT_EQ(core.Request(ready - 1, rig.Req()).reason, DeckReason::None) << "B casts at once";
}

TEST(SpellCastCore, StaleDeadlineIsReady) {   // (#3695) a stored deadline far ahead of this process's tick casts at once; within a real wait it waits
    Rig rig; FakeWorld w;
    SpellCastCore core(42, [&](uint64_t, SpellCasterView& v) { v = rig.view; return true; });
    rig.view.readyTick = 100 + kDeckMaxWaitTicks + 1;
    EXPECT_EQ(core.Request(100, rig.Req()).reason, DeckReason::None);
    SpellCastCore other(42, [&](uint64_t, SpellCasterView& v) { v = rig.view; return true; });
    rig.view.readyTick = 200;
    EXPECT_EQ(other.Request(100, rig.Req()).reason, DeckReason::Busy);
}

TEST(SpellCastCore, StaggerInterruptsAndSpendsNothing) {
    Rig rig; FakeWorld w;
    SpellCastCore core(42, [&](uint64_t, SpellCasterView& v) { v = rig.view; return true; });
    ASSERT_EQ(core.Request(100, rig.Req()).reason, DeckReason::None);
    rig.view.staggers = 1;
    std::vector<SpellCastEvent> ev;
    core.Step(101, w, ev);
    ASSERT_EQ(ev.size(), 1u);
    EXPECT_EQ(ev[0].outcome, SpellCastOutcome::Interrupted);
    EXPECT_FLOAT_EQ(rig.magic.pool, 100.0f);
    EXPECT_EQ(core.Casts(), 0);
}

TEST(SpellCastCore, RefusalsCountAndLeaveTheDeckAlone) {
    Rig rig; FakeWorld w;
    SpellCastCore core(42, [&](uint64_t, SpellCasterView& v) { v = rig.view; return true; });
    rig.view.alive = false;
    EXPECT_EQ(core.Request(100, rig.Req()).reason, DeckReason::Dead);
    rig.view.alive = true; rig.view.holdsFocus = false;
    EXPECT_EQ(core.Request(100, rig.Req()).reason, DeckReason::NoFocus);
    EXPECT_EQ(core.Refused(), 2);
    EXPECT_FALSE(core.Winding(7));
}

TEST(SpellCastCore, ItemLeavingTheHandAtTheFireTickCancels) {
    Rig rig; FakeWorld w;
    SpellCastCore core(42, [&](uint64_t, SpellCasterView& v) { v = rig.view; return true; });
    const SpellCastAnswer a = core.Request(100, rig.Req());
    ASSERT_EQ(a.reason, DeckReason::None);
    rig.view.holdsFocus = false;
    std::vector<SpellCastEvent> ev;
    core.Step(100 + Deck_Ticks(a.windupMs), w, ev);
    ASSERT_EQ(ev.size(), 1u);
    EXPECT_EQ(ev[0].outcome, SpellCastOutcome::NoFocus);
    EXPECT_FLOAT_EQ(rig.magic.pool, 100.0f);
}
#endif
