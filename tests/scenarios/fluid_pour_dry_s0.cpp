// fluid/pour-dry-s0 (#5854): fluid/pour-dry under "S0 only". 0.5 m^3 poured on a level pad carved into flat dry land of a
// planet (S0 owns no sandbox body). The same marks; the time is the window's ticks x 25 ms, the held water is read from the
// site's columns (all of them, or the measure fails) and the drying from the site's account.
// The limits are not the old water's (less than 70% held at 5 min, 30% at 8 min). The old sim dries any water under 5 cm. S0
// under its puddle rule (#6307) dries unfed films (under 5 mm), not water standing in a hollow, and the pad has hollows up to
// 40 mm. So at 8 min: every unfed film is thinner than it was 60 s of water time before (or gone), fed films are not above
// their pool, and the account closes. That a spread pour does dry is covered on flat ground by
// SweFilm.PuddlesDryWhileTheySpread.
#include "s0_pad_rig.h"

namespace {
constexpr int64_t kPourUm = 500000; // 0.5 m^3 (1 um over a 1 m^2 column = 1 ml)
constexpr uint64_t kWho = 0x5854d001;
constexpr int kCount = 4;
constexpr double kMarks[kCount] = { 10.0, 60.0, 300.0, 480.0 }; // s of water time
struct State {
    s0pad::Water before{}, early{}, at[kCount]{}; // early: kThinS before the last mark
    bool haveEarly = false;
    int64_t tick0 = -1, accepted = -1;
    int next = 0;
    // Still: the deepest column moved under 1 mm in 30 s of water time; looked for until the last mark.
    double nextLevel = 30.0, stillAt = -1.0;
    int64_t level = -1; // um, the deepest column at the last look; -1: none, or it was not read
} S;
s0pad::Pad P;
double M3(int64_t um) { return (double)um * 1e-6; }
double Held(int k) { return M3(S.at[k].um); }
}

SCENARIO("fluid/pour-dry-s0") {
    s.tags = { "fluid", "water" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" } };
    s.record = false;
    s.timeout = 1500.0;
    s0pad::Steps(s, P);
    s.step("pour 0.5 m^3 on the pad", 60.0, [](ScenarioCtx& c) {
        S = State{};
        if (!P.found) return true;
        S.before = s0pad::Measure(P, 1);
        s0world::SetSpeed(4); // 8 min of water time within the run; a tick is 25 ms all the same
        S.accepted = s0world::Pour(*c.body, P.pt(*c.body, 0.0f, 0.0f, 0.5f), kPourUm, kWho);
        return true;
    });
    s.step("wait 8 min of water time", 1200.0, [](ScenarioCtx& c) {
        if (!P.found) return true;
        const s0world::View v = s0world::Active()->view();
        if (!v.now) return false;
        if (S.tick0 < 0) { // the clock starts once the pour is in the account
            c.waitingFor("the pour in the simulation");
            const s0pad::Water w = s0pad::Measure(P, 1);
            if (w.poured - S.before.poured < kPourUm * 9 / 10) return false;
            S.tick0 = w.tick;
            return false;
        }
        const double t = (double)(v.now->tick - S.tick0) * 0.025;
        if (S.stillAt < 0.0 && t >= S.nextLevel) {
            const s0pad::Water w = s0pad::Measure(P, 1);
            if (w.read && S.level >= 0 && std::llabs(w.maxUm - S.level) < 1000) S.stillAt = t;
            S.level = w.read ? w.maxUm : -1;
            S.nextLevel = t + 30.0;
        }
        if (!S.haveEarly && t >= kMarks[kCount - 1] - s0pad::kThinS) {
            S.early = s0pad::Measure(P, 1);
            S.haveEarly = true;
        }
        const bool apart = S.next < kCount - 1 || (double)(v.now->tick - S.early.tick) * 0.025 >= s0pad::kThinS;
        if (t >= kMarks[S.next] && apart) {
            const s0pad::Water w = s0pad::Measure(P, 1);
            S.at[S.next] = w;
            c.note(TextFormat("at %.0f s: %.3f m^3 held, deepest %.1f mm, %d columns wet, %.3f m^3 dried, %d unread", kMarks[S.next],
                              M3(w.um), (double)w.maxUm * 1e-3, w.wet, M3(w.dried - S.before.dried), w.unread));
            c.note(TextFormat("at %.0f s: %d unfed films:%s", kMarks[S.next], w.unfed, w.unfedAt.c_str()));
            ++S.next;
        }
        c.waitingFor(TextFormat("water time %.0f of 480 s", t));
        return S.next == kCount;
    });
    s.step("report", 1.0, [](ScenarioCtx& c) {
        float lo = 0.0f, hi = 0.0f;
        int n = 0;
        if (P.found && s0pad::BedRange(*c.body, P, lo, hi, n))
            c.note(TextFormat("the floor under %d wet points: %.3f to %.3f m over the pad's level", n, lo, hi));
        c.note(TextFormat("levels still at %.0f s of water time (-1: never)", S.stillAt));
        if (!c.check("all marks reached", P.found && S.next == kCount)) return true;
        for (int k = 0; k < kCount; ++k)
            c.check(TextFormat("every column answers at %.0f s", kMarks[k]), S.at[k].read, std::to_string(S.at[k].unread) + " unread");
        const double poured = M3(S.at[kCount - 1].poured - S.before.poured);
        c.metric("held at 10 s", Held(0), "m^3", false);
        c.metric("held at 60 s", Held(1), "m^3", false);
        c.metric("held at 5 min", Held(2), "m^3", false);
        c.metric("held at 8 min", Held(3), "m^3", true);
        c.check("the pour was taken whole", S.accepted == kPourUm, TextFormat("%lld ml", (long long)S.accepted));
        c.gt("water poured (m^3)", poured, 0.45);
        c.check("the levels settled (under 1 mm in 30 s of water time)", S.stillAt >= 0.0, TextFormat("%.0f s", S.stillAt));
        c.gt("held at 10 s (share of the pour)", Held(0) / poured, 0.9);
        s0pad::CheckLeft(c, S.before, S.early, S.at[kCount - 1]);
        return true;
    });
    // A note, not a check, on seed 7: what the films unfed at the end hold 10 min of water time later.
    s.step("seed 7: the unfed columns 10 min of water time on", 600.0, [](ScenarioCtx& c) {
        const s0pad::Water& end = S.at[kCount - 1];
        if (!P.found || S.next != kCount || !end.read || c.field->terrainSeed() != 7) return true;
        const s0world::View v = s0world::Active()->view();
        if (!v.now) return false;
        const double t = (double)(v.now->tick - end.tick) * 0.025;
        c.waitingFor(TextFormat("water time %.0f of 600 s after the end", t));
        if (t < 600.0) return false;
        const s0pad::Water w = s0pad::Measure(P, 1);
        c.note(std::string(TextFormat("unfed films at the end, mm, then %.0f s later:", t)) + s0pad::Depths(end.unfedK, { &end, &w }));
        return true;
    });
}
