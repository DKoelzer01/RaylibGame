// water/shallow-leftovers-s0 (#5854): water/shallow-leftovers under "S0 only". 0.1 m^3 poured on a level pad carved into
// flat dry land of a planet, looked at after 300 s of water time (the window's ticks x 25 ms).
// The limits are not the old water's (no films, under 3 specks, under 1 L held). The old sim dries any water under 5 cm. S0
// dries films, not water standing in a hollow, and the pad has hollows up to 40 mm: its puddle rule (#6307) dries unfed films
// under 2 mm (swe.h kPuddleUm), and films of 2 to 5 mm dry only by the older film rule (#4903), unless moved or kept. So:
// every unfed film is thinner than it was 60 s of water time before (or gone), fed films are not above their pool, and the
// account closes (S0 has no soaking into soil). That a spread pour does dry is covered on flat ground by
// SweFilm.PuddlesDryWhileTheySpread.
#include "s0_pad_rig.h"

namespace {
constexpr int64_t kPourUm = 100000; // 0.1 m^3
constexpr int64_t kFilmUm = 2941;   // 3 units
constexpr uint64_t kWho = 0x5854d002;
struct State {
    s0pad::Water before{}, early{}, last{}; // early: kThinS or more before the last
    bool haveEarly = false;
    int64_t tick0 = -1, accepted = -1;
    double nextSample = 2.0;
    int maxFilms = 0, unreadSamples = 0;
    bool done = false;
} S;
s0pad::Pad P;
double M3(int64_t um) { return (double)um * 1e-6; }
}

SCENARIO("water/shallow-leftovers-s0") {
    s.tags = { "fluid", "water" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" } };
    s.record = false;
    s.timeout = 1500.0;
    s0pad::Steps(s, P);
    s.step("pour 0.1 m^3 on the pad", 60.0, [](ScenarioCtx& c) {
        S = State{};
        if (!P.found) return true;
        S.before = s0pad::Measure(P, kFilmUm);
        s0world::SetSpeed(4); // a tick is 25 ms all the same
        S.accepted = s0world::Pour(*c.body, P.pt(*c.body, 0.0f, 0.0f, 0.5f), kPourUm, kWho);
        return true;
    });
    s.step("wait for the leftovers to go (300 s of water time)", 1000.0, [](ScenarioCtx& c) {
        if (!P.found) return true;
        const s0world::View v = s0world::Active()->view();
        if (!v.now) return false;
        if (S.tick0 < 0) {
            c.waitingFor("the pour in the simulation");
            const s0pad::Water w = s0pad::Measure(P, kFilmUm);
            if (w.poured - S.before.poured < kPourUm * 9 / 10) return false;
            S.tick0 = w.tick;
            S.maxFilms = w.deep;
            return false;
        }
        const double t = (double)(v.now->tick - S.tick0) * 0.025;
        c.waitingFor(TextFormat("water time %.0f s, left %.4f m^3, films %d, specks %d", t, M3(S.last.um), S.last.deep, S.last.wet - S.last.deep));
        if (t < S.nextSample) return false;
        S.nextSample = t + 2.0;
        S.last = s0pad::Measure(P, kFilmUm);
        if (!S.last.read) { // never taken as dry
            ++S.unreadSamples;
            return t >= 300.0;
        }
        S.maxFilms = std::max(S.maxFilms, S.last.deep);
        if (!S.haveEarly && t >= 300.0 - s0pad::kThinS) {
            S.early = S.last;
            S.haveEarly = true;
        }
        S.done = t >= 300.0 && S.haveEarly && (double)(S.last.tick - S.early.tick) * 0.025 >= s0pad::kThinS;
        return S.done;
    });
    s.step("report", 5.0, [](ScenarioCtx& c) {
        if (!c.check("the wait ran to its end", P.found && S.done)) return true;
        c.check("every column answered in every sample", S.unreadSamples == 0 && S.last.read,
                TextFormat("%d samples with unread columns", S.unreadSamples));
        const double poured = M3(S.last.poured - S.before.poured), dried = M3(S.last.dried - S.before.dried);
        c.note(TextFormat("poured %.4f m^3, dried %.4f, left %.4f, deepest %.2f mm", poured, dried, M3(S.last.um), (double)S.last.maxUm * 1e-3));
        c.check("the pour was taken whole", S.accepted == kPourUm, TextFormat("%lld ml", (long long)S.accepted));
        c.gt("leftovers were present (max films)", S.maxFilms, 0);
        s0pad::CheckLeft(c, S.before, S.early, S.last);
        c.gt("water poured (m^3)", poured, 0.09);
        c.metric("water left after 300 s", M3(S.last.um), "m^3", true);
        return true;
    });
}
