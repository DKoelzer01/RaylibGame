// Animation blending (#3276). See animblend.h.
#include "animblend.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>

namespace animblend {

namespace {
constexpr float kMinBlend = 0.005f;  // shortest settle time (s) allowed: a 0 s cross-fade would ask for an infinite rate
constexpr float kOmegaK = 5.83f;     // frequency x settle time: what makes the settle time mean the same at any w
constexpr float kMaxGap = 0.5f;      // a frame gap (s) longer than this re-primes: the jump is too big to ease from
} // namespace

float OmegaFor(float blend) {
    return kOmegaK / std::max(blend, kMinBlend);
}

void DecayStep(float& x, float& v, float w, float dt) {
    if (dt <= 0.0f) return; // a paused frame moves nothing
    const float j = v + w * x;                     // speed the offset needs to keep: its own plus the pull back to 0
    const float e = expf(-w * dt);                 // the frame's share of the decay
    x = (x + j * dt) * e;                          // move first, then decay: exact for any step size
    v = (v - j * w * dt) * e;
}

void Update(Inertializer& s, const float target[kChannels], float dt, const Transition* events, int nEvents,
            float out[kChannels]) {
    bool bad = !std::isfinite(dt); // a non-finite target or step must never reach the pose
    for (int i = 0; i < kChannels && !bad; ++i) bad = !std::isfinite(target[i]);
    if (bad) { // hold the last pose: the state is cleared, so the next finite frame starts clean
        for (int i = 0; i < kChannels; ++i) {
            if (!std::isfinite(s.x[i])) s.x[i] = 0.0f;
            if (!std::isfinite(s.v[i])) s.v[i] = 0.0f;
            if (!std::isfinite(s.prev[i])) s.prev[i] = 0.0f;
            if (!std::isfinite(s.prevVel[i])) s.prevVel[i] = 0.0f;
            out[i] = s.primed ? s.prev[i] : 0.0f;
        }
        return;
    }
    if (dt > kMaxGap) s.primed = false; // a long gap (s): this frame snaps to the target instead of easing a huge jump

    if (!s.primed) { // the first frame: already at the target, with no measured speed to carry into the next one
        for (int i = 0; i < kChannels; ++i) {
            out[i] = s.prev[i] = target[i];
            s.prevVel[i] = 0.0f;
            s.x[i] = 0.0f;
            s.v[i] = 0.0f;
        }
        s.primed = true;
        return;
    }

    // The offsets die away on the running blend's rate; age is what a later, non-interrupting event reads.
    const float frameDt = std::max(dt, 0.0f);
    const float w = OmegaFor(s.blend);
    for (int i = 0; i < kChannels; ++i) DecayStep(s.x[i], s.v[i], w, dt);
    s.age += frameDt; // time since the last event (s)

    if (nEvents > 0) { // an event restarts the cross-fade: the offsets are rebuilt from the target, not just decayed
        for (int e = 0; e < nEvents; ++e) {
            if (events[e].interrupt || s.age >= s.blend) s.blend = events[e].blend; // fresh cross-fade wins outright
            else s.blend = std::max(events[e].blend, s.blend - s.age);              // ease off the one in progress
            s.age = 0.0f;                                                           // the new cross-fade starts now
        }
        const float we = OmegaFor(s.blend);
        for (int i = 0; i < kChannels; ++i) {
            const float x = s.prev[i] - target[i]; // the jump this frame has to cover
            float v = s.prevVel[i];                // and the speed it already had
            if (x * v > 0.0f) v = 0.0f;            // already running towards the target: do not speed it up again
            const float cap = we * fabsf(x);       // the fastest the new settle time can still cover that jump
            s.x[i] = x;
            s.v[i] = std::clamp(v, -cap, cap);
            DecayStep(s.x[i], s.v[i], we, dt); // the rebuilt jump still moves this frame: an event every frame must not freeze it
        }
    }

    for (int i = 0; i < kChannels; ++i) {
        out[i] = target[i] + s.x[i];
        if (dt > 0.0f) { // the measured speed is what the next event restarts from
            s.prevVel[i] = (out[i] - s.prev[i]) / dt;
            s.prev[i] = out[i];
        }
    }
}

namespace {
const char* const kBuiltin =
    "# Combat pose transitions (#3276): <key> <blend seconds> <interrupt 0|1>. All values GUESS (tuned on captures).\n"
    "# Keys: phase changes \"<from>-><to>\" of idle, windup, strike, recovery; guard_on, guard_off, wary_on, wary_off,\n"
    "# stagger_on, stagger_off; the reactions hit and parry. interrupt 1 cuts a running blend short; 0 never shortens one.\n"
    "default 0.12 0\n"
    "idle->windup 0.10 0\n"
    "windup->strike 0.05 1\n"
    "strike->recovery 0.06 0\n"
    "recovery->idle 0.20 0\n"
    "recovery->windup 0.08 1\n"
    "strike->idle 0.15 1\n"
    "windup->idle 0.15 1\n"
    "windup->recovery 0.12 1\n"
    "strike->windup 0.06 1\n"
    "guard_on 0.12 0\n"
    "guard_off 0.15 0\n"
    "wary_on 0.25 0\n"
    "wary_off 0.25 0\n"
    "stagger_on 0.12 1\n"
    "stagger_off 0.25 0\n"
    "hit 0.10 1\n"
    "parry 0.08 1\n";
} // namespace

bool ParseTable(const std::string& text, Table& out, std::string* err) {
    Table parsed; // parse locally: a rejected line leaves `out` alone
    std::istringstream in(text);
    std::string line;
    int lineNo = 0;
    auto bad = [&](const char* why) {
        if (err) *err = "line " + std::to_string(lineNo) + ": " + why;
        return false;
    };

    while (std::getline(in, line)) {
        ++lineNo;
        const size_t hash = line.find('#');
        if (hash != std::string::npos) line.resize(hash); // '#' starts a comment to the end of the line
        std::istringstream fields(line);
        std::string key, blendText, interruptText, extra;
        if (!(fields >> key)) continue; // a blank or comment-only line
        if (!(fields >> blendText >> interruptText)) return bad("under 3 fields");
        if (fields >> extra) return bad("too many fields");

        // The whole field must be one finite float; strtof would otherwise accept nan and inf.
        char* end = nullptr;
        const float blend = strtof(blendText.c_str(), &end);
        if (end == blendText.c_str() || *end != '\0' || !std::isfinite(blend)) return bad("blend is not a float");
        if (!(blend > 0.0f && blend <= 2.0f)) return bad("blend is not in (0, 2]");
        if (interruptText != "0" && interruptText != "1") return bad("interrupt is not exactly \"0\" or \"1\"");
        const Transition t{blend, interruptText == "1"};
        if (key == "default") parsed.fallback = t;
        else parsed.rows[key] = t;
    }

    out = std::move(parsed);
    return true;
}

Transition Lookup(const Table& t, const std::string& key) {
    const auto it = t.rows.find(key);
    return it != t.rows.end() ? it->second : t.fallback;
}

Table BuiltinTable() {
    Table t;
    if (!ParseTable(kBuiltin, t)) return Table{};
    return t;
}

const Table& GameTable() {
    static const Table table = [] {
        std::ifstream f("resources/data/anim_transitions.txt");
        if (!f) {
            printf("anim_transitions: %s, using the built-in table\n", "missing");
            return BuiltinTable();
        }
        std::stringstream ss;
        ss << f.rdbuf();
        Table t;
        std::string reason;
        if (!ParseTable(ss.str(), t, &reason)) {
            printf("anim_transitions: %s, using the built-in table\n", reason.c_str());
            return BuiltinTable();
        }
        return t;
    }();
    return table;
}

} // namespace animblend

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#3276): the settle time really means a settle time, and a jump never snaps or stalls ----
#include <gtest/gtest.h>

using namespace animblend;

namespace {
constexpr float kDt = 1.0f / 60.0f; // one frame (s)
} // namespace

TEST(AnimBlend, OmegaForLeavesTwoPercent) {
    const float w = OmegaFor(0.1f);
    // One blend of travel at the rate the settle time asks for: 2% left is what "settled" means here.
    const float left = (1.0f + w * 0.1f) * expf(-w * 0.1f);
    EXPECT_NEAR(left, 0.02f, 0.0025f);
}

TEST(AnimBlend, DecayIsExactForAnyStep) {
    const float w = OmegaFor(0.1f);

    float xa = 1.0f, va = 0.0f; // one coarse step
    DecayStep(xa, va, w, 0.06f);

    float xb = 1.0f, vb = 0.0f; // the same span in 60 small steps
    for (int i = 0; i < 60; ++i) DecayStep(xb, vb, w, 0.001f);

    EXPECT_NEAR(xa, xb, 1e-4f); // the closed form holds at any step size

    float xc = 1.0f, vc = 0.0f; // and it never overshoots back across 0
    for (int i = 0; i < 6; ++i) {
        DecayStep(xc, vc, w, kDt);
        EXPECT_GE(xc, 0.0f) << "frame " << i << " went past the target";
    }
    EXPECT_LT(fabsf(xc), 0.03f) << "0.1 s on, the offset is all but gone";
}

TEST(AnimBlend, NoEventFollowsTarget) {
    Inertializer s;
    float target[kChannels] = {};
    float out[kChannels] = {};

    Update(s, target, kDt, nullptr, 0, out); // primes

    for (int frame = 1; frame <= 30; ++frame) {
        for (int i = 0; i < kChannels; ++i) target[i] = sinf(frame * 0.1f) + i;
        Update(s, target, kDt, nullptr, 0, out);
        for (int i = 0; i < kChannels; ++i) {
            ASSERT_NEAR(out[i], target[i], 1e-5f) << "frame " << frame << " channel " << i;
        }
    }
}

TEST(AnimBlend, JumpIsContinuous) {
    Inertializer s;
    float target[kChannels] = {};
    float out[kChannels] = {};

    Update(s, target, kDt, nullptr, 0, out); // primes at 0
    for (int i = 0; i < 10; ++i) Update(s, target, kDt, nullptr, 0, out);
    const float before = out[0];

    target[0] = 100.0f; // a jump of 100 units in one frame
    const Transition event{0.08f, true};
    Update(s, target, kDt, &event, 1, out);
    EXPECT_LT(fabsf(out[0] - before), 60.0f) << "the first frame of a jump moves, but not by a snap";
    EXPECT_GT(out[0], before) << "the event frame still travels towards the target";

    float prev = out[0];
    for (int i = 0; i < 30; ++i) {
        Update(s, target, kDt, nullptr, 0, out);
        EXPECT_LT(fabsf(out[0] - prev), 40.0f) << "frame " << i << " moved too fast"; // no snap, no stall
        prev = out[0];
    }
    EXPECT_LT(fabsf(out[0] - 100.0f), 2.0f) << "0.5 s on, it has reached the target";
}

TEST(AnimBlend, EventEveryFrameStillMoves) {
    Inertializer s;
    float target[kChannels] = {};
    float out[kChannels] = {};

    Update(s, target, kDt, nullptr, 0, out); // primes at 0
    target[0] = 100.0f;
    const Transition event{0.08f, true};

    float prev = out[0];
    for (int frame = 1; frame <= 20; ++frame) {
        Update(s, target, kDt, &event, 1, out);
        if (out[0] < 100.0f) EXPECT_GT(out[0], prev) << "frame " << frame << " stalled on the event";
        prev = out[0];
    }
    EXPECT_GT(out[0], 50.0f) << "20 event frames on, the jump is well on its way";
}

TEST(AnimBlend, NanTargetLeavesFinitePose) {
    Inertializer s;
    float target[kChannels] = {};
    float out[kChannels] = {};

    Update(s, target, kDt, nullptr, 0, out); // primes at 0
    target[0] = NAN;
    Update(s, target, kDt, nullptr, 0, out);
    for (int i = 0; i < kChannels; ++i) EXPECT_TRUE(std::isfinite(out[i])) << "channel " << i << " went non-finite";

    for (int frame = 1; frame <= 120; ++frame) {
        for (int i = 0; i < kChannels; ++i) target[i] = sinf(i * 0.1f) + i;
        Update(s, target, kDt, nullptr, 0, out);
        for (int i = 0; i < kChannels; ++i) ASSERT_NEAR(out[i], target[i], 1e-3f) << "frame " << frame << " channel " << i;
    }
}

TEST(AnimBlend, GapReprimes) {
    Inertializer s;
    float target[kChannels] = {};
    float out[kChannels] = {};

    Update(s, target, kDt, nullptr, 0, out); // primes at 0
    for (int i = 0; i < kChannels; ++i) target[i] = 50.0f;
    const Transition event{0.3f, true};
    Update(s, target, 1.0f, &event, 1, out); // a 1 s gap re-primes: the event is ignored, the target taken exactly
    for (int i = 0; i < kChannels; ++i) EXPECT_NEAR(out[i], 50.0f, 1e-5f) << "channel " << i;

    Update(s, target, kDt, nullptr, 0, out);
    for (int i = 0; i < kChannels; ++i) EXPECT_NEAR(out[i], 50.0f, 1e-4f) << "channel " << i;
}

TEST(AnimBlend, NonInterruptKeepsLongerBlend) {
    Inertializer s;
    float target[kChannels] = {};
    float out[kChannels] = {};

    Update(s, target, kDt, nullptr, 0, out); // primes

    const Transition slow{0.3f, false};
    Update(s, target, kDt, &slow, 1, out); // age is 1e9f here, so the slow blend takes over outright
    for (int i = 0; i < 3; ++i) Update(s, target, kDt, nullptr, 0, out);

    const Transition quick{0.08f, false};
    Update(s, target, kDt, &quick, 1, out); // the long blend is still running, so it is eased off, not replaced
    EXPECT_NEAR(s.blend, 0.3f - 4.0f * kDt, 1e-3f) << "age counts the frame the event lands on";

    const Transition cut{0.08f, true};
    Update(s, target, kDt, &cut, 1, out);
    EXPECT_EQ(s.blend, 0.08f) << "an interrupt takes its own blend outright";
}

TEST(AnimBlendTable, ParsesRowsAndDefault) {
    Table t;
    ASSERT_TRUE(ParseTable("default 0.2 0\n# c\n\nhit 0.06 1 # x\n", t));
    EXPECT_NEAR(t.fallback.blend, 0.2f, 1e-6f);
    const Transition hit = Lookup(t, "hit");
    EXPECT_NEAR(hit.blend, 0.06f, 1e-6f);
    EXPECT_TRUE(hit.interrupt);
    EXPECT_NEAR(Lookup(t, "nope").blend, 0.2f, 1e-6f);
    EXPECT_EQ(t.rows.size(), 1u);
}

TEST(AnimBlendTable, RejectsBadLines) {
    const char* bad[] = {
        "hit 0.06\n",
        "hit abc 1\n",
        "hit 0 1\n",
        "hit 0.1 2\n",
    };
    for (const char* text : bad) {
        Table t;
        t.rows["keep"] = {0.3f, false};
        std::string err;
        EXPECT_FALSE(ParseTable(text, t, &err)) << "accepted: " << text;
        EXPECT_NE(err.find("line 1"), std::string::npos) << "err: " << err;
        EXPECT_EQ(t.rows.count("keep"), 1u) << "rejected line changed the table";
    }
}

TEST(AnimBlendTable, GameFileMatchesBuiltin) {
    std::ifstream f("resources/data/anim_transitions.txt");
    ASSERT_TRUE(f.is_open());
    std::stringstream ss;
    ss << f.rdbuf();
    Table t;
    ASSERT_TRUE(ParseTable(ss.str(), t));

    const Table b = BuiltinTable();
    EXPECT_EQ(t.rows.size(), b.rows.size());
    EXPECT_GT(t.rows.size(), 10u);
    for (const auto& [key, row] : b.rows) {
        ASSERT_EQ(t.rows.count(key), 1u) << "builtin row missing from file: " << key;
        EXPECT_NEAR(t.rows[key].blend, row.blend, 1e-6f) << key;
        EXPECT_EQ(t.rows[key].interrupt, row.interrupt) << key;
    }
    EXPECT_NEAR(t.fallback.blend, b.fallback.blend, 1e-6f);
    EXPECT_EQ(t.fallback.interrupt, b.fallback.interrupt);

    EXPECT_NEAR(Lookup(t, "windup->idle").blend, 0.15f, 1e-6f);
    EXPECT_TRUE(Lookup(t, "windup->idle").interrupt);
    EXPECT_NEAR(Lookup(t, "guard_on").blend, 0.12f, 1e-6f);
    EXPECT_NEAR(Lookup(t, "guard_off").blend, 0.15f, 1e-6f);
    EXPECT_NEAR(Lookup(t, "recovery->idle").blend, 0.20f, 1e-6f);
    EXPECT_NEAR(Lookup(t, "stagger_on").blend, 0.12f, 1e-6f);

    EXPECT_EQ(GameTable().rows.size(), b.rows.size());
}
#endif
