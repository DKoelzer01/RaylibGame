// (#2516) The rock detail rule's tests (frozen at 9c39308a5, rock_detail.h).
#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "rock_detail.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>

namespace {
using namespace stack;

TEST(Stack, RockDetailStepsDiffer) {
    const DetailTable& t = DetailRows();
    double endDiff = 0;
    for (int q = 0; q < 2560; ++q) endDiff += std::abs((int)t.val[0][q] - (int)t.val[63][q]);
    endDiff /= 2560;
    double neighbour = 0;
    for (int s = 0; s < 63; ++s) {
        double d = 0;
        for (int q = 0; q < 2560; ++q) d += std::abs((int)t.val[s][q] - (int)t.val[s + 1][q]);
        neighbour += d / 2560;
    }
    neighbour /= 63;
    double apart = 0;
    for (int s = 0; s < 32; ++s) {
        double d = 0;
        for (int q = 0; q < 2560; ++q) d += std::abs((int)t.val[s][q] - (int)t.val[s + 32][q]);
        apart += d / 2560;
    }
    apart /= 32;
    printf("rock detail steps: mean |val[0]-val[63]| %.3f, neighbour-step mean diff %.3f, 32-apart mean diff %.3f\n", endDiff, neighbour, apart);
    EXPECT_GT(endDiff, 0.0);
    EXPECT_LT(neighbour, apart);
}

TEST(Stack, RockDetailShaleBelowSandstone) {
    const DetailTable& t = DetailRows();
    for (int s : {0, 16, 32, 48, 63}) {
        double shaleSum = 0, shaleN = 0, sandSum = 0, sandN = 0;
        int q = 0;
        while (q < 2560) { // all 8 cycles: cycle 0 alone has no sandstone run >= 16 quarters for steps 0 and 63
            const int type = Beds().type[s][q / 4];
            int end = q + 1;
            while (end < 2560 && Beds().type[s][end / 4] == type) ++end;
            if (end - q >= 16) { // maximal run of at least 16 quarters
                const int mid0 = q + (end - q) / 4, mid1 = q + 3 * (end - q) / 4; // middle half
                double mean = 0;
                for (int qq = mid0; qq < mid1; ++qq) mean += t.raw[s][qq];
                mean /= std::max(1, mid1 - mid0);
                if (type == kShale) { shaleSum += mean; ++shaleN; }
                else if (type == kSandstone) { sandSum += mean; ++sandN; }
            }
            q = end;
        }
        const double shale = shaleN ? shaleSum / shaleN : 0, sand = sandN ? sandSum / sandN : 0;
        printf("rock detail step %d: shale middle-half raw mean %.3f, sandstone %.3f\n", s, shale, sand);
        ASSERT_GT(shaleN, 0) << s;
        ASSERT_GT(sandN, 0) << s;
        EXPECT_LT(shale, sand) << s;
    }
}

TEST(Stack, RockDetailCyclesNotShifted) {
    const DetailTable& t = DetailRows();
    int matches = 0;
    for (int s = 0; s < 65; ++s)
        for (int c1 = 0; c1 < 8; ++c1)
            for (int c2 = c1 + 1; c2 < 8; ++c2)
                for (int shift = 0; shift <= 20; ++shift) {
                    bool all = true;
                    for (int q = 0; q + shift < 320 && all; ++q)
                        all = t.val[s][c1 * 320 + q] == t.val[s][c2 * 320 + q + shift];
                    if (all) ++matches;
                }
    printf("rock detail cycles: exact shifted matches %d\n", matches);
    EXPECT_EQ(matches, 0);
}

TEST(Stack, RockDetailGraniteBlocks) {
    // v2 joints are hashed, not on a fixed grid: check the range and that
    // values change along x on both sides of the origin.
    for (int x = -5000; x <= 5000; x += 1000)
        for (int y = -5000; y <= 5000; y += 1000)
            for (int z = -5000; z <= 5000; z += 1000) {
                const int v = Massive2(x, y, z, kGranite, 0);
                EXPECT_GE(v, -1000); EXPECT_LE(v, 1000);
            }
    int changes = 0;
    for (int x = -10000; x < 10000; x += 250)
        if (Massive2(x + 250, 0, 0, kGranite, 0) != Massive2(x, 0, 0, kGranite, 0)) ++changes;
    printf("rock detail granite blocks: %d value changes along 20 m of x\n", changes);
    EXPECT_GT(changes, 0);
}

TEST(Stack, RockDetailRunningMeanAndPeriod) {
    const DetailTable& t = DetailRows();
    // The +-60 over-16 m limit of 16005 was wrong (16024): courses of metres
    // always leave a rest over 16 m. Pass line: |mean over the whole 640 m|
    // <= 5 for every row. Worst and rms over 16 m are printed, no limit.
    double worst = 0, sq = 0; long long windows = 0;
    for (int s = 0; s < 65; ++s) {
        int total = 0;
        for (int q = 0; q < 2560; ++q) total += t.val[s][q];
        const double rowMean = total / 2560.0;
        EXPECT_GE(rowMean, -5.0); EXPECT_LE(rowMean, 5.0) << "step " << s;
        for (int q = 0; q < 2560; ++q) {
            int sum = 0;
            for (int j = 0; j < 64; ++j) sum += t.val[s][(q + j) % 2560];
            const double mean = sum / 64.0;
            worst = std::max(worst, std::fabs(mean));
            sq += mean * mean; ++windows;
        }
    }
    printf("rock detail running mean: worst over 16 m %.1f, rms %.1f (no limit); 640 m row means within +-5\n", worst, std::sqrt(sq / windows));
    for (int step : {0, 17, 32, 63, 64})
        for (int64_t z : {-640000LL, -12345LL, 0LL, 12345LL, 639999LL, 640000LL, 1280000LL})
            EXPECT_EQ(DetailD(step, z), DetailD(step, z + 640000));
    EXPECT_EQ(DetailOffset(0, 12345, 1000, 1000), 0);
    EXPECT_EQ(FadePermille(1000), 1000);
    EXPECT_EQ(FadePermille(1500), 500);
    EXPECT_EQ(FadePermille(2000), 0);
    EXPECT_EQ(FadePermille(-1500), 500);
    Column c{}; c.fault = 0; c.faultw = 1000;
    EXPECT_EQ(BrokenMix(c), 1000);
    c.fault = 225;
    EXPECT_EQ(BrokenMix(c), 0);
}

TEST(Stack, RockDetailBedsByteEqual) {
    // Byte-equality of Beds() after the shared-MemberTh extraction: pin the
    // FNV-1a hash over all 286976 bytes of the struct (computed on
    // c3b6ccb93). Any byte change fails. (Planner's 22767c292f31e624 was
    // not reproducible with FNV-1a/1 over the struct; this value was
    // verified by probe against the base.)
    const Sequences& b = Beds();
    uint64_t h = 14695981039346656037ull;
    const uint8_t* p = reinterpret_cast<const uint8_t*>(&b);
    for (size_t i = 0; i < sizeof(Sequences); ++i) { h ^= p[i]; h *= 1099511628211ull; }
    EXPECT_EQ(h, 0xe81bbca93344b86aull);
    EXPECT_EQ(sizeof(Sequences), 286976u);
    EXPECT_EQ(b.type[0][0], kShale);
    EXPECT_EQ(b.hard[0][0], 150);
    for (int s = 0; s < Sequences::STEPS; ++s) {
        EXPECT_EQ(Sequences::TALL, 640);
        int64_t sumHard = 0;
        for (int y = 0; y < Sequences::TALL; ++y) sumHard += b.hard[s][y];
        EXPECT_EQ(b.sum[s][Sequences::TALL], sumHard) << s;
        EXPECT_EQ(b.Below(s, 0), 0) << s;
        EXPECT_EQ(b.Below(s, 640000), b.sum[s][Sequences::TALL] * 1000) << s;
    }
}

TEST(Stack, RockDetailFaceLedges) {
    // Full 640 m round: step 32's first 45 m is all shale (no ledge), so a
    // 45 m window proves nothing. Ledges must fall where RockAt changes rock.
    Column c{}; c.bed = 0; c.seq = 32 << 10;
    int changes = 0;
    Rock prev = RockAt(c, 0);
    for (int z = 250; z <= 640000; z += 250) {
        const Rock r = RockAt(c, z);
        if (r != prev) {
            printf("rock detail face ledge: z %d mm, %s -> %s, DetailD(32,z) %d\n", z, kRockName[prev], kRockName[r], DetailD(32, z));
            EXPECT_GE(DetailD(32, z), -1000); EXPECT_LE(DetailD(32, z), 1000);
            ++changes;
            prev = r;
        }
    }
    printf("rock detail face ledges: %d changes\n", changes);
    EXPECT_GE(changes, 4);
}

TEST(Stack, RockDetailCourseLengths) {
    // Fault 1 of 16016: n from the member's real thickness (top - prev out of
    // 320, averaged over steps), not MemberTh without dividing by total.
    for (int cyc = 0; cyc < 8; ++cyc)
        for (int k = 0; k < 5; ++k)
            EXPECT_LE(DetailCourseCount(cyc, k), 160) << "cyc " << cyc << " slot " << k;
    // For sandstone / limestone, the mean course (mean member length over
    // the 64 steps / n) is 4..11 quarters. A thick member in one step
    // (step 63, 60 m limestone) may have thick courses; that follows from
    // n being the same for all steps and is accepted (16024).
    double memberSum[8][5] = {};
    int runMin = 1 << 30, runMax = 0, checked = 0;
    for (int s = 0; s < Sequences::STEPS; ++s)
        for (int cyc = 0; cyc < 8; ++cyc) {
            int q = 0;
            while (q < 320) {
                const int type = Beds().type[s][cyc * 80 + q / 4];
                int end = q + 1;
                while (end < 320 && Beds().type[s][cyc * 80 + end / 4] == type) ++end;
                const int slot = type == kSandstone ? 2 : type == kLimestone ? 4 : -1;
                if (slot >= 0) {
                    memberSum[cyc][slot] += end - q;
                    if (end - q >= 16) { runMin = std::min(runMin, end - q); runMax = std::max(runMax, end - q); ++checked; }
                }
                q = end;
            }
        }
    double lo = 1e9, hi = -1e9;
    for (int cyc = 0; cyc < 8; ++cyc)
        for (int slot : {2, 4}) {
            const double meanCourse = (memberSum[cyc][slot] / Sequences::STEPS) / DetailCourseCount(cyc, slot);
            lo = std::min(lo, meanCourse); hi = std::max(hi, meanCourse);
            EXPECT_GE(meanCourse, 4.0) << "cyc " << cyc << " slot " << slot;
            EXPECT_LE(meanCourse, 11.0) << "cyc " << cyc << " slot " << slot;
        }
    printf("rock detail course lengths: %d members >=16 quarters, run lengths %d..%d quarters; mean course %.2f..%.2f quarters\n", checked, runMin, runMax, lo, hi);
    EXPECT_GT(checked, 0);
}

TEST(Stack, RockDetailBrokenRisingAt20km) {
    // Fault 2 of 16016: Massive2 mixes VALUES of two fixed sizes. With
    // `broken` rising 1 permille per metre, D must not jump at 20 km: the
    // share of 0.1 m steps with a jump (|delta D| > 20) is at most 1.5x
    // the share with broken constant, and |difference| per 0.1 m where no
    // joint lies between is under 20. Smooth drift from the mix is fine.
    const int64_t x0 = 20000000; // 20 km
    auto D = [&](int64_t x, int broken) { return Massive2(x, 0, 0, kGranite, broken); };
    int changesRising = 0, changesConst = 0;
    for (int i = 0; i < 150; ++i) {
        const int64_t x = x0 + (int64_t)i * 100;
        const int br1 = (int)((x - x0) / 1000), br2 = (int)((x + 100 - x0) / 1000);
        if (std::abs(D(x + 100, br2) - D(x, br1)) > 20) ++changesRising;
        if (std::abs(D(x + 100, 0) - D(x, 0)) > 20) ++changesConst;
    }
    // At a fixed point, D must be the linear mix of the two fixed sizes:
    // midpoint within 1 of the mean of the ends, and one permille of broken
    // moves D by at most 2 (the mix slope), so rising broken cannot jump.
    int worstMix = 0, worstStep = 0;
    for (int i = 0; i < 150; ++i) {
        const int64_t x = x0 + (int64_t)i * 100;
        worstMix = std::max(worstMix, std::abs(D(x, 500) - (D(x, 0) + D(x, 1000)) / 2));
        for (int br : {0, 250, 499, 500, 750, 999})
            worstStep = std::max(worstStep, std::abs(D(x, br + 1) - D(x, br)));
    }
    printf("rock detail broken rising at 20 km: jumps rising %d, constant %d, worst mix error %d, worst 1-permille step %d\n",
        changesRising, changesConst, worstMix, worstStep);
    EXPECT_LE(changesRising, std::max(1, (int)(1.5 * changesConst)));
    EXPECT_LE(worstMix, 1);
    EXPECT_LE(worstStep, 2);
}

TEST(Stack, RockDetailV2BlockBitEqual) {
    // 200000 points: negative coordinates, 20 km out, brick borders (x/y/z
    // on multiples of 250 mm and on joint scales). Each point gets its own
    // small begun box, so lattice points come from dense grids; the
    // evaluator's plain fallback covers anything outside the box.
    int mismatches = 0;
    for (int n = 0; n < 200000; ++n) {
        const int64_t x = (int64_t)(n % 997) * 20099 - 20000000 + (n % 250);
        const int64_t y = (int64_t)(n % 733) * 27431 - 10000000 + (n % 250);
        const int64_t z = (int64_t)(n % 619) * 32471 - 10000000 + (n % 250);
        const int type = (n % 4 == 0) ? kGranite : kBasalt;
        const int br = (n % 5 == 0) ? 0 : (n % 5 == 1) ? 1000 : 500;
        Detail2Block one; one.begin(x - 1000, x + 1000, y - 1000, y + 1000, z - 1000, z + 1000, type, true, true);
        if (one.massive(x, y, z, br) != Massive2(x, y, z, type, br)) ++mismatches;
        if (one.beds(32, x, y, z, one.shift(x, y)) != Beds2(32, x, y, z)) ++mismatches;
    }
    printf("rock detail v2 block vs plain: %d mismatches in 200000 points\n", mismatches);
    EXPECT_EQ(mismatches, 0);
}

TEST(Stack, RockDetailV2BoxBitEqual) {
    // With a box begun, lattice points come from dense grids built once:
    // still bit-equal to the plain rule over a whole 4 m cube at 250 mm.
    Detail2Block ev;
    ev.begin(20000000, 20004000, -3000000, -2996000, -2000, 2000, kGranite, true, true);
    ev.beds43.fill(20000000, 20004000, -3000000, -2996000, -6000, 6000, 6000, 43, 1000);
    int mismatches = 0;
    for (int z = -2000; z < 2000; z += 250)
        for (int y = 0; y < 4000; y += 250)
            for (int x = 0; x < 4000; x += 250) {
                if (ev.massive(20000000 + x, -3000000 + y, z, 500) != Massive2(20000000 + x, -3000000 + y, z, kGranite, 500)) ++mismatches;
                if (ev.beds(32, 20000000 + x, -3000000 + y, z, ev.shift(20000000 + x, -3000000 + y)) != Beds2(32, 20000000 + x, -3000000 + y, z)) ++mismatches;
            }
    printf("rock detail v2 box vs plain: %d mismatches in 8192 points\n", mismatches);
    EXPECT_EQ(mismatches, 0);
}

TEST(Stack, RockDetailH32NoMirror) {
    // The hash must not mirror -k-1 onto k (16049): fewer than 10 equal
    // hashes in 1000 for each of the three arguments.
    for (int arg = 0; arg < 3; ++arg) {
        int equal = 0;
        for (int k = 0; k < 1000; ++k) {
            int64_t a[3] = { k, 7, -13 }, b[3] = { k, 7, -13 };
            b[arg] = -k - 1;
            if (H32(a[0], a[1], a[2], 42) == H32(b[0], b[1], b[2], 42)) ++equal;
        }
        printf("rock detail H32 mirror, arg %d: %d equal in 1000\n", arg, equal);
        EXPECT_LT(equal, 10);
    }
}

TEST(Stack, RockDetailUV32MatchesInt64) {
    // The int32-safe q/r form must equal the int64 form over 200000 points.
    int mismatches = 0;
    for (int n = 0; n < 200000; ++n) {
        const int64_t X = (int64_t)(n % 997) * 20099 - 20000000 + (n % 250);
        const int64_t Y = (int64_t)(n % 733) * 27431 - 10000000 + (n % 250);
        int64_t u, v; UV32(X, Y, u, v);
        if (u != FloorDiv(X * 891 - Y * 454, 1000) || v != FloorDiv(Y * 891 + X * 454, 1000)) ++mismatches;
    }
    printf("rock detail UV32 vs int64: %d mismatches in 200000 points\n", mismatches);
    EXPECT_EQ(mismatches, 0);
}

TEST(Stack, RockDetailV2TimePerBrick) {
    // One thread, -O3: a brick is 16 x 16 x 16 = 4096 samples, 250 mm
    // apart, surface at z = 0 (samples -2000..1750). With the depth fade
    // (full to 1 m, zero from 2 m, 16049) samples at |depth| >= 2000 are
    // skipped. Print only: the pass line is the chunk-build table
    // (16093 step 4), not the old 0.4 ms brick line.
    const int reps = 200;
    volatile int sink = 0;
    // big/small say which sizes begin() fills; the brick is the band box
    // (|z| < 2000, the fade's range), so the grids cover exactly the samples.
    auto run = [&](auto sample, bool skip, bool big, bool small) {
        const auto t0 = std::chrono::steady_clock::now();
        for (int r = 0; r < reps; ++r) {
            Detail2Block ev;
            const int64_t ox = 20000000 + r * 1000, oy = -3000000 + r * 700;
            ev.begin(ox, ox + 4000, oy, oy + 4000, -2000, 2000, kGranite, big, small);
            if (!big && !small) ev.beds43.fill(ox, ox + 4000, oy, oy + 4000, -6000, 6000, 6000, 43, 1000);
            for (int z = -2000; z < 2000; z += 250)
                for (int y = 0; y < 4000; y += 250)
                    for (int x = 0; x < 4000; x += 250) {
                        if (skip && std::abs(z) >= 2000) continue;
                        sink += sample(ev, ox + x, oy + y, z);
                    }
        }
        const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        return ms / reps;
    };
    auto beds = [](Detail2Block& e, int64_t x, int64_t y, int64_t z) { return e.beds(32, x, y, z, e.shift(x, y)); };
    auto granite = [](Detail2Block& e, int64_t x, int64_t y, int64_t z) { return e.massive(x, y, z, 0); };
    auto broken = [](Detail2Block& e, int64_t x, int64_t y, int64_t z) { return e.massive(x, y, z, 1000); };
    auto mixed = [](Detail2Block& e, int64_t x, int64_t y, int64_t z) { return e.massive(x, y, z, 500); };
    const double bD = run(beds, true, false, false), bN = run(beds, false, false, false);
    const double gD = run(granite, true, true, false), gN = run(granite, false, true, false);
    const double kD = run(broken, true, false, true), kN = run(broken, false, false, true);
    const double mD = run(mixed, true, true, true), mN = run(mixed, false, true, true);
    printf("rock detail v2 time per brick (4096 samples): beds %.4f ms with skip / %.4f without (%.1f / %.1f ns/sample), granite %.4f / %.4f (%.1f / %.1f), broken %.4f / %.4f, mixed %.4f / %.4f\n",
        bD, bN, bD * 1e6 / 4096, bN * 1e6 / 4096, gD, gN, gD * 1e6 / 4096, gN * 1e6 / 4096, kD, kN, mD, mN);
    // Print only: the 0.4 ms brick line is superseded by the chunk-build
    // table (16093 step 4, 16123); the pass line there is a quarter of
    // today's chunk build, measured in the step-4 table.
}

} // namespace
#endif
