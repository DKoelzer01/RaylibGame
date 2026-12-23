// tmp (#2516): dry channel samples and standing water on mountain 85636's basin, on the game's own bake (RAYLIBGAME_RIVER_FLOOR).
#include "scenario.h"
#include "rivers.h"
#include "voxel.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <unordered_set>
#include <vector>

extern thread_local float gElevTrace[6];

namespace {
constexpr float kNone = PlanetField::kNoWater;
struct Seg { Vector3 a, b; float la, lb, ha, hb; };
const int kBasin[] = { 85636,85612,85611,85610,85587,85586,85567,85566,85530,85508,85467,85418,85417,85380,85348,85347,85346,85379,85378,85377,85376,85375,85374,85373,85345,85344,85343,85342,85341,85340,85339,85294,85293,85261,85260,85259,85258,85257,85219,85218,85189,85188,85187,85145,85144,85186,85185,85184,85183,85143,85142,85141,85140,85139,85182,85181,85217,85256,85096,85095,85054,85053,85019,85018,84991,84990,84989,84988,84960,84987,84959,84917,84880,84879,84878,84877,84916,84958,84957,84986,85017,85052,85094,85093,85092,85138,85180,85216,85255,85292,85337,85338,85371,85372,85416,85466,85507,85529,85565,85564,85585,85609,85635,85658,85657,85678,85677,85690,85705,85704,85729,85728,85751,85750,85773,85799,85827,85826,85825,85849,85848,84956,84955,84915,84914,84913,84876,84875,84855,84854,84836,84815,84814,84795,84775,84774,84756,84734,84733,84732,84731,84707,84678,84677,84676,84675,84674,84673,84672,84671,84670,84669,84668,84706,84705,84708,84679,84649,84650,84633,84615,84598,84577,84557,84530,84508,84482,84465,84451,84433,84434,84408,84390,84391,84372,84373,84350,84351,84352,84333,84334,84315,84300,84281,84261,84260,84248,84238,84237,84228,84218,84210,84209,84195,84194,84184,84177,84167,84168,84159,84148,84135,84136,84126,84105,84086,84064,84036,84035,84013,83997,83976,83957,83938,83937,83917,83895,83876,83875,83860,83844,83843,83842,83841,83817,83816,83790,83789,83767,83766,83765,83788,83787,83815,83814,83840,83747,83728,83729,83709,83696,83681,83661,83637,83600,83564,83542,83519,83482,83463,83419,83395,83394,83372,83371,83350,83349,83330,83310,83294,83277,83252,83232,83216,83217,83198,83215,83197,83181,83180,83179,83178,83196,83177,83195,83194,83214,83213,83212,83231,83251,83250,83276,83275,83274,83273,83272,83271,83270,83269,83268,83293,83309,83308,83329,83348,83370,83369,83393,83418,83417,83416,83462,83461,83481,83518,83517,83541,83563,83599,83598,83597,83636,83635,83634,83660,83659,83680,83679,83695,83708,83678,83658,83633,83632,83631,83596,83595,83594,83593,83562,83540,83539,83516,83515,83514,83513,83512,83511,83510,83509,83508,83507,83506,83505,83504,83538,83537,83561,83560,83480,83460,83459,83415,83392,83368,83347,83328,83307,83306,83292,83267,83266,83265,83249,83230,83211,83193,83176,83175,83158,83146,83159,83147,83132,83116,83099,83086,83073,83060,83050,83039,83040,83029,83018,83008,82991,82978,82968,82956,82955,82944,82929,82909,82895,82894,82893,82877,83115,83114,83113,83112,83111,83110,83097,83096,83098,83085,83084,83072,83071,83059,83049,83048,83038,83037,83028,83027,83017,83007,83006,83005,82990,82977,82967,82954,82953,82943,82942,82928,82908,82907,82892,82891,82876,82875,82862,82861,82853,82852,82842,82841,82840,82839,82826,82825,82824,82823,82797,82796,82795,82779,82778,82760,82759,83160,83148,83133,83117,83100,83087,83074,83075,83061,83051,83041,83030,83019,83020,83009,82992,82979,82969,82957,82946,82945,82930,82910,82897,82896,82878,82863,82854,82843,82827,82798,82780,82761,82743,82726,82727,82714,82703,82704,82705,82680,82681,84432,84431,84430,84429,84428,84427,84426,84425,84424,84450,84449,84448,84447,84446,84445,84444,84423,84422,84421,84407,84406,84405,84389,84371,84370,84349,84332,84331,84314,84313,84299,84856,84837,84817,84818,84798,84799,84777,84816,84797,84796,84776,84757,84735,84709,84680,84651,84634,84616,84599,84578 };
// Why a full-detail channel sample is dry (ground at or over the water): one cause each, in the order tested.
void Causes(const PlanetField& f, const std::vector<Seg>& segs) {
    const RiverNetwork* net = f.rivers();
    constexpr int K = 10;
    long far[3] = {};
    static const char* const name[K] = { "no water here", "dev rocks lift it", "dev fall shape/boulders", "pond or later step raises it",
        "lake shore step raises it", "freeboard bank raises it", "water below the link's own level (a lower reach's)", "not carved: at rim of the winning channel", "not carved: other", "the lake's level (lake margin, under the river)" };
    long n[3] = {}, dry[3] = {}, by[3][K] = {}, lakeDry[3] = {}, centre[3] = {}, shortLink[3] = {}, nShort[3] = {};
    std::vector<float> over[3], below[3];
    for (const Seg& g : segs) {
        const float len = Vector3Distance(g.a, g.b) * f.radius;
        if (len < 0.5f) continue;
        const float slope = (g.la - g.lb) / len;
        const int c = slope < 0.03f ? 0 : slope < 0.10f ? 1 : 2;
        const Vector3 along = Vector3Normalize(g.b - g.a);
        const int steps = std::max(1, (int)(len / 3.0f));
        for (int i = 0; i < steps; ++i) {
            const float u = (i + 0.5f) / steps;
            const Vector3 m = Vector3Normalize(Vector3Lerp(g.a, g.b, u));
            const Vector3 side = Vector3Normalize(Vector3CrossProduct(m, along));
            for (float off : { -0.5f, 0.0f, 0.5f }) {
                const Vector3 d = Vector3Normalize(m + side * (off * (g.ha + (g.hb - g.ha) * u) / f.radius));
                const float w = f.waterElevation(d, 1.0f);
                const RiverNetwork::Hit rh = net->nearest(d, 60.0f);
                const float h = f.elevation(d, 1.0f);
                float t[6];
                std::copy(gElevTrace, gElevTrace + 6, t);
                const float own = g.la + (g.lb - g.la) * u;
                ++n[c];
                nShort[c] += len < 3.0f;
                if (w != kNone && h < w) continue;
                ++dry[c];
                shortLink[c] += len < 3.0f;
                centre[c] += off == 0.0f;
                float lv = 0.0f, lo = 0.0f;
                lakeDry[c] += net->lakeAt(d, lv, lo) && lo < RiverNetwork::kLakeMargin;
                float fall = 0.0f;
                const bool inFall = false; (void)fall;
                int k;
                if (w == kNone) k = 0;
                else if (t[4] < w && t[5] >= w) k = inFall ? 2 : 1;
                else if (t[5] < w) k = 3;
                else if (t[3] < w) k = 4;
                else if (t[2] < w) k = 5;
                else if (w < own - 0.25f) k = net->lakeAt(d, lv, lo) && lo < RiverNetwork::kLakeMargin && std::fabs(w - lv) < 0.01f ? 9 : 6;
                else if (rh.found && rh.dist >= 0.8f * rh.halfWidth) k = 7;
                else k = 8;
                ++by[c][k];
                far[c] += w != kNone && own - w > 20.0f;
                if (w != kNone) { over[c].push_back(h - w); below[c].push_back(own - w); }
                if (k == 8 && by[c][k] <= 6)
                    printf("watergap: sample slope class %d: len %.1f off %.1f own %.2f water %.2f | natural %.2f uncarved %.2f carved %.2f freeboard %.2f lake %.2f shape %.2f final %.2f | hit dist %.2f half %.2f level %.2f\n",
                           c, len, off, own, w, t[0], t[1], t[2], t[3], t[4], t[5], h, rh.dist, rh.halfWidth, rh.level);
            }
        }
    }
    for (int c = 0; c < 3; ++c) {
        if (!n[c]) continue;
        auto q = [](std::vector<float>& v, double p) { if (v.empty()) return 0.0f; std::sort(v.begin(), v.end()); return v[(size_t)(p * (v.size() - 1))]; };
        const char* cls = c == 0 ? "<3%" : c == 1 ? "3-10%" : ">10%";
        printf("watergap: cause slope %s: n %ld, dry %ld (%.1f%%); of the dry: centre line %ld, in a lake %ld, on links under 3 m %ld (links under 3 m hold %ld samples); ground over water m p50 %.2f p90 %.2f; own level over water p50 %.2f p90 %.2f\n",
               cls, n[c], dry[c], 100.0 * dry[c] / n[c], centre[c], lakeDry[c], shortLink[c], nShort[c], q(over[c], 0.5), q(over[c], 0.9), q(below[c], 0.5), q(below[c], 0.9));
        printf("watergap: cause slope %s: dry with the water over 20 m under the link's own level: %ld\n", cls, far[c]);
        for (int k = 0; k < K; ++k)
            if (by[c][k]) printf("watergap: cause slope %s: %-48s %ld = %.1f%% of samples, %.0f%% of dry\n", cls, name[k], by[c][k], 100.0 * by[c][k] / n[c], 100.0 * by[c][k] / dry[c]);
    }
    fflush(stdout);
}


Vector3 LatLon(float latDeg, float lonDeg) {
    const float la = latDeg * DEG2RAD, lo = lonDeg * DEG2RAD;
    return { cosf(la) * cosf(lo), sinf(la), cosf(la) * sinf(lo) };
}

// Water standing over ground with an open edge (as world/devriver-water): a wet point over 1 m deep beside a dry one whose ground is over 1 m under it.
long Edges(const PlanetField& f, const char* name, Vector3 c, bool say) {
    const RiverNetwork* net = f.rivers();
    const Vector3 e = Vector3Normalize(Vector3CrossProduct(c, Vector3{ 0, 1, 0 })), no = Vector3CrossProduct(e, c);
    constexpr int N = 150;
    const float step = 4.0f;
    std::vector<float> w((2 * N + 1) * (2 * N + 1)), h(w.size());
    auto idx = [&](int i, int j) { return (size_t)(j + N) * (2 * N + 1) + (i + N); };
    auto dir = [&](int i, int j) { return Vector3Normalize(c + e * (i * step / f.radius) + no * (j * step / f.radius)); };
    for (int j = -N; j <= N; ++j)
        for (int i = -N; i <= N; ++i) {
            const Vector3 d = dir(i, j);
            w[idx(i, j)] = f.waterElevationMesh(d, 1.0f);
            h[idx(i, j)] = f.elevation(d, 1.0f);
        }
    long wet = 0, edge = 0, by[4] = {};
    float worst = 0.0f;
    for (int j = 1 - N; j < N; ++j)
        for (int i = 1 - N; i < N; ++i) {
            const float lv = w[idx(i, j)];
            if (lv == kNone || lv <= h[idx(i, j)]) continue;
            ++wet;
            float open = 0.0f;
            const int at[4][2] = { { i + 1, j }, { i - 1, j }, { i, j + 1 }, { i, j - 1 } };
            for (auto& a : at) { const size_t k = idx(a[0], a[1]); if (w[k] == kNone) open = std::max(open, lv - h[k]); }
            if (open <= 1.0f) continue;
            ++edge;
            worst = std::max(worst, open);
            const Vector3 d = dir(i, j);
            float l = 0.0f, lo = 0.0f;
            const RiverNetwork::Hit rh = net->nearest(d, 60.0f);
            int src = 3;
            if (net->lakeAt(d, l, lo) && lo < RiverNetwork::kLakeMargin) src = 0;
            else if (rh.found && rh.dist < rh.halfWidth * 1.05f) src = rh.slope > 0.03f ? 2 : 1;
            ++by[src];
        }
    if (say) printf("watergap: edges near %s: wet %ld, open edge >1 m %ld (worst %.1f m): lake %ld, river <3%% %ld, river >3%% %ld, other %ld\n", name, wet, edge, worst, by[0], by[1], by[2], by[3]);
    fflush(stdout);
    return edge;
}
} // namespace

SCENARIO("world/dry1512") {
    s.tags = { "scratch" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_LOAD_TIMEOUT_S", "20" } };
    s.timeout = 800.0;
    s.record = false;
    s.step("measure", 800.0, [](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        const RiverNetwork* net = f.rivers();
        if (!c.check("a river network", net != nullptr)) return true;
        const std::unordered_set<int> ids(std::begin(kBasin), std::end(kBasin));
        std::vector<Seg> segs;
        int i = 0;
        net->forEachLink([&](const RiverNetwork::Link& l) {
            if (ids.count(i++) && !l.inLake) segs.push_back({ Vector3Normalize(l.a), Vector3Normalize(l.b), l.la, l.lb, 0.5f * l.wa, 0.5f * l.wb });
        });
        double len = 0.0;
        for (const Seg& g : segs) len += Vector3Distance(g.a, g.b) * f.radius;
        printf("watergap: basin %zu links, %.0f m\n", segs.size(), len);
        Causes(f, segs);
        Edges(f, "eye-twothirds", LatLon(14.3023770f, 28.9693160f), true);
        Edges(f, "eye-fall", LatLon(14.6022635f, 28.1769435f), true);
        Edges(f, "eye-fall-step1", LatLon(14.5905390f, 27.9260870f), true);
        long total = 0;
        for (int k = 0; k < 16; ++k) total += Edges(f, "basin", segs[segs.size() * (2 * k + 1) / 32].a, false);
        printf("watergap: edges over 16 squares along the basin: %ld\n", total);
        fflush(stdout);
        return true;
    });
}
