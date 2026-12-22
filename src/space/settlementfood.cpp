// Settlement food chain (#3780): fields -> millstone -> the settlement's food stock, over the farming and factory APIs.
#include "settlementfood.h"
#include "settlements.h"
#include "farming.h"
#include "factory.h"
#include "inventory.h"
#include "net.h"
#include "netproto.h"
#include "plots.h"
#include "worldtypes.h"
#include <algorithm>
#include <cmath>
#include <cstring>
#include <map>
#include <utility>
#include <vector>

namespace {
constexpr double kActSeconds = 5.0;       // how often the mills are served
constexpr float kFieldReach = 30.0f;      // GUESS (#3780): crops this close to a millstone are the settlement's
constexpr int kBatchGrain = 2;            // one millstone recipe (machine_recipes.txt)

struct Served {
    int grain = 0;
    double sinceDelivery = -1.0;          // seconds since a mill's flour arrived; < 0: never
    // One batch in flight per mill (plot id, part) -> seconds since it went in. Not saved.
    std::map<std::pair<uint32_t, int>, double> inFlight;
};
std::map<uint64_t, Served> gServed;       // body netId
double gAccum = 0.0;

double DayLengthSeconds(const Planetoid& body) { // as settlements.cpp's
    const float spin = std::max({ std::fabs(body.spin.x), std::fabs(body.spin.y), std::fabs(body.spin.z) });
    return spin > 1e-6f ? 360.0 / (double)spin : 1200.0;
}

// Ripe grain within reach of `at` (body-local): harvested into the pool and sown again.
void HarvestNear(Planetoid& body, Vector3 at, Served& s) {
    std::vector<NetFarmField> fields;
    Farm_FieldsNear(body, at, kFieldReach, fields);
    for (const NetFarmField& f : fields) {
        if (f.crop != "grain" || f.growth < 1.0f) continue;
        Inventory basket;
        const Vector3 p{ f.x, f.y, f.z };
        if (Farm_HarvestFor(basket, body, p) <= 0) continue;
        Farm_SowFor(basket, body, p, "grain_seeds");
        s.grain += basket.count("grain");
    }
}

void ServeBody(Scene& world, uint64_t netId, Served& s, double dt) {
    if (s.sinceDelivery >= 0.0) s.sinceDelivery += dt;
    Planetoid* body = Planetoid::findNet(netId);
    if (!body || !body->plots) return;
    const double day = DayLengthSeconds(*body);
    for (const auto& plot : body->plots->plots) {
        for (int i = 0; i < (int)plot->parts.size(); ++i) {
            const Part& part = plot->parts[i];
            if (part.type != PartType::Millstone) continue;
            const Int3 o = part.origin;
            HarvestNear(*body, plot->toBody({ o.x * 0.5f, o.y * 0.5f, o.z * 0.5f }), s);
            const std::pair<uint32_t, int> mill{ plot->id, i };
            for (const auto& [item, count] : Factory::DrainOutputs(body->id, plot->id, i, "flour")) {
                if (item != "flour") continue;
                Settlements_AddFood(world, netId, count);
                s.sinceDelivery = 0.0;
                s.inFlight.erase(mill);
            }
            // A batch that never came out (a mill left unturned, or busy with something else) is given up after a day.
            const auto it = s.inFlight.find(mill);
            if (it != s.inFlight.end() && (it->second += dt) < day) continue;
            if (s.grain < kBatchGrain) continue;
            s.grain -= kBatchGrain;
            Factory::Insert(body->id, plot->id, i, "grain", kBatchGrain);
            s.inFlight[mill] = 0.0;
        }
    }
}
}

void SettlementFood_Serve(uint64_t body) { gServed[body]; }

void SettlementFood_Tick(Scene& world, double dt) {
    if (gNetRole == NetRole::Client) return;
    gAccum += dt;
    if (gAccum < kActSeconds) return;
    const double step = gAccum;
    gAccum = 0.0;
    for (auto& [netId, s] : gServed) ServeBody(world, netId, s, step);
}

SettlementFedBy SettlementFood_FedBy(uint64_t body) {
    const auto it = gServed.find(body);
    if (it == gServed.end() || it->second.sinceDelivery < 0.0) return SettlementFedBy::None;
    const Planetoid* b = Planetoid::findNet(body);
    return b && it->second.sinceDelivery <= DayLengthSeconds(*b) ? SettlementFedBy::Mill : SettlementFedBy::None;
}

int SettlementFood_Grain(uint64_t body) { const auto it = gServed.find(body); return it == gServed.end() ? 0 : it->second.grain; }

void SettlementFood_Reset() { gServed.clear(); gAccum = 0.0; }

void SettlementFood_Save(FILE* f) {
    for (const auto& [netId, s] : gServed) fprintf(f, "settlefood %llu %d %.1f\n", (unsigned long long)netId, s.grain, s.sinceDelivery);
}

bool SettlementFood_LoadLine(FILE* f, const char* tok) {
    if (strcmp(tok, "settlefood") != 0) return false;
    char rest[128];
    if (!fgets(rest, sizeof rest, f)) return true;
    unsigned long long netId = 0;
    int grain = 0;
    double since = -1.0;
    if (sscanf(rest, "%llu %d %lf", &netId, &grain, &since) != 3 || grain < 0) return true; // malformed: nothing committed
    Served& s = gServed[netId];
    s = Served{};
    s.grain = grain;
    s.sinceDelivery = since;
    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "unit_helpers.h"

TEST(SettlementFood, SaveLoadRoundTripAndMalformedLine) {
    SettlementFood_Reset();
    FILE* f = UnitTest::ScratchFile();
    ASSERT_NE(f, nullptr);
    fputs("settlefood 55 7 12.5\nsettlefood 56 -1 0\nsettlefood 57 3\n", f);
    rewind(f);
    char tok[64];
    while (fscanf(f, " %63s", tok) == 1) EXPECT_TRUE(SettlementFood_LoadLine(f, tok)) << tok;
    fclose(f);
    EXPECT_EQ(SettlementFood_Grain(55), 7);
    EXPECT_EQ(SettlementFood_Grain(56), 0);
    EXPECT_EQ(SettlementFood_Grain(57), 0);

    FILE* g = UnitTest::ScratchFile();
    ASSERT_NE(g, nullptr);
    SettlementFood_Save(g);
    rewind(g);
    SettlementFood_Reset();
    EXPECT_EQ(SettlementFood_Grain(55), 0);
    int lines = 0;
    while (fscanf(g, " %63s", tok) == 1) { EXPECT_TRUE(SettlementFood_LoadLine(g, tok)) << tok; ++lines; }
    fclose(g);
    EXPECT_EQ(lines, 1); // the malformed lines made no record
    EXPECT_EQ(SettlementFood_Grain(55), 7);
    EXPECT_EQ(SettlementFood_FedBy(999), SettlementFedBy::None);
    SettlementFood_Reset();
}
#endif
