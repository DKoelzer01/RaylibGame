// Settlement food chain (#3780): fields -> millstone -> the settlement's food stock, over the farming and factory APIs.
#include "settlementfood.h"
#include "settlements.h"
#include "farming.h"
#include "factory.h"
#include "gameui.h"
#include "hostserver.h" // (#5576) Host_SettlementSay
#include "menus.h"      // settings.showToasts
#include "inventory.h"
#include "net.h"
#include "netproto.h"
#include "plots.h"
#include "settlers.h"   // Settler_BasePlot
#include "voxel.h"
#include "worldtypes.h"
#include <algorithm>
#include <cmath>
#include <cstring>
#include <map>
#include <string>
#include <tuple>
#include <vector>

namespace {
constexpr double kActSeconds = 5.0;       // how often the mills are served
constexpr float kGroundSlack = 4.0f;      // GUESS (#3780): how far the ground may lie from the plot's height at its edge
constexpr int kBatchGrain = 2;            // one millstone recipe (machine_recipes.txt)
constexpr int kMillSlots = 4;             // a machine's input slots (factory.cpp kSlots)
constexpr float kCropSpacing = 0.5f;      // crops.txt's default, which grain has: farming refuses a closer sowing

struct Served {
    int grain = 0;
    double sinceDelivery = -1.0;          // seconds since a mill's flour arrived; < 0: never
    int seeds = 0;                        // grain seeds the harvests gave beyond the resowing
    int tookGrain = 0, tookSeeds = 0, tookFlour = 0; // taken since the player was last told
    double noticeWait = 0.0;              // seconds until the player may be told again
};
std::map<uint64_t, Served> gServed;       // body netId
// Millstones holding something a player put in by hand: (body netId, plot, part) -> seen empty at the last look.
std::map<std::tuple<uint64_t, uint32_t, int>, bool> gHand;
double gAccum = 0.0;

double DayLengthSeconds(const Planetoid& body) { // as settlements.cpp's
    const float spin = std::max({ std::fabs(body.spin.x), std::fabs(body.spin.y), std::fabs(body.spin.z) });
    return spin > 1e-6f ? 360.0 / (double)spin : 1200.0;
}

// Whether the crop at `p` can be sown again once it is harvested: farmland under it, no other crop too close.
bool CanResow(Planetoid& body, Vector3 p) {
    if (body.materialAt(p) != VoxelMaterial::Farmland) return false;
    std::vector<NetFarmField> near;
    Farm_FieldsNear(body, p, kCropSpacing - 0.001f, near);
    return near.size() == 1; // the crop itself
}

// Ripe grain inside the plot's bounds (its occupied cells seen from above): harvested into the pool and sown again.
void HarvestPlot(Planetoid& body, const Plot& plot, Served& s) {
    const Int3 cmin = plot.cellMin(), cmax = plot.cellMax();
    const Vector3 lo{ cmin.x * kCellSize, cmin.y * kCellSize, cmin.z * kCellSize };
    const Vector3 hi{ (cmax.x + 1) * kCellSize, (cmax.y + 1) * kCellSize, (cmax.z + 1) * kCellSize };
    std::vector<NetFarmField> fields;
    Farm_FieldsNear(body, plot.toBody(Vector3Scale(Vector3Add(lo, hi), 0.5f)), Vector3Distance(lo, hi) * 0.5f + kGroundSlack, fields);
    for (const NetFarmField& f : fields) {
        if (f.crop != "grain" || f.growth < 1.0f) continue;
        Inventory basket;
        const Vector3 p{ f.x, f.y, f.z };
        const Vector3 at = plot.toPlot(p);
        if (at.x < lo.x || at.x > hi.x || at.z < lo.z || at.z > hi.z) continue;
        if (!CanResow(body, p) || Farm_HarvestFor(basket, body, p) <= 0) continue;
        Farm_SowFor(basket, body, p, "grain_seeds");
        const int grain = basket.count("grain"), seeds = basket.count("grain_seeds"); // whatever the sowing left, so nothing harvested is dropped
        s.grain += grain;
        s.seeds += seeds;
        s.tookGrain += grain;
        s.tookSeeds += seeds;
    }
}

// A millstone with a hand's items in it is the player's until two looks in a row find it empty (an insert waits for the
// factory thread, so one empty look can be too early).
bool HandFed(const Factory::MachineKey& mill, uint64_t netId) {
    const auto it = gHand.find({ netId, std::get<1>(mill), std::get<2>(mill) });
    if (it == gHand.end()) return false;
    const std::vector<Factory::FluidSlots> slots = Factory::ReadFluids({ mill });
    const bool empty = slots[0].valid && slots[0].freeIn >= kMillSlots && slots[0].freeOut >= kMillSlots;
    if (empty && it->second) gHand.erase(it);
    else it->second = empty;
    return true;
}

void ServeBody(Scene& world, uint64_t netId, Served& s, double dt) {
    if (s.sinceDelivery >= 0.0) s.sinceDelivery += dt;
    Planetoid* body = Planetoid::findNet(netId);
    if (!body || !body->plots) return;
    const Plot* plot = Settler_BasePlot(*body);
    if (!plot) return;
    bool harvested = false;
    for (int i = 0; i < (int)plot->parts.size(); ++i) {
        if (plot->parts[i].type != PartType::Millstone) continue;
        if (!harvested) HarvestPlot(*body, *plot, s);
        harvested = true;
        if (HandFed({ body->id, plot->id, i }, netId)) continue;
        for (const auto& [item, count] : Factory::DrainOutputs(body->id, plot->id, i, "flour")) {
            if (item != "flour") continue;
            Settlements_AddFood(world, netId, count);
            s.tookFlour += count;
            s.sinceDelivery = 0.0;
        }
        if (s.grain < kBatchGrain) continue;
        // Only into a mill with every input slot empty: a batch still there (unturned or slow mill) or a conveyor's ore
        // keeps the pool. An empty slot takes the grain, so Insert has no leftover to hand to the local player.
        const std::vector<Factory::FluidSlots> slots = Factory::ReadFluids({ { body->id, plot->id, i } });
        if (!slots[0].valid || slots[0].freeIn < kMillSlots) continue;
        s.grain -= kBatchGrain;
        Factory::Insert(body->id, plot->id, i, "grain", kBatchGrain);
    }
}

// Tells the player what was taken since the last time, at most once a day. The totals stay until the toast can be shown.
void Notice(uint64_t netId, Served& s) {
    const Planetoid* body = Planetoid::findNet(netId);
    // (a host whose toasts are turned off still tells its joined players, #5576)
    if (!body || s.noticeWait > 0.0 || s.tookGrain + s.tookSeeds + s.tookFlour == 0 || !(GameUI_ToastReady() || (!settings.showToasts && Host_Listening()))) return;
    std::string text = "Your settlers took ";
    if (s.tookGrain + s.tookSeeds > 0) text += std::to_string(s.tookGrain) + " grain and " + std::to_string(s.tookSeeds) + " seeds from your field";
    if (s.tookGrain + s.tookSeeds > 0 && s.tookFlour > 0) text += ", ";
    if (s.tookFlour > 0) text += std::to_string(s.tookFlour) + " flour from your mill";
    GameUI_Toast(text.c_str());
    Host_SettlementSay(*body, text); // (#5576)
    s.tookGrain = s.tookSeeds = s.tookFlour = 0;
    s.noticeWait = DayLengthSeconds(*body);
}
}

void SettlementFood_Serve(uint64_t body) { gServed[body]; }

void SettlementFood_HandInsert(uint64_t factoryBody, uint32_t plot, int part) {
    Planetoid* body = Planetoid::find(factoryBody);
    if (!body || !body->netId || !body->plots) return;
    const Plot* p = body->plots->byId(plot);
    if (!p || part < 0 || part >= (int)p->parts.size() || p->parts[part].type != PartType::Millstone) return;
    gHand[{ body->netId, plot, part }] = false;
}

void SettlementFood_MovePlot(uint64_t fromBody, uint32_t fromPlot, uint64_t toBody, uint32_t toPlot, const std::vector<int>* only) {
    std::vector<int> parts;
    auto it = gHand.lower_bound({ fromBody, fromPlot, 0 });
    while (it != gHand.end() && std::get<0>(it->first) == fromBody && std::get<1>(it->first) == fromPlot) {
        if (only && std::find(only->begin(), only->end(), std::get<2>(it->first)) == only->end()) { ++it; continue; }
        parts.push_back(std::get<2>(it->first));
        it = gHand.erase(it);
    }
    for (const int part : parts) gHand[{ toBody, toPlot, part }] = false;
}

void SettlementFood_Notify() {
    for (auto& [netId, s] : gServed) Notice(netId, s); // a shown toast makes the next body's wait its turn
}

void SettlementFood_Tick(Scene& world, double dt) {
    if (gNetRole == NetRole::Client) return;
    gAccum += dt;
    if (gAccum < kActSeconds) return;
    const double step = gAccum;
    gAccum = 0.0;
    for (auto& [netId, s] : gServed) {
        ServeBody(world, netId, s, step);
        s.noticeWait = std::max(0.0, s.noticeWait - step);
    }
}

SettlementFedBy SettlementFood_FedBy(uint64_t body) {
    const auto it = gServed.find(body);
    if (it == gServed.end() || it->second.sinceDelivery < 0.0) return SettlementFedBy::None;
    const Planetoid* b = Planetoid::findNet(body);
    return b && it->second.sinceDelivery <= DayLengthSeconds(*b) ? SettlementFedBy::Mill : SettlementFedBy::None;
}

int SettlementFood_Grain(uint64_t body) { const auto it = gServed.find(body); return it == gServed.end() ? 0 : it->second.grain; }

int SettlementFood_Seeds(uint64_t body) { const auto it = gServed.find(body); return it == gServed.end() ? 0 : it->second.seeds; }

void SettlementFood_Reset() { gServed.clear(); gHand.clear(); gAccum = 0.0; }

void SettlementFood_Save(FILE* f) {
    for (const auto& [netId, s] : gServed)
        fprintf(f, "settlefood %llu %d %.1f %d %d %d %d %.1f\n", (unsigned long long)netId, s.grain, s.sinceDelivery, s.seeds, s.tookGrain, s.tookSeeds, s.tookFlour, s.noticeWait);
    for (const auto& [key, empty] : gHand) fprintf(f, "settlehand %llu %u %d\n", (unsigned long long)std::get<0>(key), std::get<1>(key), std::get<2>(key));
}

bool SettlementFood_LoadLine(FILE* f, const char* tok) {
    const bool hand = strcmp(tok, "settlehand") == 0;
    if (!hand && strcmp(tok, "settlefood") != 0) return false;
    char rest[160];
    if (!fgets(rest, sizeof rest, f)) return true;
    unsigned long long netId = 0;
    if (hand) {
        unsigned plot = 0;
        int part = 0;
        if (sscanf(rest, "%llu %u %d", &netId, &plot, &part) == 3 && part >= 0) gHand[{ netId, plot, part }] = false;
        return true;
    }
    int grain = 0, seeds = 0, tookGrain = 0, tookSeeds = 0, tookFlour = 0;
    double since = -1.0, wait = 0.0;
    const int n = sscanf(rest, "%llu %d %lf %d %d %d %d %lf", &netId, &grain, &since, &seeds, &tookGrain, &tookSeeds, &tookFlour, &wait);
    if (n < 4 || grain < 0 || seeds < 0) return true; // malformed: nothing committed
    Served& s = gServed[netId];
    s = Served{};
    s.grain = grain;
    s.sinceDelivery = since;
    s.seeds = seeds;
    s.tookGrain = tookGrain;
    s.tookSeeds = tookSeeds;
    s.tookFlour = tookFlour;
    s.noticeWait = wait;
    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "unit_helpers.h"

TEST(SettlementFood, SaveLoadRoundTripAndMalformedLine) {
    SettlementFood_Reset();
    FILE* f = UnitTest::ScratchFile();
    ASSERT_NE(f, nullptr);
    fputs("settlefood 55 7 12.5 4\nsettlefood 56 -1 0 0\nsettlefood 57 3 1.0\n", f);
    rewind(f);
    char tok[64];
    while (fscanf(f, " %63s", tok) == 1) EXPECT_TRUE(SettlementFood_LoadLine(f, tok)) << tok;
    fclose(f);
    EXPECT_EQ(SettlementFood_Grain(55), 7);
    EXPECT_EQ(SettlementFood_Seeds(55), 4);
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
    EXPECT_EQ(SettlementFood_Seeds(55), 4);
    EXPECT_EQ(SettlementFood_FedBy(999), SettlementFedBy::None);
    SettlementFood_Reset();
}

TEST(SettlementFood, HandFedMillsAndTheNoticeTotalsAreSaved) {
    SettlementFood_Reset();
    FILE* f = UnitTest::ScratchFile();
    ASSERT_NE(f, nullptr);
    const std::string lines = "settlefood 55 7 12.5 4 3 2 6 800.0\nsettlehand 55 2 9\n";
    fputs(lines.c_str(), f);
    rewind(f);
    char tok[64];
    while (fscanf(f, " %63s", tok) == 1) EXPECT_TRUE(SettlementFood_LoadLine(f, tok)) << tok;
    fclose(f);
    FILE* g = UnitTest::ScratchFile();
    ASSERT_NE(g, nullptr);
    SettlementFood_Save(g);
    rewind(g);
    char buf[256] = {};
    const size_t n = fread(buf, 1, sizeof buf - 1, g);
    fclose(g);
    EXPECT_EQ(std::string(buf, n), lines);
    SettlementFood_Reset();
}

TEST(SettlementFood, HandMarksMoveWithTheirPlot) {
    SettlementFood_Reset();
    FILE* f = UnitTest::ScratchFile();
    ASSERT_NE(f, nullptr);
    fputs("settlehand 55 2 9\nsettlehand 55 3 1\n", f);
    rewind(f);
    char tok[64];
    while (fscanf(f, " %63s", tok) == 1) EXPECT_TRUE(SettlementFood_LoadLine(f, tok)) << tok;
    fclose(f);
    SettlementFood_MovePlot(55, 2, 77, 1);
    FILE* g = UnitTest::ScratchFile();
    ASSERT_NE(g, nullptr);
    SettlementFood_Save(g);
    rewind(g);
    char buf[256] = {};
    const size_t n = fread(buf, 1, sizeof buf - 1, g);
    fclose(g);
    EXPECT_EQ(std::string(buf, n), "settlehand 55 3 1\nsettlehand 77 1 9\n");
    const std::vector<int> only{ 4 }; // (#4326) a part that is not named stays
    SettlementFood_MovePlot(55, 3, 88, 1, &only);
    FILE* h = UnitTest::ScratchFile();
    ASSERT_NE(h, nullptr);
    SettlementFood_Save(h);
    rewind(h);
    char kept[256] = {};
    const size_t m = fread(kept, 1, sizeof kept - 1, h);
    fclose(h);
    EXPECT_EQ(std::string(kept, m), "settlehand 55 3 1\nsettlehand 77 1 9\n");
    SettlementFood_Reset();
}
#endif
