#include "researchlabs.h"
#include "claims.h"
#include "factory.h"
#include "gameui.h"
#include "net.h"
#include "plots.h"
#include "research.h"
#include "researchtab.h"
#include "researchgate.h"
#include "world.h"

#include <raylib.h>
#include <cstdlib>
#include <map>
#include <string>

namespace {
double nextAt = 0.0;
int unitsCounted = 0;
std::map<const Plot*, double> engineTurned; // (#1271 L6b-3) when a steam engine on a lab's plot last turned (it stops the moment its lab runs out of work)
int LabTier(PartType t) { return t == PartType::SteamLab ? 3 : t == PartType::LvLab ? 4 : t == PartType::MvLab ? 5 : t == PartType::HvLab ? 7 : 0; }
}

int ResearchLabs_OwnerTeam(const std::string& body, Vector3 local, int fallback) {
    const Claim* c = Claims_At(body, local);
    return c ? c->team : fallback;
}

int ResearchLabs_Update(Scene& world, double now, bool force) {
    if (gNetRole == NetRole::Client) return 0;            // (the server's: synced in a later step)
    if (nextAt - now > 1.0) { nextAt = now; engineTurned.clear(); } // (the sim clock went back: a new world or a load)
    if (!force && now < nextAt) return 0;
    nextAt = now + 0.5;
    int hostTeam = 0;                                      // the host's own team (made on first need: a team of one in single player)
    int added = 0;
    for (auto& o : world.objects) {
        Planetoid* body = dynamic_cast<Planetoid*>(o.get());
        if (!body || !body->plots) continue;
        for (auto& plot : body->plots->plots) {
            for (size_t i = 0; i < plot->parts.size(); ++i) {
                const int maxTier = LabTier(plot->parts[i].type);
                if (!maxTier) continue;
                if (!hostTeam) hostTeam = ResearchTab_Team();
                const Vector3 at = plot->toBody({ (plot->parts[i].origin.x + 1) * kCellSize, (plot->parts[i].origin.y + 1) * kCellSize, (plot->parts[i].origin.z + 1) * kCellSize });
                const int team = ResearchLabs_OwnerTeam(body->name, at, hostTeam); // the lab works for the team that claims its plot
                ResearchState* st = &Research_Team(team);
                if (plot->parts[i].type == PartType::SteamLab)
                    for (int e = 0; e < (int)plot->parts.size(); ++e)
                        if (plot->parts[e].type == PartType::SteamEngine && Factory::RotationAt(body->id, plot->id, e).rpm != 0.0f) { engineTurned[plot.get()] = now; break; }
                // Steer it: the recipe of the first queued node it can run, else an output nothing makes (it idles).
                const ResearchNode* head = Research_HeadFor(*st, maxTier);
                Factory::SetVariant(body->id, plot->id, (int)i, head ? "research_t" + std::to_string(head->tier) : std::string("research_none"));
                // Collect: its units, onto the queued node of their tier.
                for (const auto& [item, count] : Factory::DrainOutputs(body->id, plot->id, (int)i, "research_t")) {
                    const int tier = atoi(item.c_str() + 10);
                    added += count;
                    for (const std::string& name : Research_AddUnits(*st, tier, count)) {
                        GameUI_Toast(TextFormat("Research done: %s", name.c_str()));
                        // (#1271 L6b-2) tier 3's working build: a steam lab, on a plot whose steam engine turns, completed a node
                        // (turning within the last 5 s: the engine stops as the last unit finishes)
                        if (plot->parts[i].type == PartType::SteamLab) if (auto it = engineTurned.find(plot.get()); it != engineTurned.end() && now - it->second < 5.0) {
                            ResearchGate_SelectTeam(team); // (#3554) the lab's team's milestone, not the host's
                            ResearchGate_MarkBuild("lab_node");
                            ResearchGate_SelectTeam(0);
                        }
                    }
                }
            }
        }
    }
    unitsCounted += added;
    return added;
}

void ResearchInsight_Local(double units) {
    if (gNetRole == NetRole::Client) return; // (the server's)
    for (const std::string& name : Research_AddInsight(Research_Team(ResearchTab_Team()), units)) GameUI_Toast(TextFormat("Research done: %s", name.c_str()));
}

int ResearchLabs_UnitsCounted() { return unitsCounted; }
void ResearchLabs_Reset() { nextAt = 0.0; unitsCounted = 0; }

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
TEST(ResearchLabs, AClaimedLabWorksForTheClaimsTeam) { Claims_Reset(); const Vector3 c{ 0, 1000, 0 }; EXPECT_EQ(ResearchLabs_OwnerTeam("Terra", c, 7), 7); std::string why; ASSERT_NE(Claims_Make(3, 99, "Terra", c, 50.0f, 1, why), 0u); EXPECT_EQ(ResearchLabs_OwnerTeam("Terra", Vector3{ 10, 1000, 0 }, 7), 3); EXPECT_EQ(ResearchLabs_OwnerTeam("Terra", Vector3{ 500, 1000, 0 }, 7), 7); EXPECT_EQ(ResearchLabs_OwnerTeam("Luna", Vector3{ 10, 1000, 0 }, 7), 7); Claims_Reset(); }
#endif // RAYLIBGAME_UNIT_TESTS
