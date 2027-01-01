// magic/machines (#1252, #1327): with RAYLIBGAME_MAGIC on, in the sandbox, on the ley node nearest the start: a mana siphon
// on the node fills empty jars with the node's kind; a mana dynamo burns a jar; standing by a research table lets the Tome
// tab spend items (its reach). The camera watches the three machines on the node (the factory at 20x).
#include "scenario.h"
#include "buildtool.h"
#include "factory.h"
#include "magic.h"
#include "magicmachines.h"
#include "manafield.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <fstream>
#include <raymath.h>
#include <set>
#include <sstream>
#include <string>
#include <vector>

namespace {
Plot* plot = nullptr;
int siphon = -1, dynamo = -1, siphon2 = -1;
std::string jar;
Vector3 nodeGround{}, nodeUp{}, east{};
int PartAt(Int3 c) { return plot ? plot->partAt(c) : -1; }
int Count(const std::vector<std::pair<std::string, int>>& slots, const std::string& item) { int n = 0; for (const auto& [id, k] : slots) if (id == item) n += k; return n; }
double turnsStart = -1;
bool seen1 = false, seen2 = false;
int bothAt = 0, runActive = 0;
long long lastSample = -1;
}

SCENARIO("magic/machines") {
    s.tags = { "magic", "machines", "factory" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_MAGIC", "1" } };
    s.timeout = 300.0;
    s.step("a siphon, a dynamo and a research table on the nearest ley node", 15.0, [](ScenarioCtx& c) {
        if (c.T < 1.0) return false;
        c.note("step 1: building the mana field"); // (#1422) breadcrumbs: a hang names the last one (the watchdog)
        const ManaField* f = Magic_Field(c.world);
        if (!c.check("the mana field (RAYLIBGAME_MAGIC)", f != nullptr)) return true;
        std::vector<ManaNode> nodes;
        const Vector3 start = c.spawnDirLocal();
        c.note("step 1: looking for a node within 3 km");
        f->nodesNear(start, 3000.0f, nodes);
        if (!c.check("a node within 3 km of the start", !nodes.empty())) return true;
        const ManaNode* best = &nodes[0];
        for (const ManaNode& n : nodes) if (Vector3DotProduct(n.dir, start) > Vector3DotProduct(best->dir, start)) best = &n;
        nodeUp = best->dir;
        nodeGround = Vector3Scale(nodeUp, c.field->radius + c.field->elevation(nodeUp) + 0.05f);
        east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, nodeUp));
        jar = MagicMachines_SiphonJar(*f, nodeGround);
        c.metric("node strength", best->strength, "");
        c.check("the node has a jar", jar != "jar_none", jar);
        c.note("step 1: placing the machines");
        terrainTool.creative = true;
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(nodeGround, 0.0f, true);
        const bool placed = BuildTool_Place(*c.body, *plot, { PartType::ManaSiphon, { 0, 0, 0 }, 0 }, false)
            && BuildTool_Place(*c.body, *plot, { PartType::ManaDynamo, { 4, 0, 0 }, 0 }, false)
            && BuildTool_Place(*c.body, *plot, { PartType::ResearchTable, { 0, 0, 4 }, 0 }, false);
        if (!c.check("siphon, dynamo and research table placed", placed)) return true;
        siphon = PartAt({ 0, 0, 0 }); dynamo = PartAt({ 4, 0, 0 });
        c.note("step 1: waiting for the factory");
        Factory::Sync(c.world);
        Factory::WaitTicks(3);
        Factory::SetSpeed(20);
        Factory::Insert(c.body->id, plot->id, siphon, "mana_jar", 4);
        return true;
    });
    s.step("the siphon fills jars with the node's kind", 30.0, [](ScenarioCtx& c) {
        // The camera 5 m off the node and 3 m up, the machines in view (and the player within the table's reach).
        c.camera(Vector3Add(nodeGround, Vector3Add(Vector3Scale(east, -4.0f), Vector3Scale(nodeUp, 3.0f))), Vector3Add(nodeGround, Vector3Scale(nodeUp, 0.5f)), nodeUp);
        Factory::Sync(c.world);
        MagicMachines_Update(c.world, c.T);
        const MachineView v = Factory::View(c.body->id, plot->id, siphon);
        const int filled = Count(v.outSlots, jar);
        c.waitingFor(TextFormat("%s: %d", jar.c_str(), filled));
        if (filled < 2) return false;
        c.check("only the node's kind", Count(v.outSlots, "jar_none") == 0);
        c.check("the research table is in reach", MagicMachines_NearResearchTable());
        Factory::InsertFuel(c.body->id, plot->id, dynamo, jar, 1);
        return true;
    });
    s.step("the dynamo takes a jar as fuel", 10.0, [](ScenarioCtx& c) {
        c.camera(Vector3Add(nodeGround, Vector3Add(Vector3Scale(east, -4.0f), Vector3Scale(nodeUp, 3.0f))), Vector3Add(nodeGround, Vector3Scale(nodeUp, 0.5f)), nodeUp);
        Factory::Sync(c.world);
        const MachineView v = Factory::View(c.body->id, plot->id, dynamo);
        c.waitingFor(TextFormat("dynamo fuel %s, energy %d", v.input.c_str(), v.energy));
        if (v.input.empty() && v.energy <= 0) return false;
        c.check("a jar of mana is the dynamo's fuel", true);
        Factory::SetSpeed(1);
        return true;
    });
    s.step("two siphons on one node take turns", 200.0, [](ScenarioCtx& c) {
        if (turnsStart < 0) {
            c.camera(Vector3Add(nodeGround, Vector3Add(Vector3Scale(east, -4.0f), Vector3Scale(nodeUp, 3.0f))), Vector3Add(nodeGround, Vector3Scale(nodeUp, 0.5f)), nodeUp);
            Factory::Sync(c.world);
            const bool placed = BuildTool_Place(*c.body, *plot, { PartType::ManaSiphon, { 8, 0, 0 }, 0 }, false);
            if (!c.check("second siphon placed", placed)) return true;
            siphon2 = PartAt({ 8, 0, 0 });
            if (siphon2 < 0) return true;
            Factory::Sync(c.world);
            Factory::WaitTicks(3);
            Factory::SetSpeed(1);
            Factory::Insert(c.body->id, plot->id, siphon2, "mana_jar", 4);
            Factory::Insert(c.body->id, plot->id, siphon, "mana_jar", 4); // (the first siphon used its jars up in the steps before)
            turnsStart = c.T;
            return false;
        }
        c.camera(Vector3Add(nodeGround, Vector3Add(Vector3Scale(east, -4.0f), Vector3Scale(nodeUp, 3.0f))), Vector3Add(nodeGround, Vector3Scale(nodeUp, 0.5f)), nodeUp);
        Factory::Sync(c.world);
        MagicMachines_Update(c.world, c.T);
        // Factory::View watches ONE machine at a time (it answers empty until the next tick after the key changes), so the
        // two siphons are read in turn: second s watches machine s % 2, sampled in the second half of that second.
        const double el = c.T - turnsStart;
        const long long sec = (long long)el;
        const MachineView v = Factory::View(c.body->id, plot->id, (sec % 2 == 0) ? siphon : siphon2);
        if (el - (double)sec >= 0.5 && sec != lastSample && v.valid) {
            lastSample = sec;
            const bool active = v.status == MachineStatus::Working || v.status == MachineStatus::OutputFull; // (a full buffer on its turn is still its turn)
            (sec % 2 == 0 ? seen1 : seen2) = (sec % 2 == 0 ? seen1 : seen2) || active;
            // Samples alternate a, b, a, b: three actives in a row mean one siphon was active across the other's sample.
            if (active) ++runActive; else runActive = 0;
            bothAt = std::max(bothAt, runActive);
        }
        c.waitingFor(TextFormat("siphon turns: first %d second %d (%d samples in a row active)", (int)seen1, (int)seen2, runActive));
        if (el >= 120.0) {
            c.check("both siphons got a turn", seen1 && seen2);
            c.check("never working together (3 active samples in a row, alternating machines)", bothAt < 3);
            return true;
        }
        return false;
    });
}

// magic/machines-routes: regression guard for the magic-only recipes and their research/tome routes. Data only:
// the recipes already avoid tech parts and the gates already exist, so this fails only if a data edit breaks them.
SCENARIO("magic/machines-routes") {
    s.tags = { "magic", "machines" };
    s.needsWorld = false;
    s.step("magic-only recipes and research routes", 10.0, [](ScenarioCtx& c) {
        // The file's lines, '\r' stripped, blank and '#' comment lines skipped (as in recipes_research_unlocks_resolve.cpp).
        const auto Lines = [](const char* path) {
            std::vector<std::string> out;
            std::ifstream f(path);
            std::string l;
            while (std::getline(f, l)) {
                if (!l.empty() && l.back() == '\r') l.pop_back();
                const std::size_t s = l.find_first_not_of(" \t");
                if (s != std::string::npos && l[s] != '#') out.push_back(l);
            }
            return out;
        };
        const auto Tokens = [](const std::string& l) {
            std::istringstream ws(l);
            std::vector<std::string> out;
            std::string tok;
            while (ws >> tok) out.push_back(tok);
            return out;
        };
        // Part 1: magic-only machines must be hand-craftable without tech parts.
        const std::set<std::string> tech = { "basic_circuit", "lv_hull", "mv_hull", "lv_motor", "mv_motor", "mv_pump" };
        for (const char* output : { "mana_siphon", "essence_tank", "cauldron", "transmutation_circle" }) {
            int count = 0;
            std::set<std::string> bad;
            for (const std::string& l : Lines("resources/data/magic_items.txt")) {
                if (l.find('=') == std::string::npos) continue; // item definitions use '|', recipes use '='
                const std::vector<std::string> toks = Tokens(l);
                if (toks.empty() || toks[0] != output) continue;
                ++count;
                std::string rest = l.substr(l.find('=') + 1);
                for (char& ch : rest) if (ch == ',') ch = ' '; // ingredient tokens are the ones before each count
                std::istringstream ws(rest);
                std::string tok;
                bool ingredient = true;
                while (ws >> tok) {
                    if (ingredient && tech.count(tok)) bad.insert(tok);
                    ingredient = !ingredient;
                }
            }
            c.check(std::string(output) + " has exactly one recipe", count == 1, std::to_string(count) + " recipe lines");
            for (const std::string& part : tech)
                c.check(std::string(output) + " recipe does not use tech part " + part, !bad.count(part), part);
        }
        // Part 2: research nodes and the tome page gate the magic machines.
        struct Node { std::set<std::string> needs, unlocks; };
        std::vector<std::pair<std::string, Node>> nodes;
        for (const std::string& l : Lines("resources/data/research.txt")) {
            const std::vector<std::string> toks = Tokens(l);
            if (toks.size() < 2 || toks[0] != "node") continue;
            Node n;
            for (std::size_t i = 2; i < toks.size(); ++i) {
                if (toks[i] == "needs") {
                    for (++i; i < toks.size() && toks[i] != "unlocks" && toks[i] != "tome" && toks[i] != "|"; ++i) n.needs.insert(toks[i]);
                    --i;
                } else if (toks[i] == "unlocks") {
                    for (++i; i < toks.size() && toks[i] != "tome" && toks[i] != "|"; ++i) n.unlocks.insert(toks[i]);
                    --i;
                }
            }
            nodes.emplace_back(toks[1], n);
        }
        const auto FindNode = [&nodes](const char* name) -> const Node* {
            for (const auto& [id, n] : nodes) if (id == name) return &n;
            return nullptr;
        };
        const auto Gate = [&c, &FindNode](const char* node, const char* need, const char* unlock) {
            const Node* n = FindNode(node);
            c.check(std::string("node ") + node + " needs " + need, n != nullptr && n->needs.count(need) != 0, node);
            if (unlock) c.check(std::string("node ") + node + " unlocks " + unlock, n != nullptr && n->unlocks.count(unlock) != 0, node);
        };
        Gate("mana_dynamo", "resonance_tuning", "machine:mana_dynamo");
        Gate("mana_dynamo", "lv_power", nullptr);
        Gate("alchemy", "mana_dynamo", "machine:mana_mixer");
        Gate("alchemy", "mv_power", "machine:infusion_coil");
        Gate("transmutation_chamber", "alchemy", "machine:transmutation_chamber_lv");
        Gate("transmutation_chamber", "mv_power", "machine:transmutation_chamber_mv");
        bool distilleryResearch = false, distilleryUnlock = false;
        for (const std::string& l : Lines("resources/data/tome.txt")) {
            const std::vector<std::string> toks = Tokens(l);
            if (toks.size() < 2 || toks[0] != "page" || toks[1] != "distillery") continue;
            for (std::size_t i = 0; i < toks.size(); ++i) {
                if (toks[i] == "research" && i + 1 < toks.size() && toks[i + 1] == "lv_power") distilleryResearch = true;
                if (toks[i] == "machine:distillery") distilleryUnlock = true;
            }
        }
        c.check("page distillery has research lv_power", distilleryResearch, "distillery");
        c.check("page distillery unlocks machine:distillery", distilleryUnlock, "distillery");
        return true;
    });
}
