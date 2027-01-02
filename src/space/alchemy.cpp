#include "alchemy.h"

#include "machineact.h" // (#1400) a joined client asks the host to pour
#include "plots.h"
#include "tome.h"
#include "mana.h"
#include "transmute.h"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <set>
#include <sstream>

namespace {
AlchemySettings settings;
std::vector<EssenceLook> looks;
std::vector<PotionDef> potions;

std::string Trim(const std::string& s) {
    const size_t a = s.find_first_not_of(" \t\r\n");
    if (a == std::string::npos) return "";
    return s.substr(a, s.find_last_not_of(" \t\r\n") - a + 1);
}
std::vector<std::string> Fields(const std::string& line) {
    std::vector<std::string> out;
    std::istringstream fs(line);
    for (std::string f; std::getline(fs, f, '|');) out.push_back(Trim(f));
    return out;
}
bool StartsWith(const std::string& s, const char* p) { return s.rfind(p, 0) == 0; }
}

bool Alchemy_LoadText(const std::string& text, std::string& error) {
    AlchemySettings outS;
    std::vector<EssenceLook> outL;
    std::vector<PotionDef> outP;
    std::istringstream in(text);
    int lineNo = 0;
    auto fail = [&](const std::string& why) { error = "alchemy.txt line " + std::to_string(lineNo) + ": " + why; return false; };
    auto knownAspect = [](const std::string& a) { return Aspects_Find(a) != nullptr; };
    for (std::string line; std::getline(in, line);) {
        ++lineNo;
        line = Trim(line);
        if (line.empty() || line[0] == '#') continue;
        if (StartsWith(line, "set ")) {
            std::istringstream ss(line.substr(4));
            std::string name; double v = 0.0;
            if (!(ss >> name >> v)) return fail("'set <name> <value>'");
            if (name == "tank_measures") outS.tankMeasures = (int)v;
            else if (name == "pipe_measures") outS.pipeMeasures = (int)v;
            else if (name == "feed_measures") outS.feedMeasures = (int)v;
            else if (name == "jar_measures") outS.jarMeasures = (int)v;
            else if (name == "spill_m3") outS.spillM3 = (float)v;
            else if (name == "fizzle_seconds") outS.fizzleSeconds = (float)v;
            else if (name == "distill_ticks") outS.distillTicks = (int)v;
            else if (name == "distill_eu") outS.distillEu = (int)v;
            else if (name == "brew_ticks") outS.brewTicks = (int)v;
            else return fail("unknown setting '" + name + "'");
            if (v <= 0.0) return fail("'" + name + "' must be above 0");
            continue;
        }
        const auto f = Fields(line);
        if (StartsWith(f[0], "essence ")) {
            EssenceLook l;
            l.aspect = Trim(f[0].substr(8));
            if (!knownAspect(l.aspect)) return fail("unknown aspect '" + l.aspect + "'");
            for (const EssenceLook& o : outL) if (o.aspect == l.aspect) return fail("essence '" + l.aspect + "' twice");
            for (size_t k = 1; k < f.size(); ++k) {
                if (StartsWith(f[k], "glow ")) l.glow = std::clamp((float)atof(f[k].c_str() + 5), 0.0f, 1.0f);
                else if (StartsWith(f[k], "text ")) l.text = Trim(f[k].substr(5));
                else return fail("unknown field '" + f[k] + "'");
            }
            outL.push_back(l);
        } else if (StartsWith(f[0], "potion ")) {
            if (f.size() < 2) return fail("a potion needs a name");
            PotionDef p;
            p.id = Trim(f[0].substr(7));
            p.name = f[1];
            if (p.id.empty() || p.id.find_first_of(" \t") != std::string::npos) return fail("bad potion id '" + p.id + "'");
            for (const PotionDef& o : outP) if (o.id == p.id) return fail("potion '" + p.id + "' twice");
            bool hasEffect = false;
            for (size_t k = 2; k < f.size(); ++k) {
                const std::string& fk = f[k];
                if (StartsWith(fk, "brew ")) {
                    std::istringstream ps(fk.substr(5));
                    for (std::string part; std::getline(ps, part, ',');) {
                        std::istringstream ws(part);
                        std::string a; int n = 0;
                        if (!(ws >> a >> n) || n <= 0) return fail("'" + Trim(part) + "' is not '<aspect> <n>'");
                        if (!knownAspect(a)) return fail("unknown aspect '" + a + "'");
                        for (const auto& b : p.brew) if (b.first == a) return fail("aspect '" + a + "' twice in a brew");
                        p.brew.push_back({ a, n });
                    }
                } else if (StartsWith(fk, "makes ")) p.makes = atoi(fk.c_str() + 6);
                else if (StartsWith(fk, "effect ")) {
                    std::istringstream es(fk.substr(7));
                    std::string kind; float amount = 0.0f;
                    es >> kind; es >> amount;
                    if (kind == "heal") p.effect = PotionEffect::Heal;
                    else if (kind == "night_vision") p.effect = PotionEffect::NightVision;
                    else if (kind == "water_breathing") p.effect = PotionEffect::WaterBreathing;
                    else if (kind == "cold_resist") p.effect = PotionEffect::ColdResist;
                    else if (kind == "mining_haste") p.effect = PotionEffect::MiningHaste;
                    else if (kind == "cleanse_burden") p.effect = PotionEffect::CleanseBurden;
                    else if (kind == "heat_resist") p.effect = PotionEffect::HeatResist;
                    else if (kind == "gas_filter") p.effect = PotionEffect::GasFilter;
                    else if (kind == "vacuum_seal") p.effect = PotionEffect::VacuumSeal;
                    else return fail("unknown effect '" + kind + "'");
                    p.amount = amount;
                    hasEffect = true;
                } else if (StartsWith(fk, "seconds ")) p.seconds = (float)atof(fk.c_str() + 8);
                else if (StartsWith(fk, "colour ")) p.colour = (unsigned)strtoul(fk.c_str() + 7, nullptr, 16);
                else if (fk == "once_a_day") p.onceADay = true;
                else if (StartsWith(fk, "text ")) p.text = Trim(fk.substr(5));
                else return fail("unknown field '" + fk + "'");
            }
            if (p.brew.empty() || p.brew.size() > 2) return fail("potion '" + p.id + "' needs one or two essences");
            if (!hasEffect) return fail("potion '" + p.id + "' has no effect");
            if (p.makes < 1 || p.makes > 8) return fail("potion '" + p.id + "' makes 1-8");
            const bool timed = p.effect == PotionEffect::NightVision || p.effect == PotionEffect::WaterBreathing ||
                               p.effect == PotionEffect::ColdResist || p.effect == PotionEffect::MiningHaste ||
                               p.effect == PotionEffect::HeatResist || p.effect == PotionEffect::GasFilter || p.effect == PotionEffect::VacuumSeal;
            if (timed && p.seconds <= 0.0f) return fail("potion '" + p.id + "' lasts no time");
            if (!timed && p.amount <= 0.0f) return fail("potion '" + p.id + "' needs an amount");
            if (p.effect == PotionEffect::HeatResist && p.amount != 1.0f && p.amount != 2.0f) return fail("potion '" + p.id + "' needs a heat rating of 1 or 2");
            outP.push_back(p);
        } else return fail("not a set, essence or potion line");
    }
    if (outS.feedMeasures > outS.tankMeasures) { error = "alchemy.txt: feed_measures above tank_measures"; return false; }
    if (outS.jarMeasures < 1 || outS.jarMeasures > outS.tankMeasures) { error = "alchemy.txt: jar_measures must be 1 .. tank_measures"; return false; }
    settings = outS;
    looks = std::move(outL);
    potions = std::move(outP);
    return true;
}

bool Alchemy_Load(const char* path) {
    std::ifstream f(path);
    if (!f) { printf("alchemy: cannot read %s\n", path); return false; }
    std::stringstream ss; ss << f.rdbuf();
    std::string error;
    if (!Alchemy_LoadText(ss.str(), error)) { printf("alchemy: %s\n", error.c_str()); return false; }
    return true;
}

const AlchemySettings& Alchemy_Settings() { return settings; }
const std::vector<EssenceLook>& Alchemy_Looks() { return looks; }
const EssenceLook* Alchemy_Look(const std::string& aspect) { for (const EssenceLook& l : looks) if (l.aspect == aspect) return &l; return nullptr; }
const std::vector<PotionDef>& Alchemy_Potions() { return potions; }
const PotionDef* Alchemy_PotionOfItem(const std::string& item) {
    if (!StartsWith(item, "potion_")) return nullptr;
    for (const PotionDef& p : potions) if (item.compare(7, std::string::npos, p.id) == 0) return &p;
    return nullptr;
}
std::string Alchemy_AspectOfItem(const std::string& item) {
    std::string a;
    if (StartsWith(item, "essence_")) a = item.substr(8);
    else if (StartsWith(item, "phial_")) a = item.substr(6);
    return Aspects_Find(a) ? a : std::string();
}
std::string Alchemy_AspectOfJar(const std::string& item) {
    std::string a;
    if (StartsWith(item, "jar_")) a = item.substr(4);
    return Aspects_Find(a) ? a : std::string();
}

std::string Alchemy_ItemsText() {
    std::string out;
    char buf[512];
    for (const AspectDef& a : Aspects_All()) {
        const int r = (a.colour >> 16) & 255, g = (a.colour >> 8) & 255, b = a.colour & 255;
        const EssenceLook* l = Alchemy_Look(a.id);
        const std::string use = l && !l->text.empty() ? " " + l->text : std::string();
        snprintf(buf, sizeof buf, "%s | %s essence | 999 | %d,%d,%d | %s essence (%s), held in a tank, a phial or a pipe run. Spilled, it fizzles.%s\n",
                 Alchemy_EssenceItem(a.id).c_str(), a.name.c_str(), r, g, b, a.name.c_str(), a.latin.c_str(), use.c_str());
        out += buf;
        snprintf(buf, sizeof buf, "%s | Phial of %s essence | 64 | %d,%d,%d | One measure of %s essence. Right-click an essence tank or a cauldron with it in hand to pour it in.%s\n",
                 Alchemy_PhialItem(a.id).c_str(), a.name.c_str(), r, g, b, a.name.c_str(), use.c_str());
        out += buf;
    }
    for (const PotionDef& p : potions) {
        const int r = (p.colour >> 16) & 255, g = (p.colour >> 8) & 255, b = p.colour & 255;
        snprintf(buf, sizeof buf, "%s | %s | 16 | %d,%d,%d | %s Drink it: bind it to the hotbar and press its key.\n", Alchemy_PotionItem(p).c_str(), p.name.c_str(), r, g, b, p.text.c_str());
        out += buf;
    }
    return out;
}

void Alchemy_Recipes(std::vector<Factory::RecipeInfo>& out) {
    for (const auto& [type, aspects] : Aspects_Sources()) {
        if (!StartsWith(type, "item:") || aspects.empty()) continue;
        Factory::RecipeInfo r;
        r.machine = PartType::Distillery;
        r.in.push_back({ type.substr(5), 1 });
        // At most four outputs (a machine's output slots): the strongest aspects (ties: by name).
        std::vector<std::pair<std::string, int>> sorted(aspects.begin(), aspects.end());
        std::stable_sort(sorted.begin(), sorted.end(), [](const auto& a, const auto& b) { return a.second > b.second; });
        for (size_t k = 0; k < sorted.size() && k < 4; ++k) if (Aspects_Find(sorted[k].first)) r.out.push_back({ Alchemy_EssenceItem(sorted[k].first), sorted[k].second });
        if (r.out.empty()) continue;
        r.ticks = settings.distillTicks;
        r.eu = settings.distillEu;
        out.push_back(r);
    }
    for (const PotionDef& p : potions) {
        Factory::RecipeInfo r;
        r.machine = PartType::Cauldron;
        for (const auto& [a, n] : p.brew) r.in.push_back({ Alchemy_EssenceItem(a), n });
        r.in.push_back({ "water", 1 });
        r.in.push_back({ "phial", p.makes });
        r.out.push_back({ Alchemy_PotionItem(p), p.makes });
        r.ticks = settings.brewTicks;
        r.eu = 0;
        out.push_back(r);
    }
    // (#2393 P10) The mana mixer: the algebra on essences, one recipe per move at 8 measures of each input (integer, pinned by Mana_*Measures).
    if (!Mana_Loaded()) Mana_Load();
    if (Mana_Loaded()) {
        constexpr int kMix = 8; // measures of each input
        auto essence = [](int kind) { const std::string id = Mana_Kind(kind).id; return Aspects_Find(id) ? Alchemy_EssenceItem(id) : std::string(); };
        // y: what the move uses and makes; kindA (and kindB, or -1) the input kinds.
        auto add = [&](const ManaYieldI& y, int kindA, int kindB) {
            if (y.kind < 0 || y.out <= 0 || y.usedA <= 0) return;
            const std::string ea = essence(kindA), eb = kindB >= 0 ? essence(kindB) : std::string(), eo = essence(y.kind);
            if (ea.empty() || eo.empty() || (kindB >= 0 && eb.empty())) return;
            Factory::RecipeInfo r;
            r.machine = PartType::ManaMixer;
            r.in.push_back({ ea, y.usedA });
            if (kindB >= 0 && y.usedB > 0) r.in.push_back({ eb, y.usedB });
            r.out.push_back({ eo, y.out });
            r.ticks = settings.brewTicks;
            r.eu = settings.distillEu * 4; // GUESS (MV machine): four distilleries' draw
            out.push_back(r);
        };
        const int n = Mana_Count(), aether = Mana_Aether();
        for (int a = 0; a < n; ++a) {
            for (int b = a + 1; b < n; ++b) if (Mana_Combine(a, b) >= 0) add(Mana_CombineMeasures(a, kMix, b, kMix), a, b); // includes a kind with its inverse: Aether
            if (a == aether) continue;
            if (Mana_Inverse(a) >= 0) add(Mana_InvertMeasures(a, kMix), a, -1);
            add(Mana_ToAetherMeasures(a, kMix), a, -1);
            if (Mana_Kind(a).op == ManaOp::Base) add(Mana_FromAetherMeasures(a, kMix), aether, -1); // the input is Aether essence
        }
    }
    // (#2393 P10) The infusion coil: a quartz and power into Aether essence (GUESS: 4 measures a 5 s, the plan's 30% read as an efficiency to tune).
    if (Aspects_Find("aether")) {
        Factory::RecipeInfo r;
        r.machine = PartType::InfusionCoil;
        r.in.push_back({ "quartz", 1 });
        r.out.push_back({ Alchemy_EssenceItem("aether"), 4 });
        r.ticks = settings.distillTicks;
        r.eu = settings.distillEu * 4;
        out.push_back(r);
    }
    // (#2391 P8) The transmutation circle: by hand, no power. One material into another that shares an aspect (Transmute_Allowed),
    // paid in Aether essence. A craft takes the fewest inputs that give a whole output at the circle's rate (Transmute_OutPer1000In,
    // integer permille): 5 stone for 1 dirt, or 1 input for several outputs when the input is worth more.
    if (Transmute_Set("circle") == 0) Transmute_Load();
    // (#2392 P9) The chambers do the same on power at a better rate: LV (chamber_lv) and MV (chamber_mv), no burden.
    struct TransmuteMachine { PartType machine; const char* set; int eu; };
    const TransmuteMachine machines[] = {
        { PartType::TransmutationCircle, "circle", 0 },
        { PartType::TransmutationChamberLv, "chamber_lv", settings.distillEu },
        { PartType::TransmutationChamberMv, "chamber_mv", settings.distillEu * 2 }, // GUESS: the MV chamber draws twice the LV one
    };
    std::vector<std::string> items;
    for (const auto& [type, aspects] : Aspects_Sources()) if (StartsWith(type, "item:") && !aspects.empty()) items.push_back(type.substr(5));
    for (const TransmuteMachine& m : machines) {
        const int rate = Transmute_Set(m.set);
        if (rate <= 0 || !Aspects_Find("aether")) continue;
        for (const std::string& from : items)
            for (const std::string& to : items) {
                if (!Transmute_Allowed(from, to)) continue;
                const int per1000 = Transmute_OutPer1000In(from, to, rate); // outputs for 1000 inputs
                if (per1000 <= 0) continue;
                const int nIn = per1000 >= 1000 ? 1 : (1000 + per1000 - 1) / per1000;
                const int nOut = (int)((long long)nIn * per1000 / 1000);
                if (nOut <= 0) continue;
                Factory::RecipeInfo r;
                r.machine = m.machine;
                r.in.push_back({ from, nIn });
                r.in.push_back({ Alchemy_EssenceItem("aether"), Transmute_AetherCost(to, nOut) });
                r.out.push_back({ to, nOut });
                r.ticks = settings.brewTicks;
                r.eu = m.eu;
                out.push_back(r);
            }
    }
}

RunPlan Alchemy_PlanRun(const std::vector<RunMember>& members, const AlchemySettings& s) {
    RunPlan plan;
    auto aspectOf = [](const std::string& item) { return item.rfind("essence_", 0) == 0 ? item.substr(8) : std::string(); };
    for (const RunMember& m : members)
        if (m.role == RunRole::WaterPump) { plan.refused = true; plan.why = "a water pump is on it: water and essence never mix"; return plan; }
    // The tanks' aspects: one at most.
    std::vector<std::string> tankAspects;
    for (const RunMember& m : members) {
        if (m.role != RunRole::Tank) continue;
        for (const auto& [item, n] : m.essence)
            if (n > 0 && std::find(tankAspects.begin(), tankAspects.end(), aspectOf(item)) == tankAspects.end()) tankAspects.push_back(aspectOf(item));
    }
    if (tankAspects.size() > 1) {
        plan.refused = true;
        plan.why = tankAspects[0] + " and " + tankAspects[1] + " would mix";
        return plan;
    }
    if (!tankAspects.empty()) plan.aspect = tankAspects[0];
    else
        for (const RunMember& m : members)
            if ((m.role == RunRole::Distillery || m.role == RunRole::Mixer || m.role == RunRole::Coil) && plan.aspect.empty())
                for (const auto& [item, n] : m.essence) if (n > 0) { plan.aspect = aspectOf(item); break; }
    if (plan.aspect.empty()) return plan; // nothing to carry
    const std::string item = "essence_" + plan.aspect;
    auto held = [&](const RunMember& m) { int c = 0; for (const auto& [it, n] : m.essence) if (it == item) c += n; return c; };
    std::vector<int> have(members.size()), room(members.size(), 0);
    for (size_t i = 0; i < members.size(); ++i) {
        have[i] = held(members[i]);
        const RunMember& m = members[i];
        if (m.role == RunRole::Tank) room[i] = std::max(0, s.tankMeasures - have[i]);
        else if (m.role == RunRole::Cauldron && std::find(m.wants.begin(), m.wants.end(), item) != m.wants.end()) room[i] = std::max(0, s.feedMeasures - have[i]);
        else if (m.role == RunRole::Mixer) { // (#2393) its inputs hold up to a feed of each aspect; what it made waits in its outputs
            int waiting = 0;
            for (const auto& [it, n] : m.inEssence) if (it == item) waiting += n;
            room[i] = std::max(0, s.feedMeasures - waiting);
        }
        else if (m.role == RunRole::Outlet) room[i] = 1 << 30;
    }
    int budget = s.pipeMeasures;
    auto send = [&](RunRole fromRole, RunRole toRole) {
        for (size_t f = 0; f < members.size() && budget > 0; ++f) {
            if (members[f].role != fromRole) continue;
            for (size_t t = 0; t < members.size() && budget > 0 && have[f] > 0; ++t) {
                if (t == f || members[t].role != toRole || room[t] <= 0) continue;
                const int n = std::min({ have[f], room[t], budget });
                plan.moves.push_back({ (int)f, (int)t, item, n });
                have[f] -= n; room[t] -= n; budget -= n;
            }
        }
    };
    // (#2393) a mixer is a producer (its result) and a taker (its inputs); a coil only produces.
    for (const RunRole from : { RunRole::Distillery, RunRole::Mixer, RunRole::Coil }) {
        send(from, RunRole::Cauldron);
        send(from, RunRole::Mixer);
        send(from, RunRole::Tank);
        send(from, RunRole::Outlet);
    }
    send(RunRole::Tank, RunRole::Cauldron);
    send(RunRole::Tank, RunRole::Mixer);
    send(RunRole::Tank, RunRole::Outlet);
    return plan;
}

// ---------------------------------------------------------------------------------------------
// The game
// ---------------------------------------------------------------------------------------------
#include "fluid.h"
#include "gameui.h"
#include "inventory.h"
#include "magic.h"
#include "net.h"
#include "particles.h"
#include "spellsounds.h"
#include "plots.h"
#include "world.h"
#include "worldtypes.h"

#include <deque>
#include <unordered_map>
#include <unordered_set>

namespace {
double nextAt = 0.0;
AlchemyStats stats;
int essenceKind = -1;
std::map<Factory::MachineKey, std::string> panel; // the last pass's run state per vessel
inline int64_t CellKey(Int3 c) { return ((int64_t)(c.x + 100000) << 40) | ((int64_t)(c.y + 100000) << 20) | (int64_t)(c.z + 100000); }
// Where a vessel keeps its essence: a distillery in its outputs, a tank and a cauldron in their inputs.
int WhichOf(PartType t) { return t == PartType::Distillery || t == PartType::ManaMixer || t == PartType::InfusionCoil ? 1 : 0; }
std::string AspectName(const std::string& aspect) { const AspectDef* a = Aspects_Find(aspect); return a ? a->name : aspect; }
// The pipe runs of a plot's parts that have a vessel: pipe cells joined face to face, and the vessels, outlets and pumps they
// touch.
struct PipeRun { std::vector<int> pipes, parts; std::vector<RunRole> roles; }; // pipes: the run's pipe parts
std::vector<PipeRun> RunsOf(const std::vector<Part>& parts) {
    std::vector<PipeRun> runs;
    std::vector<std::pair<Int3, CellShape>> fp;
    std::unordered_map<int64_t, int> pipes, ends; // ends: vessels, outlets and pumps by cell
    bool anyVessel = false;
    for (int i = 0; i < (int)parts.size(); ++i) {
        const PartType t = parts[i].type;
        const bool vessel = Alchemy_IsRunPart(t);
        anyVessel = anyVessel || vessel;
        if (t != PartType::Pipe && !vessel && t != PartType::Outlet && !IsWaterPump(t)) continue;
        Plot::Footprint(parts[i], fp);
        for (auto& c : fp) (t == PartType::Pipe ? pipes : ends)[CellKey(c.first)] = i;
    }
    if (!anyVessel || pipes.empty()) return runs;
    std::unordered_set<int64_t> seen;
    const int d[6][3] = { { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
    for (int i = 0; i < (int)parts.size(); ++i) {
        if (parts[i].type != PartType::Pipe) continue;
        Plot::Footprint(parts[i], fp);
        if (fp.empty() || seen.count(CellKey(fp[0].first))) continue;
        PipeRun run;
        std::deque<Int3> q;
        for (auto& c : fp) if (seen.insert(CellKey(c.first)).second) q.push_back(c.first);
        std::set<int> members;
        while (!q.empty() && seen.size() < 20000) {
            const Int3 c = q.front(); q.pop_front();
            run.pipes.push_back(pipes[CellKey(c)]);
            for (auto& o : d) {
                const Int3 n = { c.x + o[0], c.y + o[1], c.z + o[2] };
                const int64_t k = CellKey(n);
                if (auto e = ends.find(k); e != ends.end()) { members.insert(e->second); continue; }
                if (pipes.count(k) && seen.insert(k).second) q.push_back(n);
            }
        }
        bool hasVessel = false;
        for (int m : members) {
            const PartType t = parts[m].type;
            run.parts.push_back(m);
            run.roles.push_back(t == PartType::Distillery ? RunRole::Distillery : t == PartType::EssenceTank ? RunRole::Tank : t == PartType::Cauldron ? RunRole::Cauldron
                              : t == PartType::ManaMixer ? RunRole::Mixer : t == PartType::InfusionCoil ? RunRole::Coil
                              : t == PartType::Outlet ? RunRole::Outlet : RunRole::WaterPump);
            hasVessel = hasVessel || Alchemy_IsRunPart(t);
        }
        if (hasVessel) runs.push_back(std::move(run));
    }
    return runs;
}
}

bool Alchemy_IsVessel(PartType t) { return t == PartType::Distillery || t == PartType::EssenceTank || t == PartType::Cauldron; }
bool Alchemy_IsRunPart(PartType t) { return Alchemy_IsVessel(t) || t == PartType::ManaMixer || t == PartType::InfusionCoil; }
int Alchemy_EssenceKind() { return essenceKind; }
AlchemyStats Alchemy_Stats() { return stats; }

void Alchemy_Install() {
    static bool done = false;
    if (done) return;
    done = true;
    Factory::AddFluidPrefix("essence_");
    if (!Alchemy_Load()) return;
    itemDB.loadExtraText(Alchemy_ItemsText());
    gFactoryExtraRecipes = [](std::vector<Factory::RecipeInfo>& out) { Alchemy_Recipes(out); };
}

std::string Alchemy_PanelLine(uint64_t body, uint32_t plot, int part) {
    auto it = panel.find(std::make_tuple(body, plot, part));
    return it == panel.end() ? std::string() : it->second;
}

std::string Alchemy_PlaceRefusal(uint64_t body, const Plot& plot, const Part& part) {
    if (!Magic_Enabled() || (part.type != PartType::Pipe && !Alchemy_IsRunPart(part.type) && !IsWaterPump(part.type))) return std::string();
    std::vector<Part> with = plot.parts;
    with.push_back(part);
    const int added = (int)plot.parts.size();
    const std::vector<PipeRun> after = RunsOf(with);
    if (after.empty()) return std::string();
    const std::vector<PipeRun> before = RunsOf(plot.parts);
    // A run's refusal with what its tanks hold now (a joined client reads nothing: only the pump rule applies there).
    const auto refusal = [&](const PipeRun& run) {
        std::vector<Factory::MachineKey> keys;
        std::vector<size_t> at;
        std::vector<RunMember> members(run.parts.size());
        for (size_t m = 0; m < run.parts.size(); ++m) {
            members[m].role = run.roles[m];
            if (run.roles[m] == RunRole::Tank && run.parts[m] != added && gNetRole != NetRole::Client) {
                keys.push_back(std::make_tuple(body, plot.id, run.parts[m]));
                at.push_back(m);
            }
        }
        const std::vector<Factory::FluidSlots> slots = Factory::ReadFluids(keys);
        for (size_t k = 0; k < keys.size(); ++k)
            if (slots[k].valid) members[at[k]].essence = slots[k].in;
        const RunPlan plan = Alchemy_PlanRun(members, Alchemy_Settings());
        return plan.refused ? plan.why : std::string();
    };
    const auto has = [](const std::vector<int>& v, int x) { return std::find(v.begin(), v.end(), x) != v.end(); };
    for (const PipeRun& run : after) {
        if (!has(run.parts, added) && !has(run.pipes, added)) continue;
        std::string why = refusal(run);
        if (why.empty()) continue;
        // A run that is mixed already (an older save, essence poured in later) may still be built on, but not joined to a
        // clean one. A joined client can't see what tanks hold: with two on a run it leaves the answer to the host.
        bool joins = false, clean = false, unseen = false;
        for (const PipeRun& b : before) {
            if (std::none_of(b.pipes.begin(), b.pipes.end(), [&](int p) { return has(run.pipes, p); })) continue;
            joins = true;
            clean = clean || refusal(b).empty();
            unseen = unseen || (gNetRole == NetRole::Client && std::count(b.roles.begin(), b.roles.end(), RunRole::Tank) > 1);
        }
        if (!unseen && (!joins || clean)) return "Can't place that: " + why;
    }
    return std::string();
}

void Alchemy_Update(Scene& world, double now) {
    if (!Magic_Enabled() || gNetRole == NetRole::Client) return;
    if (nextAt - now > 1.0) nextAt = now; // (the sim clock went back: a new world or a load)
    if (now < nextAt) return;
    nextAt = now + 0.5;
    const AlchemySettings& s = Alchemy_Settings();
    if (essenceKind < 0) essenceKind = Fluid::KindByName("essence");
    struct Run { Planetoid* body; Plot* plot; std::vector<int> parts; std::vector<RunRole> roles; };
    std::vector<Run> runs;
    std::vector<std::pair<Int3, CellShape>> fp;
    for (auto& obj : world.objects) {
        Planetoid* body = dynamic_cast<Planetoid*>(obj.get());
        if (!body || !body->plots) continue;
        for (auto& pl : body->plots->plots)
            for (PipeRun& run : RunsOf(pl->parts)) runs.push_back({ body, pl.get(), std::move(run.parts), std::move(run.roles) });
    }
    // The vessels' essence, in one read.
    std::vector<Factory::MachineKey> keys;
    std::vector<std::vector<int>> keyOf(runs.size());
    for (size_t r = 0; r < runs.size(); ++r)
        for (size_t m = 0; m < runs[r].parts.size(); ++m) {
            const bool vessel = runs[r].roles[m] != RunRole::Outlet && runs[r].roles[m] != RunRole::WaterPump;
            keyOf[r].push_back(vessel ? (int)keys.size() : -1);
            if (vessel) keys.push_back(std::make_tuple(runs[r].body->id, runs[r].plot->id, runs[r].parts[m]));
        }
    const std::vector<Factory::FluidSlots> slots = Factory::ReadFluids(keys);
    // The cauldron's wants: the essences its brews take.
    std::vector<std::string> cauldronWants;
    for (const PotionDef& p : Alchemy_Potions()) for (const auto& [a, n] : p.brew) cauldronWants.push_back(Alchemy_EssenceItem(a));
    std::vector<Factory::FluidMove> moves;
    struct SpillAt { size_t move; Planetoid* body; Plot* plot; int part; };
    std::vector<SpillAt> spillMoves;
    panel.clear();
    stats.runs = (int)runs.size(); stats.refused = 0;
    for (size_t r = 0; r < runs.size(); ++r) {
        Run& run = runs[r];
        std::vector<RunMember> members(run.parts.size());
        for (size_t m = 0; m < run.parts.size(); ++m) {
            members[m].role = run.roles[m];
            const int k = keyOf[r][m];
            if (k >= 0 && slots[k].valid) {
                members[m].essence = WhichOf(run.plot->parts[run.parts[m]].type) ? slots[k].out : slots[k].in;
                if (run.roles[m] == RunRole::Mixer) members[m].inEssence = slots[k].in;
            }
            if (run.roles[m] == RunRole::Cauldron) members[m].wants = cauldronWants;
        }
        const RunPlan plan = Alchemy_PlanRun(members, s);
        if (plan.refused) ++stats.refused;
        const std::string line = plan.refused ? "Pipe run refused: " + plan.why : plan.aspect.empty() ? std::string("Pipe run: empty") : "Pipe run: " + AspectName(plan.aspect) + " essence";
        for (size_t m = 0; m < run.parts.size(); ++m) { // a vessel on several runs (a tank between two) shows a refused one first
            if (keyOf[r][m] < 0) continue;
            std::string& shown = panel[keys[keyOf[r][m]]];
            if (shown.find("refused") == std::string::npos) shown = line;
        }
        for (const RunMove& mv : plan.moves) {
            Factory::FluidMove fm;
            fm.item = mv.item; fm.count = mv.count;
            fm.hasFrom = true; fm.from = keys[keyOf[r][mv.from]]; fm.fromWhich = WhichOf(run.plot->parts[run.parts[mv.from]].type);
            if (members[mv.to].role == RunRole::Outlet) spillMoves.push_back({ moves.size(), run.body, run.plot, run.parts[mv.to] });
            else {
                fm.hasTo = true; fm.to = keys[keyOf[r][mv.to]]; fm.toWhich = 0;
                fm.cap = members[mv.to].role == RunRole::Tank ? s.tankMeasures : s.feedMeasures;
            }
            moves.push_back(fm);
        }
    }
    if (moves.empty()) return;
    const std::vector<int> done = Factory::MoveFluids(moves);
    for (int n : done) stats.moved += n;
    for (const SpillAt& sp : spillMoves) {
        const int n = done[sp.move];
        if (n <= 0) continue;
        stats.spilled += n;
        ++stats.fizzled;
        Plot::Footprint(sp.plot->parts[sp.part], fp);
        const Int3 c = fp.empty() ? sp.plot->parts[sp.part].origin : fp[0].first;
        const Vector3 at = sp.plot->toBody({ (c.x + 0.5f) * kCellSize, (c.y + 0.5f) * kCellSize, (c.z + 0.5f) * kCellSize });
        // (Coordinator, 2026-11-21) Spilled essence loses its aspect and fizzles at once: a burst of sparks and a hiss at the outlet.
        // It doesn't pour into the world yet: Fluid::Take didn't remove the essence kind there (a puddle stayed), so a visible
        // puddle that fizzles comes back once that works. Nothing reaches the fluid simulation, so water near an outlet is safe.
        ParticleBurst pb; pb.kind = ParticleKind::Spark; pb.color = { 215, 195, 255, 255 }; pb.count = std::min(40, 8 + 4 * n); pb.size = 0.07f; pb.life = 0.8f; pb.speed = 1.6f; pb.spread = 0.9f;
        Particles_Emit(*sp.body, at, pb);
        const DVec3 spot = sp.body->toWorldD(DVec3{ at.x, at.y, at.z });
        SpellSounds_Fizzle(spot); // (#5254)
    }
}

bool Alchemy_UsePhials(uint64_t body, uint32_t plot, int part, PartType type, const std::string& held) {
    if (!Alchemy_IsPhialUse(type, held)) return false;
    if (gNetRole == NetRole::Client) { // (#1400) the server owns the vessel and the inventory: it pours and sends the deltas
        if (gMachineRequest) gMachineRequest(body, plot, part, kMachineActPhial, held, 0, 0, 0);
        return true;
    }
    std::string say;
    Alchemy_UsePhialsFor(inventory, body, plot, part, type, held, say);
    if (!say.empty()) GameUI_Toast(say.c_str());
    return true;
}

bool Alchemy_IsPhialUse(PartType type, const std::string& held) {
    if (type == PartType::EssenceTank && !Alchemy_AspectOfJar(held).empty()) return true;
    if (!Alchemy_IsVessel(type)) return false;
    return held == "phial" || (!Alchemy_AspectOfItem(held).empty() && held.rfind("phial_", 0) == 0);
}

bool Alchemy_UsePhialsFor(Inventory& inventory, uint64_t body, uint32_t plot, int part, PartType type, const std::string& held, std::string& say) {
    if (!Alchemy_IsPhialUse(type, held)) return false;
    if (type == PartType::EssenceTank && !Alchemy_AspectOfJar(held).empty()) {
        const int have = inventory.count(held);
        if (have <= 0) return true;
        const Factory::MachineKey key = std::make_tuple(body, plot, part);
        std::string refusal;
        const int n = Alchemy_PourJars(key, type, held, have, refusal);
        if (!refusal.empty()) say = refusal;
        if (n > 0 && inventory.remove(held, n)) inventory.add("mana_jar", n);
        return true;
    }
    const std::string heldAspect = Alchemy_AspectOfItem(held);
    const bool empty = held == "phial";
    const int have = inventory.count(held);
    if (have <= 0) return true;
    const Factory::MachineKey key = std::make_tuple(body, plot, part);
    const std::vector<Factory::FluidSlots> slots = Factory::ReadFluids({ key });
    if (slots.empty() || !slots[0].valid) return true;
    const int which = WhichOf(type);
    const auto& stacks = which ? slots[0].out : slots[0].in;
    const AlchemySettings& s = Alchemy_Settings();
    if (empty) { // fill: from its biggest essence
        const std::pair<std::string, int>* best = nullptr;
        for (const auto& st : stacks) if (!best || st.second > best->second) best = &st;
        if (!best || best->second <= 0) { say = "Nothing to fill a phial with"; return true; }
        Factory::FluidMove fm; fm.hasFrom = true; fm.from = key; fm.fromWhich = which; fm.item = best->first; fm.count = std::min(have, best->second);
        const int n = Factory::MoveFluids({ fm })[0];
        if (n > 0 && inventory.remove("phial", n)) inventory.add(Alchemy_PhialItem(Alchemy_AspectOfItem(fm.item)), n);
        return true;
    }
    // Pour: a tank of one aspect, or a cauldron's brew; never into a distillery.
    if (type == PartType::Distillery) { say = "A distillery only gives essence"; return true; }
    const std::string item = Alchemy_EssenceItem(heldAspect);
    int cap = s.feedMeasures;
    if (type == PartType::EssenceTank) {
        for (const auto& st : stacks)
            if (st.second > 0 && st.first != item) { say = TextFormat("This tank holds %s essence: aspects never mix", AspectName(Alchemy_AspectOfItem(st.first)).c_str()); return true; }
        cap = s.tankMeasures;
    } else {
        bool wanted = false;
        for (const PotionDef& p : Alchemy_Potions()) for (const auto& [a, n] : p.brew) wanted = wanted || a == heldAspect;
        if (!wanted) { say = TextFormat("No brew uses %s essence", AspectName(heldAspect).c_str()); return true; }
    }
    Factory::FluidMove fm; fm.hasTo = true; fm.to = key; fm.toWhich = 0; fm.item = item; fm.count = have; fm.cap = cap;
    const int n = Factory::MoveFluids({ fm })[0];
    if (n <= 0) { say = "It's full"; return true; }
    if (inventory.remove(held, n)) inventory.add("phial", n);
    return true;
}

int Alchemy_PourJars(const Factory::MachineKey& key, PartType type, const std::string& jar, int count, std::string& refusal) {
    if (type != PartType::EssenceTank) { refusal = "Jars pour only into an essence tank"; return 0; }
    const std::string aspect = Alchemy_AspectOfJar(jar);
    if (aspect.empty()) { refusal = "Not a full jar"; return 0; }
    const auto& slots = Factory::ReadFluids({ key });
    if (slots.empty() || !slots[0].valid) { refusal = "Tank not ready"; return 0; }
    const int which = 0;
    const auto& stacks = slots[0].in;
    auto Count = [](const std::vector<std::pair<std::string, int>>& slots, const std::string& item) { int n = 0; for (const auto& [id, k] : slots) if (id == item) n += k; return n; };
    for (const auto& st : stacks)
        if (st.second > 0 && st.first != Alchemy_EssenceItem(aspect)) {
            refusal = TextFormat("This tank holds %s essence: aspects never mix", AspectName(Alchemy_AspectOfItem(st.first)).c_str());
            return 0;
        }
    const AlchemySettings& s = Alchemy_Settings();
    const int room = s.tankMeasures - Count(stacks, Alchemy_EssenceItem(aspect));
    const int jars = std::min(count, room / s.jarMeasures);
    if (jars <= 0) { refusal = "It's full"; return 0; }
    Factory::FluidMove fm; fm.hasTo = true; fm.to = key; fm.toWhich = 0; fm.item = Alchemy_EssenceItem(aspect); fm.count = jars * s.jarMeasures; fm.cap = s.tankMeasures;
    const int moved = Factory::MoveFluids({ fm })[0];
    return moved / s.jarMeasures;
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#1254) ----
#include <gtest/gtest.h>

namespace {
void LoadShipped() {
    ASSERT_TRUE(Tome_Load());
    ASSERT_TRUE(Alchemy_Load()) << "resources/data/alchemy.txt (tests run from the repo root)";
}
RunMember Member(RunRole role, std::vector<std::pair<std::string, int>> essence = {}, std::vector<std::string> wants = {}) {
    RunMember m; m.role = role; m.essence = std::move(essence); m.wants = std::move(wants); return m;
}
}

TEST(Alchemy, ShippedDataLoadsAndEveryAspectHasALook) {
    LoadShipped();
    EXPECT_EQ(Alchemy_Looks().size(), Aspects_All().size()) << "a look line per aspect";
    EXPECT_EQ(Alchemy_Potions().size(), 9u);
    const PotionDef* c = Alchemy_PotionOfItem("potion_cleansing");
    ASSERT_NE(c, nullptr);
    EXPECT_EQ(c->effect, PotionEffect::CleanseBurden);
    EXPECT_FLOAT_EQ(c->amount, 15.0f);
    EXPECT_TRUE(c->onceADay);
    EXPECT_EQ(Alchemy_PotionOfItem("potion_nothing"), nullptr);
    EXPECT_EQ(Alchemy_AspectOfItem("phial_fire"), "fire");
    EXPECT_EQ(Alchemy_AspectOfItem("essence_life"), "life");
    EXPECT_EQ(Alchemy_AspectOfItem("phial_nothing"), "");
    EXPECT_EQ(Alchemy_AspectOfItem("phial"), "");
}

TEST(Alchemy, AspectOfJar) {
    LoadShipped();
    EXPECT_EQ(Alchemy_AspectOfJar("jar_water"), "water");
    EXPECT_EQ(Alchemy_AspectOfJar("jar_fire"), "fire");
    EXPECT_EQ(Alchemy_AspectOfJar("jar_none"), "");
    EXPECT_EQ(Alchemy_AspectOfJar("mana_jar"), "");
    EXPECT_EQ(Alchemy_AspectOfJar("jar_nothing"), "");
    EXPECT_EQ(Alchemy_AspectOfJar("phial_water"), "");
}

TEST(Alchemy, BadDataIsRefused) {
    LoadShipped();
    std::string error;
    EXPECT_FALSE(Alchemy_LoadText("essence nothing | glow 1\n", error)) << "unknown aspect";
    EXPECT_FALSE(Alchemy_LoadText("set nothing 3\n", error));
    EXPECT_FALSE(Alchemy_LoadText("set tank_measures 0\n", error));
    EXPECT_FALSE(Alchemy_LoadText("set jar_measures 0\n", error));
    EXPECT_FALSE(Alchemy_LoadText("potion a | A | brew life 2 | effect fly\n", error)) << "unknown effect";
    EXPECT_FALSE(Alchemy_LoadText("potion a | A | brew life 2, fire 1, water 1 | effect heal 5\n", error)) << "three essences";
    EXPECT_FALSE(Alchemy_LoadText("potion a | A | brew life 2 | effect night_vision\n", error)) << "a timed effect needs seconds";
    EXPECT_FALSE(Alchemy_LoadText("potion a | A | brew life 2, life 1 | effect heal 5\n", error)) << "an aspect twice";
    EXPECT_FALSE(Alchemy_LoadText("potion a | A | brew life 2 | effect heat_resist | seconds 60\n", error)) << "no heat rating";
    EXPECT_FALSE(Alchemy_LoadText("potion a | A | brew life 2 | effect heat_resist 3 | seconds 60\n", error)) << "no such heat rating";
    EXPECT_TRUE(Alchemy_LoadText("potion a | A | brew life 2 | effect heal 5\n", error)) << error;
    EXPECT_EQ(Alchemy_Potions().size(), 1u);
    LoadShipped(); // back to the shipped tables for the other tests
}

TEST(Alchemy, RecipesComeFromTheAspectsAndTheBrews) {
    LoadShipped();
    std::vector<Factory::RecipeInfo> rs;
    Alchemy_Recipes(rs);
    int distill = 0, brew = 0;
    const Factory::RecipeInfo* oak = nullptr; const Factory::RecipeInfo* cleanse = nullptr;
    for (const auto& r : rs) {
        if (r.machine == PartType::Distillery) { ++distill; if (r.in[0].first == "oak_log") oak = &r; EXPECT_LE(r.out.size(), 4u); }
        if (r.machine == PartType::Cauldron) { ++brew; if (r.out[0].first == "potion_cleansing") cleanse = &r; }
    }
    int items = 0;
    for (const auto& [type, a] : Aspects_Sources()) items += type.rfind("item:", 0) == 0;
    EXPECT_EQ(distill, items) << "every item with aspects distils";
    EXPECT_EQ(brew, (int)Alchemy_Potions().size());
    ASSERT_NE(oak, nullptr);
    ASSERT_EQ(oak->out.size(), 1u);
    EXPECT_EQ(oak->out[0], (std::pair<std::string, int>{ "essence_plant", 2 }));
    ASSERT_NE(cleanse, nullptr);
    std::map<std::string, int> in(cleanse->in.begin(), cleanse->in.end());
    EXPECT_EQ(in["essence_life"], 2);
    EXPECT_EQ(in["essence_order"], 2);
    EXPECT_EQ(in["water"], 1);
    EXPECT_EQ(in["phial"], 1) << "an empty phial per potion";
    EXPECT_LE(cleanse->in.size(), 4u) << "fits a machine's four input slots";
}

TEST(Alchemy, ManaMixerRecipesFollowTheAlgebra) {
    LoadShipped();
    ASSERT_TRUE(Mana_Loaded() || Mana_Load());
    std::vector<Factory::RecipeInfo> rs;
    Alchemy_Recipes(rs);
    int mixes = 0;
    const Factory::RecipeInfo* storm = nullptr; const Factory::RecipeInfo* cancel = nullptr; const Factory::RecipeInfo* fromAether = nullptr;
    for (const auto& r : rs) {
        if (r.machine != PartType::ManaMixer) continue;
        ++mixes;
        EXPECT_LE(r.in.size(), 2u);
        ASSERT_EQ(r.out.size(), 1u);
        for (const auto& i : r.in) EXPECT_EQ(i.first.rfind("essence_", 0), 0u);
        std::map<std::string, int> in(r.in.begin(), r.in.end());
        if (r.out[0].first == "essence_storm" && in.count("essence_fire") && in.count("essence_air")) storm = &r;
        if (r.out[0].first == "essence_aether" && in.count("essence_fire") && in.count("essence_frost")) cancel = &r;
        if (r.out[0].first == "essence_fire" && r.in.size() == 1 && in.count("essence_aether")) fromAether = &r;
    }
    EXPECT_GT(mixes, 10);
    ASSERT_NE(storm, nullptr) << "fire and air combine into Storm";
    const ManaYieldI y = Mana_CombineMeasures(Mana_Find("fire"), 8, Mana_Find("air"), 8);
    EXPECT_EQ(storm->out[0].second, y.out);
    EXPECT_GT(storm->out[0].second, 0);
    ASSERT_NE(cancel, nullptr) << "a kind and its inverse cancel into Aether";
    ASSERT_NE(fromAether, nullptr) << "Aether turns back into a base";
}

// (#2391 P8) The circle's recipes follow transmute.txt: only allowed pairs, never more than the circle's rate gives, paid in Aether.
TEST(Alchemy, TransmutationCircleRecipesFollowTheTable) {
    LoadShipped();
    ASSERT_TRUE(Transmute_Set("circle") > 0 || Transmute_Load());
    const int circle = Transmute_Set("circle");
    std::vector<Factory::RecipeInfo> rs;
    Alchemy_Recipes(rs);
    int n = 0;
    for (const auto& r : rs) {
        if (r.machine != PartType::TransmutationCircle) continue;
        ++n;
        ASSERT_EQ(r.in.size(), 2u);
        ASSERT_EQ(r.out.size(), 1u);
        const std::string& from = r.in[0].first; const int nIn = r.in[0].second;
        const std::string& to = r.out[0].first; const int nOut = r.out[0].second;
        EXPECT_TRUE(Transmute_Allowed(from, to)) << from << " -> " << to;
        EXPECT_EQ(r.in[1].first, "essence_aether");
        EXPECT_EQ(r.in[1].second, Transmute_AetherCost(to, nOut)) << "paid in Aether by the output's aspect points";
        EXPECT_LE((long long)nOut * 1000, (long long)nIn * Transmute_OutPer1000In(from, to, circle)) << from << " -> " << to << ": never more than the rate gives";
        EXPECT_EQ(r.eu, 0) << "by hand: no power";
        if (Transmute_IsGem(to)) EXPECT_TRUE(Transmute_IsGem(from)) << "a gem comes only from a gem";
    }
    EXPECT_GT(n, 10);
}

TEST(Alchemy, InfusionCoilMakesAetherFromQuartz) {
    LoadShipped();
    std::vector<Factory::RecipeInfo> rs;
    Alchemy_Recipes(rs);
    int coil = 0;
    for (const auto& r : rs) {
        if (r.machine != PartType::InfusionCoil) continue;
        ++coil;
        ASSERT_EQ(r.in.size(), 1u);
        EXPECT_EQ(r.in[0], (std::pair<std::string, int>{ "quartz", 1 }));
        ASSERT_EQ(r.out.size(), 1u);
        EXPECT_EQ(r.out[0], (std::pair<std::string, int>{ "essence_aether", 4 }));
        EXPECT_GT(r.eu, 0);
    }
    EXPECT_EQ(coil, 1);
}

TEST(Alchemy, ItemsLoadIntoTheItemTable) {
    LoadShipped();
    ItemDB db;
    ASSERT_TRUE(db.load("resources/data/items.txt", "resources/data/recipes.txt"));
    ASSERT_TRUE(db.loadExtra("resources/data/magic_items.txt"));
    ASSERT_TRUE(db.loadExtraText(Alchemy_ItemsText()));
    ASSERT_NE(db.find("phial"), nullptr);
    ASSERT_NE(db.find("phial_fire"), nullptr);
    ASSERT_NE(db.find("essence_order"), nullptr);
    ASSERT_NE(db.find("potion_healing"), nullptr);
    EXPECT_EQ(db.find("potion_cleansing")->name, "Cleansing draught");
    EXPECT_EQ(db.find("distillery")->kind, ItemKind::Block);
    EXPECT_EQ(db.find("cauldron")->kind, ItemKind::Block);
    EXPECT_EQ(db.find("essence_tank")->kind, ItemKind::Block);
    const Color fire = db.find("phial_fire")->color;
    EXPECT_EQ(fire.r, 0xe8); EXPECT_EQ(fire.g, 0x64); EXPECT_EQ(fire.b, 0x2c) << "the aspect's colour";
}

TEST(Alchemy, EssenceIsFluidToTheFactory) {
    Factory::AddFluidPrefix("essence_");
    EXPECT_TRUE(Factory::IsFluidItem("essence_fire"));
    EXPECT_FALSE(Factory::IsFluidItem("phial_fire"));
    EXPECT_FALSE(Factory::Accepts(PartType::Chest, "essence_fire")) << "no chest takes it from a conveyor or a hand";
    EXPECT_TRUE(Factory::Accepts(PartType::Chest, "stone"));
}

TEST(Alchemy, ARunCarriesOneAspect) {
    AlchemySettings s; s.pipeMeasures = 8; s.tankMeasures = 20; s.feedMeasures = 4;
    // A distillery, a tank, a cauldron that wants Life: Life goes to the cauldron first, then the tank.
    std::vector<RunMember> run = { Member(RunRole::Distillery, { { "essence_life", 10 }, { "essence_plant", 3 } }), Member(RunRole::Tank),
                                   Member(RunRole::Cauldron, {}, { "essence_life", "essence_order" }) };
    RunPlan p = Alchemy_PlanRun(run, s);
    EXPECT_FALSE(p.refused);
    EXPECT_EQ(p.aspect, "life");
    int toCauldron = 0, toTank = 0;
    for (const RunMove& m : p.moves) { EXPECT_EQ(m.item, "essence_life") << "plant waits"; (m.to == 2 ? toCauldron : toTank) += m.count; }
    EXPECT_EQ(toCauldron, 4) << "up to its feed";
    EXPECT_EQ(toTank, 4) << "the rest of the pass's budget";
    // The tank's aspect wins over the distillery's first essence: Plant waits in the distillery.
    run[1].essence = { { "essence_plant", 5 } };
    p = Alchemy_PlanRun(run, s);
    EXPECT_EQ(p.aspect, "plant");
    for (const RunMove& m : p.moves) EXPECT_EQ(m.item, "essence_plant");
    // Nothing on it: idle.
    p = Alchemy_PlanRun({ Member(RunRole::Tank), Member(RunRole::Outlet) }, s);
    EXPECT_TRUE(p.aspect.empty());
    EXPECT_TRUE(p.moves.empty());
}

// (#2393) A mana mixer is a taker (its inputs, up to a feed of the run's aspect) and a producer (its result goes on to a tank); a coil only produces.
TEST(Alchemy, MixerAndCoilJoinARun) {
    AlchemySettings s; s.pipeMeasures = 8; s.tankMeasures = 20; s.feedMeasures = 4;
    // A tank of Fire feeds the mixer up to its feed, less what already waits in its inputs.
    RunMember mixer = Member(RunRole::Mixer);
    mixer.inEssence = { { "essence_fire", 1 } };
    RunPlan p = Alchemy_PlanRun({ Member(RunRole::Tank, { { "essence_fire", 10 } }), mixer }, s);
    EXPECT_EQ(p.aspect, "fire");
    ASSERT_EQ(p.moves.size(), 1u);
    EXPECT_EQ(p.moves[0].from, 0); EXPECT_EQ(p.moves[0].to, 1); EXPECT_EQ(p.moves[0].count, 3);
    // The mixer's result (Aether) goes to a tank on its own run, and never back into the mixer.
    RunMember made = Member(RunRole::Mixer, { { "essence_aether", 6 } });
    p = Alchemy_PlanRun({ made, Member(RunRole::Tank) }, s);
    EXPECT_EQ(p.aspect, "aether");
    ASSERT_EQ(p.moves.size(), 1u);
    EXPECT_EQ(p.moves[0].from, 0); EXPECT_EQ(p.moves[0].to, 1); EXPECT_EQ(p.moves[0].count, 6);
    // A coil makes Aether into a tank; an empty coil on a run with an empty tank is idle.
    p = Alchemy_PlanRun({ Member(RunRole::Coil, { { "essence_aether", 4 } }), Member(RunRole::Tank) }, s);
    ASSERT_EQ(p.moves.size(), 1u);
    EXPECT_EQ(p.moves[0].count, 4);
    p = Alchemy_PlanRun({ Member(RunRole::Coil), Member(RunRole::Tank) }, s);
    EXPECT_TRUE(p.moves.empty());
}

TEST(Alchemy, MixingIsRefused) {
    AlchemySettings s;
    RunPlan p = Alchemy_PlanRun({ Member(RunRole::Tank, { { "essence_fire", 5 } }), Member(RunRole::Tank, { { "essence_life", 5 } }), Member(RunRole::Outlet) }, s);
    EXPECT_TRUE(p.refused) << "two aspects in its tanks";
    EXPECT_TRUE(p.moves.empty());
    EXPECT_NE(p.why.find("would mix"), std::string::npos) << p.why;
    p = Alchemy_PlanRun({ Member(RunRole::Distillery, { { "essence_fire", 5 } }), Member(RunRole::Tank), Member(RunRole::WaterPump) }, s);
    EXPECT_TRUE(p.refused) << "water and essence never mix";
    EXPECT_TRUE(p.moves.empty());
    // A full tank of the run's aspect takes no more; an outlet spills what is left.
    s.tankMeasures = 5; s.pipeMeasures = 8;
    p = Alchemy_PlanRun({ Member(RunRole::Distillery, { { "essence_fire", 6 } }), Member(RunRole::Tank, { { "essence_fire", 5 } }), Member(RunRole::Outlet) }, s);
    ASSERT_FALSE(p.refused);
    int fromDistillery = 0, fromTank = 0;
    for (const RunMove& m : p.moves) { EXPECT_EQ(m.to, 2) << "the full tank takes none"; (m.from == 0 ? fromDistillery : fromTank) += m.count; }
    EXPECT_EQ(fromDistillery, 6) << "the distillery's essence spills";
    EXPECT_EQ(fromTank, 2) << "the tank drains through the outlet with the rest of the pass's 8";
    // The budget caps a pass: a tank emptying through an outlet.
    s.pipeMeasures = 3;
    p = Alchemy_PlanRun({ Member(RunRole::Tank, { { "essence_fire", 50 } }), Member(RunRole::Outlet) }, s);
    ASSERT_EQ(p.moves.size(), 1u);
    EXPECT_EQ(p.moves[0].count, 3);
}

TEST(Alchemy, APlacementThatWouldMixFluidsIsRefused) { // (#3682)
    PlotSet set;
    Plot* pl = set.createAt(1, { 0, 40, 0 });
    ASSERT_NE(pl, nullptr);
    ASSERT_GE(pl->place({ PartType::Distillery, { 0, 0, 0 }, 0 }), 0);
    for (int x = 2; x <= 3; ++x) ASSERT_GE(pl->place({ PartType::Pipe, { x, 0, 0 }, 0 }), 0);
    const Part pump{ PartType::WaterPump, { 4, 0, 0 }, 0 };
    EXPECT_NE(Alchemy_PlaceRefusal(1, *pl, pump).find("water and essence never mix"), std::string::npos);
    EXPECT_EQ(Alchemy_PlaceRefusal(1, *pl, { PartType::Outlet, { 4, 0, 0 }, 0 }), "") << "an outlet joins nothing";
    // A pipe that joins a pump's pipes to the essence run.
    ASSERT_GE(pl->place({ PartType::WaterPump, { 6, 0, 0 }, 0 }), 0);
    const Part gap{ PartType::Pipe, { 5, 0, 0 }, 0 };
    ASSERT_GE(pl->place({ PartType::Pipe, { 4, 0, 0 }, 0 }), 0);
    EXPECT_NE(Alchemy_PlaceRefusal(1, *pl, gap), "");
    // Once mixed (an older save), the run can still be built on.
    ASSERT_GE(pl->place(gap), 0);
    EXPECT_EQ(Alchemy_PlaceRefusal(1, *pl, { PartType::Pipe, { 3, 0, 1 }, 0 }), "");
    // But not joined to a clean run.
    ASSERT_GE(pl->place({ PartType::Distillery, { 0, 0, 4 }, 0 }), 0);
    for (int x = 2; x <= 3; ++x) ASSERT_GE(pl->place({ PartType::Pipe, { x, 0, 4 }, 0 }), 0);
    for (int z = 1; z <= 2; ++z) ASSERT_GE(pl->place({ PartType::Pipe, { 3, 0, z }, 0 }), 0);
    EXPECT_NE(Alchemy_PlaceRefusal(1, *pl, { PartType::Pipe, { 3, 0, 3 }, 0 }), "");
}

TEST(Alchemy, AJoinedClientLeavesUnseenTanksToTheHost) { // (#3682)
    PlotSet set;
    Plot* pl = set.createAt(1, { 0, 40, 0 });
    ASSERT_NE(pl, nullptr);
    for (int x = 0; x <= 6; ++x) ASSERT_GE(pl->place({ PartType::Pipe, { x, 0, 0 }, 0 }), 0);
    ASSERT_GE(pl->place({ PartType::EssenceTank, { 0, 0, 1 }, 0 }), 0);
    const Part pump{ PartType::WaterPump, { 7, 0, 0 }, 0 };
    const NetRole was = gNetRole;
    gNetRole = NetRole::Client;
    EXPECT_NE(Alchemy_PlaceRefusal(1, *pl, pump), "") << "one tank can't be mixed";
    EXPECT_GE(pl->place({ PartType::EssenceTank, { 4, 0, 1 }, 0 }), 0);
    EXPECT_EQ(Alchemy_PlaceRefusal(1, *pl, pump), "") << "two tanks may be mixed already";
    gNetRole = was;
}

// (#3004) the run-ends test must treat every pump type as a water pump: a RotaryPump joins the run as RunRole::WaterPump.
TEST(Alchemy, EveryPumpTypeIsAWaterPump) {
    EXPECT_TRUE(IsWaterPump(PartType::WaterPump));
    EXPECT_TRUE(IsWaterPump(PartType::HandPump));
    EXPECT_TRUE(IsWaterPump(PartType::RotaryPump)) << "the rotary pump (#1734) pushes water like the electric one";
    EXPECT_FALSE(IsWaterPump(PartType::Pipe));
    EXPECT_FALSE(IsWaterPump(PartType::Outlet));
    EXPECT_FALSE(IsWaterPump(PartType::Distillery));
    AlchemySettings s;
    const RunPlan p = Alchemy_PlanRun({ Member(RunRole::Distillery, { { "essence_life", 5 } }), Member(RunRole::Tank), Member(RunRole::WaterPump) }, s);
    EXPECT_TRUE(p.refused) << "water and essence never mix";
    EXPECT_TRUE(p.moves.empty());
}
#endif
