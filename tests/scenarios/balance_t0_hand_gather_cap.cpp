// balance/t0-hand-gather-cap (#3671): the tier 0-1 task ladder must stay hand-gatherable. Every `get`/`place` requirement of
// tiers 0 and 1 expands through the recipes.txt and machine_recipes.txt rows (first occurrence of an output wins) down to the
// raw items a player gathers with bare hands and the early machines; the whole sum must stay <= 300 items. A guard on the data:
// the composed tools (stone_pickaxe, bronze_pickaxe) have no recipe, so they stay raw leaves.
#include "scenario.h"
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

namespace {
constexpr int kMaxDepth = 8;     // expansion depth limit: deeper is a chain, not a craft ladder
constexpr int kItemCap = 300;    // the cap on the hand-gathered items of tiers 0-1 (#3671)

struct Requirement { std::string item; int n = 1; };

std::string Trim(const std::string& s) {
    const size_t a = s.find_first_not_of(" \t\r\n");
    if (a == std::string::npos) return "";
    const size_t b = s.find_last_not_of(" \t\r\n");
    return s.substr(a, b - a + 1);
}

std::vector<std::string> Split(const std::string& line) {
    std::vector<std::string> parts;
    std::stringstream ss(line);
    std::string part;
    while (std::getline(ss, part, '|')) parts.push_back(Trim(part));
    return parts;
}

// The hand recipes (recipes.txt): "output N = input N, ..."; a line whose output count carries '%' is skipped; the first
// occurrence of an output item wins. Keyed by output item.
void ParseHandRecipes(const std::string& path, std::map<std::string, std::vector<std::pair<std::string, int>>>& map) {
    std::ifstream f(path);
    if (!f) return;
    std::string line;
    while (std::getline(f, line)) {
        std::string s = line;
        const size_t hash = s.find('#'); // strip from '#' to the end of the line
        if (hash != std::string::npos) s = s.substr(0, hash);
        const size_t eq = s.find('=');
        if (eq == std::string::npos) continue;
        std::vector<std::pair<std::string, int>> out, in;
        { // the outputs "name count": a count carrying '%' skips the line
            std::stringstream ss(Trim(s.substr(0, eq)));
            std::string name, count;
            bool chance = false;
            while (ss >> name >> count) {
                if (count.find('%') != std::string::npos) chance = true;
                else out.push_back({ name, atoi(count.c_str()) });
            }
            if (chance || out.empty()) continue;
        }
        { // the inputs "name count, ..."
            std::stringstream ss(Trim(s.substr(eq + 1)));
            std::string name, count;
            while (ss >> name >> count) in.push_back({ name, atoi(count.c_str()) });
        }
        if (map.count(out[0].first)) continue; // the first occurrence of an output item wins
        map[out[0].first] = in;
    }
}

// The machine recipes (machine_recipes.txt): exactly 5 columns "machine | output N | inputs | ticks | EU"; a 6th column
// (alt, tier) marks an alternate - skip; an input named '-' is skipped; a recipe whose input count carries '%' is skipped;
// the first occurrence of an output wins. Keyed by output item.
void ParseMachineRecipes(const std::string& path, std::map<std::string, std::vector<std::pair<std::string, int>>>& map) {
    std::ifstream f(path);
    if (!f) return;
    std::string line;
    while (std::getline(f, line)) {
        std::string s = line;
        const size_t hash = s.find('#');
        if (hash != std::string::npos) s = s.substr(0, hash);
        const std::vector<std::string> cols = Split(s);
        if (cols.size() != 5) continue; // a 6th column (alt) marks an alternate: skip
        std::vector<std::pair<std::string, int>> out, in;
        { // the outputs "name count": a count carrying '%' (a chance) skips the row
            std::stringstream ss(cols[1]);
            std::string name, count;
            bool chance = false;
            while (ss >> name >> count) {
                if (count.find('%') != std::string::npos) chance = true;
                else out.push_back({ name, atoi(count.c_str()) });
            }
            if (chance || out.empty()) continue;
        }
        { // the inputs "name count, ...": an input named '-' and an input count carrying '%' are skipped
            std::stringstream ss(cols[2]);
            std::string name, count;
            while (ss >> name >> count) {
                if (name == "-") continue;
                if (count.find('%') != std::string::npos) continue;
                in.push_back({ name, atoi(count.c_str()) });
            }
        }
        if (map.count(out[0].first)) continue; // the first occurrence of an output wins
        map[out[0].first] = in;
    }
}

// tiers.txt: a line whose first column is an integer starts a new tier; while the tier is 0 or 1, a "task" line adds a
// requirement from "task | <kind> <target> [n] | text": "get" -> (target, n, default 1), "place" -> (target, 1); any other
// kind is skipped. False when the file cannot be opened (the run works from the repo root, so that fails check 1).
// The whole file is read before any check runs, so a missing file never stops the expansion.
bool ParseTiers(const std::string& path, std::vector<Requirement>& reqs) {
    std::ifstream f(path);
    if (!f) return false;
    std::vector<std::vector<std::string>> lines;
    std::string line;
    while (std::getline(f, line)) lines.push_back(Split(line));
    int tier = -1;
    for (const auto& cols : lines) {
        if (cols.empty()) continue;
        if (!cols[0].empty() && cols[0][0] >= '0' && cols[0][0] <= '9') { // the first column an integer: a new tier
            tier = atoi(cols[0].c_str());
            continue;
        }
        if (tier != 0 && tier != 1) continue; // only the tiers 0-1 are hand-gathered
        if (cols[0] != "task" || cols.size() < 3) continue; // "task | <kind> <target> [n] | text"
        std::stringstream spec(cols[1]);
        std::string kind, target, count;
        spec >> kind >> target >> count;
        if (target.empty()) continue;
        if (kind == "get") reqs.push_back({ target, count.empty() ? 1 : atoi(count.c_str()) });
        else if (kind == "place") reqs.push_back({ target, 1 }); // one machine placed
    }
    return true;
}

// The expansion of one requirement: the hand and machine recipe maps keyed by output item, the raw items gathered
// (item -> need), and the per-requirement recursion stack (an item on it again is a cycle).
struct Expansion {
    const std::map<std::string, std::vector<std::pair<std::string, int>>>& hand;
    const std::map<std::string, std::vector<std::pair<std::string, int>>>& machine;
    std::map<std::string, long> raw;
    std::set<std::string> stack;
    bool cycle = false;

    Expansion(const std::map<std::string, std::vector<std::pair<std::string, int>>>& h, const std::map<std::string, std::vector<std::pair<std::string, int>>>& m) : hand(h), machine(m) {}

    void Expand(const std::string& item, long need, int depth) {
        if (need <= 0) return; // nothing to gather
        if (depth > kMaxDepth || stack.count(item)) { cycle = true; return; } // deeper than a craft ladder, or a cycle: stop
        stack.insert(item);
        auto hit = hand.find(item);
        const bool inHand = hit != hand.end();
        if (!inHand) hit = machine.find(item);
        const bool found = inHand || hit != machine.end();
        if (found) { // a recipe of the item: whole crafts rounded up, every input at the next depth
            const long outN = hit->second.empty() ? 1 : (long)hit->second[0].second;
            const long crafts = outN > 0 ? (need + outN - 1) / outN : need;
            for (const auto& input : hit->second) Expand(input.first, crafts * (long)input.second, depth + 1);
        }
        else raw[item] += need; // no recipe: a raw leaf, gathered as it stands
        stack.erase(item);
    }
};
}

SCENARIO("balance/t0-hand-gather-cap") {
    s.needsWorld = false; // (#2249) no world: the data is read from the working directory (the repo root)
    s.tags = { "local" }; // data-only guard (reads resources/data): no runner step needed
    s.step("sum tiers 0-1 task requirements expanded to raw items; at most 300", 15.0, [](ScenarioCtx& c) {
        // Everything is read and expanded on the first call: the step is done in one frame.
        std::vector<Requirement> reqs;
        const bool tiersOpened = ParseTiers("resources/data/tiers.txt", reqs);
        std::map<std::string, std::vector<std::pair<std::string, int>>> hand, machine;
        ParseHandRecipes("resources/data/recipes.txt", hand);
        ParseMachineRecipes("resources/data/machine_recipes.txt", machine);

        Expansion ex(hand, machine);
        for (const Requirement& r : reqs) { ex.stack.clear(); ex.Expand(r.item, r.n, 0); } // a fresh stack per requirement
        long total = 0;
        for (const auto& kv : ex.raw) total += kv.second;

        if (!tiersOpened) { c.check("tiers 0-1 tasks parsed", false, "resources/data/tiers.txt could not be opened"); return true; }
        if (!c.check("tiers 0-1 tasks parsed", !reqs.empty(), std::to_string(reqs.size()) + " requirements from tiers 0-1")) return true;
        if (!c.check("no recipe cycles in tiers 0-1 requirements", !ex.cycle, "a requirement expands through itself")) return true;
        c.check("tiers 0-1 hand-gathered raw items <= 300 (#3671)", total <= kItemCap, std::to_string(total) + " items over " + std::to_string(ex.raw.size()) + " raw items");
        for (const auto& kv : ex.raw) printf("balance/t0-hand-gather-cap: raw %s %ld\n", kv.first.c_str(), kv.second);
        printf("balance/t0-hand-gather-cap: total %ld items over %zu raw items (cap %d)\n", total, ex.raw.size(), kItemCap);
        return true;
    });
}
