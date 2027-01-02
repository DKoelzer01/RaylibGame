// recipes/research-unlocks-resolve (#3790): every "recipe:<id>" unlock in resources/data/research.txt must be an
// output of a recipe - a hand-craft row of recipes.txt, a machine row of machine_recipes.txt, or a cauldron row of alchemy.txt - or the unlock is
// silently inert. #3790 added the rows for rifle, shield_module, diving_suit and survey_scanner; this guards the
// class. kKnownGaps are the ids that dangled on 2026-12-14 (#3797: gunpowder, blasting_charge; the rest unfiled);
// when one starts resolving, the check fails so the list stays honest. Data files are CRLF: lines may end in '\r'.
#include "scenario.h"
#include <fstream>
#include <sstream>
#include <set>
#include <string>
#include <vector>

namespace {

const std::set<std::string> kKnownGaps = {};

// The file's lines, '\r' stripped, blank and '#' comment lines skipped.
std::vector<std::string> Lines(const char* path) {
    std::vector<std::string> out;
    std::ifstream f(path);
    std::string l;
    while (std::getline(f, l)) {
        if (!l.empty() && l.back() == '\r') l.pop_back();
        const std::size_t s = l.find_first_not_of(" \t");
        if (s != std::string::npos && l[s] != '#') out.push_back(l);
    }
    return out;
}

// Every recipe output: recipes.txt "<output> <count> = ..." first token; machine_recipes.txt
// "<machine> | <output> <count> | <inputs> | <EU> | <ticks>" second field's first token.
std::set<std::string> Outputs() {
    std::set<std::string> out;
    for (const std::string& l : Lines("resources/data/recipes.txt")) {
        const std::size_t e = l.find_first_of(" \t=");
        if (e != std::string::npos) out.insert(l.substr(0, e));
    }
    for (const std::string& l : Lines("resources/data/machine_recipes.txt")) {
        const std::size_t b1 = l.find('|');
        if (b1 == std::string::npos) continue;
        const std::size_t b2 = l.find('|', b1 + 1);
        if (b2 == std::string::npos) continue;
        std::string f = l.substr(b1 + 1, b2 - b1 - 1);
        const std::size_t s = f.find_first_not_of(" \t");
        if (s == std::string::npos) continue;
        f = f.substr(s);
        const std::size_t e = f.find_first_of(" \t");
        out.insert(f.substr(0, e));
    }
    for (const std::string& l : Lines("resources/data/alchemy.txt")) {
        if (l.rfind("potion ", 0) != 0) continue;
        const std::size_t e = l.find_first_of(" \t|", 7);
        if (e != std::string::npos) out.insert("potion_" + l.substr(7, e - 7));
    }
    return out;
}

std::string Join(const std::vector<std::string>& v) {
    std::string s;
    for (std::size_t i = 0; i < v.size(); ++i) { if (i) s += ", "; s += v[i]; }
    return s;
}

} // namespace

SCENARIO("recipes/research-unlocks-resolve") {
    s.tags = { "craft" }; // runner part 2; a data check, no world (#2249)
    s.needsWorld = false;
    s.step("unlocks resolve", 10.0, [](ScenarioCtx& c) {
        std::vector<std::string> unlocks;
        for (const std::string& l : Lines("resources/data/research.txt")) {
            std::istringstream ws(l);
            std::string tok;
            while (ws >> tok)
                if (tok.rfind("recipe:", 0) == 0) unlocks.push_back(tok.substr(7));
        }
        const std::set<std::string> out = Outputs();
        std::vector<std::string> bad, stale;
        for (const std::string& id : unlocks)
            if (!out.count(id) && !kKnownGaps.count(id)) bad.push_back(id);
        for (const std::string& id : kKnownGaps)
            if (out.count(id)) stale.push_back(id);
        std::vector<std::string> no3790;
        for (const char* id : { "rifle", "shield_module", "diving_suit", "survey_scanner" })
            if (!out.count(id)) no3790.push_back(id);
        c.gt("parsed at least 25 research recipe: unlocks", (double)unlocks.size(), 25.0);
        c.check("every research recipe: unlock resolves or is a known gap", bad.empty(), "unresolved: " + Join(bad));
        c.check("kKnownGaps lists only ids that dangle", stale.empty(), "now resolves, remove it: " + Join(stale));
        c.check("rifle, shield_module, diving_suit, survey_scanner have recipe rows", no3790.empty(), Join(no3790));
        c.note("research.txt: " + std::to_string(unlocks.size()) + " recipe: unlocks; recipe outputs: " + std::to_string(out.size()));
        return true;
    });
}
