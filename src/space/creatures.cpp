// Creature framework (#1223): see creatures.h.
#include "creatures.h"
#include "menace.h"
#include "rangedweapons.h"
#include "underground.h"

#include <raymath.h>
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>

namespace {
std::string Trim(const std::string& s) {
    const size_t a = s.find_first_not_of(" \t\r\n"), b = s.find_last_not_of(" \t\r\n");
    return a == std::string::npos ? std::string() : s.substr(a, b - a + 1);
}
std::vector<std::string> SplitOn(const std::string& s, char sep) {
    std::vector<std::string> out;
    size_t start = 0, at;
    while ((at = s.find(sep, start)) != std::string::npos) { out.push_back(Trim(s.substr(start, at - start))); start = at + 1; }
    out.push_back(Trim(s.substr(start)));
    return out;
}
std::string ReadFile(const char* path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) return {};
    std::stringstream ss; ss << f.rdbuf();
    return ss.str();
}
bool ToFloat(const std::string& v, float& out) { char* end = nullptr; out = strtof(v.c_str(), &end); return end && end != v.c_str() && *end == '\0'; }
} // namespace

extern int worldDifficulty; // survival.cpp: 0 peaceful, 1 normal, 2 hard, 3 easy

// ---- Factions ----
int FactionTable::find(const std::string& name) const {
    for (size_t i = 0; i < names.size(); ++i) if (names[i] == name) return (int)i;
    return -1;
}

int FactionTable::add(const std::string& name) {
    const int f = find(name);
    if (f >= 0) return f;
    const size_t n = names.size();
    std::vector<Stance> grown((n + 1) * (n + 1), Stance::Neutral);
    for (size_t a = 0; a < n; ++a) for (size_t b = 0; b < n; ++b) grown[a * (n + 1) + b] = m[a * n + b];
    m.swap(grown);
    names.push_back(name);
    return (int)n;
}

Stance FactionTable::stance(int a, int b) const {
    const int n = (int)names.size();
    if (a < 0 || b < 0 || a >= n || b >= n) return Stance::Neutral;
    if (a == b) return Stance::Friendly;
    return m[a * n + b];
}

void FactionTable::set(int a, int b, Stance s) {
    const int n = (int)names.size();
    if (a >= 0 && b >= 0 && a < n && b < n) m[a * n + b] = s;
}

bool Factions_Parse(const std::string& text, FactionTable& out, std::string* error) {
    std::istringstream in(text);
    std::string line;
    int lineNo = 0;
    while (std::getline(in, line)) {
        ++lineNo;
        line = Trim(line);
        if (line.empty() || line[0] == '#') continue;
        const auto parts = SplitOn(line, '|');
        if (parts[0].empty()) { if (error) *error = "line " + std::to_string(lineNo) + ": no faction"; return false; }
        const int self = out.add(parts[0]);
        for (size_t k = 1; k < parts.size(); ++k) {
            const size_t colon = parts[k].find(':');
            if (colon == std::string::npos) { if (error) *error = "line " + std::to_string(lineNo) + ": '" + parts[k] + "' needs 'stance: factions'"; return false; }
            const std::string what = Trim(parts[k].substr(0, colon));
            Stance st;
            if (what == "hostile") st = Stance::Hostile;
            else if (what == "fears") st = Stance::Fears;
            else if (what == "friendly") st = Stance::Friendly;
            else if (what == "neutral") st = Stance::Neutral;
            else { if (error) *error = "line " + std::to_string(lineNo) + ": unknown stance '" + what + "'"; return false; }
            for (const std::string& other : SplitOn(parts[k].substr(colon + 1), ','))
                if (!other.empty()) { const int o = out.add(other); out.set(self, o, st); }
        }
    }
    return true;
}

const FactionTable& Factions() {
    static FactionTable t;
    static bool loaded = false;
    if (!loaded) {
        loaded = true;
        std::string err;
        if (!Factions_Parse(ReadFile("resources/data/factions.txt"), t, &err)) fprintf(stderr, "factions.txt: %s\n", err.c_str());
        t.add("player");
    }
    return t;
}

int Faction_Player() { return Factions().find("player"); }

// ---- Species data ----
const char* Move_Name(MoveKind k) {
    switch (k) {
        case MoveKind::Light: return "light";
        case MoveKind::Circle: return "circle";
        case MoveKind::BackOff: return "back";
        case MoveKind::Heavy: return "heavy";
        case MoveKind::Feint: return "feint";
        default: break; // Approach (and Count): the plain strike the picker falls back to
    }
    return "approach";
}

bool Creatures_ParseLine(const std::string& line, CreatureSpec& c, std::string* error, int difficulty) {
    const auto parts = SplitOn(line, '|');
    if (parts.size() < 2 || parts[0].empty() || parts[1].empty()) { if (error) *error = "needs 'id | faction | key=value ...'"; return false; }
    c = CreatureSpec{};
    c.id = parts[0];
    c.faction = parts[1];
    c.rowLine = line;
    auto fail = [&](const std::string& why) { if (error) *error = c.id + ": " + why; return false; };
    std::string rest;
    for (size_t k = 2; k < parts.size(); ++k) rest += parts[k] + " ";
    std::istringstream ws(rest);
    std::string tok;
    auto apply = [&](CreatureSpec& c, const std::string& k, const std::string& v) -> bool {
        float f = 0.0f;
        auto num = [&](float& dst) { if (!ToFloat(v, f)) return false; dst = f; return true; };
        bool ok = true;
        if (k == "aggro") {
            if (v == "passive") c.aggro = Aggro::Passive; else if (v == "defensive") c.aggro = Aggro::Defensive;
            else if (v == "territorial") c.aggro = Aggro::Territorial; else if (v == "predator") c.aggro = Aggro::Predator; else ok = false;
        } else if (k == "range") ok = num(c.aggroRange);
        else if (k == "chase") ok = num(c.chaseRange);
        else if (k == "angry") ok = num(c.angryTime);
        else if (k == "retreat") ok = num(c.retreatAt);
        else if (k == "threat") ok = num(c.threat);
        else if (k == "sight") ok = num(c.sight);
        else if (k == "darksight") ok = num(c.darkSight);
        else if (k == "hearing") ok = num(c.hearing);
        else if (k == "light") { if (v == "none") c.light = LightPref::None; else if (v == "avoids") c.light = LightPref::Avoids; else if (v == "drawn") c.light = LightPref::Drawn; else ok = false; }
        else if (k == "sleeps") c.sleepsByDay = v == "day" || v == "1";
        else if (k == "fire") c.fireScares = v == "scares" || v == "1";
        else if (k == "firesafe") c.fireSafe = !(v == "0" || v == "no");
        else if (k == "elite") c.elite = !(v == "0" || v == "no");
        else if (k == "shield") ok = num(c.frontShield);
        else if (k == "shieldarc") ok = num(c.shieldArcDeg);
        else if (k == "wake") { c.wakeByLight = v == "light"; ok = v == "light" || v == "none"; }
        else if (k == "wakerange") ok = num(c.wakeRange);
        else if (k == "rare") { // item:n:chance,...
            for (const std::string& p : SplitOn(v, ',')) {
                const auto f = SplitOn(p, ':');
                float n = 1.0f, ch = 0.0f;
                if (f.size() != 3 || f[0].empty() || !ToFloat(f[1], n) || !ToFloat(f[2], ch)) { ok = false; break; }
                c.rare.push_back({ f[0], (int)n, ch });
            }
        }
        else if (k == "essence") { // aspect:n:chance,... (#2405)
            for (const std::string& p : SplitOn(v, ',')) {
                const auto f = SplitOn(p, ':');
                float n = 1.0f, ch = 0.0f;
                if (f.size() != 3 || f[0].empty() || !ToFloat(f[1], n) || !ToFloat(f[2], ch)) { ok = false; break; }
                c.rare.push_back({ "essence_" + f[0], (int)n, ch, true });
            }
        }
        else if (k == "ceiling") c.ceiling = v == "1" || v == "yes";
        else if (k == "drop") ok = num(c.dropScale);
        else if (k == "droprange") ok = num(c.dropRange);
        else if (k == "burst") c.burst = v == "1" || v == "yes";
        else if (k == "group") { float n = 1.0f; ok = num(n); c.group = std::max(1, (int)n); }
        else if (k == "thrower") c.thrower = v == "1" || v == "yes";
        else if (k == "thief") c.thief = v == "1" || v == "yes";
        else if (k == "ranged") {
            if (v == "1" || v == "yes") c.ranged = true;
            else if (v == "0" || v == "no") c.ranged = false;
            else {
                const Launcher* l = Launcher_Find(v);
                if (!l) {
                    // Unknown launcher id: keep the row with ranged off rather than failing it.
                    TraceLog(LOG_ERROR, "creatures.txt: creature '%s' names unknown launcher ranged=%s; kept with ranged off", c.id.c_str(), v.c_str());
                    c.ranged = false;
                } else {
                    c.launcher = v;
                    c.throwDamage = l->shotDamage;
                    c.throwMin = l->rangeMin;
                    c.throwRange = l->rangeMax;
                    c.throwWindUp = l->windUp;
                    c.throwCooldown = l->rate;
                    c.dart = l->kind == "dart";
                    if (l->speedFull > 0.0f) c.dartSpeed = l->speedFull;
                    if (l->cls == LauncherClass::Turret) c.ranged = true;
                }
            }
        }
        else if (k == "dart") c.dart = v == "1" || v == "yes";
        else if (k == "dartspeed") ok = num(c.dartSpeed);
        else if (k == "immune") { for (const std::string& s : SplitOn(v, ',')) { if (s == "bleed") c.immuneBleed = true; else if (s == "poison") c.immunePoison = true; else ok = false; } }
        else if (k == "torch") c.torch = v == "1" || v == "yes";
        else if (k == "split") c.split = v == "1" || v == "yes";
        else if (k == "wet") c.wet = v == "1" || v == "yes";
        else if (k == "corrode") { float n = 0.0f; ok = num(n); c.corrode = (int)n; }
        else if (k == "throw") ok = num(c.throwDamage);
        else if (k == "throwmin") ok = num(c.throwMin);
        else if (k == "throwrange") ok = num(c.throwRange);
        else if (k == "throwwindup") ok = num(c.throwWindUp);
        else if (k == "throwcooldown") ok = num(c.throwCooldown);
        else if (k == "squad") c.squad = v == "1" || v == "yes";
        else if (k == "memory") c.memory = v == "1" || v == "yes";
        else if (k == "squadtokens") { float n = 2.0f; ok = num(n) && n >= 1.0f; c.squadTokens = (int)n; }
        else if (k == "squadflankcircle") ok = num(c.squadFlankCircle);
        else if (k == "squadflankattack") ok = num(c.squadFlankAttack);
        else if (k == "squadbackmargin") ok = num(c.squadBackMargin);
        else if (k == "damage") ok = num(c.damage);
        else if (k == "reach") ok = num(c.reach);
        else if (k == "windup") ok = num(c.windUp);
        else if (k == "cooldown") ok = num(c.cooldown);
        else if (k == "mv_light") ok = num(c.mvLight);
        else if (k == "mv_circle") ok = num(c.mvCircle);
        else if (k == "mv_back") ok = num(c.mvBack);
        else if (k == "mv_heavy") ok = num(c.mvHeavy);
        else if (k == "mv_feint") ok = num(c.mvFeint);
        else if (k == "cunning") ok = num(c.cunning) && c.cunning >= 0.0f && c.cunning <= 1.0f;
        else if (k == "mind") { ok = Mind_FromName(v, c.mind); if (ok) c.mindSet = true; }
        else if (k == "pers") { // (#3249) name:share:aggression:caution:patience:cunning[:stance/sound]
            const auto f = SplitOn(v, ':');
            Personality p;
            if (f.size() < 6 || f.size() > 7 || f[0].empty()) ok = false;
            else {
                p.name = f[0];
                float share, aggr, ca, pa, cu;
                if (!ToFloat(f[1], share) || !ToFloat(f[2], aggr) || !ToFloat(f[3], ca) || !ToFloat(f[4], pa) || !ToFloat(f[5], cu)) ok = false;
                else if (share <= 0.0f || aggr < 0.0f || aggr > 1.0f || ca < 0.0f || ca > 1.0f || pa < 0.0f || pa > 1.0f || cu < 0.0f || cu > 1.0f) ok = false;
                else {
                    p.share = share; p.k.aggression = aggr; p.k.caution = ca; p.k.patience = pa; p.k.cunning = cu;
                    if (f.size() == 7) {
                        const size_t slash = f[6].find('/');
                        if (slash == std::string::npos) ok = false;
                        else { p.tellStance = f[6].substr(0, slash); p.tellSound = f[6].substr(slash + 1); }
                    }
                }
            }
            if (ok) c.personalities.push_back(p); // one per pers= key; a bad value only sets ok (the other keys fall through)
        }
        else if (k == "mt_circlerange") ok = num(c.mt.circleRange);
        else if (k == "mt_backrange") ok = num(c.mt.backRange);
        else if (k == "mt_avoidheavy") ok = num(c.mt.avoidHeavy);
        else if (k == "mt_avoidfeint") ok = num(c.mt.avoidFeint);
        else if (k == "mt_avoidcircle") ok = num(c.mt.avoidCircle);
        else if (k == "mt_swingback") ok = num(c.mt.swingBack);
        else if (k == "mt_swingheavy") ok = num(c.mt.swingHeavy);
        else if (k == "mt_swingcircle") ok = num(c.mt.swingCircle);
        else if (k == "mt_calmafter") ok = num(c.mt.calmAfter);
        else if (k == "mt_calmheavy") ok = num(c.mt.calmHeavy);
        else if (k == "mt_calmlight") ok = num(c.mt.calmLight);
        else if (k == "mt_swingdecay") ok = num(c.mt.swingDecay);
        else if (k == "mt_avoiddecay") ok = num(c.mt.avoidDecay);
        else if (k == "mt_circlelen") ok = num(c.mt.circleLen);
        else if (k == "mt_circlevar") ok = num(c.mt.circleVar);
        else if (k == "mt_backlen") ok = num(c.mt.backLen);
        else if (k == "mt_backvar") ok = num(c.mt.backVar);
        else if (k == "mt_circlespeed") ok = num(c.mt.circleSpeed);
        else if (k == "mt_backspeed") ok = num(c.mt.backSpeed);
        else if (k == "mt_repickmin") ok = num(c.mt.repickMin);
        else if (k == "mt_repickvar") ok = num(c.mt.repickVar);
        else if (k == "mt_approachrepick") ok = num(c.mt.approachRepick);
        else if (k == "mt_feintbreak") ok = num(c.mt.feintBreak);
        else if (k == "mt_efflow") ok = num(c.mt.effLow);
        else if (k == "mt_effback") ok = num(c.mt.effBack);
        else if (k == "mt_effattack") ok = num(c.mt.effAttack);
        else if (k == "mt_effdecay") ok = num(c.mt.effDecay);
        else if (k == "cn_recoverattack") ok = num(c.cn.recoverAttack);
        else if (k == "cn_windback") ok = num(c.cn.windBack);
        else if (k == "cn_windattack") ok = num(c.cn.windAttack);
        else if (k == "cn_guardfeint") ok = num(c.cn.guardFeint);
        else if (k == "cn_guardcircle") ok = num(c.cn.guardCircle);
        else if (k == "cn_guardlight") ok = num(c.cn.guardLight);
        else if (k == "cn_guardheavy") ok = num(c.cn.guardHeavy);
        else if (k == "cn_windedattack") ok = num(c.cn.windedAttack);
        else if (k == "cn_outreachback") ok = num(c.cn.outreachBack);
        else if (k == "cn_outreachcircle") ok = num(c.cn.outreachCircle);
        else if (k == "cn_hurtbelow") ok = num(c.cn.hurtBelow);
        else if (k == "cn_hurtback") ok = num(c.cn.hurtBack);
        else if (k == "cn_hurtattack") ok = num(c.cn.hurtAttack);
        else if (k == "cn_allyattack") ok = num(c.cn.allyAttack);
        else if (k == "cn_spearcircle") ok = num(c.cn.spearCircle);
        else if (k == "cn_spearclose") ok = num(c.cn.spearClose);
        else if (k == "cn_knifeback") ok = num(c.cn.knifeBack);
        else if (k == "cn_knifelight") ok = num(c.cn.knifeLight);
        else if (k == "cn_knifeedge") ok = num(c.cn.knifeEdge);
        else if (k == "cn_twohandfeint") ok = num(c.cn.twoHandFeint);
        else if (k == "cn_twohandpunish") ok = num(c.cn.twoHandPunish);
        else if (k == "cn_shieldcircle") ok = num(c.cn.shieldCircle);
        else if (k == "cn_shieldheavy") ok = num(c.cn.shieldHeavy);
        else if (k == "cn_aimclose") ok = num(c.cn.aimClose);
        else if (k == "cn_aimcircle") ok = num(c.cn.aimCircle);
        else if (k == "cn_aimback") ok = num(c.cn.aimBack);
        else if (k == "heavywind") ok = num(c.heavyWind);
        else if (k == "heavydamage") ok = num(c.heavyDamage);
        else if (k == "feintgap") ok = num(c.feintGap);
        else if (k == "knock") ok = num(c.knockback);
        else if (k == "charge") ok = num(c.charge); // (#3250)
        else if (k == "chargemin") ok = num(c.chargeMin);
        else if (k == "chargewind") ok = num(c.chargeWindUp);
        else if (k == "chargespeed") ok = num(c.chargeSpeed) && c.chargeSpeed > 0.0f;
        else if (k == "chargecooldown") ok = num(c.chargeCooldown);
        else if (k == "poise") ok = num(c.poise);
        else if (k == "parry_resist") c.parryResist = v == "1" || v == "yes";
        else if (k == "bite") c.bite = v == "1" || v == "yes";
        else if (k == "type") {
            ok = false;
            for (int t = 0; t < (int)DamageType::Count; ++t) if (v == DamageType_Name((DamageType)t)) { c.type = (DamageType)t; ok = true; }
        } else if (k == "armour") ok = num(c.resist.armour);
        else if (k == "resist") { // type:share,type:share
            for (const std::string& p : SplitOn(v, ',')) {
                const size_t colon = p.find(':');
                bool found = false; float share = 0.0f;
                if (colon != std::string::npos && ToFloat(p.substr(colon + 1), share))
                    for (int t = 0; t < (int)DamageType::Count; ++t) if (p.substr(0, colon) == DamageType_Name((DamageType)t)) { c.resist.r[t] = share; found = true; }
                if (!found) { ok = false; break; }
            }
        } else if (k == "habitat") {
            if (v == "surface") c.habitat = Habitat::Surface; else if (v == "night") c.habitat = Habitat::Night; else if (v == "cave") c.habitat = Habitat::Cave;
            else if (v == "mouth") c.habitat = Habitat::Mouth; else if (v == "dungeon") c.habitat = Habitat::Dungeon; else ok = false;
        } else if (k == "depth") { // min-max (m)
            const size_t dash = v.find('-');
            ok = dash != std::string::npos && ToFloat(v.substr(0, dash), c.depthMin) && ToFloat(v.substr(dash + 1), c.depthMax);
        } else if (k == "dark") ok = num(c.darkMax);
        else if (k == "cap") { float n = 0.0f; ok = num(n); c.capPerChunk = (int)n; }
        else if (k == "respawn") ok = num(c.respawn);
        else if (k == "nests") c.nests = v == "1" || v == "yes";
        else if (k == "region") { // (#1740) region=karst,flooded: the underground regions it spawns in (underground.h names)
            static_assert((int)UndergroundRegion::Count <= 32, "CreatureSpec::regions is a 32-bit mask");
            c.regions = 0;
            for (const std::string& name : SplitOn(v, ',')) {
                bool found = false;
                for (int r = 0; r < (int)UndergroundRegion::Count; ++r)
                    if (name == UndergroundRegion_Name((UndergroundRegion)r)) { c.regions |= 1u << r; found = true; }
                if (!found) { ok = false; break; }
            }
        }
        else if (k == "loot") { // item:n,item:n
            for (const std::string& p : SplitOn(v, ',')) {
                const size_t colon = p.find(':');
                float n = 1.0f;
                if (p.empty() || (colon != std::string::npos && !ToFloat(p.substr(colon + 1), n))) { ok = false; break; }
                c.loot.push_back({ p.substr(0, colon), (int)n });
            }
        } else if (k == "say_windup" || k == "say_hit") { // (#1635) '_' for spaces
            std::string t = v;
            std::replace(t.begin(), t.end(), '_', ' ');
            (k == "say_windup" ? c.sayWindup : c.sayHit) = t;
        } else if (k.rfind("sound_", 0) == 0) {
            static const char* kNames[6] = { "idle", "alert", "telegraph", "hurt", "death", "warn" };
            ok = false;
            for (int e = 0; e < 6; ++e) if (k.substr(6) == kNames[e]) { c.sounds[e] = v; ok = true; }
        } else return fail("unknown key '" + k + "'");
        if (!ok) return fail("bad value for " + k + ": '" + v + "'");
        return true;
    };
    bool cunningAnyDifficulty = false; // (#3280) a cunning@<difficulty>= override above 0 counts for the default mind on every difficulty
    std::vector<std::pair<std::string, std::string>> overrides; // key@difficulty tokens for `difficulty`
    while (ws >> tok) {
        const size_t eq = tok.find('=');
        if (eq == std::string::npos) return fail("'" + tok + "' is not key=value");
        const std::string k = tok.substr(0, eq), v = tok.substr(eq + 1);
        const size_t at = k.find('@');
        if (at == std::string::npos) { if (!apply(c, k, v)) return false; continue; }
        const std::string suffix = k.substr(at + 1), key = k.substr(0, at);
        if (key == "mind") return fail("mind has no per-difficulty override: it is the same on every difficulty");
        const int d = Difficulty_Index(suffix);
        if (d < 0) return fail("unknown difficulty '" + suffix + "' in '" + k + "' (peaceful, easy, normal, hard)");
        CreatureSpec scratch; // every override is checked, whichever difficulty it is for
        if (!apply(scratch, key, v)) return false;
        if (key == "cunning" && scratch.cunning > 0.0f) cunningAnyDifficulty = true;
        if (d == difficulty) overrides.push_back({ key, v });
    }
    for (const auto& o : overrides) {
        if (!apply(c, o.first, o.second)) return false;
        if (o.first == "cunning") c.mdCunningOverride = true;       // (#3294) the row's own exception wins over the mind_difficulty.txt table
        else if (o.first == "squadtokens") c.mdTokensOverride = true;
    }
    if (!c.mindSet) c.mind = (c.cunning > 0.0f || cunningAnyDifficulty) ? Mind::Cunning2 : Mind::Beast;
    return true;
}

// (#3265) Per-difficulty tuning (difficulty.txt): peaceful = the Peaceful world, normal, hard.
int Difficulty_Index(const std::string& name) {
    if (name == "peaceful") return 0;
    if (name == "normal") return 1;
    if (name == "hard") return 2;
    if (name == "easy") return 3;
    return -1;
}

bool Difficulty_ParseTable(const std::string& text, DifficultyTable& out, std::string* error) {
    std::istringstream in(text);
    std::string line;
    while (std::getline(in, line)) {
        line = Trim(line);
        if (line.empty() || line[0] == '#') continue;
        const auto parts = SplitOn(line, '|');
        if (parts.size() != 2) { if (error) *error = "needs 'difficulty | key=value ...'"; return false; }
        const int d = Difficulty_Index(parts[0]);
        if (d < 0) { if (error) *error = "unknown difficulty '" + parts[0] + "'"; return false; }
        std::istringstream ws(parts[1]);
        std::string tok;
        while (ws >> tok) {
            const size_t eq = tok.find('=');
            if (eq == std::string::npos) { if (error) *error = parts[0] + ": unknown key '" + tok + "'"; return false; }
            const std::string k = tok.substr(0, eq), v = tok.substr(eq + 1);
            float f = 0.0f;
            if (!ToFloat(v, f)) { if (error) *error = parts[0] + ": bad value for " + k + ": '" + v + "'"; return false; }
            if (k == "react") { if (f < 0.0f) { if (error) *error = parts[0] + ": bad value for " + k + ": '" + v + "'"; return false; } out.t[d].react = f; }
            else if (k == "sight" || k == "hearing" || k == "cooldown") {
                if (f <= 0.0f) { if (error) *error = parts[0] + ": bad value for " + k + ": '" + v + "'"; return false; }
                if (k == "sight") out.t[d].sight = f; else if (k == "hearing") out.t[d].hearing = f; else out.t[d].cooldown = f;
            } else { if (error) *error = parts[0] + ": unknown key '" + k + "'"; return false; }
        }
    }
    return true;
}

const DifficultyTable& Difficulty_Table() {
    static DifficultyTable t;
    static bool loaded = false;
    if (!loaded) {
        loaded = true;
        std::string err;
        if (!Difficulty_ParseTable(ReadFile("resources/data/difficulty.txt"), t, &err)) {
            fprintf(stderr, "difficulty.txt: %s\n", err.c_str());
            t = DifficultyTable{}; // a bad line: the defaults, not half a table
        }
    }
    return t;
}

const DifficultyTune& Difficulty_Tune(int d) { return Difficulty_Table().t[std::clamp(d, 0, kDifficulties - 1)]; }

float Difficulty_ReactDelay(int d) { return Difficulty_Tune(d).react; }

void Difficulty_Apply(CreatureSpec& c, int d) {
    const DifficultyTune& t = Difficulty_Tune(d);
    c.sight *= t.sight;
    c.hearing *= t.hearing;
    c.cooldown *= t.cooldown;
}

// (#3294) Per-difficulty tuning of the mind features (mind_difficulty.txt).
MindDiffTable::MindDiffTable() {
    t[0].aimSigma = 0.0f; // deg: peaceful never errs
    t[2].habitCap = 2.0f; t[2].habitEvidence = 2.0f; t[2].habitTau = 30.0f; t[2].aimSigma = 2.0f; t[2].tokenBigBonus = 1; // hard
    t[3].cunningCap = 0.5f; t[3].habitCap = 1.25f; t[3].habitEvidence = 5.0f; t[3].habitTau = 10.0f; t[3].aimSigma = 6.0f; t[3].tokenDelta = -1; // easy
}

bool MindDiff_ParseTable(const std::string& text, MindDiffTable& out, std::string* error) {
    std::istringstream in(text);
    std::string line;
    while (std::getline(in, line)) {
        line = Trim(line);
        if (line.empty() || line[0] == '#') continue;
        const auto parts = SplitOn(line, '|');
        if (parts.size() != 2) { if (error) *error = "needs 'difficulty | key=value ...'"; return false; }
        const int d = Difficulty_Index(parts[0]);
        if (d < 0) { if (error) *error = "unknown difficulty '" + parts[0] + "'"; return false; }
        std::istringstream ws(parts[1]);
        std::string tok;
        while (ws >> tok) {
            const size_t eq = tok.find('=');
            if (eq == std::string::npos) { if (error) *error = parts[0] + ": unknown key '" + tok + "'"; return false; }
            const std::string k = tok.substr(0, eq), v = tok.substr(eq + 1);
            float f = 0.0f;
            if (!ToFloat(v, f)) { if (error) *error = parts[0] + ": bad value for " + k + ": '" + v + "'"; return false; }
            if (k == "cunning_cap" || k == "habit_cap" || k == "habit_evidence" || k == "habit_tau") {
                if (f <= 0.0f) { if (error) *error = parts[0] + ": bad value for " + k + ": '" + v + "'"; return false; }
                if (k == "cunning_cap") out.t[d].cunningCap = f;
                else if (k == "habit_cap") out.t[d].habitCap = f;
                else if (k == "habit_evidence") out.t[d].habitEvidence = f;
                else out.t[d].habitTau = f;
            } else if (k == "aim_sigma") {
                if (f < 0.0f) { if (error) *error = parts[0] + ": bad value for " + k + ": '" + v + "'"; return false; }
                out.t[d].aimSigma = f;
            } else if (k == "tokens_delta" || k == "tokens_big_bonus") {
                if (k == "tokens_delta") out.t[d].tokenDelta = (int)f; else out.t[d].tokenBigBonus = (int)f;
            } else if (k == "tokens_big_at") {
                if (f < 1.0f) { if (error) *error = parts[0] + ": bad value for " + k + ": '" + v + "'"; return false; }
                out.t[d].tokenBigAt = (int)f;
            } else { if (error) *error = parts[0] + ": unknown key '" + k + "'"; return false; }
        }
    }
    return true;
}

const MindDiffTable& MindDiff_Table() {
    static MindDiffTable t;
    static bool loaded = false;
    if (!loaded) {
        loaded = true;
        std::string err;
        if (!MindDiff_ParseTable(ReadFile("resources/data/mind_difficulty.txt"), t, &err)) {
            fprintf(stderr, "mind_difficulty.txt: %s\n", err.c_str());
            t = MindDiffTable{}; // a bad line: the defaults, not half a table
        }
    }
    return t;
}

const MindDiffTune& MindDiff_Tune(int d) { return MindDiff_Table().t[std::clamp(d, 0, kDifficulties - 1)]; }

void MindDiff_Apply(CreatureSpec& c, int d) { c.md = MindDiff_Tune(d); }

bool Creature_ResolveFor(const std::string& id, int d, CreatureSpec& out) {
    const CreatureSpec* row = Creature_Spec(id);
    if (row == nullptr) return false;
    std::string err;
    if (!Creatures_ParseLine(row->rowLine, out, &err, d)) return false;
    Difficulty_Apply(out, d);
    MindDiff_Apply(out, d);
    out.factionIdx = row->factionIdx;
    return true;
}

int Squad_Tokens(const CreatureSpec& c, int members) {
    if (c.mdTokensOverride) return c.squadTokens;
    return std::max(1, c.squadTokens + c.md.tokenDelta + (members >= c.md.tokenBigAt ? c.md.tokenBigBonus : 0));
}

float Mind_EffCunningCap(const CreatureSpec& c) {
    return Mind_CunningCap(c.mind) * (c.mdCunningOverride ? 1.0f : c.md.cunningCap);
}

// (#3294) What the mind features of one species amount to at one difficulty: the aim spread the table's sigma gives in
// practice, the caps and the tokens a group of `members` fights with.
bool MindDiff_Measure(const std::string& species, int d, int members, MindDiffMeasure& out) {
    CreatureSpec c;
    if (!Creature_ResolveFor(species, d, c)) return false;
    out.tokens = Squad_Tokens(c, members);
    out.cunningCap = Mind_EffCunningCap(c);
    out.habitUp = c.md.habitCap - 1.0f;
    out.habitEvidence = c.md.habitEvidence;
    out.habitTau = c.md.habitTau;
    // The spread Aim_Error really gives at this sigma: 4000 draws from a fixed seed, mean-removed sd of yaw in deg.
    uint32_t rng = 12345u;
    double sum = 0.0, sumSq = 0.0;
    for (int i = 0; i < 4000; ++i) {
        float yaw = 0.0f, pitch = 0.0f;
        Aim_Error(rng, Aim_SigmaDeg(d), yaw, pitch);
        const double yd = (double)yaw * (180.0 / PI); // deg
        sum += yd; sumSq += yd * yd;
    }
    const double mean = sum / 4000.0;
    out.aimSigmaDeg = (float)sqrt(std::max(0.0, sumSq / 4000.0 - mean * mean)); // deg
    return true;
}

bool Creatures_On() {
    static const bool on = !(getenv("RAYLIBGAME_CREATURES") && getenv("RAYLIBGAME_CREATURES")[0] == '0');
    return on;
}

static int gResolvedFor = -1; // (#3265) the difficulty AllMut()'s rows are resolved for
static std::vector<CreatureSpec>& AllMut() {
    static std::vector<CreatureSpec> all;
    static bool loaded = false;
    const int d = std::clamp(worldDifficulty, 0, kDifficulties - 1);
    if (!loaded) {
        loaded = true;
        gResolvedFor = d;
        std::istringstream in(ReadFile("resources/data/creatures.txt"));
        std::string line;
        while (std::getline(in, line)) {
            const std::string t = Trim(line);
            if (t.empty() || t[0] == '#') continue;
            CreatureSpec c; std::string err;
            if (!Creatures_ParseLine(t, c, &err, d)) { fprintf(stderr, "creatures.txt: %s\n", err.c_str()); continue; }
            Difficulty_Apply(c, d);
            MindDiff_Apply(c, d);
            c.factionIdx = Factions().find(c.faction);
            if (c.factionIdx < 0) fprintf(stderr, "creatures.txt: %s: faction '%s' is not in factions.txt\n", c.id.c_str(), c.faction.c_str());
            all.push_back(c);
        }
    } else if (gResolvedFor != d) { // the world's difficulty changed: re-resolve each row from its text, in place (pointers stay valid)
        gResolvedFor = d;
        for (CreatureSpec& o : all) {
            CreatureSpec c; std::string err;
            if (o.rowLine.empty() || !Creatures_ParseLine(o.rowLine, c, &err, d)) continue;
            Difficulty_Apply(c, d);
            MindDiff_Apply(c, d);
            c.factionIdx = o.factionIdx;
            o = c;
        }
    }
    return all;
}

const std::vector<CreatureSpec>& Creature_All() { return AllMut(); }

bool Creatures_TestAdd(const std::string& line, std::string* error) {
    std::vector<CreatureSpec>& all = AllMut(); // resolves for the current difficulty first
    CreatureSpec c;
    if (!Creatures_ParseLine(line, c, error, gResolvedFor)) return false;
    Difficulty_Apply(c, gResolvedFor);
    MindDiff_Apply(c, gResolvedFor);
    c.factionIdx = Factions().find(c.faction);
    for (CreatureSpec& o : all) if (o.id == c.id) { o = c; return true; }
    all.push_back(c);
    return true;
}

const CreatureSpec* Creature_Spec(const std::string& id) {
    if (!Creatures_On()) return nullptr;
    for (const CreatureSpec& c : Creature_All()) if (c.id == id) return &c;
    return nullptr;
}

bool Creature_CanBeElite(const CreatureSpec* cs) { return cs && cs->aggro != Aggro::Passive && !cs->nests && cs->elite; }

const char* CreatureEvent_Name(CreatureEvent e) {
    switch (e) {
        case CreatureEvent::Idle: return "idle";
        case CreatureEvent::Alert: return "alert";
        case CreatureEvent::Telegraph: return "telegraph";
        case CreatureEvent::Hurt: return "hurt";
        case CreatureEvent::Death: return "death";
        case CreatureEvent::Warn: return "warn";
    }
    return "?";
}

static int gEventCounts[6] = {};
void Creature_Event(const CreatureSpec& c, CreatureEvent e, uint64_t body, Vector3 local) {
    ++gEventCounts[(int)e];
    if (gCreatureEvent) gCreatureEvent(c.id, e, body, local, c.sounds[(int)e]);
}
int Creature_EventCount(CreatureEvent e) { return gEventCounts[(int)e]; }

// ---- Senses ----
float Sense_SightRange(const CreatureSpec& c, float light) {
    const float l = std::clamp(light, 0.0f, 1.0f);
    return c.sight * (c.darkSight + (1.0f - c.darkSight) * l);
}
bool Sense_Sees(const CreatureSpec& c, float dist, float light, bool los) { return los && dist <= Sense_SightRange(c, light); }
bool Sense_Hears(const CreatureSpec& c, float dist, float loudness) { return loudness > 0.0f && dist <= c.hearing * loudness; }

static std::vector<NoiseEvent> gNoise;
void Noise_Emit(uint64_t body, Vector3 local, float loudness, double now, uint64_t source) {
    if (gNoise.size() > 256) gNoise.erase(gNoise.begin(), gNoise.begin() + 128);
    gNoise.push_back({ body, local, loudness, now, source });
}
const std::vector<NoiseEvent>& Noise_Recent(double now) {
    gNoise.erase(std::remove_if(gNoise.begin(), gNoise.end(), [&](const NoiseEvent& e) { return now - e.at > NoiseTune::kKeep || e.at > now + 1.0; }), gNoise.end());
    return gNoise;
}
void Noise_Clear() { gNoise.clear(); }

// ---- The brain ----
const char* Mood_Name(Mood m) {
    static const char* n[] = { "idle", "wander", "alert", "chase", "attack", "retreat", "flee", "sleep", "warn", "withdraw" };
    return n[std::clamp((int)m, 0, 9)];
}

const char* Squad_RoleName(SquadRole r) { static const char* n[] = { "none", "thrower", "front", "flanker" }; return n[std::clamp((int)r, 0, 3)]; }
void Squad_Assign(const SquadMate* mates, int n, SquadRole* out) {
    for (int i = 0; i < n; i++) out[i] = SquadRole::None;
    bool threw = false;
    for (int i = 0; i < n; i++) {
        if (mates[i].alive && mates[i].thrower && !threw) { out[i] = SquadRole::Thrower; threw = true; }
    }
    std::vector<int> rest;
    for (int i = 0; i < n; i++) if (mates[i].alive && out[i] == SquadRole::None) rest.push_back(i);
    std::sort(rest.begin(), rest.end(), [&](int a, int b) { return mates[a].id < mates[b].id; }); // ids differ: deterministic
    for (int j = 0; j < (int)rest.size(); j++) out[rest[j]] = (j == 0) ? SquadRole::Front : SquadRole::Flanker; // one Front: the lowest id
}
ThrowerAct Squad_ThrowerAct(const CreatureSpec& c, float dist) {
    const float lo = c.throwMin + (Squad_On(c) ? c.squadBackMargin : 0.0f);
    if (dist < lo) return ThrowerAct::Retreat;
    if (dist <= c.throwRange) return ThrowerAct::Throw;
    return ThrowerAct::Close;
}

// (#3252) What the squad adds to the weights: a flanker circles more and attacks less; with no attack token free the
// attacks go and, in close, it circles instead (the hold). Same arithmetic as the old inline block; tr only remembers it.
void Move_SquadAdjust(const CreatureSpec& c, SquadRole role, bool denied, float dist, float w[(int)MoveKind::Count], PickTrace* tr) {
    if (!Squad_On(c) || role == SquadRole::None) return;
    const int L = (int)MoveKind::Light, H = (int)MoveKind::Heavy, F = (int)MoveKind::Feint, C = (int)MoveKind::Circle;
    if (role == SquadRole::Flanker) {
        w[C] *= c.squadFlankCircle; if (tr) tr->add("squad_flankcircle", "flanker", MoveKind::Circle, c.squadFlankCircle);
        w[L] *= c.squadFlankAttack; w[H] *= c.squadFlankAttack; w[F] *= c.squadFlankAttack;
        if (tr) { tr->add("squad_flankattack", "flanker", MoveKind::Light, c.squadFlankAttack); tr->add("squad_flankattack", "flanker", MoveKind::Heavy, c.squadFlankAttack); tr->add("squad_flankattack", "flanker", MoveKind::Feint, c.squadFlankAttack); }
    }
    if (denied) { // no token: the attacks are out; in close it circles instead
        for (int k : { L, H, F }) if (w[k] > 0.0f) {
            if (tr) tr->add("squad_token", "attack token denied", (MoveKind)k, 0.0f);
            w[k] = 0.0f;
        }
        if (dist <= c.reach * c.mt.circleRange) {
            const float old = w[C];
            w[C] = std::max(w[C], 1.0f);
            if (tr && w[C] != old) tr->add("squad_token", "attack token denied", MoveKind::Circle, old > 0.0f ? w[C] / old : 1000.0f);
        }
    }
}

static BrainOut Brain_Moves(BrainState& s, const CreatureSpec& c, const BrainInput& in, float dt, const Percept& t, BrainOut o) {
    // 1. Decay fight memory, track swing rising edge.
    s.mem.swings *= expf(-dt / c.mt.swingDecay);
    s.mem.avoided *= expf(-dt / c.mt.avoidDecay);
    s.mem.efficacy = 1.0f - (1.0f - s.mem.efficacy) * expf(-dt / c.mt.effDecay); // (#3280) recovers to 1; exactly 1 stays 1
    Habit_Decay(s.mem, dt, c.md.habitTau); // (#3281) the habit counts fade with the difficulty's tau; the block window closes on its own
    if (in.targetSwinging && !s.mem.swingOn) { s.mem.swings += 1.0f; s.mem.lastSwing = in.now; }
    s.mem.swingOn = in.targetSwinging;
    const bool seen = in.sense.known && (in.sense.phase == 1 || in.sense.phase == 2); // (#3281) a swing was visible this step
    if (seen && !s.mem.seenSwing) Move_NoteSwing(s.mem, in.sense.heavy, t.dist);
    s.mem.seenSwing = seen;

    // 2. Wind-up length for the current state.
    float windLen = s.heavy ? c.windUp * c.heavyWind : c.windUp;
    o.windUp = windLen;
    o.heavy = s.heavy;

    // 3. If winding up: check feint break-off or strike.
    if (Motor_Winding(s.motor)) {
        if (s.move == MoveKind::Feint && in.now - s.motor.windUpAt >= c.mt.feintBreak * windLen) {
            Motor_Cancel(s.motor);
            s.gapUntil = in.now + c.feintGap;
            s.move = MoveKind::Approach;
            o.feint = true;
        } else if (Motor_Tick(s.motor, in.now, windLen)) {
            o.strike = true;
            s.heavy = false;
            s.move = MoveKind::Approach;
        }
        s.mood = o.mood = Mood::Attack;
        return o;
    }

    // 4. If running a circle or back-off movement.
    const float pf = Knob_Mul(s.knobs.patience, 1.0f); // (#3249) the patience knob scales every move length and repick delay
    if (s.move == MoveKind::Circle || s.move == MoveKind::BackOff) {
        if (in.now < s.moveEnd) {
            s.mood = o.mood = Mood::Chase;
            o.move = true;
            o.goal = t.pos;
            o.moveKind = s.move;
            o.away = (s.move == MoveKind::BackOff);
            o.strafe = (s.move == MoveKind::Circle) ? s.strafe : 0;
            o.speed = (s.move == MoveKind::Circle) ? c.mt.circleSpeed : c.mt.backSpeed;
            return o;
        }
        s.move = MoveKind::Approach;
        s.nextPick = in.now + (c.mt.repickMin + c.mt.repickVar * Move_Rand01(s.rng)) * pf; // (#3249) an impatient one repicks sooner
    }

    // 5. Pick a move when the pick timer is up.
    if (in.now >= s.nextPick) {
        bool attackOk = Motor_Phase(s.motor, in.now, c.cooldown) == MotorPhase::Ready && in.now >= s.gapUntil;
        float w[(int)MoveKind::Count];
        Senses sn = Mind_Senses(c.mind, in.sense); sn.health01 = in.health01; // (#3280) the mind level decides which senses the picker gets; (#3248) what it knows of itself comes from the brain input
        PickTrace tr; PickTrace* tp = Creatures_Reasons() ? &tr : nullptr;
        const FightMemory mem = Mind_Memory(c.mind, s.mem); // (#3280) a beast gets a zeroed memory (s.mem itself is still kept)
        Move_Weights(c, mem, t.dist, attackOk, in.now, w, &sn, &s.knobs, tp);
        Move_SquadAdjust(c, in.role, in.attackDenied, t.dist, w, tp); // (#3252) squad roles and attack tokens
        MoveKind k = Move_Pick(w, Move_Rand01(s.rng)); // the roll is always drawn, so a forced pick keeps the same sequence
        const MoveKind rolled = k;
        if (s.forceMove >= 0) k = (MoveKind)s.forceMove;
        if (tp) {
            if (s.forceMove >= 0) snprintf(s.reason, sizeof s.reason, "%s forced (roll gave %s)", Move_Name(k), Move_Name(rolled));
            else Move_Reason(s.reason, (int)sizeof s.reason, w, k, tr);
        } else s.reason[0] = 0;

        if (k == MoveKind::Light || k == MoveKind::Heavy || k == MoveKind::Feint) {
            s.heavy = (k == MoveKind::Heavy);
            s.move = (k == MoveKind::Feint) ? MoveKind::Feint : MoveKind::Approach;
            if (Motor_RequestAttack(s.motor, in.now, c.cooldown)) {
                o.windUpStarted = o.picked = true;
                o.moveKind = k;
                o.windUp = s.heavy ? c.windUp * c.heavyWind : c.windUp;
                o.heavy = s.heavy;
            }
        } else if (k == MoveKind::Circle) {
            s.move = MoveKind::Circle;
            s.moveEnd = in.now + (c.mt.circleLen + c.mt.circleVar * Move_Rand01(s.rng)) * pf;
            s.strafe = Move_Rand01(s.rng) < 0.5f ? 1 : -1;
            o.picked = true;
            o.moveKind = k;
        } else if (k == MoveKind::BackOff) {
            s.move = MoveKind::BackOff;
            s.moveEnd = in.now + (c.mt.backLen + c.mt.backVar * Move_Rand01(s.rng)) * pf;
            o.picked = true;
            o.moveKind = k;
        } else { // Approach
            s.nextPick = in.now + c.mt.approachRepick * pf;
        }
    }

    // 6. Set mood and movement based on whether we just started a wind-up or are in reach.
    if (o.windUpStarted || t.dist < c.reach) {
        s.mood = Mood::Attack;
    } else {
        s.mood = Mood::Chase;
        o.move = true;
        o.goal = t.pos;
        o.speed = 1.0f;
    }
    o.mood = s.mood;
    return o;
}

// (#3268) GUESS values, untested tuning, named in one block on purpose:
static constexpr double kTargetMemFresh = 25.0;  // s a last-seen place stays worth walking to
static constexpr double kTargetMemSearch = 20.0; // s it searches there before giving up

// (#3690) Adds the player to the warned ones: false when already there, or the list is full (no further warnings).
static bool Warned_Add(BrainState& s, uint64_t id) {
    uint64_t* end = s.warnedIds + s.warnedN;
    if (s.warnedN >= (int)std::size(s.warnedIds) || std::find(s.warnedIds, end, id) != end) return false;
    *end = id; ++s.warnedN;
    return true;
}

BrainOut Brain_Step(BrainState& s, const CreatureSpec& c, const BrainInput& in, float dt) {
    BrainOut o;
    const FactionTable& ft = Factions();
    // (#1227) A light sleeper: asleep until a light comes near or it is hit; then awake a minute after the last of either.
    if (c.wakeByLight) {
        if (in.lightNear || in.hurt) s.awakeUntil = in.now + 60.0;
        if (in.now >= s.awakeUntil) { s.mood = Mood::Sleep; Motor_Cancel(s.motor); s.target = 0; o.mood = Mood::Sleep; return o; }
    }
    // Fire: a creature that fears it backs off (3 s away from it).
    if (c.fireScares && in.nearFire) { s.mood = Mood::Flee; s.timer = std::max(s.timer, 3.0f); s.goal = in.fire; }
    // Hurt: the passive run; one badly hurt retreats; the rest turn on whoever hit it for a while.
    if (in.hurt) {
        // (#3249) A cautious one backs off at a healthier share (never above 0.9, never below 0.05).
        float ret = c.retreatAt;
        if (ret > 0.0f) ret = std::clamp(ret + 0.15f * Knob_M(s.knobs.caution), 0.05f, 0.9f);
        if (c.aggro == Aggro::Passive || (ret > 0.0f && in.health01 < ret)) {
            s.mood = c.aggro == Aggro::Passive ? Mood::Flee : Mood::Retreat;
            s.timer = 5.0f; s.goal = in.hurtFrom; Motor_Cancel(s.motor);
        } else { s.angryUntil = in.now + c.angryTime; s.angryAt = in.hurtBy; }
    }
    if (in.cave && in.hurt) { // (#3690) hit: no more warning, and a withdrawing one stands its ground
        s.warnUntil = -1.0;
        if (in.hurtBy & kPlayerSource) Warned_Add(s, in.hurtBy);
        if (in.withdraw) s.corneredUntil = in.now + WarnTune::kCornered;
    }
    // Fleeing or retreating: away from what it runs from until the timer runs out (no attacks meanwhile).
    if ((s.mood == Mood::Flee || s.mood == Mood::Retreat) && s.timer > 0.0f) {
        s.timer -= dt;
        Motor_Cancel(s.motor);
        o.mood = s.mood; o.move = true; o.away = true; o.goal = s.goal; o.speed = 1.0f;
        return o;
    }
    // Something it fears in sight: away from it.
    for (const Percept& p : in.others)
        if (p.seen && ft.stance(c.factionIdx, p.faction) == Stance::Fears && p.dist < Sense_SightRange(c, 1.0f)) {
            s.mood = Mood::Flee; s.timer = 3.0f; s.goal = p.pos; Motor_Cancel(s.motor);
            o.mood = s.mood; o.move = true; o.away = true; o.goal = p.pos; o.speed = 1.0f;
            return o;
        }
    if (in.withdraw && in.now >= s.corneredUntil) { // (#3690) the menace cap: home, and the fight is forgotten
        s.mood = o.mood = Mood::Withdraw;
        s.target = 0; s.tmem = TargetMemory{}; s.mem = FightMemory{}; s.move = MoveKind::Approach; s.heavy = false;
        s.warnedN = 0; s.warnUntil = -1.0; s.angryUntil = -1.0;
        Motor_Cancel(s.motor);
        const float dx = in.home.x - in.self.x, dy = in.home.y - in.self.y, dz = in.home.z - in.self.z;
        o.move = dx * dx + dy * dy + dz * dz > 4.0f; // there within 2 m
        o.goal = in.home; o.speed = 1.0f;
        return o;
    }
    // A target: the nearest it is hostile to (a predator by its range; a territorial one when it comes near and is seen;
    // defensive and territorial ones also whoever hit it, while angry), within its chase range. Never on peaceful.
    const Percept* best = nullptr;
    if (!in.peaceful && !(c.sleepsByDay && in.daylight) && c.aggro != Aggro::Passive)
        for (const Percept& p : in.others) {
            if (!p.vulnerable || p.safe) continue;
            const bool angryAt = in.now < s.angryUntil && p.id == s.angryAt;
            const bool hostile = ft.stance(c.factionIdx, p.faction) == Stance::Hostile;
            // (#1851) Taken within its range; the target it has is kept out to its chase range (it gave up at the range).
            const bool inRange = p.dist < c.aggroRange || (p.id == s.target && s.target != 0);
            bool want = false;
            if (c.aggro == Aggro::Predator) want = hostile && inRange && (p.seen || p.heard);
            else if (c.aggro == Aggro::Territorial) want = (hostile && inRange && (p.seen || p.heard)) || angryAt;
            else want = angryAt; // defensive
            if (!want || p.dist >= std::max(c.aggroRange, c.chaseRange)) continue; // (never given up within the range it takes at)
            if (!best || p.dist < best->dist) best = &p;
        }
    if (!best) {
        s.target = 0;
        s.mem = FightMemory{}; s.move = MoveKind::Approach; s.heavy = false;
        Motor_Cancel(s.motor); // a wind-up broken off (the target gone or safe) never lands later
        // (#3268) no target: search the place it last saw one, instead of resetting.
        if (c.memory && s.tmem.has && in.now - s.tmem.lastSeenAt >= kTargetMemFresh) s.tmem = TargetMemory{}; // stale
        if (c.memory && s.tmem.has && s.mood != Mood::Alert) { s.mood = Mood::Alert; s.timer = kTargetMemSearch; s.goal = s.tmem.lastSeen; }
        if (in.heardNoise && c.aggro != Aggro::Passive && !(c.sleepsByDay && in.daylight)) { s.mood = Mood::Alert; s.timer = 6.0f; s.goal = in.noiseAt; }
        const bool middle = in.cave && Menace_Middle(in.menace); // middle band: drift to the noise at walk speed, throttled call
        if (s.mood == Mood::Alert && s.timer > 0.0f) {
            s.timer -= dt;
            o.mood = Mood::Alert; o.move = true; o.goal = s.goal; o.speed = middle ? std::min(0.35f, MenaceTune::kDriftSpeed) : 0.35f;
            if (middle && in.now - s.menaceCallAt >= MenaceTune::kCallGap) { o.callStarted = true; s.menaceCallAt = in.now; }
            return o;
        }
        if (c.memory) s.tmem = TargetMemory{}; // gave up: the search (or a noise alert) expired
        s.mood = c.sleepsByDay && in.daylight ? Mood::Sleep : Mood::Idle;
        o.mood = s.mood;
        return o;
    }
    // Chase, and in reach the telegraphed attack: a wind-up, then the strike (which misses if the target stepped away).
    s.target = best->id;
    o.target = best->id;
    if (c.memory) { // (#3268) remember where the target is
        if (!s.tmem.has || s.tmem.id != best->id) s.tmem = TargetMemory{};
        s.tmem.id = best->id;
        if (best->seen) { s.tmem.lastSeen = best->pos; s.tmem.lastSeenAt = in.now; s.tmem.has = true; } // heard only: no place to walk to
        if (best->heard) s.tmem.lastHeardAt = in.now;
    }
    if (in.cave) { // (#3690) it warns a player before the first attack
        if (in.now - s.targetAt > WarnTune::kForget && !in.hurt) { s.warnedN = 0; s.warnUntil = -1.0; }
        s.targetAt = in.now;
        // Each player gets one: a new one (re)starts the warning, switching back to a warned one does not.
        if ((best->id & kPlayerSource) && best->dist <= WarnTune::kRange && Warned_Add(s, best->id)) {
            s.warnUntil = in.now + WarnTune::kWarnFor; o.warnStarted = true;
        }
        if ((best->id & kPlayerSource) && in.now < s.warnUntil) { // backing off does not end it
            Motor_Cancel(s.motor);
            s.mood = o.mood = Mood::Warn;
            o.goal = best->pos;
            return o;
        }
    }
    if (Creature_HasMoves(c)) return Brain_Moves(s, c, in, dt, *best, o);
    if (best->dist < c.reach) {
        s.mood = Mood::Attack;
        if (!(Squad_On(c) && in.attackDenied) && Motor_RequestAttack(s.motor, in.now, c.cooldown)) o.windUpStarted = true;
    } else {
        s.mood = Mood::Chase;
        o.move = true; o.goal = best->pos; o.speed = 1.0f;
    }
    if (Motor_Tick(s.motor, in.now, c.windUp)) o.strike = true;
    o.mood = s.mood;
    return o;
}

// ---- Personality (#3249) ----
int Personality_Index(const CreatureSpec& c, uint64_t id) {
    const int n = (int)c.personalities.size();
    if (n <= 1) return 0;
    float total = 0.0f;
    for (const Personality& p : c.personalities) total += p.share;
    if (total <= 0.0f) return 0;
    // Splitmix64 over the id, then u in [0, total): the same id always lands on the same preset.
    uint64_t z = id + 0x9E3779B97F4A7C15ull;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
    z ^= z >> 31;
    const float u = (float)(z >> 40) * (1.0f / 16777216.0f) * total;
    float acc = 0.0f;
    for (int i = 0; i < n; ++i) {
        acc += c.personalities[i].share;
        if (u < acc) return i;
    }
    return n - 1;
}

const Personality& Creature_Personality(const CreatureSpec& c, uint64_t id) {
    if (c.personalities.empty()) {
        static const Personality kNeutral; // neutral knobs, the whole share, no tell
        return kNeutral;
    }
    return c.personalities[Personality_Index(c, id)];
}

const Personality& Creature_Personality(const std::string& species, uint64_t id) {
    const CreatureSpec* c = Creature_Spec(species);
    return c ? Creature_Personality(*c, id) : Creature_Personality(CreatureSpec{}, id);
}

const Personality* Personality_Find(const CreatureSpec& c, const std::string& name) {
    for (const Personality& p : c.personalities) if (p.name == name) return &p;
    return nullptr;
}

void Brain_SeedPersonality(BrainState& s, const CreatureSpec& c, uint64_t id) {
    if (s.personaSet) return;
    s.personaSet = true;
    s.knobs = Creature_Personality(c, id).k;
}


// ---- Spawning (#1223) ----
bool Spawn_Fits(const CreatureSpec& c, const SpawnSite& s) {
    if (s.kind == 2) return false;                                 // rubble is solid
    if (s.depth < c.depthMin || s.depth > c.depthMax) return false;
    if (s.light > c.darkMax + 1e-4f) return false;
    if (c.wet && !s.wet) return false;                             // (#1226) by the cave water only
    if (c.regions && !((c.regions >> s.region) & 1u)) return false; // (#1740) only in its underground regions
    switch (c.habitat) {
        case Habitat::Cave: return !s.nearMouth && !s.openSky && (s.kind == 0 || s.kind == 3 || s.kind == 4); // (#1592) under rock
        case Habitat::Mouth: return s.nearMouth;                    // scavengers: by the entrances (decided)
        default: return false;                                     // the surface and night ones spawn as herds and hunters do; dungeons later
    }
}

float SpawnSite_Light(bool nearMouth, float depth, bool openSky, int gridLevel) {
    const float sky = nearMouth ? 0.5f : depth < 4.0f || openSky ? 0.6f : 0.0f;
    return std::max(sky, std::clamp(gridLevel, 0, 255) / 255.0f);
}

int Spawn_Due(const CreatureSpec& c, SpawnChunk& ch, int alive, double now) {
    if (alive >= c.capPerChunk) { ch.returned = 0; return 0; }
    if (!ch.filled) { ch.filled = true; ch.nextAt = now + c.respawn; return c.capPerChunk - alive; }
    if (c.nests && ch.hasNest && ch.nestDestroyed) return 0;      // the nest is gone: the chunk stays clear
    // (#1740) the ones that went home when the player left come back one at a time, not all at once
    if (ch.returned > 0) {
        if (now < ch.returnAt) return 0;
        --ch.returned; ch.returnAt = now + SpawnTune::kReturnEvery;
        return 1;
    }
    if (now < ch.nextAt) return 0;
    ch.nextAt = now + c.respawn;
    return 1;
}

// ---- Throws (#1225) ----
bool Throw_Aim(Vector3 from, Vector3 to, Vector3 up, float speed, float g, Vector3& vel) {
    const Vector3 d = Vector3Subtract(to, from);
    const float h = Vector3DotProduct(d, up);
    Vector3 flat = Vector3Subtract(d, Vector3Scale(up, h));
    const float x = Vector3Length(flat);
    flat = x > 1e-4f ? Vector3Scale(flat, 1.0f / x) : Vector3{ 0, 0, 0 };
    const float v2 = speed * speed;
    const float disc = v2 * v2 - g * (g * x * x + 2.0f * h * v2);
    if (x < 1e-4f) { vel = Vector3Scale(up, h >= 0.0f ? speed : 0.0f); return true; }
    if (disc < 0.0f || g <= 0.0f) {
        const float c = 0.70710678f;
        vel = Vector3Add(Vector3Scale(flat, speed * c), Vector3Scale(up, speed * c));
        return false;
    }
    const float ang = atanf((v2 - sqrtf(disc)) / (g * x)); // the flatter arc
    vel = Vector3Add(Vector3Scale(flat, speed * cosf(ang)), Vector3Scale(up, speed * sinf(ang)));
    return true;
}

// (#3296) The aim model: see creatures.h.
Vector3 Throw_Lead(Vector3 from, Vector3 to, Vector3 targetVel, Vector3 up, float speed, float g) {
    Vector3 p = to;
    for (int i = 0; i < 2; ++i) { // two refinements of the flight time
        Vector3 v;
        Throw_Aim(from, p, up, speed, g, v);
        const float h = Vector3DotProduct(v, up);
        const float flatV = Vector3Length(Vector3Subtract(v, Vector3Scale(up, h))); // m/s along the flat
        const Vector3 d = Vector3Subtract(p, from); // the flat distance to the point being aimed at
        const float flatD = Vector3Length(Vector3Subtract(d, Vector3Scale(up, Vector3DotProduct(d, up)))); // m
        float t = flatV > 1e-3f ? flatD / flatV : 0.0f; // s
        t = std::clamp(t, 0.0f, 5.0f); // s
        p = Vector3Add(to, Vector3Scale(targetVel, t));
    }
    return p;
}

float Aim_SigmaDeg(int difficulty) { return MindDiff_Tune(difficulty).aimSigma; } // deg (#3294): resources/data/mind_difficulty.txt

void Aim_Error(uint32_t& rng, float sigmaDeg, float& yawRad, float& pitchRad) {
    const float rad = sigmaDeg * (PI / 180.0f); // deg to rad
    auto gauss = [&rng]() { // Box-Muller
        const float u1 = std::max(Move_Rand01(rng), 1e-6f);
        const float u2 = Move_Rand01(rng);
        return sqrtf(-2.0f * logf(u1)) * cosf(2.0f * PI * u2);
    };
    yawRad = gauss() * rad;
    pitchRad = gauss() * rad;
}

Vector3 Aim_Apply(Vector3 vel, Vector3 up, float yawRad, float pitchRad) {
    vel = Vector3RotateByAxisAngle(vel, up, yawRad);
    const Vector3 dir = Vector3LengthSqr(vel) > 1e-6f ? Vector3Scale(vel, 1.0f / sqrtf(Vector3LengthSqr(vel))) : vel;
    const float par = fabsf(Vector3DotProduct(dir, up));
    if (par < 1.0f - 1e-3f) { // not within 1e-3 of parallel to up: there is a horizontal axis to pitch about
        const Vector3 axis = Vector3Normalize(Vector3CrossProduct(up, dir));
        vel = Vector3RotateByAxisAngle(vel, axis, pitchRad);
    }
    return vel;
}

bool Throw_LineClear(Vector3 from, Vector3 to, const std::function<float(Vector3)>& density, float iso) {
    const float len = Vector3Length(Vector3Subtract(to, from)); // m
    const int n = std::clamp((int)lroundf(len), 3, 48); // one sample per metre, at least 3, at most 48
    for (int i = 0; i < n; ++i) {
        const float t = 0.04f + (0.96f - 0.04f) * ((float)i / (float)(n - 1));
        const Vector3 p = Vector3Add(from, Vector3Scale(Vector3Subtract(to, from), t));
        if (density(p) >= iso) return false;
    }
    return true;
}

bool Throw_AllyInLine(Vector3 from, Vector3 to, const std::vector<Vector3>& allies, float radius) {
    const Vector3 d = Vector3Subtract(to, from);
    const float len2 = Vector3LengthSqr(d);
    for (const Vector3& a : allies) {
        const Vector3 w = Vector3Subtract(a, from);
        const float t = len2 > 1e-9f ? Vector3DotProduct(w, d) / len2 : 0.0f; // the projection parameter along the segment
        if (t <= 0.0f || t >= 0.9f) continue; // only before the target
        const float dist = Vector3Length(Vector3Subtract(w, Vector3Scale(d, t))); // m off the segment
        if (dist <= radius) return true;
    }
    return false;
}

// (#3281) Habits: a shift never exceeds x1.5 or x0.67 at the habit cap (md.habitCap; Normal 1.5).

// (#3281) What the target's habits do to the mix: k is the share of the full shift, 0..1 = cun * conf(n) * share.
static void Habit_Shifts(const CreatureSpec& c, const FightMemory& m, const Senses& sn, float cun, float out[(int)MoveKind::Count], PickTrace* tr) {
    cun = std::clamp(cun, 0.0f, 1.0f);
    const float hUp = c.md.habitCap - 1.0f, hDown = 0.66f * (c.md.habitCap - 1.0f); // the full up/down shift at the cap; Normal: 0.5 and 0.33
    // (#3281) Shifts on the same move compound; the cap is per move, so they collect in acc first.
    float acc[(int)MoveKind::Count];
    for (float& a : acc) a = 1.0f;
    auto conf = [&](float n) { return std::min(1.0f, n / c.md.habitEvidence); }; // md.habitEvidence answers or swings = full confidence
    auto up = [&](MoveKind mv, const char* tag, const char* why, float k) {
        const float f = 1.0f + hUp * k;
        acc[(int)mv] *= f;
        if (tr) tr->add(tag, why, mv, f);
    };
    auto dn = [&](MoveKind mv, const char* tag, const char* why, float k) {
        const float f = 1.0f - hDown * k;
        acc[(int)mv] *= f;
        if (tr) tr->add(tag, why, mv, f);
    };
    const float kb = cun * conf(m.defN) * m.blockS; // it blocks a lot
    if (kb > 0.0f) { up(MoveKind::Feint, "habit_block", "target blocks a lot", kb); up(MoveKind::Heavy, "habit_block", "target blocks a lot", kb); dn(MoveKind::Light, "habit_block", "target blocks a lot", kb); }
    const float kd = cun * conf(m.defN) * m.dodgeS; // it dodges a lot
    if (kd > 0.0f) { up(MoveKind::Light, "habit_dodge", "target dodges a lot", kd); dn(MoveKind::Heavy, "habit_dodge", "target dodges a lot", kd); }
    const float kp = cun * conf(m.defN) * m.parryS; // it parries a lot
    if (kp > 0.0f) { up(MoveKind::Feint, "habit_parry", "target parries a lot", kp); dn(MoveKind::Heavy, "habit_parry", "target parries a lot", kp); }
    if (sn.known && sn.guardUp) {
        const float ka = cun * conf(m.blkN) * m.afterBlockS; // it strikes after a block
        if (ka > 0.0f) { dn(MoveKind::Light, "habit_afterblock", "target strikes after a block", ka); up(MoveKind::Circle, "habit_afterblock", "target strikes after a block", ka); }
    }
    const float kh = cun * conf(m.atkN) * m.heavyS; // it favours heavies
    if (kh > 0.0f) up(MoveKind::Circle, "habit_heavy", "target favours heavies", kh);
    const float kl = cun * conf(m.atkN) * (1.0f - m.heavyS); // it favours lights
    if (kl > 0.0f) dn(MoveKind::Heavy, "habit_light", "target favours lights", kl);
    const float kr = cun * conf(m.atkN); // the range it fights at
    if (kr > 0.0f) {
        if (m.rangeEma > 1.2f * c.reach) up(MoveKind::Approach, "habit_far", "target fights from afar", kr);
        else if (m.atkN > 0.0f && m.rangeEma < 0.7f * c.reach) up(MoveKind::BackOff, "habit_near", "target fights up close", kr);
    }
    // (#3281) The cap is per move: scale the compounded shifts once, and remember the correction.
    const float lo = 1.0f - hDown, hi = 1.0f + hUp;
    for (int i = 0; i < (int)MoveKind::Count; ++i) {
        const float cl = std::clamp(acc[i], lo, hi);
        if (tr && cl != acc[i]) tr->add("habit_cap", "habit shifts capped", (MoveKind)i, cl / acc[i]);
        out[i] *= cl;
    }
}

// (#3283) Counter-play per player weapon class, each rule one reason; mix gain = 1 + cun * (g - 1) as the other cn.* terms. cun is already inside the mind level's cap. Needs the weapon sense: a class of 0 (Tools; Cunning1 masks it) and no shield mean no rule.
static void Weapon_Shifts(const CreatureSpec& c, const Senses& sn, float dist, float cun, float out[(int)MoveKind::Count], PickTrace* tr) {
    if (!sn.known) return;
    constexpr uint8_t kKnife = 1, kSpear = 5, kTwoHanded = 6; // WeaponClass values (melee.h)
    auto mul = [&](MoveKind k, float g, const char* tag, const char* why) { const float f = 1.0f + cun * (g - 1.0f); out[(int)k] *= f; if (tr) tr->add(tag, why, k, f); };
    if (sn.weaponClass == kSpear) {
        if (sn.weaponReach > 0.0f && dist < sn.weaponReach) mul(MoveKind::Circle, c.cn.spearCircle, "cn_spearcircle", "target's spear: leave its arc");
        if (dist >= c.reach) mul(MoveKind::Approach, c.cn.spearClose, "cn_spearclose", "target's spear: close inside its reach");
    } else if (sn.weaponClass == kKnife) {
        if (dist < c.cn.knifeEdge * c.reach) mul(MoveKind::BackOff, c.cn.knifeBack, "cn_knifeback", "target's knife: stay at our reach edge");
        else if (dist < c.reach) mul(MoveKind::Light, c.cn.knifeLight, "cn_knifelight", "target's knife: strike from our reach edge");
    } else if (sn.weaponClass == kTwoHanded) {
        if (sn.phase == 0) mul(MoveKind::Feint, c.cn.twoHandFeint, "cn_twohandfeint", "target's two-hander: bait the swing");
        else if (sn.phase == 3) { mul(MoveKind::Light, c.cn.twoHandPunish, "cn_twohandpunish", "target's two-hander recovering"); mul(MoveKind::Heavy, c.cn.twoHandPunish, "cn_twohandpunish", "target's two-hander recovering"); }
    }
    if (sn.shield) { // any weapon class (also 0: only Cunning1 masks it, and it clears shield)
        mul(MoveKind::Circle, c.cn.shieldCircle, "cn_shieldcircle", "target holds a shield: circle to its open side");
        mul(MoveKind::Heavy, c.cn.shieldHeavy, "cn_shieldheavy", "target holds a shield: guard-break");
    }
}

void Move_Weights(const CreatureSpec& c, const FightMemory& m, float dist, bool attackOk, double now, float out[(int)MoveKind::Count], const Senses* sn, const Knobs* kn, PickTrace* tr) {
    const Knobs kk = kn ? *kn : Knobs{};
    // (#3267) Same multiply, same order; the trace only remembers it.
    auto mul = [&](MoveKind k, float f, const char* tag, const char* why) { out[(int)k] *= f; if (tr) tr->add(tag, why, k, f); };
    for (int i = 0; i < (int)MoveKind::Count; ++i) out[i] = 0.0f;
    if (dist < c.reach) {
        if (attackOk) {
            out[(int)MoveKind::Light] = c.mvLight;
            out[(int)MoveKind::Heavy] = c.mvHeavy;
            out[(int)MoveKind::Feint] = c.mvFeint;
        }
        out[(int)MoveKind::Circle] = c.mvCircle;
        out[(int)MoveKind::BackOff] = c.mvBack;
    } else {
        out[(int)MoveKind::Approach] = 1.0f;
        if (dist < c.mt.circleRange * c.reach) out[(int)MoveKind::Circle] = c.mvCircle;
        // (#3249) A cautious one keeps its distance: the back-off range grows with the caution knob.
        if (dist < c.mt.backRange * (1.0f + 0.5f * Knob_M(kk.caution)) * c.reach) out[(int)MoveKind::BackOff] = c.mvBack;
    }
    const float av = std::clamp(m.avoided, 0.0f, 1.0f);
    const float sw = std::min(m.swings, 4.0f) / 4.0f;
    mul(MoveKind::Heavy, 1.0f - c.mt.avoidHeavy * av, "mt_avoidheavy", "target dodged or parried");
    mul(MoveKind::Feint, 1.0f + c.mt.avoidFeint * av, "mt_avoidfeint", "target dodged or parried");
    mul(MoveKind::Circle, 1.0f + c.mt.avoidCircle * av, "mt_avoidcircle", "target dodged or parried");
    mul(MoveKind::BackOff, 1.0f + c.mt.swingBack * sw, "mt_swingback", "target swings a lot");
    mul(MoveKind::Heavy, 1.0f - c.mt.swingHeavy * sw, "mt_swingheavy", "target swings a lot");
    mul(MoveKind::Circle, 1.0f + c.mt.swingCircle * sw, "mt_swingcircle", "target swings a lot");
    // (#3249) An impatient one waits less for the target's swing to run down.
    if (now - m.lastSwing > (double)(c.mt.calmAfter * Knob_Mul(kk.patience, 1.0f))) {
        mul(MoveKind::Heavy, c.mt.calmHeavy, "mt_calmheavy", "target's swing ran down");
        mul(MoveKind::Light, c.mt.calmLight, "mt_calmlight", "target's swing ran down");
    }
    // (#3280) Its own hits do little (armour, a shield): back off and strike less. t is 0 at effLow and 1 at efficacy 0; no effect at or above effLow.
    if (m.efficacy < c.mt.effLow && c.mt.effLow > 0.0f) {
        const float t = std::clamp((c.mt.effLow - m.efficacy) / c.mt.effLow, 0.0f, 1.0f);
        mul(MoveKind::BackOff, 1.0f + t * (c.mt.effBack - 1.0f), "mt_effback", "its hits do little");
        mul(MoveKind::Light, 1.0f + t * (c.mt.effAttack - 1.0f), "mt_effattack", "its hits do little");
        mul(MoveKind::Heavy, 1.0f + t * (c.mt.effAttack - 1.0f), "mt_effattack", "its hits do little");
        mul(MoveKind::Feint, 1.0f + t * (c.mt.effAttack - 1.0f), "mt_effattack", "its hits do little");
    }
    // (#3248) What it sees of the target and of itself: each gain is the multiplier at cunning 1, blended by c.cunning.
    // (#3249) The cunning knob moves the effective cunning, inside the cap of the creature's mind level (#3280).
    const float cun = std::clamp(c.cunning + Knob_M(kk.cunning), 0.0f, Mind_EffCunningCap(c)); // (#3280) the mind level caps cunning; the knob moves it only inside the cap
    if (cun > 0.0f && sn) {
        auto mix = [&](float g) { return 1.0f + cun * (g - 1.0f); };
        if (sn->known) {
            if (sn->phase == 3) { // the target's swing is spent: punish it
                mul(MoveKind::Light, mix(c.cn.recoverAttack), "cn_recoverattack", "target recovering");
                mul(MoveKind::Heavy, mix(c.cn.recoverAttack), "cn_recoverattack", "target recovering");
            } else if (sn->phase == 1 || sn->phase == 2) { // winding up or hitting: back off, strike less
                mul(MoveKind::BackOff, mix(c.cn.windBack), "cn_windback", "target winding up");
                mul(MoveKind::Light, mix(c.cn.windAttack), "cn_windattack", "target winding up");
                mul(MoveKind::Heavy, mix(c.cn.windAttack), "cn_windattack", "target winding up");
            }
            if (sn->guardUp) { // behind its guard: feints and circles pay, plain strikes less
                mul(MoveKind::Feint, mix(c.cn.guardFeint), "cn_guardfeint", "target guarding");
                mul(MoveKind::Circle, mix(c.cn.guardCircle), "cn_guardcircle", "target guarding");
                mul(MoveKind::Light, mix(c.cn.guardLight), "cn_guardlight", "target guarding");
                mul(MoveKind::Heavy, mix(c.cn.guardHeavy), "cn_guardheavy", "target guarding");
            }
            if (sn->winded) {
                mul(MoveKind::Light, mix(c.cn.windedAttack), "cn_windedattack", "target winded");
                mul(MoveKind::Heavy, mix(c.cn.windedAttack), "cn_windedattack", "target winded");
            }
            if (sn->aiming) { // (#3284) a ranged weapon is up: close in off its line (weights of moves not on offer stay 0)
                mul(MoveKind::Approach, mix(c.cn.aimClose), "cn_aimclose", "target aiming: close in");
                mul(MoveKind::Circle, mix(c.cn.aimCircle), "cn_aimcircle", "target aiming: sidestep");
                mul(MoveKind::BackOff, mix(c.cn.aimBack), "cn_aimback", "target aiming: give no range");
            }
            if (sn->weaponReach > 0.0f && dist < sn->weaponReach && dist >= c.reach) { // its weapon reaches, ours does not
                mul(MoveKind::BackOff, mix(c.cn.outreachBack), "cn_outreachback", "target outreaches us");
                mul(MoveKind::Circle, mix(c.cn.outreachCircle), "cn_outreachcircle", "target outreaches us");
            }
        }
        if (sn->health01 < c.cn.hurtBelow) { // hurt: keep away, strike less
            mul(MoveKind::BackOff, mix(c.cn.hurtBack), "cn_hurtback", "it is hurt");
            mul(MoveKind::Light, mix(c.cn.hurtAttack), "cn_hurtattack", "it is hurt");
            mul(MoveKind::Heavy, mix(c.cn.hurtAttack), "cn_hurtattack", "it is hurt");
        }
        const int allies = std::min(sn->alliesNear, 2); // numbers help
        for (int i = 0; i < allies; ++i) {
            mul(MoveKind::Light, mix(c.cn.allyAttack), "cn_allyattack", "allies near");
            mul(MoveKind::Heavy, mix(c.cn.allyAttack), "cn_allyattack", "allies near");
        }
        if (Creatures_Habits()) Habit_Shifts(c, m, *sn, cun, out, tr); // (#3281) what the target's habits do to the mix
        if (Creatures_WeaponRules()) Weapon_Shifts(c, *sn, dist, cun, out, tr); // (#3283) counter-play per player weapon class
    }
    // (#3249) The personality's last word on the mix: aggression pushes into strikes, caution and aggression pull back.
    const float aggr = Knob_Mul(kk.aggression, 1.0f), aggrBack = Knob_Mul(kk.aggression, -0.5f);
    mul(MoveKind::Light, aggr, "aggression", "personality");
    mul(MoveKind::Heavy, aggr, "aggression", "personality");
    mul(MoveKind::Feint, aggr, "aggression", "personality");
    mul(MoveKind::Circle, aggrBack, "aggression", "personality");
    mul(MoveKind::BackOff, aggrBack, "aggression", "personality");
    mul(MoveKind::BackOff, Knob_Mul(kk.caution, 1.5f), "caution", "personality");
    mul(MoveKind::Circle, Knob_Mul(kk.caution, 0.5f), "caution", "personality");
}

MoveKind Move_Pick(const float w[(int)MoveKind::Count], float u01) {
    float sum = 0.0f;
    for (int i = 0; i < (int)MoveKind::Count; ++i) sum += w[i];
    if (sum <= 0.0f) return MoveKind::Approach;
    float t = u01 * sum;
    int lastNonZero = -1;
    for (int i = 0; i < (int)MoveKind::Count; ++i) {
        if (w[i] > 0.0f) lastNonZero = i;
        t -= w[i];
        if (t < 0.0f) return (MoveKind)i;
    }
    return (MoveKind)lastNonZero;
}

static bool gReasons = getenv("RAYLIBGAME_CREATURE_LOG") != nullptr; // (#3267) built only when someone wants to read them
bool Creatures_Reasons() { return gReasons; }
void Creatures_SetReasons(bool on) { gReasons = on; }

bool Move_FromName(const char* name, MoveKind& out) {
    for (int k = 0; k < (int)MoveKind::Count; ++k)
        if (std::strcmp(name, Move_Name((MoveKind)k)) == 0) { out = (MoveKind)k; return true; }
    return false;
}

// (#3267) Debug only: "species:move" forces that species, "move" every one. Parsed once; an unknown move disables it.
int Creatures_ForceMove(const std::string& species) {
    static const std::pair<std::string, int> rule = [] {
        const char* text = getenv("RAYLIBGAME_FORCE_MOVE");
        if (!text || !text[0]) return std::pair<std::string, int>(std::string(), -1); // unset: nothing forced
        const std::string v = text;
        const size_t sep = v.find(':');
        const std::string sp = sep == std::string::npos ? std::string() : v.substr(0, sep);
        const std::string nm = sep == std::string::npos ? v : v.substr(sep + 1);
        MoveKind k = MoveKind::Approach;
        if (!Move_FromName(nm.c_str(), k)) { printf("creatures: RAYLIBGAME_FORCE_MOVE: unknown move '%s'\n", nm.c_str()); return std::pair<std::string, int>(sp, -1); }
        return std::pair<std::string, int>(sp, (int)k);
    }();
    if (rule.second < 0) return -1;
    return rule.first.empty() || rule.first == species ? rule.second : -1; // an empty species part: every species
}

int Move_Reason(char* buf, int cap, const float w[(int)MoveKind::Count], MoveKind chosen, const PickTrace& tr) {
    if (!buf || cap <= 0) return 0;
    // The bracket: up to 2 other moves with the highest weight above 0, descending; first wins a tie.
    int other[2] = { -1, -1 };
    for (int i = 0; i < (int)MoveKind::Count; ++i) {
        if (i == (int)chosen || !(w[i] > 0.0f)) continue;
        int at = -1;
        if (other[0] < 0) at = 0; else if (other[1] < 0) at = 1; else if (w[i] > w[other[0]]) at = 0; else if (w[i] > w[other[1]]) at = 1;
        if (at >= 0) other[at] = i;
    }
    char br[64] = ""; // "light 0.9 circle 0.7": the two names and weights, at most
    for (int j = 0; j < 2; ++j) if (other[j] >= 0) {
        const char* nm = Move_Name((MoveKind)other[j]);
        char num[16]; snprintf(num, sizeof num, " %.2g", w[other[j]]);
        if (br[0] != '\0') strncat(br, " ", sizeof br - strlen(br) - 1); // (#3267) the second entry needs its own space
        strncat(br, nm, sizeof br - strlen(br) - 1); strncat(br, num, sizeof br - strlen(br) - 1);
    }
    // The tip: the step that pushed hardest in the direction of the pick.
    int tip = -1; float best = 0.0f;
    for (int i = 0; i < tr.n; ++i) {
        const PickStep& s = tr.st[i];
        const float sc = (int)s.move == (int)chosen ? (s.f > 1.0f ? logf(s.f) : 0.0f)
                                                    : (s.f < 1.0f ? -logf(std::max(s.f, 1e-6f)) : 0.0f);
        if (sc > 0.0f && sc > best) { best = sc; tip = i; } // first wins a tie; nothing above 0 prints none
    }
    const int n = snprintf(buf, (size_t)cap, "%s w=%.2g [%s] tip=%s x%.2g (%s)", Move_Name(chosen), w[(int)chosen], br,
                           tip >= 0 ? tr.st[tip].tag : "none", tip >= 0 ? tr.st[tip].f : 0.0f, tip >= 0 ? tr.st[tip].why : "");
    return n;
}

void Move_NoteStrike(FightMemory& m, StrikeResult r) {
    m.avoided = m.avoided * 0.6f + 0.4f * ((r == StrikeResult::Dodged || r == StrikeResult::Parried) ? 1.0f : 0.0f);
    m.defN += 1.0f; // (#3281) the player answered this strike: confidence in its own strikes
    m.blockS = m.blockS * 0.7f + 0.3f * (r == StrikeResult::Blocked ? 1.0f : 0.0f);
    m.parryS = m.parryS * 0.7f + 0.3f * (r == StrikeResult::Parried ? 1.0f : 0.0f);
    m.dodgeS = m.dodgeS * 0.7f + 0.3f * (r == StrikeResult::Dodged ? 1.0f : 0.0f);
    if (r == StrikeResult::Blocked) { m.blkN += 1.0f; m.blockWatch = 1.2f; } // s: a swing within this window counts as after the block
}

// (#3281) Habits: on unless the env says 0, false or off; read once, cached; SetHabits overrides for the gym A/B.
static std::atomic<int> gHabits{-1}; // -1 unread, 0 off, 1 on
bool Creatures_Habits() {
    int v = gHabits.load(std::memory_order_relaxed);
    if (v < 0) {
        const char* e = getenv("RAYLIBGAME_HABITS");
        v = (e && (!strcmp(e, "0") || !strcmp(e, "false") || !strcmp(e, "off"))) ? 0 : 1;
        gHabits.store(v, std::memory_order_relaxed);
    }
    return v != 0;
}
void Creatures_SetHabits(bool on) { gHabits.store(on ? 1 : 0, std::memory_order_relaxed); }

// (#3283) Weapon rules: on unless the env says 0, false or off; read once, cached; SetWeaponRules overrides for the gym A/B.
static std::atomic<int> gWeaponRules{-1}; // -1 unread, 0 off, 1 on
bool Creatures_WeaponRules() {
    int v = gWeaponRules.load(std::memory_order_relaxed);
    if (v < 0) {
        const char* e = getenv("RAYLIBGAME_WEAPONRULES");
        v = (e && (!strcmp(e, "0") || !strcmp(e, "false") || !strcmp(e, "off"))) ? 0 : 1;
        gWeaponRules.store(v, std::memory_order_relaxed);
    }
    return v != 0;
}
void Creatures_SetWeaponRules(bool on) { gWeaponRules.store(on ? 1 : 0, std::memory_order_relaxed); }

void Move_NoteSwing(FightMemory& m, bool heavy, float dist) { // (#3281) a player swing seen
    const bool first = m.atkN < 0.5f; // atkN before the add: the first swing sets the range
    m.atkN += 1.0f;
    m.heavyS = m.heavyS * 0.7f + 0.3f * (heavy ? 1.0f : 0.0f);
    m.rangeEma = first ? dist : m.rangeEma * 0.7f + 0.3f * dist;
    if (m.blockWatch > 0.0f) { m.afterBlockS = m.afterBlockS * 0.7f + 0.3f; m.blockWatch = 0.0f; }
}

void Habit_Decay(FightMemory& m, float dt, float tau) { // (#3281) the counts fade with tau s; the block window closes on its own
    const float k = expf(-dt / tau);
    m.defN *= k; m.atkN *= k; m.blkN *= k;
    if (m.blockWatch > 0.0f) {
        m.blockWatch -= dt;
        if (m.blockWatch <= 0.0f) { m.blockWatch = 0.0f; m.afterBlockS *= 0.7f; } // no swing came
    }
}

const char* Mind_Name(Mind m) {
    switch (m) {
        case Mind::Beast: return "beast";
        case Mind::Instinct: return "instinct";
        case Mind::Cunning1: return "cunning1";
        case Mind::Cunning2: return "cunning2";
        case Mind::Intelligent: return "intelligent";
    }
    return "cunning2";
}

bool Mind_FromName(const std::string& s, Mind& out) {
    if (s == "beast") { out = Mind::Beast; return true; }
    if (s == "instinct") { out = Mind::Instinct; return true; }
    if (s == "cunning1") { out = Mind::Cunning1; return true; }
    if (s == "cunning2") { out = Mind::Cunning2; return true; }
    if (s == "intelligent") { out = Mind::Intelligent; return true; }
    return false;
}

float Mind_CunningCap(Mind m) {
    switch (m) {
        case Mind::Beast: return 0.0f;
        case Mind::Instinct: return 0.0f;
        case Mind::Cunning1: return 0.6f;
        case Mind::Cunning2: return 1.0f;
        case Mind::Intelligent: return 1.0f;
    }
    return 1.0f;
}

Senses Mind_Senses(Mind m, const Senses& s) {
    switch (m) {
        case Mind::Beast:
        case Mind::Instinct:
            return Senses{};
        case Mind::Cunning1: {
            Senses out = s;
            out.weaponClass = 0;
            out.weaponArcDeg = 0.0f;
            out.shield = false; // (#3283) no weapon sense: it does not see a shield either
            return out;
        }
        case Mind::Cunning2:
        case Mind::Intelligent:
            return s;
    }
    return s;
}

FightMemory Mind_Memory(Mind m, const FightMemory& mem) {
    switch (m) {
        case Mind::Beast:
            return FightMemory{};
        case Mind::Instinct:
        case Mind::Cunning1:
        case Mind::Cunning2:
        case Mind::Intelligent:
            return mem;
    }
    return mem;
}

void Move_NoteHit(FightMemory& m, float dealt, float raw) {
    if (raw <= 0.0f) return;
    float ratio = std::clamp(dealt / raw, 0.0f, 1.0f);
    m.efficacy = m.efficacy * 0.6f + 0.4f * ratio;
}

Senses Senses_Delayed(SenseHistory& h, const Senses& cur, double now, float delay) {
    // Push the current senses unless the newest entry already carries this same `now` (many creatures in a step push once).
    if (h.count == 0 || now > h.e[(h.next + 31) % 32].t) {
        h.e[h.next] = SenseHistory::Entry{ now, cur };
        h.next = (h.next + 1) % 32;
        h.count = std::min(h.count + 1, 32);
    }
    // Walk back from the newest entry over the ring and return the newest sample at least `delay` s old.
    for (int i = 0; i < h.count; ++i) {
        const SenseHistory::Entry& en = h.e[(h.next + 31 - i) % 32];
        if (en.t <= now - delay) return en.s;
    }
    return Senses{}; // nothing old enough yet: the creature knows nothing
}

SenseHistory& SenseBook::For(uint32_t session, double now) {
    Slot& s = slots[session];
    s.touched = now;
    // Drop the slots of sessions that left: untouched for 30 s of `now`.
    for (auto it = slots.begin(); it != slots.end(); ) {
        if (it->first != session && it->second.touched < now - 30.0) it = slots.erase(it);
        else ++it;
    }
    return s.hist;
}

void Move_NoteBite(FightMemory& m, bool parried, bool dodged, bool blocked, float dealt, float raw) {
    Move_NoteStrike(m, parried ? StrikeResult::Parried : dodged ? StrikeResult::Dodged : blocked ? StrikeResult::Blocked : StrikeResult::Hit);
    if (!parried && !dodged) Move_NoteHit(m, dealt, raw);
}

void Mind_Plan(const MindPlanIn& in, MindPlanOut* out) {
    out->order.clear();
    out->nextCursor = in.cursor;
    out->nextEngagedCursor = in.engagedCursor;
    out->nextIdleCredit = in.idleCredit;
    if (in.count <= 0 || in.engaged == nullptr) return;
    const double cost = in.perMindMs > 0.0 ? in.perMindMs : MindSched::kDefaultMindMs;
    // At least one (#4746): perMindMs is re-measured only when a mind runs, so one update whose measured cost passed the
    // whole budget (a stall on a loaded machine) planned no minds from then on: every creature stopped deciding.
    const int fits = std::max(1, (int)(in.budgetMs / cost)); // how many minds the budget pays for
    const int active = std::max(0, std::min(std::min(in.maxActive, fits), in.count));
    int engagedCount = 0;
    for (int k = 0; k < in.count; ++k) if (in.engaged[k]) ++engagedCount;
    const int idleCount = in.count - engagedCount;
    int reserved = 0; // (#5278) turns the engaged may not take; at one mind a frame, one frame in four
    if (engagedCount > 0 && idleCount > 0) {
        const double credit = in.idleCredit + active * MindSched::kIdleShare;
        out->nextIdleCredit = credit - (int)credit;
        reserved = std::min((int)credit, idleCount); // (kIdleShare 0.2 sums to exactly 1.0 after five)
    }
    // Up to `want` minds of one group, round-robin from `from`; `next` moves past the last one taken.
    auto take = [&](bool engaged, int want, int from, int& next) {
        const int start = std::max(0, std::min(from, in.count - 1));
        for (int k = 0; k < in.count && want > 0; ++k) {
            const int m = (start + k) % in.count;
            if ((in.engaged[m] != 0) != engaged) continue;
            out->order.push_back(m);
            next = (m + 1) % in.count; // the cut minds come first next frame
            --want;
        }
    };
    take(true, std::min(std::min(in.maxEngaged, active - reserved), engagedCount), in.engagedCursor, out->nextEngagedCursor); // engaged first, so a fight never waits
    take(false, active - (int)out->order.size(), in.cursor, out->nextCursor);
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <algorithm>
#include <vector>
namespace {
// A small world of factions for the tests (the brain reads Factions(); these tests build specs against it).
CreatureSpec Thornback() {
    CreatureSpec c; std::string err;
    EXPECT_TRUE(Creatures_ParseLine("thornback | beast | aggro=territorial range=12 chase=30 angry=20 retreat=0.35 sight=1000 darksight=1 "
                                    "damage=8 reach=1.8 windup=0.5 cooldown=1.2 knock=6", c, &err)) << err;
    c.factionIdx = Factions().find(c.faction);
    return c;
}
Percept Player(float dist, bool safe = false) {
    Percept p; p.id = 7; p.pos = { dist, 0, 0 }; p.dist = dist; p.faction = Faction_Player(); p.seen = true; p.safe = safe; return p;
}
BrainOut Step(BrainState& s, const CreatureSpec& c, double now, std::vector<Percept> others, bool hurt = false, float health = 1.0f) {
    BrainInput in; in.now = now; in.others = std::move(others); in.hurt = hurt; in.hurtBy = 7; in.health01 = health;
    return Brain_Step(s, c, in, 1.0f / 60.0f);
}
}

TEST(Creatures, SayLines) { // (#1635)
    CreatureSpec c; std::string err;
    ASSERT_TRUE(Creatures_ParseLine("miner | undead | say_windup=raises_its_pick say_hit=swings_its_pick_into_you", c, &err)) << err;
    EXPECT_EQ(c.sayWindup, "raises its pick");
    EXPECT_EQ(c.sayHit, "swings its pick into you");
}

TEST(Creatures, ParseAndRejects) {
    CreatureSpec c; std::string err;
    ASSERT_TRUE(Creatures_ParseLine("ooze | ooze | aggro=defensive type=heat resist=heat:0.5,cold:0.2 armour=2 depth=10-80 loot=ooze_gel:2,stone:1 sound_telegraph=ooze_gurgle cap=3", c, &err)) << err;
    EXPECT_EQ(c.aggro, Aggro::Defensive);
    EXPECT_EQ(c.type, DamageType::Heat);
    EXPECT_FLOAT_EQ(c.resist.r[(int)DamageType::Heat], 0.5f);
    EXPECT_FLOAT_EQ(c.resist.armour, 2.0f);
    EXPECT_FLOAT_EQ(c.depthMin, 10.0f); EXPECT_FLOAT_EQ(c.depthMax, 80.0f);
    ASSERT_EQ(c.loot.size(), 2u); EXPECT_EQ(c.loot[0].first, "ooze_gel"); EXPECT_EQ(c.loot[0].second, 2);
    EXPECT_EQ(c.sounds[(int)CreatureEvent::Telegraph], "ooze_gurgle");
    EXPECT_EQ(c.capPerChunk, 3);
    EXPECT_FALSE(Creatures_ParseLine("x | beast | speed=3", c, &err));     // unknown key
    EXPECT_FALSE(Creatures_ParseLine("x | beast | aggro=angry", c, &err)); // bad value
    EXPECT_FALSE(Creatures_ParseLine("x", c, &err));                       // no faction
}

TEST(Creatures, ParryResistKey) { // (#3686)
    CreatureSpec c; std::string err;
    ASSERT_TRUE(Creatures_ParseLine("heavy | beast | damage=8 parry_resist=yes", c, &err)) << err;
    EXPECT_TRUE(c.parryResist);
    ASSERT_TRUE(Creatures_ParseLine("light | beast | damage=8", c, &err)) << err;
    EXPECT_FALSE(c.parryResist);
    if (Faction_Player() < 0 || Factions().find("beast") < 0) FAIL() << "factions.txt not found";
    const CreatureSpec* m = Creature_Spec("lost_miner"); ASSERT_NE(m, nullptr); EXPECT_TRUE(m->parryResist);
    const CreatureSpec* s = Creature_Spec("ruin_sentinel"); ASSERT_NE(s, nullptr); EXPECT_TRUE(s->parryResist);
    const CreatureSpec* t = Creature_Spec("thornback"); ASSERT_NE(t, nullptr); EXPECT_FALSE(t->parryResist);
}

TEST(Creatures, MindKeyParse) {
    CreatureSpec c; std::string err;
    ASSERT_TRUE(Creatures_ParseLine("m1 | beast | cunning=0.5", c, &err)) << err;
    EXPECT_EQ(c.mind, Mind::Cunning2);
    ASSERT_TRUE(Creatures_ParseLine("m2 | beast | aggro=territorial", c, &err)) << err;
    EXPECT_EQ(c.mind, Mind::Beast);
    ASSERT_TRUE(Creatures_ParseLine("m3 | beast | cunning=0.5 mind=instinct", c, &err)) << err;
    EXPECT_EQ(c.mind, Mind::Instinct);
    EXPECT_TRUE(c.mindSet);
    ASSERT_TRUE(Creatures_ParseLine("m4 | beast | mind=cunning1", c, &err)) << err;
    EXPECT_EQ(c.mind, Mind::Cunning1);
    ASSERT_TRUE(Creatures_ParseLine("m5 | beast | mind=intelligent", c, &err)) << err;
    EXPECT_EQ(c.mind, Mind::Intelligent);
    EXPECT_FALSE(Creatures_ParseLine("m6 | beast | mind=wise", c, &err));
    EXPECT_FALSE(Creatures_ParseLine("m7 | beast | mind@hard=beast", c, &err));
    EXPECT_NE(std::string(err).find("per-difficulty"), std::string::npos) << "error text should contain per-difficulty";
    EXPECT_FLOAT_EQ(Mind_CunningCap(Mind::Beast), 0.0f);
    EXPECT_FLOAT_EQ(Mind_CunningCap(Mind::Instinct), 0.0f);
    EXPECT_FLOAT_EQ(Mind_CunningCap(Mind::Cunning1), 0.6f);
    EXPECT_FLOAT_EQ(Mind_CunningCap(Mind::Cunning2), 1.0f);
    EXPECT_FLOAT_EQ(Mind_CunningCap(Mind::Intelligent), 1.0f);
}

// (#3294) The mind_difficulty.txt table: the shipped rows, and what a bad line cannot do.
TEST(MindDifficulty, TableLoads) {
    const MindDiffTune& easy = MindDiff_Table().t[3];
    EXPECT_FLOAT_EQ(easy.cunningCap, 0.5f);
    EXPECT_FLOAT_EQ(easy.habitCap, 1.25f);
    EXPECT_FLOAT_EQ(easy.habitEvidence, 5.0f);
    EXPECT_FLOAT_EQ(easy.habitTau, 10.0f);
    EXPECT_FLOAT_EQ(easy.aimSigma, 6.0f);
    EXPECT_EQ(easy.tokenDelta, -1);
    const MindDiffTune& normal = MindDiff_Table().t[1];
    EXPECT_FLOAT_EQ(normal.cunningCap, 1.0f);
    EXPECT_FLOAT_EQ(normal.habitCap, 1.5f);
    EXPECT_FLOAT_EQ(normal.habitEvidence, 4.0f);
    EXPECT_FLOAT_EQ(normal.habitTau, 20.0f);
    EXPECT_FLOAT_EQ(normal.aimSigma, 3.5f);
    EXPECT_EQ(normal.tokenDelta, 0);
    const MindDiffTune& hard = MindDiff_Table().t[2];
    EXPECT_FLOAT_EQ(hard.cunningCap, 1.0f);
    EXPECT_FLOAT_EQ(hard.habitCap, 2.0f);
    EXPECT_FLOAT_EQ(hard.habitEvidence, 2.0f);
    EXPECT_FLOAT_EQ(hard.habitTau, 30.0f);
    EXPECT_FLOAT_EQ(hard.aimSigma, 2.0f);
    EXPECT_EQ(hard.tokenBigBonus, 1);
    EXPECT_FLOAT_EQ(MindDiff_Table().t[0].aimSigma, 0.0f); // peaceful never errs

    std::string err;
    for (const char* bad : { "easy | bogus=1", "mild | aim_sigma=1", "easy | habit_cap=0" }) {
        MindDiffTable t;
        EXPECT_FALSE(MindDiff_ParseTable(bad, t, &err)) << bad;
    }
}

// (#3294) The table's multipliers land on the resolved row: the cunning cap, the squad tokens, the aim sigma.
TEST(MindDifficulty, Multipliers) {
    std::string err;
    ASSERT_TRUE(Creatures_TestAdd("md_t | scavenger | aggro=territorial reach=1.6 mv_light=1 mv_circle=1 cunning=0.9 mind=cunning2 squad=1 squadtokens=2", &err)) << err;
    const int ds[3] = { 3, 1, 2 }; // easy, normal, hard
    for (int i = 0; i < 3; ++i) {
        const int d = ds[i];
        CreatureSpec c;
        ASSERT_TRUE(Creature_ResolveFor("md_t", d, c)) << err;
        EXPECT_FLOAT_EQ(Mind_EffCunningCap(c), d == 3 ? 0.5f : 1.0f) << "difficulty " << d;
        EXPECT_EQ(Squad_Tokens(c, 3), d == 3 ? 1 : 2) << "difficulty " << d;
        EXPECT_EQ(Squad_Tokens(c, 5), d == 3 ? 1 : d == 1 ? 2 : 3) << "difficulty " << d;
        EXPECT_FLOAT_EQ(c.md.aimSigma, Aim_SigmaDeg(d)) << "difficulty " << d;
    }
}

// (#3294) A row's own squadtokens@ / cunning@ exception wins over the table for that difficulty only.
TEST(MindDifficulty, ExceptionWins) {
    std::string err;
    ASSERT_TRUE(Creatures_TestAdd("md_x | scavenger | aggro=territorial reach=1.6 mv_light=1 cunning=0.9 mind=cunning2 squad=1 squadtokens=2 squadtokens@easy=4 cunning@hard=0.3", &err)) << err;
    CreatureSpec easy, hard, normal;
    ASSERT_TRUE(Creature_ResolveFor("md_x", 3, easy)) << err;
    EXPECT_EQ(Squad_Tokens(easy, 5), 4);
    EXPECT_TRUE(easy.mdTokensOverride);
    ASSERT_TRUE(Creature_ResolveFor("md_x", 2, hard)) << err;
    EXPECT_TRUE(hard.mdCunningOverride);
    EXPECT_FLOAT_EQ(Mind_EffCunningCap(hard), 1.0f);
    EXPECT_FLOAT_EQ(hard.cunning, 0.3f);
    ASSERT_TRUE(Creature_ResolveFor("md_x", 1, normal)) << err;
    EXPECT_FALSE(normal.mdCunningOverride);
    EXPECT_FALSE(normal.mdTokensOverride);
}

// (#3294) The mind level itself is the same on every difficulty (rule R4).
TEST(MindDifficulty, MindUnchanged) {
    std::string err;
    ASSERT_TRUE(Creatures_TestAdd("md_t | scavenger | aggro=territorial reach=1.6 mv_light=1 mv_circle=1 cunning=0.9 mind=cunning2 squad=1 squadtokens=2", &err)) << err;
    for (int d = 0; d < kDifficulties; ++d) {
        CreatureSpec c;
        ASSERT_TRUE(Creature_ResolveFor("md_t", d, c));
        EXPECT_EQ(c.mind, Mind::Cunning2) << "difficulty " << d;
        EXPECT_FLOAT_EQ(Mind_CunningCap(c.mind), 1.0f) << "difficulty " << d;
    }
}

// (#3294) What MindDiff_Measure reports for one species: the aim spread, the cap, the habit shift and the tokens.
TEST(MindDifficulty, GymOrdering) {
    std::string err;
    ASSERT_TRUE(Creatures_TestAdd("md_t | scavenger | aggro=territorial reach=1.6 mv_light=1 mv_circle=1 cunning=0.9 mind=cunning2 squad=1 squadtokens=2", &err)) << err;
    MindDiffMeasure m[3];
    ASSERT_TRUE(MindDiff_Measure("md_t", 3, 5, m[0])); // easy
    ASSERT_TRUE(MindDiff_Measure("md_t", 1, 5, m[1])); // normal
    ASSERT_TRUE(MindDiff_Measure("md_t", 2, 5, m[2])); // hard
    EXPECT_GT(m[0].aimSigmaDeg, m[1].aimSigmaDeg);
    EXPECT_GT(m[1].aimSigmaDeg, m[2].aimSigmaDeg);
    EXPECT_NEAR(m[0].aimSigmaDeg, 6.0f, 0.6f); // deg: within 10% of the table's sigma
    EXPECT_NEAR(m[1].aimSigmaDeg, 3.5f, 0.35f);
    EXPECT_NEAR(m[2].aimSigmaDeg, 2.0f, 0.2f);
    EXPECT_EQ(m[0].tokens, 1);
    EXPECT_EQ(m[1].tokens, 2);
    EXPECT_EQ(m[2].tokens, 3);
    EXPECT_FLOAT_EQ(m[0].habitUp, 0.25f);
    EXPECT_FLOAT_EQ(m[1].habitUp, 0.5f);
    EXPECT_FLOAT_EQ(m[2].habitUp, 1.0f);
    EXPECT_FLOAT_EQ(m[0].habitTau, 10.0f); // s
    EXPECT_FLOAT_EQ(m[1].habitTau, 20.0f);
    EXPECT_FLOAT_EQ(m[2].habitTau, 30.0f);
}

// (#3280) One row per mind test: the spec's keys before `extra`, so every test of the group reads the same creature.
static CreatureSpec MindRow(const char* extra) {
    CreatureSpec c; std::string err;
    EXPECT_TRUE(Creatures_ParseLine(std::string("m | scavenger | aggro=territorial reach=1.6 mv_light=1 mv_circle=1 mv_back=1 mv_heavy=1 mv_feint=1 ") + extra, c, &err)) << err;
    return c;
}

// (#3280) What each mind level lets the picker see of the target and remember of the fight.
TEST(Creatures, MindMasks) {
    Senses in; in.known = true; in.phase = 2; in.heavy = true; in.guardUp = true; in.winded = true;
    in.weaponClass = 3; in.weaponReach = 2.8f; in.weaponArcDeg = 20.0f; in.health01 = 0.5f; in.alliesNear = 2;
    const FightMemory mem{ 3.0f, 0.5f, false, 5.0, 0.2f }; // swings, avoided, swingOn, lastSwing (s), efficacy

    Senses b = Mind_Senses(Mind::Beast, in), i = Mind_Senses(Mind::Instinct, in), c1 = Mind_Senses(Mind::Cunning1, in);
    Senses c2 = Mind_Senses(Mind::Cunning2, in), g = Mind_Senses(Mind::Intelligent, in);
    EXPECT_FALSE(b.known); EXPECT_EQ(b.phase, 0); EXPECT_FALSE(b.guardUp); EXPECT_FLOAT_EQ(b.weaponReach, 0.0f);
    EXPECT_FALSE(i.known); EXPECT_EQ(i.phase, 0); EXPECT_FALSE(i.guardUp); EXPECT_FLOAT_EQ(i.weaponReach, 0.0f);
    EXPECT_TRUE(c1.known); EXPECT_EQ(c1.phase, 2); EXPECT_TRUE(c1.heavy); EXPECT_TRUE(c1.guardUp); EXPECT_TRUE(c1.winded);
    EXPECT_FLOAT_EQ(c1.weaponReach, 2.8f); EXPECT_EQ(c1.alliesNear, 2); // the rest of what it sees stays
    EXPECT_EQ(c1.weaponClass, 0); EXPECT_FLOAT_EQ(c1.weaponArcDeg, 0.0f); // but not the weapon's class or arc
    EXPECT_EQ(c2.known, in.known); EXPECT_EQ(c2.phase, in.phase); EXPECT_EQ(c2.heavy, in.heavy); EXPECT_EQ(c2.guardUp, in.guardUp);
    EXPECT_EQ(c2.winded, in.winded); EXPECT_EQ(c2.weaponClass, in.weaponClass); EXPECT_FLOAT_EQ(c2.weaponReach, in.weaponReach);
    EXPECT_FLOAT_EQ(c2.weaponArcDeg, in.weaponArcDeg); EXPECT_FLOAT_EQ(c2.health01, in.health01); EXPECT_EQ(c2.alliesNear, in.alliesNear);
    EXPECT_EQ(g.known, in.known); EXPECT_EQ(g.phase, in.phase); EXPECT_EQ(g.heavy, in.heavy); EXPECT_EQ(g.guardUp, in.guardUp);
    EXPECT_EQ(g.winded, in.winded); EXPECT_EQ(g.weaponClass, in.weaponClass); EXPECT_FLOAT_EQ(g.weaponReach, in.weaponReach);
    EXPECT_FLOAT_EQ(g.weaponArcDeg, in.weaponArcDeg); EXPECT_FLOAT_EQ(g.health01, in.health01); EXPECT_EQ(g.alliesNear, in.alliesNear);

    const FightMemory mb = Mind_Memory(Mind::Beast, mem); // a beast remembers nothing of the fight
    EXPECT_EQ(mb.swings, 0.0f); EXPECT_FLOAT_EQ(mb.avoided, 0.0f); EXPECT_FLOAT_EQ(mb.efficacy, 1.0f); EXPECT_FLOAT_EQ(mb.lastSwing, -1e9);
    for (Mind m : { Mind::Instinct, Mind::Cunning1, Mind::Cunning2, Mind::Intelligent }) {
        const FightMemory k = Mind_Memory(m, mem);
        EXPECT_EQ(k.swings, mem.swings) << Mind_Name(m);
        EXPECT_FLOAT_EQ(k.avoided, mem.avoided) << Mind_Name(m);
        EXPECT_EQ(k.swingOn, mem.swingOn) << Mind_Name(m);
        EXPECT_FLOAT_EQ(k.lastSwing, mem.lastSwing) << Mind_Name(m);
        EXPECT_FLOAT_EQ(k.efficacy, mem.efficacy) << Mind_Name(m);
    }
}

// (#3280) The cunning knob moves the effective cunning only inside the mind level's cap: beast and instinct ignore it.
TEST(Creatures, MindCapsPersonalityKnob) {
    Senses sn; sn.known = true; sn.phase = 3; // the target's swing is spent: punish it
    Knobs kn; kn.cunning = 1.0f;
    FightMemory mem; mem.lastSwing = 100.0; // just swung: no calm bonus on light
    const char* rows[] = { "cunning=1 mind=beast", "cunning=1 mind=instinct", "cunning=1 mind=cunning1", "cunning=1 mind=cunning2", "cunning=0 mind=intelligent" };
    const float want[] = { 1.0f, 1.0f, 1.6f, 2.0f, 2.0f }; // cunning1 is capped at 0.6: 1 + 0.6 * (2 - 1)
    for (int r = 0; r < 5; ++r) {
        const CreatureSpec c = MindRow(rows[r]);
        float w[(int)MoveKind::Count];
        Move_Weights(c, mem, 0.5f, true, 100.0, w, &sn, &kn);
        EXPECT_NEAR(w[(int)MoveKind::Light], want[r], 1e-4f) << rows[r];
        Move_Weights(c, mem, 0.5f, true, 100.0, w, nullptr, &kn); // nothing seen: the knob alone changes nothing
        EXPECT_FLOAT_EQ(w[(int)MoveKind::Light], 1.0f) << rows[r];
    }
}

// (#3284) A target that draws or aims: cunning minds close in and sidestep, beasts and instinct minds sense nothing.
TEST(Creatures, AimingTargetShiftsWeights) {
    auto weights = [](const char* row, bool aiming, float out[(int)MoveKind::Count]) {
        const CreatureSpec c = MindRow(row);
        Senses s; s.known = true; s.aiming = aiming;
        s = Mind_Senses(c.mind, s);
        FightMemory mem; mem.lastSwing = 100.0;
        Move_Weights(c, mem, 2.0f, true, 100.0, out, &s); // past reach 1.6, inside the circle and back-off ranges
    };
    float off[(int)MoveKind::Count], on[(int)MoveKind::Count];
    for (const char* row : { "cunning=1 mind=cunning1", "cunning=1 mind=cunning2 cn_aimclose=3" }) {
        weights(row, false, off);
        weights(row, true, on);
        const float cap = Mind_EffCunningCap(MindRow(row));
        const float close = MindRow(row).cn.aimClose;
        EXPECT_NEAR(on[(int)MoveKind::Approach] / off[(int)MoveKind::Approach], 1.0f + cap * (close - 1.0f), 1e-4f) << row;
        EXPECT_NEAR(on[(int)MoveKind::Circle] / off[(int)MoveKind::Circle], 1.0f + cap * 0.6f, 1e-4f) << row;
        EXPECT_NEAR(on[(int)MoveKind::BackOff] / off[(int)MoveKind::BackOff], 1.0f - cap * 0.5f, 1e-4f) << row;
    }
    for (const char* row : { "cunning=1 mind=beast", "cunning=1 mind=instinct" }) {
        weights(row, false, off);
        weights(row, true, on);
        for (int i = 0; i < (int)MoveKind::Count; ++i) EXPECT_FLOAT_EQ(on[i], off[i]) << row << " move " << i;
    }
}

// (#3283) Weapon rules shift move weights based on weapon class, reach, phase, and shield.
TEST(Creatures, WeaponRulesShiftWeights) {
    auto ratio = [](const CreatureSpec& c, Senses s, float dist, MoveKind k) -> std::pair<float,float> {
        s.known = true;
        s = Mind_Senses(c.mind, s);
        FightMemory mem; mem.lastSwing = 100.0;
        float wOff[(int)MoveKind::Count], wOn[(int)MoveKind::Count];
        Creatures_SetWeaponRules(false);
        Move_Weights(c, mem, dist, true, 100.0, wOff, &s);
        Creatures_SetWeaponRules(true);
        Move_Weights(c, mem, dist, true, 100.0, wOn, &s);
        return { wOff[(int)k], wOn[(int)k] };
    };

    CreatureSpec cc = MindRow("cunning=1 mind=cunning2");

    // spear: class 5, reach 2.5, phase 0, dist 2.0
    {
        Senses s; s.weaponClass = 5; s.weaponReach = 2.5f; s.phase = 0;
        auto [off, on] = ratio(cc, s, 2.0f, MoveKind::Circle);
        EXPECT_NEAR(on / off, 1.8f, 1e-4f);
        auto [off2, on2] = ratio(cc, s, 2.0f, MoveKind::Approach);
        EXPECT_NEAR(on2 / off2, 1.6f, 1e-4f);
    }
    // knife: class 1, dist 0.5 -> BackOff ratio 1.8
    {
        Senses s; s.weaponClass = 1;
        auto [off, on] = ratio(cc, s, 0.5f, MoveKind::BackOff);
        EXPECT_NEAR(on / off, 1.8f, 1e-4f);
    }
    // knife: class 1, dist 1.3 -> Light ratio 1.4
    {
        Senses s; s.weaponClass = 1;
        auto [off, on] = ratio(cc, s, 1.3f, MoveKind::Light);
        EXPECT_NEAR(on / off, 1.4f, 1e-4f);
    }
    // two-handed: class 6, phase 0, dist 1.0 -> Feint ratio 1.8
    {
        Senses s; s.weaponClass = 6; s.phase = 0;
        auto [off, on] = ratio(cc, s, 1.0f, MoveKind::Feint);
        EXPECT_NEAR(on / off, 1.8f, 1e-4f);
    }
    // two-handed: class 6, phase 3, dist 1.0 -> Light ratio 1.6
    {
        Senses s; s.weaponClass = 6; s.phase = 3;
        auto [off, on] = ratio(cc, s, 1.0f, MoveKind::Light);
        EXPECT_NEAR(on / off, 1.6f, 1e-4f);
    }
    // shield: class 0, shield=true, dist 1.0 -> Circle 1.6, Heavy 1.5
    {
        Senses s; s.weaponClass = 0; s.shield = true;
        auto [off, on] = ratio(cc, s, 1.0f, MoveKind::Circle);
        EXPECT_NEAR(on / off, 1.6f, 1e-4f);
        auto [off2, on2] = ratio(cc, s, 1.0f, MoveKind::Heavy);
        EXPECT_NEAR(on2 / off2, 1.5f, 1e-4f);
    }
    // half cunning: spear dist 2.0 -> Circle ratio 1.4 (1 + 0.5 * 0.8)
    {
        CreatureSpec half = MindRow("cunning=0.5 mind=cunning2");
        Senses s; s.weaponClass = 5; s.weaponReach = 2.5f; s.phase = 0;
        auto [off, on] = ratio(half, s, 2.0f, MoveKind::Circle);
        EXPECT_NEAR(on / off, 1.4f, 1e-4f);
    }

    Creatures_SetWeaponRules(true);
}

// (#3283) Weapon rules need the weapon sense: Cunning1 masks weaponClass and shield.
TEST(Creatures, WeaponRulesNeedTheWeaponSense) {
    auto ratio = [](const CreatureSpec& c, Senses s, float dist, MoveKind k) -> std::pair<float,float> {
        s.known = true;
        s = Mind_Senses(c.mind, s);
        FightMemory mem; mem.lastSwing = 100.0;
        float wOff[(int)MoveKind::Count], wOn[(int)MoveKind::Count];
        Creatures_SetWeaponRules(false);
        Move_Weights(c, mem, dist, true, 100.0, wOff, &s);
        Creatures_SetWeaponRules(true);
        Move_Weights(c, mem, dist, true, 100.0, wOn, &s);
        return { wOff[(int)k], wOn[(int)k] };
    };

    CreatureSpec c = MindRow("cunning=1 mind=cunning1");

    // (class 5 reach 2.5 dist 2.0)
    {
        Senses s; s.weaponClass = 5; s.weaponReach = 2.5f; s.phase = 0;
        for (int k = 0; k < (int)MoveKind::Count; ++k) {
            auto [off, on] = ratio(c, s, 2.0f, (MoveKind)k);
            float r = (off == 0.0f && on == 0.0f) ? 1.0f : on / off;
            EXPECT_FLOAT_EQ(r, 1.0f) << "MoveKind " << k;
        }
    }
    // (class 1 dist 0.5)
    {
        Senses s; s.weaponClass = 1;
        for (int k = 0; k < (int)MoveKind::Count; ++k) {
            auto [off, on] = ratio(c, s, 0.5f, (MoveKind)k);
            float r = (off == 0.0f && on == 0.0f) ? 1.0f : on / off;
            EXPECT_FLOAT_EQ(r, 1.0f) << "MoveKind " << k;
        }
    }
    // (class 6 phase 3 dist 1.0)
    {
        Senses s; s.weaponClass = 6; s.phase = 3;
        for (int k = 0; k < (int)MoveKind::Count; ++k) {
            auto [off, on] = ratio(c, s, 1.0f, (MoveKind)k);
            float r = (off == 0.0f && on == 0.0f) ? 1.0f : on / off;
            EXPECT_FLOAT_EQ(r, 1.0f) << "MoveKind " << k;
        }
    }
    // (class 0 shield=true dist 1.0)
    {
        Senses s; s.weaponClass = 0; s.shield = true;
        for (int k = 0; k < (int)MoveKind::Count; ++k) {
            auto [off, on] = ratio(c, s, 1.0f, (MoveKind)k);
            float r = (off == 0.0f && on == 0.0f) ? 1.0f : on / off;
            EXPECT_FLOAT_EQ(r, 1.0f) << "MoveKind " << k;
        }
    }
}

// (#3283) Creatures_ParseLine parses cn_ keys for weapon-class tuning.
TEST(Creatures, WeaponRulesParse) {
    CreatureSpec c; std::string err;
    EXPECT_TRUE(Creatures_ParseLine(std::string("m | scavenger | aggro=territorial reach=1.6 mv_light=1 mv_circle=1 mv_back=1 mv_heavy=1 mv_feint=1 cn_spearcircle=3 cn_shieldheavy=2.5 cn_knifeedge=0.4"), c, &err)) << err;
    EXPECT_FLOAT_EQ(c.cn.spearCircle, 3.0f);
    EXPECT_FLOAT_EQ(c.cn.shieldHeavy, 2.5f);
    EXPECT_FLOAT_EQ(c.cn.knifeEdge, 0.4f);

    CreatureSpec d; std::string err2;
    EXPECT_TRUE(Creatures_ParseLine(std::string("m | scavenger | aggro=territorial reach=1.6 mv_light=1 mv_circle=1 mv_back=1 mv_heavy=1 mv_feint=1"), d, &err2)) << err2;
    EXPECT_FLOAT_EQ(d.cn.twoHandFeint, 1.8f);
}

// (#3280) The mind level masks only what a lower one may not see: the scavenger's own picks stay as they were.
TEST(Creatures, MindCunning2WeightsUnchanged) {
    const CreatureSpec c = MindRow("cunning=0.7"); // no mind= key: cunning > 0 is Cunning2
    FightMemory mem; mem.swings = 2.0f; mem.avoided = 0.5f; mem.efficacy = 1.0f; mem.lastSwing = 90.0;
    for (int phase = 0; phase <= 3; ++phase)
        for (int guard = 0; guard <= 1; ++guard)
            for (int winded = 0; winded <= 1; ++winded)
                for (float health : { 1.0f, 0.2f })
                    for (int allies = 0; allies <= 2; ++allies)
                        for (float reach : { 0.0f, 2.8f })
                            for (float dist : { 0.8f, 2.5f, 5.0f }) {
                                Senses sn; sn.known = true; sn.phase = (uint8_t)phase; sn.guardUp = guard != 0; sn.winded = winded != 0;
                                sn.health01 = health; sn.alliesNear = allies; sn.weaponReach = reach;
                                const Senses masked = Mind_Senses(c.mind, sn);
                                float a[(int)MoveKind::Count], b[(int)MoveKind::Count];
                                Move_Weights(c, mem, dist, true, 100.0, a, &sn, nullptr);
                                Move_Weights(c, Mind_Memory(c.mind, mem), dist, true, 100.0, b, &masked, nullptr);
                                // Pins that the Scavenger's picks do not change.
                                for (int i = 0; i < (int)MoveKind::Count; ++i)
                                    EXPECT_EQ(a[i], b[i]) << "phase " << phase << " guard " << guard << " winded " << winded << " health " << health
                                                          << " allies " << allies << " reach " << reach << " dist " << dist << " " << Move_Name((MoveKind)i);
                            }
}

// (#3280) Its own hits that do little (armour, a shield) pull the strikes back and the back-off out; a beast forgets them.
TEST(Creatures, MindOwnHitEfficacy) {
    const CreatureSpec c = MindRow("cunning=0.7");
    FightMemory mem; mem.lastSwing = 100.0; // just swung: no calm bonus on light
    float wBase[(int)MoveKind::Count], w[(int)MoveKind::Count];
    Move_Weights(c, mem, 0.5f, true, 100.0, wBase, nullptr, nullptr); // efficacy 1: every hit got through

    FightMemory edge; edge.lastSwing = 100.0; edge.efficacy = 0.3f; // at effLow: no effect at all
    Move_Weights(c, edge, 0.5f, true, 100.0, w, nullptr, nullptr);
    for (int i = 0; i < (int)MoveKind::Count; ++i) EXPECT_EQ(w[i], wBase[i]) << Move_Name((MoveKind)i);

    FightMemory half; half.lastSwing = 100.0; half.efficacy = 0.15f; // t = 0.5: half way to the full pull
    Move_Weights(c, half, 0.5f, true, 100.0, w, nullptr, nullptr);
    EXPECT_NEAR(w[(int)MoveKind::BackOff], wBase[(int)MoveKind::BackOff] * 1.75f, 1e-4f);
    EXPECT_NEAR(w[(int)MoveKind::Light], wBase[(int)MoveKind::Light] * 0.75f, 1e-4f);
    EXPECT_NEAR(w[(int)MoveKind::Heavy], wBase[(int)MoveKind::Heavy] * 0.75f, 1e-4f);
    EXPECT_NEAR(w[(int)MoveKind::Feint], wBase[(int)MoveKind::Feint] * 0.75f, 1e-4f);
    EXPECT_EQ(w[(int)MoveKind::Circle], wBase[(int)MoveKind::Circle]); // circling is no strike

    FightMemory none; none.lastSwing = 100.0; none.efficacy = 0.0f; // nothing of its damage got through
    Move_Weights(c, none, 0.5f, true, 100.0, w, nullptr, nullptr);
    EXPECT_NEAR(w[(int)MoveKind::BackOff], wBase[(int)MoveKind::BackOff] * 2.5f, 1e-4f);
    EXPECT_NEAR(w[(int)MoveKind::Light], wBase[(int)MoveKind::Light] * 0.5f, 1e-4f);

    const CreatureSpec beast = MindRow("cunning=0.7 mind=beast"); // a beast keeps no efficacy of its own
    FightMemory beastMem = Mind_Memory(beast.mind, none); beastMem.lastSwing = 100.0; // the zeroed memory would bring the calm bonus back
    Move_Weights(beast, beastMem, 0.5f, true, 100.0, w, nullptr, nullptr);
    for (int i = 0; i < (int)MoveKind::Count; ++i) EXPECT_EQ(w[i], wBase[i]) << Move_Name((MoveKind)i);

    FightMemory h; // dealt / raw, an EMA of 0.6 / 0.4
    Move_NoteHit(h, 0.0f, 10.0f);
    Move_NoteHit(h, 0.0f, 10.0f);
    EXPECT_GE(h.efficacy, 0.3f); // 0.36
    Move_NoteHit(h, 0.0f, 10.0f);
    EXPECT_LT(h.efficacy, 0.3f); // 0.216
    Move_NoteHit(h, 5.0f, 0.0f); // no raw damage: no change
    EXPECT_FLOAT_EQ(h.efficacy, 0.216f);
    Move_NoteHit(h, 10.0f, 10.0f);
    EXPECT_NEAR(h.efficacy, 0.5296f, 1e-4f);
}

// (#3281) A target that blocks a lot: feint and heavy up, light down, each shift within x1.5 / x0.67.
TEST(Creatures, HabitBlockerRaisesFeintAndHeavy) {
    const CreatureSpec c = MindRow("cunning=1 mind=cunning2");
    FightMemory mem; mem.lastSwing = 100.0; // just swung: no calm bonus on light
    Senses sn; sn.known = true;
    float wBase[(int)MoveKind::Count], w[(int)MoveKind::Count];
    Move_Weights(c, mem, 0.5f, true, 100.0, wBase, &sn, nullptr);
    for (int i = 0; i < 8; ++i) Move_NoteStrike(mem, StrikeResult::Blocked); // 8 blocks: full confidence
    Move_Weights(c, mem, 0.5f, true, 100.0, w, &sn, nullptr);
    EXPECT_GT(w[(int)MoveKind::Feint] / wBase[(int)MoveKind::Feint], 1.0f);
    EXPECT_LE(w[(int)MoveKind::Feint] / wBase[(int)MoveKind::Feint], 1.5f);
    EXPECT_GT(w[(int)MoveKind::Heavy] / wBase[(int)MoveKind::Heavy], 1.0f);
    EXPECT_LE(w[(int)MoveKind::Heavy] / wBase[(int)MoveKind::Heavy], 1.5f);
    EXPECT_GE(w[(int)MoveKind::Light] / wBase[(int)MoveKind::Light], 0.67f);
    EXPECT_LT(w[(int)MoveKind::Light] / wBase[(int)MoveKind::Light], 1.0f);
    for (int i = 0; i < (int)MoveKind::Count; ++i) if (wBase[i] > 0.0f) {
        EXPECT_GE(w[i] / wBase[i], 0.67f) << Move_Name((MoveKind)i);
        EXPECT_LE(w[i] / wBase[i], 1.5f) << Move_Name((MoveKind)i);
    }
    PickTrace tr;
    Move_Weights(c, mem, 0.5f, true, 100.0, w, &sn, nullptr, &tr);
    bool found = false;
    for (int i = 0; i < tr.n; ++i) if (std::strcmp(tr.st[i].tag, "habit_block") == 0) found = true;
    EXPECT_TRUE(found) << "the trace holds no habit_block step";
}

// (#3281) The shares follow the answers; the counts fade with tau 20 s.
TEST(Creatures, HabitDecaysWhenTheStyleChanges) {
    FightMemory m; m.lastSwing = 100.0;
    for (int i = 0; i < 10; ++i) Move_NoteStrike(m, StrikeResult::Blocked);
    EXPECT_GT(m.blockS, 0.9f);
    for (int i = 0; i < 8; ++i) Move_NoteStrike(m, StrikeResult::Hit);
    EXPECT_LT(m.blockS, 0.1f);
    for (int i = 0; i < 8; ++i) Move_NoteStrike(m, StrikeResult::Dodged);
    EXPECT_GT(m.dodgeS, 0.9f);
    EXPECT_LT(m.blockS, 0.05f);
    EXPECT_GT(m.defN, 20.0f); // about 26 answers so far
    Habit_Decay(m, 200.0f);   // 200 s = 10 time constants
    EXPECT_LT(m.defN, 0.01f);
}

// (#3281) Beast and instinct get no shift; instinct keeps its old memory shifts.
TEST(Creatures, HabitBeastAndInstinctGetNoShift) {
    FightMemory m; m.lastSwing = 100.0;
    for (int i = 0; i < 8; ++i) Move_NoteStrike(m, StrikeResult::Blocked);
    for (int i = 0; i < 8; ++i) Move_NoteStrike(m, StrikeResult::Dodged);
    for (int i = 0; i < 4; ++i) Move_NoteSwing(m, true, 3.0f);
    m.lastSwing = 100.0; // just swung: no calm bonus on light
    Senses sn; sn.known = true;

    const CreatureSpec beast = MindRow("cunning=1 mind=beast"); // a beast's memory is zeroed
    FightMemory fresh; fresh.lastSwing = 100.0;
    float a[(int)MoveKind::Count], b[(int)MoveKind::Count];
    Move_Weights(beast, Mind_Memory(beast.mind, m), 0.5f, true, 100.0, a, &sn, nullptr);
    Move_Weights(beast, Mind_Memory(beast.mind, fresh), 0.5f, true, 100.0, b, &sn, nullptr);
    for (int i = 0; i < (int)MoveKind::Count; ++i) EXPECT_EQ(a[i], b[i]) << Move_Name((MoveKind)i);

    const CreatureSpec ins = MindRow("cunning=1 mind=instinct"); // the old memory shifts stay
    const bool prev = Creatures_Habits();
    Creatures_SetHabits(true);
    Move_Weights(ins, m, 0.5f, true, 100.0, a, &sn, nullptr);
    Creatures_SetHabits(false);
    Move_Weights(ins, m, 0.5f, true, 100.0, b, &sn, nullptr);
    Creatures_SetHabits(prev);
    for (int i = 0; i < (int)MoveKind::Count; ++i) EXPECT_EQ(a[i], b[i]) << Move_Name((MoveKind)i);

    const CreatureSpec c2 = MindRow("cunning=1 mind=cunning2"); // the habit model does move the mix
    Creatures_SetHabits(true);
    Move_Weights(c2, m, 0.5f, true, 100.0, a, &sn, nullptr);
    Creatures_SetHabits(false);
    Move_Weights(c2, m, 0.5f, true, 100.0, b, &sn, nullptr);
    Creatures_SetHabits(prev);
    bool differs = false;
    for (int i = 0; i < (int)MoveKind::Count; ++i) if (a[i] != b[i]) differs = true;
    EXPECT_TRUE(differs) << "the habit model moved no weight at all";
}

// (#3281) A block followed by a swing within 1.2 s: light down, circle up; the window closes on its own.
TEST(Creatures, HabitAfterBlockAndTrace) {
    const CreatureSpec c = MindRow("cunning=1 mind=cunning2");
    Senses sn; sn.known = true; sn.guardUp = true;
    FightMemory m; m.lastSwing = 100.0;
    Move_NoteStrike(m, StrikeResult::Blocked);
    Move_NoteSwing(m, false, 2.0f);
    EXPECT_GT(m.afterBlockS, 0.0f);
    EXPECT_EQ(m.blockWatch, 0.0f);
    FightMemory m2; m2.lastSwing = 100.0;
    Move_NoteStrike(m2, StrikeResult::Blocked);
    Habit_Decay(m2, 2.0f); // no swing within the 1.2 s window
    EXPECT_EQ(m2.blockWatch, 0.0f);
    EXPECT_EQ(m2.afterBlockS, 0.0f);
    for (int i = 0; i < 4; ++i) { // 5 blocks, each followed by a swing
        Move_NoteStrike(m, StrikeResult::Blocked);
        Move_NoteSwing(m, false, 2.0f);
    }
    FightMemory base; base.lastSwing = 100.0;
    float wBase[(int)MoveKind::Count], w[(int)MoveKind::Count];
    Move_Weights(c, base, 0.5f, true, 100.0, wBase, &sn, nullptr);
    PickTrace tr;
    Move_Weights(c, m, 0.5f, true, 100.0, w, &sn, nullptr, &tr);
    EXPECT_LT(w[(int)MoveKind::Light], wBase[(int)MoveKind::Light]);
    bool found = false;
    for (int i = 0; i < tr.n; ++i) if (std::strcmp(tr.st[i].tag, "habit_afterblock") == 0) found = true;
    EXPECT_TRUE(found) << "the trace holds no habit_afterblock step";
}

// (#3281) Shifts on the same move compound but the cap is per move: the total stays within x1.5 / x0.67.
TEST(Creatures, HabitShiftsCapPerMove) {
    const CreatureSpec c = MindRow("cunning=1 mind=cunning2");
    Senses sn; sn.known = true; sn.guardUp = true;
    FightMemory m; m.lastSwing = 100.0;
    m.afterBlockS = 1.0f; m.blkN = 8.0f; m.heavyS = 1.0f; m.atkN = 8.0f; // light down, circle up twice (afterblock + heavy)
    FightMemory base; base.lastSwing = 100.0; // a fresh memory: no habit shift
    float wBase[(int)MoveKind::Count], w[(int)MoveKind::Count];
    Move_Weights(c, base, 0.5f, true, 100.0, wBase, &sn, nullptr);
    PickTrace tr;
    Move_Weights(c, m, 0.5f, true, 100.0, w, &sn, nullptr, &tr);
    EXPECT_GT(w[(int)MoveKind::Circle] / wBase[(int)MoveKind::Circle], 1.0f);
    EXPECT_LE(w[(int)MoveKind::Circle] / wBase[(int)MoveKind::Circle], 1.5f + 1e-4f);
    bool capped = false;
    for (int i = 0; i < tr.n; ++i) if (std::strcmp(tr.st[i].tag, "habit_cap") == 0) capped = true;
    EXPECT_TRUE(capped) << "the trace holds no habit_cap step";

    FightMemory m2; m2.lastSwing = 100.0;
    m2.defN = 8.0f; m2.blockS = 0.5f; m2.parryS = 0.5f; // feint up twice (block + parry), heavy down twice (parry + light)
    float w2[(int)MoveKind::Count];
    Move_Weights(c, m2, 0.5f, true, 100.0, w2, &sn, nullptr);
    EXPECT_GT(w2[(int)MoveKind::Feint] / wBase[(int)MoveKind::Feint], 1.0f);
    EXPECT_LE(w2[(int)MoveKind::Feint] / wBase[(int)MoveKind::Feint], 1.5f + 1e-4f);
    EXPECT_GE(w2[(int)MoveKind::Heavy] / wBase[(int)MoveKind::Heavy], 0.67f - 1e-4f);

    for (int i = 0; i < (int)MoveKind::Count; ++i) if (wBase[i] > 0.0f) {
        EXPECT_GE(w[i] / wBase[i], 0.67f - 1e-4f) << Move_Name((MoveKind)i);
        EXPECT_LE(w[i] / wBase[i], 1.5f + 1e-4f) << Move_Name((MoveKind)i);
        EXPECT_GE(w2[i] / wBase[i], 0.67f - 1e-4f) << Move_Name((MoveKind)i);
        EXPECT_LE(w2[i] / wBase[i], 1.5f + 1e-4f) << Move_Name((MoveKind)i);
    }
}

TEST(Creatures, MindDefaultSameOnEveryDifficulty) { // (#3280)
    CreatureSpec c; std::string err;
    const std::string row = "d | beast | aggro=territorial mv_circle=1 cunning=0 cunning@normal=0.4 cunning@hard=0.7";
    for (int d : { -1, 0, 1, 2 }) {
        ASSERT_TRUE(Creatures_ParseLine(row, c, &err, d)) << err;
        EXPECT_EQ(c.mind, Mind::Cunning2) << "difficulty " << d;
    }
    const std::string zero = "e | beast | cunning=0 cunning@hard=0";
    for (int d : { -1, 0, 1, 2 }) {
        ASSERT_TRUE(Creatures_ParseLine(zero, c, &err, d)) << err;
        EXPECT_EQ(c.mind, Mind::Beast) << "difficulty " << d;
    }
    const std::string explicitMind = "f | beast | mind=beast cunning@hard=0.7";
    for (int d : { -1, 0, 1, 2 }) {
        ASSERT_TRUE(Creatures_ParseLine(explicitMind, c, &err, d)) << err;
        EXPECT_EQ(c.mind, Mind::Beast) << "difficulty " << d;
    }
}

TEST(Creatures, MoveKeysParse) { // (#3092)
    CreatureSpec c; std::string err;
    ASSERT_TRUE(Creatures_ParseLine("t_scav | scavenger | aggro=territorial mv_circle=0.7 mv_back=0.4 mv_heavy=0.5 mv_feint=0.6 "
                                    "heavywind=2 heavydamage=1.5 feintgap=0.8", c, &err)) << err;
    EXPECT_FLOAT_EQ(c.mvLight, 1.0f);
    EXPECT_FLOAT_EQ(c.mvCircle, 0.7f);
    EXPECT_FLOAT_EQ(c.mvBack, 0.4f);
    EXPECT_FLOAT_EQ(c.mvHeavy, 0.5f);
    EXPECT_FLOAT_EQ(c.mvFeint, 0.6f);
    EXPECT_FLOAT_EQ(c.heavyWind, 2.0f);
    EXPECT_FLOAT_EQ(c.heavyDamage, 1.5f);
    EXPECT_FLOAT_EQ(c.feintGap, 0.8f);
    EXPECT_TRUE(Creature_HasMoves(c));
    const CreatureSpec def;
    EXPECT_FALSE(Creature_HasMoves(def));   // no move picker: the old attack code
    EXPECT_FLOAT_EQ(def.mvLight, 1.0f);
    EXPECT_STREQ(Move_Name(MoveKind::BackOff), "back");
}

TEST(Creatures, PickerTunableKeys) { // (#3248)
    CreatureSpec c; std::string err;
    ASSERT_TRUE(Creatures_ParseLine("x | beast | cunning=0.7 mt_circlerange=5 mt_swingdecay=9 mt_feintbreak=0.4 "
                                    "cn_recoverattack=3 cn_hurtbelow=0.25", c, &err)) << err;
    EXPECT_FLOAT_EQ(c.cunning, 0.7f);
    EXPECT_FLOAT_EQ(c.mt.circleRange, 5.0f);
    EXPECT_FLOAT_EQ(c.mt.swingDecay, 9.0f);
    EXPECT_FLOAT_EQ(c.mt.feintBreak, 0.4f);
    EXPECT_FLOAT_EQ(c.cn.recoverAttack, 3.0f);
    EXPECT_FLOAT_EQ(c.cn.hurtBelow, 0.25f);
    ASSERT_TRUE(Creatures_ParseLine("x | beast", c, &err)) << err;
    EXPECT_FLOAT_EQ(c.cunning, 0.0f);
    EXPECT_FLOAT_EQ(c.mt.circleRange, 3.5f);
    EXPECT_FLOAT_EQ(c.mt.backRange, 2.5f);
    EXPECT_FLOAT_EQ(c.mt.swingDecay, 6.0f);
    EXPECT_FLOAT_EQ(c.mt.avoidDecay, 20.0f);
    EXPECT_FLOAT_EQ(c.mt.calmHeavy, 1.8f);
    EXPECT_FLOAT_EQ(c.cn.recoverAttack, 2.0f);
    EXPECT_FALSE(Creatures_ParseLine("x | beast | cunning=1.5", c, &err));
    EXPECT_FALSE(Creatures_ParseLine("x | beast | cunning=-0.1", c, &err));
    EXPECT_FALSE(Creatures_ParseLine("x | beast | mt_nosuch=1", c, &err));
}

TEST(Creatures, MovePickRoulette) {
    const float w[(int)MoveKind::Count] = {0, 1, 0, 0, 1, 0};
    EXPECT_EQ(Move_Pick(w, 0.25f), MoveKind::Light);
    EXPECT_EQ(Move_Pick(w, 0.75f), MoveKind::Heavy);
    const float zero[(int)MoveKind::Count] = {0, 0, 0, 0, 0, 0};
    EXPECT_EQ(Move_Pick(zero, 0.5f), MoveKind::Approach);
}

TEST(Creatures, MoveWeightsMask) {
    CreatureSpec c;
    c.reach = 1.6f; c.mvLight = 1.0f; c.mvCircle = 0.7f; c.mvBack = 0.4f; c.mvHeavy = 0.5f; c.mvFeint = 0.5f;
    FightMemory m; m.lastSwing = 100.0;
    float w[(int)MoveKind::Count];

    // dist 6.0 (>= 3.5*reach), attackOk true: only Approach nonzero
    Move_Weights(c, m, 6.0f, true, 100.0, w);
    EXPECT_GT(w[(int)MoveKind::Approach], 0.0f);
    for (int i = 0; i < (int)MoveKind::Count; ++i)
        if (i != (int)MoveKind::Approach) EXPECT_FLOAT_EQ(w[i], 0.0f);

    // dist 1.0, attackOk false: Approach, Light, Heavy, Feint all 0 and Circle, BackOff > 0
    Move_Weights(c, m, 1.0f, false, 100.0, w);
    EXPECT_FLOAT_EQ(w[(int)MoveKind::Approach], 0.0f);
    EXPECT_FLOAT_EQ(w[(int)MoveKind::Light], 0.0f);
    EXPECT_FLOAT_EQ(w[(int)MoveKind::Heavy], 0.0f);
    EXPECT_FLOAT_EQ(w[(int)MoveKind::Feint], 0.0f);
    EXPECT_GT(w[(int)MoveKind::Circle], 0.0f);
    EXPECT_GT(w[(int)MoveKind::BackOff], 0.0f);

    // dist 1.0 attackOk true: Light, Heavy, Feint > 0
    Move_Weights(c, m, 1.0f, true, 100.0, w);
    EXPECT_GT(w[(int)MoveKind::Light], 0.0f);
    EXPECT_GT(w[(int)MoveKind::Heavy], 0.0f);
    EXPECT_GT(w[(int)MoveKind::Feint], 0.0f);
}

TEST(Creatures, MoveMemoryShiftsMix) {
    CreatureSpec c;
    c.reach = 1.6f; c.mvLight = 1.0f; c.mvCircle = 0.7f; c.mvBack = 0.4f; c.mvHeavy = 0.5f; c.mvFeint = 0.5f;

    FightMemory mA;
    FightMemory mB; mB.avoided = 1.0f; mB.swings = 4.0f; mB.lastSwing = 99.0;

    int heavyA = 0, heavyB = 0, feintA = 0, feintB = 0, backA = 0, backB = 0;
    uint32_t seedA = 7, seedB = 7;
    float w[(int)MoveKind::Count];
    for (int i = 0; i < 2000; ++i) {
        Move_Weights(c, mA, 1.0f, true, 100.0, w);
        MoveKind kA = Move_Pick(w, Move_Rand01(seedA));
        if (kA == MoveKind::Heavy) ++heavyA;
        if (kA == MoveKind::Feint) ++feintA;
        if (kA == MoveKind::BackOff) ++backA;

        Move_Weights(c, mB, 1.0f, true, 100.0, w);
        MoveKind kB = Move_Pick(w, Move_Rand01(seedB));
        if (kB == MoveKind::Heavy) ++heavyB;
        if (kB == MoveKind::Feint) ++feintB;
        if (kB == MoveKind::BackOff) ++backB;
    }
    EXPECT_GT(heavyA, 2 * heavyB);
    EXPECT_GT(feintB, feintA);
    EXPECT_GT(backB, backA);
}

// (#3249) The spec's knob creature: territorial, 12 m range, retreat at 0.4 health, 1.8 m reach, all five moves; mind=cunning2 so the personality knob and a set cunning act (#3280).
CreatureSpec KnobSpec() {
    CreatureSpec c; std::string err;
    EXPECT_TRUE(Creatures_ParseLine("x | beast | aggro=territorial range=12 retreat=0.4 reach=1.8 mv_light=1 mv_circle=0.7 mv_back=0.4 "
                                    "mv_heavy=0.5 mv_feint=0.5 mind=cunning2", c, &err)) << err;
    c.factionIdx = Factions().find(c.faction);
    return c;
}
// One knob set on its own, the rest neutral.
Knobs Knob(float aggression = 0.5f, float caution = 0.5f, float patience = 0.5f, float cunning = 0.5f) {
    Knobs k; k.aggression = aggression; k.caution = caution; k.patience = patience; k.cunning = cunning; return k;
}

// (#3249) No knobs (null, or all 0.5) change nothing at all.
TEST(Creatures, KnobNeutralIdentical) {
    const CreatureSpec c = KnobSpec();
    const double now = 100.0;
    const float dists[] = {1.0f, 3.0f, 5.0f};
    for (float dist : dists) {
        FightMemory m; m.swings = 2.0f; m.avoided = 0.5f; m.lastSwing = now - 7.0;
        float nul[(int)MoveKind::Count], neu[(int)MoveKind::Count];
        Move_Weights(c, m, dist, true, now, nul, nullptr, nullptr);
        const Knobs k = Knobs{};
        Move_Weights(c, m, dist, true, now, neu, nullptr, &k);
        for (int i = 0; i < (int)MoveKind::Count; ++i)
            EXPECT_EQ(nul[i], neu[i]) << "dist " << dist << " move " << Move_Name((MoveKind)i);
    }
}

// (#3249) Aggression: into the strikes, away from the circling and the backing off.
TEST(Creatures, KnobAggression) {
    const CreatureSpec c = KnobSpec();
    const double now = 100.0;
    FightMemory m; m.swings = 2.0f; m.avoided = 0.5f; m.lastSwing = now - 7.0;
    float base[(int)MoveKind::Count], hi[(int)MoveKind::Count], lo[(int)MoveKind::Count];
    Move_Weights(c, m, 1.0f, true, now, base, nullptr, nullptr);
    const Knobs a1 = Knob(1.0f), a0 = Knob(0.0f);
    Move_Weights(c, m, 1.0f, true, now, hi, nullptr, &a1);
    Move_Weights(c, m, 1.0f, true, now, lo, nullptr, &a0);
    for (MoveKind k : {MoveKind::Light, MoveKind::Heavy, MoveKind::Feint}) {
        EXPECT_GT(hi[(int)k], base[(int)k]) << Move_Name(k);
        EXPECT_LT(lo[(int)k], base[(int)k]) << Move_Name(k);
    }
    for (MoveKind k : {MoveKind::Circle, MoveKind::BackOff}) {
        EXPECT_LT(hi[(int)k], base[(int)k]) << Move_Name(k);
        EXPECT_GT(lo[(int)k], base[(int)k]) << Move_Name(k);
    }
}

// (#3249) Caution: a wider back-off range, more backing off, and a retreat at a healthier share.
TEST(Creatures, KnobCaution) {
    const CreatureSpec c = KnobSpec();
    const double now = 100.0;
    FightMemory m; m.swings = 2.0f; m.avoided = 0.5f; m.lastSwing = now - 7.0;
    // The back gate at neutral is 2.5 * 1.8 = 4.5 m, at caution 1 it is 2.5 * 1.5 * 1.8 = 6.75 m.
    float base[(int)MoveKind::Count], hi[(int)MoveKind::Count];
    Move_Weights(c, m, 4.8f, true, now, base, nullptr, nullptr);
    const Knobs c1 = Knob(0.5f, 1.0f);
    Move_Weights(c, m, 4.8f, true, now, hi, nullptr, &c1);
    EXPECT_FLOAT_EQ(base[(int)MoveKind::BackOff], 0.0f);
    EXPECT_GT(hi[(int)MoveKind::BackOff], 0.0f);
    // In reach: backing off pays more.
    Move_Weights(c, m, 1.0f, true, now, base, nullptr, nullptr);
    Move_Weights(c, m, 1.0f, true, now, hi, nullptr, &c1);
    EXPECT_GT(hi[(int)MoveKind::BackOff], base[(int)MoveKind::BackOff]);
    // Hurt at 0.45 health: neutral (retreat at 0.4) turns on the attacker, a cautious one retreats.
    BrainState s0, s1;
    const BrainInput in = [] { BrainInput i; i.now = 100.0; i.daylight = true; i.hurt = true; i.hurtBy = 7; i.health01 = 0.45f; i.hurtFrom = { 5.0f, 0, 0 }; return i; }();
    EXPECT_NE(Brain_Step(s0, c, in, 0.1f).mood, Mood::Retreat);
    s1.knobs = c1;
    EXPECT_EQ(Brain_Step(s1, c, in, 0.1f).mood, Mood::Retreat);
}

// (#3249) Patience: an impatient one strikes before the target's swing has run down.
TEST(Creatures, KnobPatience) {
    const CreatureSpec c = KnobSpec();
    const double now = 100.0;
    FightMemory m; m.swings = 2.0f; m.avoided = 0.5f; m.lastSwing = now - 7.0; // past the 5 s calm gate: light and heavy x
    float base[(int)MoveKind::Count], hi[(int)MoveKind::Count], lo[(int)MoveKind::Count];
    Move_Weights(c, m, 1.0f, true, now, base, nullptr, nullptr);
    const Knobs p1 = Knob(0.5f, 0.5f, 1.0f), p0 = Knob(0.5f, 0.5f, 0.0f);
    Move_Weights(c, m, 1.0f, true, now, hi, nullptr, &p1);
    Move_Weights(c, m, 1.0f, true, now, lo, nullptr, &p0);
    EXPECT_LT(hi[(int)MoveKind::Light], base[(int)MoveKind::Light]); // calm bonus gone
    for (int i = 0; i < (int)MoveKind::Count; ++i) EXPECT_EQ(lo[i], base[i]); // 2.5 s gate: still calm
}

// (#3249) Cunning: the knob moves the effective cunning of the spec.
TEST(Creatures, KnobCunning) {
    const double now = 100.0;
    FightMemory m; m.swings = 2.0f; m.avoided = 0.5f; m.lastSwing = now - 7.0;
    Senses sn; sn.known = true; sn.phase = 3; // the target's swing is spent: punish it
    const CreatureSpec beast = KnobSpec(); // cunning 0
    float base[(int)MoveKind::Count], hi[(int)MoveKind::Count], lo[(int)MoveKind::Count], half[(int)MoveKind::Count];
    Move_Weights(beast, m, 1.0f, true, now, base, &sn, nullptr);
    const Knobs k1 = Knob(0.5f, 0.5f, 0.5f, 1.0f);
    Move_Weights(beast, m, 1.0f, true, now, hi, &sn, &k1);
    EXPECT_GT(hi[(int)MoveKind::Light], base[(int)MoveKind::Light]);
    CreatureSpec sly = KnobSpec(); sly.cunning = 0.5f;
    const Knobs k0 = Knob(0.5f, 0.5f, 0.5f, 0.0f);
    Move_Weights(sly, m, 1.0f, true, now, lo, &sn, &k0);
    Move_Weights(beast, m, 1.0f, true, now, half, &sn, nullptr);
    for (int i = 0; i < (int)MoveKind::Count; ++i) EXPECT_EQ(lo[i], half[i]);
}

TEST(Creatures, PersonalityParse) { // (#3249)
    std::string err;
    CreatureSpec c;
    ASSERT_TRUE(Creatures_ParseLine("x | beast | aggro=territorial pers=a:0.5:0.9:0.1:0.5:0.5:stance_bold/snarl "
                                    "pers=b:0.5:0.2:0.8:0.5:0.5", c, &err)) << err;
    ASSERT_EQ(c.personalities.size(), 2u);
    EXPECT_EQ(c.personalities[0].name, "a");
    EXPECT_FLOAT_EQ(c.personalities[0].share, 0.5f);
    EXPECT_FLOAT_EQ(c.personalities[0].k.aggression, 0.9f);
    EXPECT_FLOAT_EQ(c.personalities[0].k.caution, 0.1f);
    EXPECT_FLOAT_EQ(c.personalities[0].k.patience, 0.5f);
    EXPECT_FLOAT_EQ(c.personalities[0].k.cunning, 0.5f);
    EXPECT_EQ(c.personalities[0].tellStance, "stance_bold");
    EXPECT_EQ(c.personalities[0].tellSound, "snarl");
    EXPECT_EQ(c.personalities[1].name, "b");
    EXPECT_FLOAT_EQ(c.personalities[1].share, 0.5f);
    EXPECT_FLOAT_EQ(c.personalities[1].k.aggression, 0.2f);
    EXPECT_FLOAT_EQ(c.personalities[1].k.caution, 0.8f);
    EXPECT_FLOAT_EQ(c.personalities[1].k.patience, 0.5f);
    EXPECT_FLOAT_EQ(c.personalities[1].k.cunning, 0.5f);
    EXPECT_EQ(c.personalities[1].tellStance, "");
    EXPECT_EQ(c.personalities[1].tellSound, "");

    CreatureSpec zero;   // share must be > 0
    EXPECT_FALSE(Creatures_ParseLine("x | beast | pers=a:0:0.5:0.5:0.5:0.5", zero, &err));
    CreatureSpec over;   // a knob outside 0..1
    EXPECT_FALSE(Creatures_ParseLine("x | beast | pers=a:0.5:1.5:0.5:0.5:0.5", over, &err));
    CreatureSpec short5; // only 5 fields
    EXPECT_FALSE(Creatures_ParseLine("x | beast | pers=a:0.5:0.5:0.5:0.5", short5, &err));
    CreatureSpec noSlash; // a 7th field without '/'
    EXPECT_FALSE(Creatures_ParseLine("x | beast | pers=a:0.5:0.5:0.5:0.5:0.5:stance_bold", noSlash, &err));
}

TEST(Creatures, PersonalityPickDeterministic) { // (#3249)
    std::string err;
    CreatureSpec c;
    ASSERT_TRUE(Creatures_ParseLine("x | beast | pers=a:0.5:0.5:0.5:0.5:0.5 pers=b:0.5:0.5:0.5:0.5:0.5", c, &err)) << err;
    for (uint64_t id : { 1ull, 7ull, 1001ull, 123456789ull })
        EXPECT_EQ(Personality_Index(c, id), Personality_Index(c, id));

    CreatureSpec none; // 0 presets
    CreatureSpec one;  // 1 preset
    ASSERT_TRUE(Creatures_ParseLine("x | beast | pers=a:1:0.5:0.5:0.5:0.5", one, &err)) << err;
    for (uint64_t id = 0; id < 100; ++id) {
        EXPECT_EQ(Personality_Index(none, id), 0);
        EXPECT_EQ(Personality_Index(one, id), 0);
    }
}

TEST(Creatures, PersonalityPickShares) { // (#3249)
    std::string err;
    CreatureSpec c;
    ASSERT_TRUE(Creatures_ParseLine("x | beast | pers=a:0.5:0.5:0.5:0.5:0.5 pers=b:0.3:0.5:0.5:0.5:0.5 pers=c:0.2:0.5:0.5:0.5:0.5", c, &err)) << err;
    int count[3] = { 0, 0, 0 };
    for (uint64_t id = 1; id <= 20000; ++id) ++count[Personality_Index(c, id)];
    const float shares[3] = { 0.5f, 0.3f, 0.2f };
    for (int i = 0; i < 3; ++i)
        EXPECT_NEAR(count[i], shares[i] * 20000.0f, 0.03f * 20000.0f) << "preset " << i;
}

TEST(Creatures, PersonalitySeedOnce) { // (#3249)
    std::string err;
    CreatureSpec c;
    ASSERT_TRUE(Creatures_ParseLine("x | beast | pers=a:0.5:0.9:0.1:0.5:0.5 pers=b:0.5:0.2:0.8:0.5:0.5", c, &err)) << err;
    const int ia = Personality_Index(c, 1001), ib = Personality_Index(c, 2002);
    ASSERT_NE(ia, ib) << "the two ids must pick different presets for this test";
    BrainState s;
    Brain_SeedPersonality(s, c, 1001);
    EXPECT_TRUE(s.personaSet);
    EXPECT_FLOAT_EQ(s.knobs.aggression, c.personalities[ia].k.aggression);
    EXPECT_FLOAT_EQ(s.knobs.caution, c.personalities[ia].k.caution);
    EXPECT_FLOAT_EQ(s.knobs.patience, c.personalities[ia].k.patience);
    EXPECT_FLOAT_EQ(s.knobs.cunning, c.personalities[ia].k.cunning);
    const Knobs first = s.knobs;
    Brain_SeedPersonality(s, c, 2002); // already set: another id changes nothing
    EXPECT_FLOAT_EQ(s.knobs.aggression, first.aggression);
    EXPECT_FLOAT_EQ(s.knobs.caution, first.caution);
    EXPECT_FLOAT_EQ(s.knobs.patience, first.patience);
    EXPECT_FLOAT_EQ(s.knobs.cunning, first.cunning);
}

// (#3248) cunning 0 is a beast: the senses it sees change nothing.
TEST(Creatures, CunningZeroIsBeast) {
    CreatureSpec c;
    c.reach = 1.6f; c.mvLight = 1.0f; c.mvCircle = 0.7f; c.mvBack = 0.4f; c.mvHeavy = 0.5f; c.mvFeint = 0.5f;
    c.cunning = 0.0f;

    Senses sn; sn.known = true; sn.phase = 1; sn.guardUp = true; sn.winded = true;
    sn.weaponReach = 2.8f; sn.health01 = 0.1f; sn.alliesNear = 3;

    FightMemory m; m.lastSwing = 100.0;
    const float dists[] = {1.0f, 2.0f, 4.0f};
    float a[(int)MoveKind::Count], b[(int)MoveKind::Count];
    for (float dist : dists) {
        for (bool attackOk : {true, false}) {
            Move_Weights(c, m, dist, attackOk, 100.0, a);
            Move_Weights(c, m, dist, attackOk, 100.0, b, &sn);
            for (int i = 0; i < (int)MoveKind::Count; ++i)
                EXPECT_EQ(a[i], b[i]) << "dist " << dist << " attackOk " << attackOk << " move " << Move_Name((MoveKind)i);
        }
    }
}

// (#3248) A cunning creature reads the target's state and its own health into the picker.
TEST(Creatures, CunningSensesShiftWeights) {
    CreatureSpec c;
    c.reach = 1.6f; c.mvLight = 1.0f; c.mvCircle = 0.7f; c.mvBack = 0.4f; c.mvHeavy = 0.5f; c.mvFeint = 0.5f;
    c.cunning = 1.0f;

    FightMemory m; m.lastSwing = 100.0;
    float base[(int)MoveKind::Count], w[(int)MoveKind::Count];
    Move_Weights(c, m, 1.0f, true, 100.0, base);

    Senses sn; sn.known = true; // otherwise idle: nothing of the target to read
    Move_Weights(c, m, 1.0f, true, 100.0, w, &sn);
    for (int i = 0; i < (int)MoveKind::Count; ++i) EXPECT_EQ(w[i], base[i]);

    sn.phase = 3; // its swing is spent
    Move_Weights(c, m, 1.0f, true, 100.0, w, &sn);
    EXPECT_GT(w[(int)MoveKind::Light], base[(int)MoveKind::Light]);
    EXPECT_GT(w[(int)MoveKind::Heavy], base[(int)MoveKind::Heavy]);

    sn.phase = 1; // winding up
    Move_Weights(c, m, 1.0f, true, 100.0, w, &sn);
    EXPECT_GT(w[(int)MoveKind::BackOff], base[(int)MoveKind::BackOff]);
    EXPECT_LT(w[(int)MoveKind::Light], base[(int)MoveKind::Light]);

    sn.phase = 0; sn.guardUp = true; // behind its guard
    Move_Weights(c, m, 1.0f, true, 100.0, w, &sn);
    EXPECT_GT(w[(int)MoveKind::Feint], base[(int)MoveKind::Feint]);
    EXPECT_LT(w[(int)MoveKind::Light], base[(int)MoveKind::Light]);

    sn.guardUp = false; sn.winded = true;
    Move_Weights(c, m, 1.0f, true, 100.0, w, &sn);
    EXPECT_GT(w[(int)MoveKind::Light], base[(int)MoveKind::Light]);

    sn.winded = false; sn.health01 = 0.2f; // hurt
    Move_Weights(c, m, 1.0f, true, 100.0, w, &sn);
    EXPECT_GT(w[(int)MoveKind::BackOff], base[(int)MoveKind::BackOff]);
    EXPECT_LT(w[(int)MoveKind::Light], base[(int)MoveKind::Light]);

    sn.health01 = 1.0f; sn.alliesNear = 2; // not alone
    Move_Weights(c, m, 1.0f, true, 100.0, w, &sn);
    EXPECT_GT(w[(int)MoveKind::Light], base[(int)MoveKind::Light]);

    sn.known = false; sn.phase = 3; sn.health01 = 1.0f; sn.alliesNear = 0; // what it does not know of, it does not act on
    Move_Weights(c, m, 1.0f, true, 100.0, w, &sn);
    EXPECT_EQ(w[(int)MoveKind::Light], base[(int)MoveKind::Light]);

    // Inside the target's weapon reach but outside its own: back off more.
    Senses reach; reach.known = true; reach.weaponReach = 2.8f;
    float far[(int)MoveKind::Count];
    Move_Weights(c, m, 2.0f, true, 100.0, far);
    Move_Weights(c, m, 2.0f, true, 100.0, w, &reach);
    EXPECT_GT(w[(int)MoveKind::BackOff], far[(int)MoveKind::BackOff]);
}

// (#3248) The old Move_Weights body with the literals, to check the MoveTune defaults behave identically.
void RefWeights(const CreatureSpec& c, const FightMemory& m, float dist, bool attackOk, double now, float out[(int)MoveKind::Count]) {
    for (int i = 0; i < (int)MoveKind::Count; ++i) out[i] = 0.0f;
    if (dist < c.reach) {
        if (attackOk) {
            out[(int)MoveKind::Light] = c.mvLight;
            out[(int)MoveKind::Heavy] = c.mvHeavy;
            out[(int)MoveKind::Feint] = c.mvFeint;
        }
        out[(int)MoveKind::Circle] = c.mvCircle;
        out[(int)MoveKind::BackOff] = c.mvBack;
    } else {
        out[(int)MoveKind::Approach] = 1.0f;
        if (dist < 3.5f * c.reach) out[(int)MoveKind::Circle] = c.mvCircle;
        if (dist < 2.5f * c.reach) out[(int)MoveKind::BackOff] = c.mvBack;
    }
    const float av = std::clamp(m.avoided, 0.0f, 1.0f);
    const float sw = std::min(m.swings, 4.0f) / 4.0f;
    out[(int)MoveKind::Heavy] *= 1.0f - 0.7f * av;
    out[(int)MoveKind::Feint] *= 1.0f + 2.0f * av;
    out[(int)MoveKind::Circle] *= 1.0f + av;
    out[(int)MoveKind::BackOff] *= 1.0f + 2.0f * sw;
    out[(int)MoveKind::Heavy] *= 1.0f - 0.7f * sw;
    out[(int)MoveKind::Circle] *= 1.0f + sw;
    if (now - m.lastSwing > 5.0) {
        out[(int)MoveKind::Heavy] *= 1.8f;
        out[(int)MoveKind::Light] *= 1.3f;
    }
}

TEST(Creatures, PickerLiteralsAsData) { // (#3248)
    CreatureSpec c;
    c.reach = 1.6f; c.mvLight = 1.0f; c.mvCircle = 0.7f; c.mvBack = 0.4f; c.mvHeavy = 0.5f; c.mvFeint = 0.5f;

    const float dists[] = {0.5f, 1.0f, 1.6f, 2.5f, 4.0f, 5.0f, 6.0f, 9.0f};
    const float sws[] = {0.0f, 1.0f, 3.0f, 5.0f};
    const float avs[] = {0.0f, 0.5f, 1.0f, 0.2f};
    const double nows[] = {100.0, 103.0, 110.0};
    float w[(int)MoveKind::Count], ref[(int)MoveKind::Count];

    for (float dist : dists) {
        for (bool attackOk : {true, false}) {
            for (int p = 0; p < 4; ++p) {
                const float sw = sws[p], av = avs[p];
                for (double now : nows) {
                    FightMemory m; m.swings = sw; m.avoided = av; m.lastSwing = 100.0;
                    Move_Weights(c, m, dist, attackOk, now, w);
                    RefWeights(c, m, dist, attackOk, now, ref);
                    for (int i = 0; i < (int)MoveKind::Count; ++i)
                        EXPECT_EQ(w[i], ref[i]) << "dist " << dist << " attackOk " << attackOk
                                                << " swings " << sw << " avoided " << av << " now " << now;
                }
            }
        }
    }

    // Default circle range 3.5 * 1.6 = 5.6: at 7.0 no circle; a wider range allows one.
    FightMemory m; m.lastSwing = 100.0;
    Move_Weights(c, m, 7.0f, false, 100.0, w);
    EXPECT_FLOAT_EQ(w[(int)MoveKind::Circle], 0.0f);
    c.mt.circleRange = 6.0f;
    Move_Weights(c, m, 7.0f, false, 100.0, w);
    EXPECT_GT(w[(int)MoveKind::Circle], 0.0f);
}

// (#3267) A cunning beast that sees the target recovering: the pick tip is the recovery bonus on the chosen move.
TEST(Creatures, PickReasonTipRecovering) {
    CreatureSpec c = KnobSpec();
    c.cunning = 1.0f;
    FightMemory m; m.lastSwing = 100.0;
    Senses sn; sn.known = true; sn.phase = 3; // the target's swing is spent: punish it
    float w[(int)MoveKind::Count];
    PickTrace tr;
    Move_Weights(c, m, 1.0f, true, 100.0, w, &sn, nullptr, &tr);
    char buf[160];
    Move_Reason(buf, 160, w, MoveKind::Light, tr);
    EXPECT_EQ(std::strstr(buf, "light w="), buf);
    EXPECT_NE(std::strstr(buf, "tip=cn_recoverattack"), nullptr) << buf;
    EXPECT_NE(std::strstr(buf, "(target recovering)"), nullptr) << buf;
}

// (#3267) A squad member with no attack token free: the attacks go to 0, it circles in close, and the tip is the token.
TEST(Creatures, PickReasonTipToken) {
    CreatureSpec c = KnobSpec();
    c.squad = true;
    FightMemory m; m.lastSwing = 100.0;
    float w[(int)MoveKind::Count];
    PickTrace tr;
    Move_Weights(c, m, 1.0f, true, 100.0, w, nullptr, nullptr, &tr);
    Move_SquadAdjust(c, SquadRole::Front, true, 1.0f, w, &tr);
    EXPECT_FLOAT_EQ(w[(int)MoveKind::Light], 0.0f);
    EXPECT_FLOAT_EQ(w[(int)MoveKind::Heavy], 0.0f);
    EXPECT_FLOAT_EQ(w[(int)MoveKind::Feint], 0.0f);
    EXPECT_GE(w[(int)MoveKind::Circle], 1.0f);
    char buf[160];
    Move_Reason(buf, 160, w, MoveKind::Circle, tr);
    EXPECT_EQ(std::strstr(buf, "circle w="), buf) << buf;
    EXPECT_NE(std::strstr(buf, "tip=squad_token"), nullptr) << buf;
}

// (#3267) The personality's last word is the tip; with no knobs at all there is no tip.
TEST(Creatures, PickReasonTipAggression) {
    CreatureSpec c = KnobSpec();
    const Knobs k = Knob(1.0f); // aggression high
    FightMemory m; m.lastSwing = 100.0;
    float w[(int)MoveKind::Count];
    PickTrace tr;
    Move_Weights(c, m, 1.0f, true, 100.0, w, nullptr, &k, &tr);
    char buf[160];
    Move_Reason(buf, 160, w, MoveKind::Light, tr);
    EXPECT_NE(std::strstr(buf, "tip=aggression"), nullptr) << buf;

    const Knobs neutral; // no knob is set: no factor at all
    float w2[(int)MoveKind::Count];
    PickTrace tr2;
    Move_Weights(c, m, 1.0f, true, 100.0, w2, nullptr, &neutral, &tr2);
    Move_Reason(buf, 160, w2, MoveKind::Light, tr2);
    EXPECT_NE(std::strstr(buf, "tip=none"), nullptr) << buf;
}

// (#3267) The trace is observation only: with and without one, every weight is the same.
TEST(Creatures, PickReasonNoTraceSameWeights) {
    CreatureSpec c = KnobSpec();
    c.cunning = 1.0f;
    FightMemory m; m.lastSwing = 100.0;
    Senses sn; sn.known = true; sn.phase = 3;
    const Knobs k = Knob(1.0f, 0.2f);
    float with[(int)MoveKind::Count], without[(int)MoveKind::Count];
    PickTrace tr;
    Move_Weights(c, m, 1.0f, true, 100.0, with, &sn, &k, &tr);
    Move_Weights(c, m, 1.0f, true, 100.0, without, &sn, &k);
    ASSERT_GT(tr.n, 0) << "the trace must have steps to be worth comparing";
    for (int i = 0; i < (int)MoveKind::Count; ++i)
        EXPECT_EQ(with[i], without[i]) << Move_Name((MoveKind)i);
}

// (#3267) The inverse of Move_Name over the exact names; anything else is rejected.
TEST(Creatures, PickReasonFromName) {
    MoveKind k = MoveKind::Approach;
    ASSERT_TRUE(Move_FromName("heavy", k));
    EXPECT_EQ(k, MoveKind::Heavy);
    ASSERT_TRUE(Move_FromName("back", k));
    EXPECT_EQ(k, MoveKind::BackOff);
    EXPECT_FALSE(Move_FromName("nope", k));
}

// (#3267) Building pick reasons changes no weight, roll or output: 900 steps (15 s at 1/60 s) twice, step by step identical.
TEST(Creatures, PickReasonBrainIdentical) {
    if (Faction_Player() < 0 || Factions().find("beast") < 0) FAIL() << "factions.txt not found";
    CreatureSpec c; std::string err;
    ASSERT_TRUE(Creatures_ParseLine("thornback | beast | aggro=territorial range=12 chase=30 angry=20 retreat=0.35 sight=1000 darksight=1 "
                                    "damage=8 reach=1.8 windup=0.5 cooldown=1.2 knock=6 mv_circle=0.7 mv_back=0.4 mv_heavy=0.5 mv_feint=0.5",
                                    c, &err)) << err;
    c.factionIdx = Factions().find(c.faction);

    struct Rec { Mood mood; bool move; MoveKind moveKind; bool picked, strike, windUpStarted, heavy; };
    const int steps = 900;
    auto run = [&](BrainState& s, std::vector<Rec>& recs) {
        recs.clear();
        for (int i = 0; i < steps; ++i) {
            BrainOut o = Step(s, c, i / 60.0, { Player(1.2f) });
            recs.push_back({ o.mood, o.move, o.moveKind, o.picked, o.strike, o.windUpStarted, o.heavy });
        }
    };

    const bool prev = Creatures_Reasons();
    Creatures_SetReasons(false);
    BrainState off; std::vector<Rec> recOff;
    run(off, recOff);
    ASSERT_EQ(recOff.size(), (size_t)steps);
    int picksOff = 0;
    for (const Rec& r : recOff) if (r.picked) ++picksOff;
    Creatures_SetReasons(true);
    BrainState on; std::vector<Rec> recOn;
    run(on, recOn);
    ASSERT_EQ(recOn.size(), (size_t)steps);
    ASSERT_GT(picksOff, 0) << "no pick at all in 900 steps: nothing to compare";
    for (int i = 0; i < steps; ++i) {
        EXPECT_EQ(recOff[i].mood, recOn[i].mood) << "step " << i;
        EXPECT_EQ(recOff[i].move, recOn[i].move) << "step " << i;
        EXPECT_EQ(recOff[i].moveKind, recOn[i].moveKind) << "step " << i;
        EXPECT_EQ(recOff[i].picked, recOn[i].picked) << "step " << i;
        EXPECT_EQ(recOff[i].strike, recOn[i].strike) << "step " << i;
        EXPECT_EQ(recOff[i].windUpStarted, recOn[i].windUpStarted) << "step " << i;
        EXPECT_EQ(recOff[i].heavy, recOn[i].heavy) << "step " << i;
    }
    // Only the picked steps say why. Between picks the on run keeps the reason of the last pick (it writes nothing else);
    // the off run keeps that same reason out, so its field stays empty until the first pick.
    for (int i = 0; i < steps; ++i) {
        if (!recOff[i].picked) continue;
        EXPECT_NE(on.reason[0], 0) << "step " << i; // every pick says why
        EXPECT_EQ(off.reason[0], 0) << "step " << i; // reasons off: nothing is written
    }
    EXPECT_EQ(off.rng, on.rng) << "the roll sequence must be the same either way";

    // A forced move: every pick goes the forced way and says it was forced.
    BrainState f; std::vector<Rec> recF;
    f.forceMove = (int8_t)MoveKind::Heavy;
    run(f, recF);
    int picksForced = 0;
    for (int i = 0; i < steps; ++i) if (recF[i].picked) {
        ++picksForced;
        EXPECT_EQ(recF[i].moveKind, MoveKind::Heavy) << "step " << i;
        EXPECT_NE(std::strstr(f.reason, "forced"), nullptr) << "step " << i;
    }
    ASSERT_GT(picksForced, 0) << "no pick at all in 900 steps: nothing forced";

    Creatures_SetReasons(prev);
}

// (#3267) The bracket lists the two runners-up, each on its own: name, weight, then a space before the next.
TEST(Creatures, PickReasonBracketSpaced) {
    float w[(int)MoveKind::Count] = { 0, 1.0f, 0.7f, 0.5f, 2.0f, 0 };
    PickTrace tr;
    char buf[160];
    Move_Reason(buf, 160, w, MoveKind::Heavy, tr);
    EXPECT_STREQ(buf, "heavy w=2 [light 1 circle 0.7] tip=none x0 ()");
}

TEST(Creatures, MoveNoteStrike) {
    FightMemory m;
    Move_NoteStrike(m, StrikeResult::Dodged);
    EXPECT_NEAR(m.avoided, 0.4f, 1e-4f);
    Move_NoteStrike(m, StrikeResult::Dodged);
    EXPECT_NEAR(m.avoided, 0.64f, 1e-4f);
    Move_NoteStrike(m, StrikeResult::Hit);
    EXPECT_NEAR(m.avoided, 0.384f, 1e-4f);
}

TEST(Creatures, SenseDelayHoldsReaction) {
    // A guard raised at 0.2 s must not be reacted to until 0.45 s (0.25 s reaction delay).
    SenseHistory h;
    Senses seen[4];
    int which = 0;
    for (int i = 0; i <= 50; ++i) {
        const double now = i * 0.01; // s
        Senses cur; cur.known = true; cur.guardUp = now >= 0.2 - 1e-9;
        const Senses r = Senses_Delayed(h, cur, now, 0.25f);
        if (i == 10) seen[which++] = r;
        else if (i == 30) seen[which++] = r;
        else if (i == 43) seen[which++] = r;
        else if (i == 47) seen[which++] = r;
    }
    EXPECT_FALSE(seen[0].known); // 0.10 s: the whole history is younger than the delay
    EXPECT_TRUE(seen[1].known);  // 0.30 s
    EXPECT_FALSE(seen[1].guardUp); // sees 0.05 s, before the guard at 0.2 s
    EXPECT_FALSE(seen[2].guardUp); // 0.43 s sees 0.18 s, still before the guard
    EXPECT_TRUE(seen[3].guardUp);  // 0.47 s sees 0.22 s, past the guard
    // Zero delay: the current senses come straight back.
    SenseHistory h2;
    Senses cur; cur.known = true; cur.guardUp = true;
    EXPECT_TRUE(Senses_Delayed(h2, cur, 1.0, 0.0f).guardUp);
}

TEST(Creatures, SenseBookKeepsTargetsApart) {
    // Two sessions feeding the same book: each sees only its own guard.
    SenseBook b;
    Senses A; A.known = true; A.guardUp = true;
    Senses B; B.known = true; B.guardUp = false;
    Senses r1, r2;
    for (int i = 0; i <= 50; ++i) {
        const double now = i * 0.01; // s
        r1 = Senses_Delayed(b.For(1, now), A, now, 0.25f);
        r2 = Senses_Delayed(b.For(2, now), B, now, 0.25f);
    }
    EXPECT_TRUE(r1.guardUp);
    EXPECT_FALSE(r2.guardUp);
    EXPECT_TRUE(r2.known);
    EXPECT_EQ(b.Size(), 2);
    b.For(2, 100.0); // session 1 untouched for 30 s: dropped
    EXPECT_EQ(b.Size(), 1);
}

TEST(Creatures, NoteBiteMatchesStrikePlusHit) {
    FightMemory m, m2;
    for (int i = 0; i < 2; ++i) Move_NoteBite(m, false, false, false, 0.0f, 10.0f);
    for (int i = 0; i < 2; ++i) { Move_NoteStrike(m2, StrikeResult::Hit); Move_NoteHit(m2, 0.0f, 10.0f); }
    EXPECT_FLOAT_EQ(m.efficacy, m2.efficacy);
    EXPECT_FLOAT_EQ(m.avoided, m2.avoided);
    EXPECT_NEAR(m.efficacy, 0.36f, 1e-4f);
    const float e0 = m.efficacy;
    Move_NoteBite(m, true, false, false, 5.0f, 10.0f); // parried: no hit noted
    EXPECT_FLOAT_EQ(m.efficacy, e0);
    EXPECT_GT(m.avoided, 0.0f);
}

TEST(Creatures, FactionTable) {
    FactionTable t; std::string err;
    ASSERT_TRUE(Factions_Parse("# test\nbeast | hostile: player, livestock\nlivestock | fears: beast\nscavenger | hostile: lurker | friendly: player\n", t, &err)) << err;
    const int beast = t.find("beast"), player = t.find("player"), stock = t.find("livestock"), lurker = t.find("lurker"), scav = t.find("scavenger");
    ASSERT_GE(lurker, 0);
    EXPECT_EQ(t.stance(beast, player), Stance::Hostile);
    EXPECT_EQ(t.stance(stock, beast), Stance::Fears);
    EXPECT_EQ(t.stance(player, beast), Stance::Neutral); // not stated: neutral
    EXPECT_EQ(t.stance(scav, lurker), Stance::Hostile);
    EXPECT_EQ(t.stance(beast, beast), Stance::Friendly);
    EXPECT_FALSE(Factions_Parse("beast | loves: player\n", t, &err));
}

TEST(Creatures, SensesLightAndNoise) {
    CreatureSpec c; c.sight = 20.0f; c.darkSight = 0.25f; c.hearing = 10.0f;
    EXPECT_FLOAT_EQ(Sense_SightRange(c, 1.0f), 20.0f);
    EXPECT_FLOAT_EQ(Sense_SightRange(c, 0.0f), 5.0f);
    EXPECT_TRUE(Sense_Sees(c, 15.0f, 1.0f, true));
    EXPECT_FALSE(Sense_Sees(c, 15.0f, 0.0f, true));  // in the dark it sees 5 m
    EXPECT_FALSE(Sense_Sees(c, 2.0f, 1.0f, false));  // behind rock
    EXPECT_TRUE(Sense_Hears(c, 9.0f, 1.0f));
    EXPECT_FALSE(Sense_Hears(c, 9.0f, 0.4f));        // a walk is quieter
    Noise_Clear();
    Noise_Emit(1, { 0, 0, 0 }, 1.0f, 10.0);
    EXPECT_EQ(Noise_Recent(10.5).size(), 1u);
    EXPECT_EQ(Noise_Recent(12.0).size(), 0u);        // kept 1.5 s
}

// The acceptance gate (#1223): a thornback on the brain behaves as the old hostile code did.
TEST(Creatures, ThornbackAsBefore) {
    if (Faction_Player() < 0 || Factions().find("beast") < 0) FAIL() << "factions.txt not found (run from the repo root)";
    const CreatureSpec c = Thornback();
    BrainState s;
    EXPECT_EQ(Step(s, c, 0.0, { Player(13.0f) }).mood, Mood::Idle);        // outside 12 m: left alone
    BrainOut o = Step(s, c, 0.1, { Player(11.0f) });
    EXPECT_EQ(o.mood, Mood::Chase); EXPECT_TRUE(o.move);                    // inside: it charges
    EXPECT_EQ(Step(s, c, 0.2, { Player(11.0f, true) }).mood, Mood::Idle); // the player by a fire is safe
    // In reach: the wind-up, the strike 0.5 s later, then the 1.2 s cooldown.
    o = Step(s, c, 1.0, { Player(1.0f) });
    EXPECT_EQ(o.mood, Mood::Attack); EXPECT_TRUE(o.windUpStarted); EXPECT_FALSE(o.strike);
    EXPECT_FALSE(Step(s, c, 1.4, { Player(1.0f) }).strike);
    EXPECT_TRUE(Step(s, c, 1.5, { Player(1.0f) }).strike);
    EXPECT_FALSE(Step(s, c, 2.0, { Player(1.0f) }).windUpStarted);       // cooling down
    EXPECT_TRUE(Step(s, c, 2.8, { Player(1.0f) }).windUpStarted);
    // Hit from 25 m: angry for 20 s, it chases out to 30 m, not past.
    BrainState h;
    EXPECT_EQ(Step(h, c, 10.0, { Player(25.0f) }, true).mood, Mood::Chase);
    EXPECT_EQ(Step(h, c, 20.0, { Player(29.0f) }).mood, Mood::Chase);
    EXPECT_EQ(Step(h, c, 21.0, { Player(31.0f) }).mood, Mood::Idle);
    EXPECT_EQ(Step(h, c, 31.0, { Player(20.0f) }).mood, Mood::Idle);        // anger over
    // Badly hurt (under 35%): it runs for 5 s.
    BrainState r;
    EXPECT_EQ(Step(r, c, 0.0, { Player(3.0f) }, true, 0.3f).mood, Mood::Retreat);
}

// (#1851) A target taken within the range is chased out to the chase range: it gave up at the range.
TEST(Creatures, ChaseKeptToChaseRange) {
    if (Faction_Player() < 0 || Factions().find("beast") < 0) FAIL() << "factions.txt not found (run from the repo root)";
    for (const char* aggro : { "predator", "territorial" }) {
        CreatureSpec c; std::string err;
        ASSERT_TRUE(Creatures_ParseLine(std::string("stalker | beast | aggro=") + aggro + " range=12 chase=30 sight=1000 darksight=1 damage=8 reach=1.8", c, &err)) << err;
        c.factionIdx = Factions().find(c.faction);
        BrainState s;
        EXPECT_EQ(Step(s, c, 0.0, { Player(13.0f) }).mood, Mood::Idle) << aggro;  // not taken past its range
        EXPECT_EQ(Step(s, c, 0.1, { Player(11.0f) }).mood, Mood::Chase) << aggro; // taken
        EXPECT_EQ(Step(s, c, 0.2, { Player(13.0f) }).mood, Mood::Chase) << aggro; // kept past the range
        EXPECT_EQ(Step(s, c, 0.3, { Player(29.0f) }).mood, Mood::Chase) << aggro;
        EXPECT_EQ(Step(s, c, 0.4, { Player(31.0f) }).mood, Mood::Idle) << aggro;  // given up past the chase range
        EXPECT_EQ(Step(s, c, 0.5, { Player(20.0f) }).mood, Mood::Idle) << aggro;  // and not taken again from there
    }
}

TEST(Creatures, MotorTimersPinned) {
    // (#3091) The motor machine on its own: a 0.5 s wind-up, a 1.2 s cooldown after the strike.
    MotorState m;
    EXPECT_EQ(Motor_Phase(m, 0.0, 1.2f), MotorPhase::Ready);
    EXPECT_TRUE(Motor_RequestAttack(m, 1.0, 1.2f)); EXPECT_DOUBLE_EQ(m.windUpAt, 1.0);
    EXPECT_EQ(Motor_Phase(m, 1.0, 1.2f), MotorPhase::WindUp);
    EXPECT_FALSE(Motor_RequestAttack(m, 1.1, 1.2f)); EXPECT_DOUBLE_EQ(m.windUpAt, 1.0); // one wind-up at a time
    EXPECT_FALSE(Motor_Tick(m, 1.4, 0.5f));  // 0.4 s in: not yet
    EXPECT_TRUE(Motor_Tick(m, 1.5, 0.5f));   // the strike lands at 0.5 s
    EXPECT_DOUBLE_EQ(m.windUpAt, -1.0); EXPECT_DOUBLE_EQ(m.lastStrike, 1.5);
    EXPECT_EQ(Motor_Phase(m, 2.0, 1.2f), MotorPhase::Cooldown);
    EXPECT_FALSE(Motor_RequestAttack(m, 2.7, 1.2f)); // 2.7 - 1.5 = 1.2 is not > 1.2
    EXPECT_TRUE(Motor_RequestAttack(m, 2.71, 1.2f));
    // A wind-up broken off never lands later.
    MotorState w;
    ASSERT_TRUE(Motor_RequestAttack(w, 1.0, 1.2f));
    Motor_Cancel(w);
    EXPECT_DOUBLE_EQ(w.windUpAt, -1.0);
    EXPECT_FALSE(Motor_Tick(w, 5.0, 0.5f));
    // The drop: the cooldown starts without a strike.
    MotorState d;
    Motor_StartCooldown(d, 5.0);
    EXPECT_FALSE(Motor_RequestAttack(d, 6.0, 1.2f));
    EXPECT_TRUE(Motor_RequestAttack(d, 6.3, 1.2f));
}

TEST(Creatures, NightHunterFireAndDay) {
    if (Faction_Player() < 0) FAIL() << "factions.txt not found";
    CreatureSpec c; std::string err;
    ASSERT_TRUE(Creatures_ParseLine("dusk_stalker | beast | aggro=predator range=70 sight=1000 darksight=1 sleeps=day fire=scares reach=1.7", c, &err)) << err;
    c.factionIdx = Factions().find(c.faction);
    BrainState s;
    BrainInput in; in.now = 0.0; in.daylight = true; in.others = { Player(40.0f) };
    EXPECT_NE(Brain_Step(s, c, in, 0.1f).mood, Mood::Chase); // daylight: no hunt
    in.daylight = false;
    EXPECT_EQ(Brain_Step(s, c, in, 0.1f).mood, Mood::Chase); // dark, within 70 m
    in.nearFire = true; in.fire = { 5, 0, 0 };
    const BrainOut o = Brain_Step(s, c, in, 0.1f);
    EXPECT_EQ(o.mood, Mood::Flee); EXPECT_TRUE(o.away);      // a fire within 14 m: it backs off
}

TEST(Creatures, MiddleBandDriftAndThrottledCall) {
    if (Faction_Player() < 0) FAIL() << "factions.txt not found";
    CreatureSpec c; std::string err;
    ASSERT_TRUE(Creatures_ParseLine("x | lurker | aggro=predator range=24 sight=30 damage=9 reach=1.5 windup=0.4 habitat=cave", c, &err)) << err;
    c.factionIdx = Factions().find(c.faction);
    EXPECT_FALSE(Menace_Middle(59.9f));
    EXPECT_TRUE(Menace_Middle(60.0f));
    EXPECT_FALSE(Menace_Middle(100.0f));
    BrainState s;
    BrainInput in; in.now = 1.0; in.cave = true; in.menace = 70.0f; in.heardNoise = true; in.noiseAt = { 5, 0, 0 };
    const BrainOut o = Brain_Step(s, c, in, 0.1f);
    EXPECT_EQ(o.mood, Mood::Alert); EXPECT_TRUE(o.move);
    EXPECT_EQ(o.goal, in.noiseAt); EXPECT_LE(o.speed, MenaceTune::kDriftSpeed); EXPECT_TRUE(o.callStarted);
    in.now = 2.0;
    EXPECT_FALSE(Brain_Step(s, c, in, 0.1f).callStarted);
    in.now = 5.1;
    EXPECT_TRUE(Brain_Step(s, c, in, 0.1f).callStarted);
    BrainState fresh;
    BrainInput low; low.now = 1.0; low.cave = true; low.menace = 30.0f; low.heardNoise = true; low.noiseAt = { 5, 0, 0 };
    const BrainOut lo = Brain_Step(fresh, c, low, 0.1f);
    EXPECT_EQ(lo.mood, Mood::Alert); EXPECT_FLOAT_EQ(lo.speed, 0.35f); EXPECT_FALSE(lo.callStarted);
}

TEST(Creatures, WarnSoundRowAndFacingGoal) {
    CreatureSpec c; std::string err;
    ASSERT_TRUE(Creatures_ParseLine("lurker | lurker | sound_warn=my_warn sound_alert=my_alert", c, &err)) << err;
    EXPECT_EQ(c.sounds[(int)CreatureEvent::Warn], "my_warn");
    EXPECT_EQ(c.sounds[(int)CreatureEvent::Alert], "my_alert");
    if (Faction_Player() < 0) FAIL() << "factions.txt not found";
    ASSERT_TRUE(Creatures_ParseLine("x | lurker | aggro=predator range=24 sight=30 damage=9 reach=1.5 windup=0.4 habitat=cave", c, &err)) << err;
    c.factionIdx = Factions().find(c.faction);
    BrainState s;
    BrainInput in; in.now = 1.0; in.cave = true;
    Percept p; p.pos = { 1, 0, 0 }; p.dist = 1.0f; p.faction = Faction_Player(); p.id = kPlayerSource; p.seen = true;
    in.others = { p };
    const BrainOut o = Brain_Step(s, c, in, 0.1f);
    EXPECT_EQ(o.mood, Mood::Warn);
    EXPECT_TRUE(o.warnStarted);
    EXPECT_FALSE(o.move);
    EXPECT_FALSE(o.away);
    EXPECT_EQ(o.goal, (Vector3{ 1, 0, 0 }));
}

TEST(Creatures, InfightingAndAlert) {
    if (Factions().find("beast") < 0 || Factions().find("livestock") < 0) FAIL() << "factions.txt not found";
    CreatureSpec c = Thornback();
    BrainState s;
    Percept prey; prey.id = 99; prey.dist = 6.0f; prey.pos = { 6, 0, 0 }; prey.faction = Factions().find("livestock"); prey.seen = true;
    const bool beastHuntsStock = Factions().stance(c.factionIdx, prey.faction) == Stance::Hostile;
    const BrainOut o = Step(s, c, 0.0, { prey });
    EXPECT_EQ(o.mood == Mood::Chase, beastHuntsStock); // as factions.txt says
    // A noise with nothing in sight: it goes to look.
    BrainState a;
    BrainInput in; in.now = 0.0; in.heardNoise = true; in.noiseAt = { 3, 0, 4 };
    const BrainOut al = Brain_Step(a, c, in, 0.1f);
    EXPECT_EQ(al.mood, Mood::Alert); EXPECT_TRUE(al.move);
    // Peaceful: never hostile.
    BrainState p;
    BrainInput pin; pin.now = 0.0; pin.peaceful = true; pin.others = { Player(2.0f) };
    EXPECT_EQ(Brain_Step(p, c, pin, 0.1f).mood, Mood::Idle);
}

// (#1740) region= keeps a species to its underground regions; absent, any region. The site's light reads the light grid.
TEST(Creatures, SpawnRegionAndGridLight) {
    CreatureSpec any, ooze; std::string err;
    ASSERT_TRUE(Creatures_ParseLine("miner | undead | habitat=cave depth=8-400 dark=0.1", any, &err)) << err;
    ASSERT_TRUE(Creatures_ParseLine("ooze | ooze | habitat=cave depth=8-400 dark=0.2 region=karst,flooded", ooze, &err)) << err;
    EXPECT_EQ(any.regions, 0u);
    EXPECT_EQ(ooze.regions, (1u << (int)UndergroundRegion::Karst) | (1u << (int)UndergroundRegion::Flooded));
    CreatureSpec bad; EXPECT_FALSE(Creatures_ParseLine("x | y | region=karst,lava", bad, &err)) << "an unknown region name";
    SpawnSite s; s.kind = 0; s.depth = 50.0f; s.light = 0.0f;
    for (int r = 0; r < (int)UndergroundRegion::Count; ++r) {
        s.region = (uint8_t)r;
        EXPECT_TRUE(Spawn_Fits(any, s)) << UndergroundRegion_Name((UndergroundRegion)r);
        const bool in = r == (int)UndergroundRegion::Karst || r == (int)UndergroundRegion::Flooded;
        EXPECT_EQ(Spawn_Fits(ooze, s), in) << UndergroundRegion_Name((UndergroundRegion)r);
    }
    // Light: a deep site with no grid light is dark; a torch-lit one (grid 200 of 255) is too bright; the sky's share stays.
    EXPECT_FLOAT_EQ(SpawnSite_Light(false, 50.0f, false, 0), 0.0f);
    EXPECT_NEAR(SpawnSite_Light(false, 50.0f, false, 200), 200.0f / 255.0f, 1e-6f);
    EXPECT_FLOAT_EQ(SpawnSite_Light(true, 50.0f, false, 0), 0.5f);
    EXPECT_FLOAT_EQ(SpawnSite_Light(false, 2.0f, false, 10), 0.6f);
    EXPECT_FLOAT_EQ(SpawnSite_Light(false, 50.0f, false, 999), 1.0f);
    s.region = 0;
    s.light = SpawnSite_Light(false, 50.0f, false, 200); EXPECT_FALSE(Spawn_Fits(any, s)) << "lit by the grid";
    s.light = SpawnSite_Light(false, 50.0f, false, 0); EXPECT_TRUE(Spawn_Fits(any, s)) << "dark";
}

TEST(Creatures, SpawnFitsAndDue) {
    CreatureSpec c; std::string err;
    ASSERT_TRUE(Creatures_ParseLine("lurker | lurker | habitat=cave depth=8-200 dark=0.1 cap=2 respawn=600 nests=1", c, &err)) << err;
    SpawnSite s; s.kind = 0; s.depth = 20.0f; s.light = 0.0f;
    EXPECT_TRUE(Spawn_Fits(c, s));
    s.depth = 4.0f; EXPECT_FALSE(Spawn_Fits(c, s));       // too shallow
    s.depth = 20.0f; s.light = 0.5f; EXPECT_FALSE(Spawn_Fits(c, s)); // too light
    s.light = 0.0f; s.nearMouth = true; EXPECT_FALSE(Spawn_Fits(c, s)); // a cave dweller keeps off the entrances
    s.nearMouth = false; s.kind = 2; EXPECT_FALSE(Spawn_Fits(c, s));   // rubble
    s.kind = 0; s.openSky = true; EXPECT_FALSE(Spawn_Fits(c, s));       // (#1592) open sky over it: not a cave, however deep the field says
    s.openSky = false;
    CreatureSpec m; ASSERT_TRUE(Creatures_ParseLine("scav | scavenger | habitat=mouth depth=0-30", m, &err)) << err;
    SpawnSite mouth; mouth.kind = 1; mouth.depth = 3.0f; mouth.nearMouth = true;
    EXPECT_TRUE(Spawn_Fits(m, mouth));
    mouth.nearMouth = false; EXPECT_FALSE(Spawn_Fits(m, mouth));
    // A chunk: filled to the cap at once, then one per 600 s while below it, none once its nest is destroyed.
    SpawnChunk ch;
    EXPECT_EQ(Spawn_Due(c, ch, 0, 0.0), 2);
    EXPECT_EQ(Spawn_Due(c, ch, 2, 10.0), 0);   // full
    EXPECT_EQ(Spawn_Due(c, ch, 0, 300.0), 0);  // cleared, waiting
    EXPECT_EQ(Spawn_Due(c, ch, 0, 600.0), 1);
    EXPECT_EQ(Spawn_Due(c, ch, 1, 700.0), 0);
    ch.hasNest = true; ch.nestDestroyed = true;
    EXPECT_EQ(Spawn_Due(c, ch, 0, 5000.0), 0);
    // (#1740) Two went home when the player left: back one every kReturnEvery, not at once (and not before the first is due).
    SpawnChunk back; back.filled = true; back.nextAt = 1e9; back.returned = 2; back.returnAt = 100.0;
    EXPECT_EQ(Spawn_Due(c, back, 0, 50.0), 0);
    EXPECT_EQ(Spawn_Due(c, back, 0, 100.0), 1);
    EXPECT_EQ(Spawn_Due(c, back, 1, 101.0), 0);
    EXPECT_EQ(Spawn_Due(c, back, 1, 100.0 + SpawnTune::kReturnEvery), 1);
    EXPECT_EQ(back.returned, 0);
}

// #1224: a blind hunter (sight 0) goes by sound alone: a heard player is chased, a silent one (sneaking) is not.
TEST(Creatures, BlindHunterBySound) {
    if (Faction_Player() < 0 || Factions().find("lurker") < 0) FAIL() << "factions.txt not found";
    CreatureSpec c; std::string err;
    ASSERT_TRUE(Creatures_ParseLine("tunnel_lurker | lurker | aggro=predator range=24 sight=0 darksight=0 hearing=22 ceiling=1 burst=1 drop=1.5", c, &err)) << err;
    c.factionIdx = Factions().find(c.faction);
    EXPECT_TRUE(c.ceiling); EXPECT_TRUE(c.burst); EXPECT_FLOAT_EQ(c.dropScale, 1.5f);
    EXPECT_FALSE(Sense_Sees(c, 3.0f, 1.0f, true));              // blind, even in full light
    EXPECT_TRUE(Sense_Hears(c, 20.0f, NoiseTune::kSprint));      // a sprint at 20 m
    EXPECT_FALSE(Sense_Hears(c, 12.0f, NoiseTune::kWalk));       // a walk only within ~9 m
    Percept p; p.id = 7; p.dist = 10.0f; p.pos = { 10, 0, 0 }; p.faction = Faction_Player();
    BrainState s; BrainInput in; in.now = 0.0; in.others = { p };
    EXPECT_EQ(Brain_Step(s, c, in, 0.1f).mood, Mood::Idle);      // silent: nothing
    in.others[0].heard = true;
    EXPECT_EQ(Brain_Step(s, c, in, 0.1f).mood, Mood::Chase);     // heard: it comes
}

// #1225: a throw's arc lands where it was aimed (12 m off, 1 m up), and out of reach it says so.
TEST(Creatures, ThrowAimLands) {
    const Vector3 up{ 0, 1, 0 }, from{ 0, 1.5f, 0 }, to{ 12.0f, 2.5f, 0 };
    Vector3 v;
    ASSERT_TRUE(Throw_Aim(from, to, up, 16.0f, 9.81f, v));
    Vector3 p = from, vel = v;
    float best = 1e9f;
    for (int i = 0; i < 600; ++i) {
        vel = Vector3Add(vel, Vector3Scale(up, -9.81f / 600.0f * 2.0f));
        p = Vector3Add(p, Vector3Scale(vel, 2.0f / 600.0f));
        best = std::min(best, Vector3Distance(p, to));
    }
    EXPECT_LT(best, 0.3f);
    EXPECT_FALSE(Throw_Aim(from, { 200.0f, 0, 0 }, up, 16.0f, 9.81f, v)); // 200 m: out of reach at 16 m/s
    CreatureSpec c; std::string err;
    ASSERT_TRUE(Creatures_ParseLine("scav | scavenger | group=3 thrower=1 thief=1 torch=1 throw=6 throwmin=5 throwrange=14 throwwindup=0.6 throwcooldown=2.8", c, &err)) << err;
    EXPECT_EQ(c.group, 3); EXPECT_TRUE(c.thrower && c.thief && c.torch); EXPECT_FLOAT_EQ(c.throwRange, 14.0f);
}

// (#3296) The lead point meets a moving target; the unled arc misses it.
TEST(Creatures, AimLeadMeetsMovingTarget) {
    const Vector3 up{ 0, 1, 0 }, from{ 0, 1.5f, 0 }, to{ 20.0f, 1.5f, 0 }, targetVel{ 0, 0, 5 };
    const Vector3 p = Throw_Lead(from, to, targetVel, up, 40.0f, 9.81f);
    Vector3 v;
    ASSERT_TRUE(Throw_Aim(from, p, up, 40.0f, 9.81f, v));
    float best = 1e9f;
    for (int i = 0; i <= 3000; ++i) { // t in s, one step per ms up to 3 s
        const float t = 0.001f * i;
        const Vector3 shot = Vector3Add(Vector3Add(from, Vector3Scale(v, t)), Vector3Scale(up, -0.5f * 9.81f * t * t));
        const Vector3 tgt = Vector3Add(to, Vector3Scale(targetVel, t));
        best = std::min(best, Vector3Distance(shot, tgt));
    }
    EXPECT_LT(best, 0.25f); // m
    Vector3 v0;
    ASSERT_TRUE(Throw_Aim(from, to, up, 40.0f, 9.81f, v0)); // the same shot unled: it misses
    float best0 = 1e9f;
    for (int i = 0; i <= 3000; ++i) {
        const float t = 0.001f * i;
        const Vector3 shot = Vector3Add(Vector3Add(from, Vector3Scale(v0, t)), Vector3Scale(up, -0.5f * 9.81f * t * t));
        const Vector3 tgt = Vector3Add(to, Vector3Scale(targetVel, t));
        best0 = std::min(best0, Vector3Distance(shot, tgt));
    }
    EXPECT_GT(best0, 0.5f); // m
    const Vector3 q = Throw_Lead(from, to, Vector3{ 0, 0, 0 }, up, 40.0f, 9.81f); // a still target: the lead is the target
    EXPECT_NEAR(q.x, to.x, 1e-4f);
    EXPECT_NEAR(q.y, to.y, 1e-4f);
    EXPECT_NEAR(q.z, to.z, 1e-4f);
}

// (#3296) The 1-sigma aim error per difficulty (deg).
TEST(Creatures, AimSigmaTable) {
    EXPECT_FLOAT_EQ(Aim_SigmaDeg(3), 6.0f);
    EXPECT_FLOAT_EQ(Aim_SigmaDeg(1), 3.5f);
    EXPECT_FLOAT_EQ(Aim_SigmaDeg(2), 2.0f);
    EXPECT_FLOAT_EQ(Aim_SigmaDeg(0), 0.0f);
}

// (#3296) The error draws spread by sigma, stay centred, and are deterministic.
TEST(Creatures, AimErrorSpread) {
    for (int d : { 3, 1, 2 }) {
        const float sigma = Aim_SigmaDeg(d); // deg
        uint32_t rng = 12345u;
        double sumY = 0.0, sumP = 0.0, sumAbs = 0.0;
        for (int i = 0; i < 4000; ++i) {
            float yaw = 0.0f, pitch = 0.0f;
            Aim_Error(rng, sigma, yaw, pitch);
            const float yd = yaw * (180.0f / PI);
            const float pd = pitch * (180.0f / PI);
            sumY += (double)yd * yd;
            sumP += (double)pd * pd;
            sumAbs += fabs((double)yd);
        }
        const float rmsY = sqrtf((float)(sumY / 4000.0));
        const float rmsP = sqrtf((float)(sumP / 4000.0));
        EXPECT_NEAR(rmsY, sigma, 0.08f * sigma) << "difficulty " << d;
        EXPECT_NEAR(rmsP, sigma, 0.08f * sigma) << "difficulty " << d;
        // mean |yaw| of a Gaussian is sigma * sqrt(2/pi) ~ 0.798 sigma; the spec's 0.1*sigma is unattainable, so this is that bound
        EXPECT_LT(sumAbs / 4000.0, 0.9 * sigma) << "difficulty " << d;
    }
    uint32_t rng = 12345u;
    float yaw = 1.0f, pitch = 1.0f;
    Aim_Error(rng, 0.0f, yaw, pitch);
    EXPECT_FLOAT_EQ(yaw, 0.0f);
    EXPECT_FLOAT_EQ(pitch, 0.0f);
    uint32_t a = 12345u, b = 12345u;
    float ya = 0.0f, pa = 0.0f, yb = 0.0f, pb = 0.0f;
    Aim_Error(a, Aim_SigmaDeg(1), ya, pa);
    Aim_Error(b, Aim_SigmaDeg(1), yb, pb);
    EXPECT_FLOAT_EQ(ya, yb);
    EXPECT_FLOAT_EQ(pa, pb);
}

// (#3296) The aim error turns the velocity and keeps its length.
TEST(Creatures, AimApplyKeepsLength) {
    const Vector3 vel{ 10, 3, 4 }, up{ 0, 1, 0 };
    const Vector3 n = Aim_Apply(vel, up, 0.1f, -0.05f);
    EXPECT_NEAR(Vector3Length(n), Vector3Length(vel), 1e-4f);
    const float ang = acosf(std::clamp(Vector3DotProduct(Vector3Normalize(vel), Vector3Normalize(n)), -1.0f, 1.0f));
    EXPECT_GT(ang, 0.05f); // rad
    EXPECT_LT(ang, 0.15f); // rad
    const Vector3 same = Aim_Apply(vel, up, 0.0f, 0.0f);
    EXPECT_FLOAT_EQ(same.x, vel.x);
    EXPECT_FLOAT_EQ(same.y, vel.y);
    EXPECT_FLOAT_EQ(same.z, vel.z);
}

// (#3296) A wall blocks the line; allies only count near the segment and before the target.
TEST(Creatures, AimLineAndAllies) {
    auto wall = [](Vector3 p) { return (p.x >= 9.0f && p.x <= 11.0f) ? 1.0f : 0.0f; };
    EXPECT_FALSE(Throw_LineClear({ 0, 0, 0 }, { 20, 0, 0 }, wall, 0.5f));
    EXPECT_TRUE(Throw_LineClear({ 0, 0, 0 }, { 8, 0, 0 }, wall, 0.5f)); // the wall is behind the target
    const Vector3 from{ 0, 0, 0 }, to{ 20, 0, 0 };
    EXPECT_TRUE(Throw_AllyInLine(from, to, { { 10, 0.5f, 0 } }, 0.8f));
    EXPECT_FALSE(Throw_AllyInLine(from, to, { { 10, 1.2f, 0 } }, 0.8f));
    EXPECT_FALSE(Throw_AllyInLine(from, to, { { 19.5f, 0, 0 } }, 0.8f)); // projection 0.975: at the target
    EXPECT_FALSE(Throw_AllyInLine(from, to, { { -2, 0, 0 } }, 0.8f));    // behind the shooter
    EXPECT_FALSE(Throw_AllyInLine(from, to, {}, 0.8f));
}

// #1227: a light sleeper sleeps through a player near in the dark, wakes at a light (or a hit), and stays awake a minute.
// (#2405) essence=aspect:n:chance is a rare drop of essence_<aspect>, flagged for magic worlds only; a bad one is refused;
// the shipped creatures' essences are real items (once the alchemy items are loaded, as the game does) and chances are odds.
TEST(Creatures, EssenceDropsAreRareAndMagicOnly) {
    if (Faction_Player() < 0 || Factions().find("undead") < 0) FAIL() << "factions.txt not found";
    CreatureSpec c; std::string err;
    ASSERT_TRUE(Creatures_ParseLine("lost_miner | undead | aggro=territorial rare=map_fragment:1:0.25 essence=rot:1:0.2,void:2:0.05", c, &err)) << err;
    ASSERT_EQ(c.rare.size(), 3u);
    EXPECT_FALSE(c.rare[0].magicOnly);
    EXPECT_EQ(c.rare[1].item, "essence_rot"); EXPECT_TRUE(c.rare[1].magicOnly); EXPECT_FLOAT_EQ(c.rare[1].chance, 0.2f);
    EXPECT_EQ(c.rare[2].item, "essence_void"); EXPECT_EQ(c.rare[2].n, 2);
    CreatureSpec bad;
    EXPECT_FALSE(Creatures_ParseLine("x | undead | aggro=territorial essence=rot:1", bad, &err)) << "an essence is aspect:n:chance";
}

TEST(Creatures, LightSleeperAndShieldKeys) {
    if (Faction_Player() < 0 || Factions().find("undead") < 0) FAIL() << "factions.txt not found";
    CreatureSpec c; std::string err;
    ASSERT_TRUE(Creatures_ParseLine("lost_miner | undead | aggro=territorial range=12 sight=1000 darksight=1 wake=light wakerange=10 shield=0.85 shieldarc=60 rare=map_fragment:1:0.25", c, &err)) << err;
    c.factionIdx = Factions().find(c.faction);
    EXPECT_TRUE(c.wakeByLight); EXPECT_FLOAT_EQ(c.frontShield, 0.85f);
    ASSERT_EQ(c.rare.size(), 1u); EXPECT_EQ(c.rare[0].item, "map_fragment"); EXPECT_FLOAT_EQ(c.rare[0].chance, 0.25f);
    BrainState s; BrainInput in; in.now = 0.0; in.others = { Player(4.0f) };
    EXPECT_EQ(Brain_Step(s, c, in, 0.1f).mood, Mood::Sleep);  // a player 4 m off in the dark: asleep
    in.lightNear = true; in.now = 1.0;
    EXPECT_EQ(Brain_Step(s, c, in, 0.1f).mood, Mood::Chase);  // a light: awake and after them
    in.lightNear = false; in.now = 30.0;
    EXPECT_EQ(Brain_Step(s, c, in, 0.1f).mood, Mood::Chase);  // still awake 29 s on
    in.now = 62.0; in.others.clear();
    EXPECT_EQ(Brain_Step(s, c, in, 0.1f).mood, Mood::Sleep);  // a minute after the light: asleep again
}

// #1226: the ooze keys, and a wet-only species keeps to wet sites.
TEST(Creatures, OozeKeysAndWetSites) {
    CreatureSpec c; std::string err;
    ASSERT_TRUE(Creatures_ParseLine("ooze | ooze | split=1 corrode=15 wet=1 habitat=cave depth=10-400 dark=0.2", c, &err)) << err;
    EXPECT_TRUE(c.split); EXPECT_TRUE(c.wet); EXPECT_EQ(c.corrode, 15);
    SpawnSite s; s.kind = 0; s.depth = 30.0f; s.light = 0.0f;
    EXPECT_FALSE(Spawn_Fits(c, s)); // dry
    s.wet = true;
    EXPECT_TRUE(Spawn_Fits(c, s));
}

// #1228: the sentinel keys; a weakness parses as a negative resistance.
TEST(Creatures, SentinelKeys) {
    CreatureSpec c; std::string err;
    ASSERT_TRUE(Creatures_ParseLine("ruin_sentinel | construct | ranged=1 dart=1 dartspeed=28 immune=bleed,poison resist=blunt:-0.5,slash:0.4", c, &err)) << err;
    EXPECT_TRUE(c.ranged); EXPECT_TRUE(c.dart); EXPECT_FLOAT_EQ(c.dartSpeed, 28.0f);
    EXPECT_TRUE(c.immuneBleed); EXPECT_TRUE(c.immunePoison);
    EXPECT_FLOAT_EQ(c.resist.r[(int)DamageType::Blunt], -0.5f);
    EXPECT_FLOAT_EQ(Damage_Apply(10.0f, DamageType::Blunt, c.resist), 15.0f);
    EXPECT_FALSE(Creatures_ParseLine("x | construct | immune=fire", c, &err));
}

TEST(Creatures, RangedKeyTakesItsNumbersFromTheLauncherRow) {
    CreatureSpec c; std::string err;
    // A named launcher fills the throw fields from its row.
    ASSERT_TRUE(Creatures_ParseLine("s | construct | ranged=sentinel_dart", c, &err)) << err;
    EXPECT_TRUE(c.ranged); EXPECT_TRUE(c.dart);
    EXPECT_FLOAT_EQ(c.dartSpeed, 28.0f);
    EXPECT_FLOAT_EQ(c.throwDamage, 7.0f);
    EXPECT_FLOAT_EQ(c.throwMin, 0.0f);
    EXPECT_FLOAT_EQ(c.throwRange, 22.0f);
    EXPECT_FLOAT_EQ(c.throwWindUp, 1.2f);
    EXPECT_FLOAT_EQ(c.throwCooldown, 2.5f);
    EXPECT_EQ(c.launcher, "sentinel_dart");

    // A thrower with a named launcher keeps its own non-ranged state but gets the throw numbers.
    ASSERT_TRUE(Creatures_ParseLine("t | scavenger | thrower=1 ranged=scav_stone", c, &err)) << err;
    EXPECT_FALSE(c.ranged); EXPECT_FALSE(c.dart);
    EXPECT_FLOAT_EQ(c.throwDamage, 6.0f);
    EXPECT_FLOAT_EQ(c.throwMin, 5.0f);
    EXPECT_FLOAT_EQ(c.throwRange, 14.0f);
    EXPECT_FLOAT_EQ(c.throwWindUp, 0.6f);
    EXPECT_FLOAT_EQ(c.throwCooldown, 2.8f);

    // A later key overrides the launcher's throwDamage.
    ASSERT_TRUE(Creatures_ParseLine("u | scavenger | ranged=scav_stone throw=9", c, &err)) << err;
    EXPECT_FLOAT_EQ(c.throwDamage, 9.0f);

    // ranged=1 without a launcher name sets the flag but leaves the launcher empty.
    ASSERT_TRUE(Creatures_ParseLine("v | construct | ranged=1", c, &err)) << err;
    EXPECT_TRUE(c.ranged);
    EXPECT_EQ(c.launcher, "");

    // An unknown launcher id keeps the row with ranged off (logged, not fatal).
    ASSERT_TRUE(Creatures_ParseLine("w | construct | ranged=no_such_launcher", c, &err)) << err;
    EXPECT_FALSE(c.ranged);
    EXPECT_EQ(c.launcher, "");
}

TEST(Creatures, UnknownLauncherKeepsCreatureRangedOff) {
    CreatureSpec c; std::string err;
    ASSERT_TRUE(Creatures_ParseLine("v | scavenger | ranged=nonexistent_launcher_row", c, &err)) << err;
    EXPECT_FALSE(c.ranged);
    EXPECT_EQ(c.launcher, "");
}

TEST(Creatures, TheShippedSentinelAndScavengerRowsKeepTheirOldThrowNumbers) {
    if (Faction_Player() < 0 || Factions().find("scavenger") < 0) FAIL() << "factions.txt not found";
    const CreatureSpec* s = Creature_Spec("ruin_sentinel");
    ASSERT_NE(s, nullptr);
    EXPECT_TRUE(s->ranged); EXPECT_TRUE(s->dart);
    EXPECT_FLOAT_EQ(s->dartSpeed, 28.0f);
    EXPECT_FLOAT_EQ(s->throwDamage, 7.0f);
    EXPECT_FLOAT_EQ(s->throwMin, 0.0f);
    EXPECT_FLOAT_EQ(s->throwRange, 22.0f);
    EXPECT_FLOAT_EQ(s->throwWindUp, 1.2f);
    EXPECT_FLOAT_EQ(s->throwCooldown, 2.5f);

    const CreatureSpec* v = Creature_Spec("cave_scavenger");
    ASSERT_NE(v, nullptr);
    EXPECT_TRUE(v->thrower); EXPECT_FALSE(v->ranged); EXPECT_FALSE(v->dart);
    EXPECT_FLOAT_EQ(v->throwDamage, 6.0f);
    EXPECT_FLOAT_EQ(v->throwMin, 5.0f);
    EXPECT_FLOAT_EQ(v->throwRange, 14.0f);
    EXPECT_FLOAT_EQ(v->throwWindUp, 0.6f);
    EXPECT_FLOAT_EQ(v->throwCooldown, 2.8f);
    EXPECT_EQ(v->launcher, "scav_stone");
}

TEST(Creatures, NoMovesKeepsOldAttack) {
    if (Faction_Player() < 0 || Factions().find("beast") < 0) FAIL() << "factions.txt not found";
    // Default spec: territorial, reach 1.6, windUp 0.5, cooldown 1.3, no mv keys (HasMoves = false).
    CreatureSpec c; std::string err;
    ASSERT_TRUE(Creatures_ParseLine("plain_beast | beast | aggro=territorial range=12 sight=1000 darksight=1 reach=1.6 windup=0.5 cooldown=1.3", c, &err)) << err;
    c.factionIdx = Factions().find(c.faction);
    ASSERT_FALSE(Creature_HasMoves(c));
    BrainState s;
    // First step in reach: wind-up starts.
    BrainOut o = Step(s, c, 0.0, { Player(1.0f) });
    EXPECT_TRUE(o.windUpStarted);
    EXPECT_FALSE(o.picked);
    // Step 0.5 s later: strike lands.
    o = Step(s, c, 0.5, { Player(1.0f) });
    EXPECT_TRUE(o.strike);
    EXPECT_FALSE(o.picked);
}

TEST(Creatures, ScavengerMovesAllHappen) {
    if (Faction_Player() < 0 || Factions().find("beast") < 0) FAIL() << "factions.txt not found";
    // A scavenger with every move key on: over 4000 steps (0.0 s .. 4000/60 s) each move kind must be picked at least once.
    CreatureSpec c; std::string err;
    ASSERT_TRUE(Creatures_ParseLine("scav_t | beast | aggro=territorial range=12 sight=1000 darksight=1 reach=1.6 windup=0.5 cooldown=1.3 "
                                    "mv_light=1 mv_circle=1 mv_back=1 mv_heavy=1 mv_feint=1 feintgap=0.7", c, &err)) << err;
    c.factionIdx = Factions().find(c.faction);
    BrainState s;
    int count[(int)MoveKind::Count] = { 0 };
    bool struck = false;
    bool heavyWound = false; double heavyWindAt = 0.0; // the last heavy wind-up start, waiting for its strike
    double now = 0.0;
    for (int i = 0; i < 4000; ++i) { // 1/60 s per step
        BrainOut o = Step(s, c, now, { Player(1.0f) });
        if (o.picked) count[(int)o.moveKind]++;
        if (o.strike) struck = true;
        if (o.windUpStarted && o.heavy) { heavyWound = true; heavyWindAt = now; }
        else if (heavyWound && o.strike) {
            // The heavy wind-up (windUp * heavyWind = 0.9 s) must run before its strike lands.
            EXPECT_GE(now - heavyWindAt, 0.85);
            heavyWound = false;
        }
        now += 1.0 / 60.0;
    }
    EXPECT_GE(count[(int)MoveKind::Light], 1);
    EXPECT_GE(count[(int)MoveKind::Circle], 1);
    EXPECT_GE(count[(int)MoveKind::BackOff], 1);
    EXPECT_GE(count[(int)MoveKind::Heavy], 1);
    EXPECT_GE(count[(int)MoveKind::Feint], 1);
    EXPECT_TRUE(struck);
}

TEST(Creatures, FeintGapBeforeRealWindUp) {
    if (Faction_Player() < 0 || Factions().find("beast") < 0) FAIL() << "factions.txt not found";
    // After a feint breaks off, no real wind-up may start until the feint gap (0.7 s) has run.
    CreatureSpec c; std::string err;
    ASSERT_TRUE(Creatures_ParseLine("scav_t | beast | aggro=territorial range=12 sight=1000 darksight=1 reach=1.6 windup=0.5 cooldown=1.3 "
                                    "mv_light=1 mv_circle=1 mv_back=1 mv_heavy=1 mv_feint=1 feintgap=0.7", c, &err)) << err;
    c.factionIdx = Factions().find(c.faction);
    BrainState s;
    int feints = 0;
    bool gapped = false; double feintAt = 0.0; // the last feint break-off, waiting for the next real wind-up
    double now = 0.0;
    for (int i = 0; i < 4000; ++i) { // 1/60 s per step
        BrainOut o = Step(s, c, now, { Player(1.0f) });
        if (o.feint) { feints++; gapped = true; feintAt = now; }
        else if (gapped && o.windUpStarted && o.moveKind != MoveKind::Feint) {
            EXPECT_GE(now - feintAt, c.feintGap);
            gapped = false;
        }
        now += 1.0 / 60.0;
    }
    EXPECT_GE(feints, 1);
}

TEST(Creatures, FeintNeverStrikes) {
    if (Faction_Player() < 0 || Factions().find("beast") < 0) FAIL() << "factions.txt not found";
    // Feint-only attacks (light off, a trace of circle keeps HasMoves): the feint breaks off, and nothing ever lands.
    CreatureSpec c; std::string err;
    ASSERT_TRUE(Creatures_ParseLine("scav_t | beast | aggro=territorial range=12 sight=1000 darksight=1 reach=1.6 windup=0.5 cooldown=1.3 "
                                    "mv_light=0 mv_circle=0.01 mv_feint=1 feintgap=0.7", c, &err)) << err;
    c.factionIdx = Factions().find(c.faction);
    ASSERT_TRUE(Creature_HasMoves(c));
    BrainState s;
    int strikes = 0, feints = 0;
    double now = 0.0;
    for (int i = 0; i < 3000; ++i) { // 1/60 s per step
        BrainOut o = Step(s, c, now, { Player(1.0f) });
        if (o.strike) strikes++;
        if (o.feint) feints++;
        now += 1.0 / 60.0;
    }
    EXPECT_EQ(strikes, 0);
    EXPECT_GE(feints, 1);
}

TEST(Creatures, BrainRngSeededPerCreature) { // (#3092)
    // The seed comes from the creature id, once: ids differ, so a group does not pick in lockstep, and a re-seed is a no-op.
    BrainState a, b;
    Brain_SeedFromId(a, 1001);
    Brain_SeedFromId(b, 1002);
    EXPECT_NE(a.rng, b.rng);
    EXPECT_NE(a.rng, kBrainRngDefault);
    uint32_t seeded = a.rng;
    Brain_SeedFromId(a, 2002); // already seeded: the id is ignored
    EXPECT_EQ(a.rng, seeded);

    if (Faction_Player() < 0 || Factions().find("beast") < 0) FAIL() << "factions.txt not found";
    // Two scavengers with the same spec and inputs over 1500 steps (25 s at 1/60 s): their first 20 picks must differ somewhere.
    CreatureSpec c; std::string err;
    ASSERT_TRUE(Creatures_ParseLine("scav_t | beast | aggro=territorial range=12 sight=1000 darksight=1 reach=1.6 windup=0.5 cooldown=1.3 "
                                    "mv_light=1 mv_circle=1 mv_back=1 mv_heavy=1 mv_feint=1 feintgap=0.7", c, &err)) << err;
    c.factionIdx = Factions().find(c.faction);
    BrainState s1, s2;
    Brain_SeedFromId(s1, 1001);
    Brain_SeedFromId(s2, 1002);
    std::vector<int> picks1, picks2;
    double now = 0.0;
    for (int i = 0; i < 1500; ++i) { // 1/60 s per step
        BrainOut o1 = Step(s1, c, now, { Player(1.0f) });
        BrainOut o2 = Step(s2, c, now, { Player(1.0f) });
        if (o1.picked) picks1.push_back((int)o1.moveKind);
        if (o2.picked) picks2.push_back((int)o2.moveKind);
        now += 1.0 / 60.0;
    }
    ASSERT_GE(picks1.size(), 20u);
    ASSERT_GE(picks2.size(), 20u);
    std::vector<int> first1(picks1.begin(), picks1.begin() + 20), first2(picks2.begin(), picks2.begin() + 20);
    EXPECT_NE(first1, first2);
}

// (#3252) Squad roles: deterministic from the ids alone (the first thrower, then Front/Flanker by id).
TEST(Creatures, SquadAssignDeterministic) {
    SquadMate mates[] = { { 50, true, true }, { 9, false, true }, { 31, false, true } };
    SquadRole roles[3];
    Squad_Assign(mates, 3, roles);
    EXPECT_EQ(roles[0], SquadRole::Thrower);
    EXPECT_EQ(roles[1], SquadRole::Front);
    EXPECT_EQ(roles[2], SquadRole::Flanker);

    // Same ids in another order: each id gets the same role.
    SquadMate mates2[] = { { 31, false, true }, { 9, false, true }, { 50, true, true } };
    SquadRole roles2[3];
    Squad_Assign(mates2, 3, roles2);
    EXPECT_EQ(roles2[0], SquadRole::Flanker);
    EXPECT_EQ(roles2[1], SquadRole::Front);
    EXPECT_EQ(roles2[2], SquadRole::Thrower);

    // With the id-9 mate dead: it gets None, and 31 becomes Front.
    mates[1].alive = false;
    Squad_Assign(mates, 3, roles);
    EXPECT_EQ(roles[0], SquadRole::Thrower);
    EXPECT_EQ(roles[1], SquadRole::None);
    EXPECT_EQ(roles[2], SquadRole::Front);
}

// (#3252 finding 10) Exactly one Front among the non-thrower alive mates (the lowest id), whatever order the array is in.
TEST(Creatures, SquadAssignOneFront) {
    const uint64_t ids[3] = { 9, 31, 50 };
    int idx[3] = { 0, 1, 2 };
    do {
        SquadMate mates[3];
        for (int i = 0; i < 3; i++) mates[i] = { ids[idx[i]], false, true };
        SquadRole roles[3];
        Squad_Assign(mates, 3, roles);
        int fronts = 0, flankers = 0;
        for (int i = 0; i < 3; i++) {
            if (roles[i] == SquadRole::Front) ++fronts;
            else if (roles[i] == SquadRole::Flanker) ++flankers;
            EXPECT_EQ(roles[i], mates[i].id == 9u ? SquadRole::Front : SquadRole::Flanker) << "id " << mates[i].id;
        }
        EXPECT_EQ(fronts, 1);
        EXPECT_EQ(flankers, 2);
    } while (std::next_permutation(idx, idx + 3));

    // A thrower among four mates: one Thrower, one Front (id 9), the rest Flanker.
    SquadMate mates4[] = { { 50, false, true }, { 31, true, true }, { 9, false, true }, { 77, false, true } };
    SquadRole roles4[4];
    Squad_Assign(mates4, 4, roles4);
    int throwers = 0, fronts = 0, flankers = 0;
    for (int i = 0; i < 4; i++) {
        if (roles4[i] == SquadRole::Thrower) ++throwers;
        else if (roles4[i] == SquadRole::Front) ++fronts;
        else if (roles4[i] == SquadRole::Flanker) ++flankers;
        EXPECT_EQ(roles4[i], mates4[i].thrower ? SquadRole::Thrower : (mates4[i].id == 9u ? SquadRole::Front : SquadRole::Flanker)) << "id " << mates4[i].id;
    }
    EXPECT_EQ(throwers, 1);
    EXPECT_EQ(fronts, 1);
    EXPECT_EQ(flankers, 2);
}

// (#3252 finding 10) The Front follows the ids: when the lowest dies the next one takes it.
TEST(Creatures, SquadAssignReassignsOnDeath) {
    SquadMate mates[] = { { 9, false, true }, { 31, false, true }, { 50, false, true } };
    mates[0].alive = false;
    SquadRole roles[3];
    Squad_Assign(mates, 3, roles);
    EXPECT_EQ(roles[0], SquadRole::None);
    EXPECT_EQ(roles[1], SquadRole::Front);
    EXPECT_EQ(roles[2], SquadRole::Flanker);
}

// (#3252 finding 10) Squad keys only reach minds that can be cunning: beast and instinct never get a role.
TEST(Creatures, SquadMindGate) {
    CreatureSpec c;
    c.squad = true;
    c.mind = Mind::Beast;
    EXPECT_FALSE(Squad_On(c));
    c.mind = Mind::Instinct;
    EXPECT_FALSE(Squad_On(c));
    c.mind = Mind::Cunning1;
    EXPECT_TRUE(Squad_On(c));
    c.mind = Mind::Cunning2;
    EXPECT_TRUE(Squad_On(c));
    c.mind = Mind::Intelligent;
    EXPECT_TRUE(Squad_On(c));
    c.squad = false;
    c.mind = Mind::Cunning2;
    EXPECT_FALSE(Squad_On(c));
}

// (#3252) Squad keys parse to the spec fields; absent keys keep the defaults.
TEST(Creatures, SquadParseKeys) {
    CreatureSpec c; std::string err;
    ASSERT_TRUE(Creatures_ParseLine("squad_test | beast | squad=1 squadtokens=3 squadflankcircle=4 squadflankattack=0.2 squadbackmargin=1.5", c, &err)) << err;
    EXPECT_TRUE(c.squad);
    EXPECT_EQ(c.squadTokens, 3);
    EXPECT_FLOAT_EQ(c.squadFlankCircle, 4.0f);
    EXPECT_FLOAT_EQ(c.squadFlankAttack, 0.2f);
    EXPECT_FLOAT_EQ(c.squadBackMargin, 1.5f);

    CreatureSpec def;
    ASSERT_TRUE(Creatures_ParseLine("no_squad | beast", def, &err)) << err;
    EXPECT_FALSE(def.squad);
    EXPECT_EQ(def.squadTokens, 2);
}

// (#3252) Thrower distance: backs off under throwMin (+ squadBackMargin when squad=1), throws up to throwRange.
TEST(Creatures, SquadThrowerBacksOff) {
    CreatureSpec c; std::string err;
    ASSERT_TRUE(Creatures_ParseLine("thrower_test | beast | throwmin=5 throwrange=14", c, &err)) << err;
    EXPECT_EQ(Squad_ThrowerAct(c, 4.9f), ThrowerAct::Retreat);
    EXPECT_EQ(Squad_ThrowerAct(c, 5.5f), ThrowerAct::Throw);
    EXPECT_EQ(Squad_ThrowerAct(c, 14.5f), ThrowerAct::Close);

    CreatureSpec sq = c;
    sq.squad = true;
    sq.squadBackMargin = 2.0f;
    sq.mind = Mind::Cunning2; // the back-off margin is a squad key: it needs a mind that can be cunning (finding 10)
    EXPECT_EQ(Squad_ThrowerAct(sq, 6.9f), ThrowerAct::Retreat);
    EXPECT_EQ(Squad_ThrowerAct(sq, 7.5f), ThrowerAct::Throw);
}

// (#3252) Attack token cap: with 2 tokens, at most 2 members are busy at once; without the cap it reaches 3.
TEST(Creatures, SquadTokenCapHolds) {
    if (Faction_Player() < 0 || Factions().find("scavenger") < 0) FAIL() << "factions.txt not found";
    CreatureSpec c; std::string err;
    ASSERT_TRUE(Creatures_ParseLine("squad_scav | scavenger | aggro=territorial range=16 chase=30 reach=1.6 windup=0.5 cooldown=1.3 "
                                    "mv_light=1 mv_circle=0.7 mv_back=0.4 mv_heavy=0.5 mv_feint=0.5 heavywind=1.8 heavydamage=1.7 feintgap=0.7 "
                                    "squad=1 squadtokens=2 mind=cunning2", c, &err)) << err; // mind= keeps the squad gate on (finding 10)
    // One wind-up lasts 1.8 s (heavywind), the cooldown 1.3 s: three members can hold a token at once, so the cap is what
    // holds them down. mind= keeps the spec a squad creature (finding 10).
    c.factionIdx = Factions().find(c.faction);

    BrainState bs[3];
    for (int i = 0; i < 3; ++i) Brain_SeedFromId(bs[i], i + 1);
    SquadMate mates[] = { { 1, false, true }, { 2, false, true }, { 3, false, true } };
    SquadRole roles[3];
    Squad_Assign(mates, 3, roles);

    // Run with the token cap.
    int peakBusy = 0;
    bool anyWindUp = false;
    double now = 0.0;
    for (int step = 0; step < 60 * 40; ++step) {
        now = step / 60.0;
        for (int k = 0; k < 3; ++k) {
            int busy = 0;
            for (int j = 0; j < 3; ++j) if (j != k && Squad_Busy(bs[j].motor, now, c.cooldown)) ++busy;
            BrainInput in;
            in.now = now;
            in.others = { Player(1.2f) };
            in.others[0].heard = true;
            in.role = roles[k];
            in.attackDenied = !Squad_TokenFree(2, busy);
            BrainOut o = Brain_Step(bs[k], c, in, 1.0f / 60.0f);
            if (o.windUpStarted) anyWindUp = true;
        }
        int busyNow = 0;
        for (int k = 0; k < 3; ++k) if (Squad_Busy(bs[k].motor, now, c.cooldown)) ++busyNow;
        peakBusy = std::max(peakBusy, busyNow);
        EXPECT_LE(busyNow, 2);
    }
    EXPECT_TRUE(anyWindUp);
    EXPECT_LE(peakBusy, 2);

    // Rerun without the cap: peak busy should reach 3.
    for (int i = 0; i < 3; ++i) bs[i] = BrainState{};
    for (int i = 0; i < 3; ++i) Brain_SeedFromId(bs[i], i + 1);
    // No roles and no token denial: nothing holds the three back, so all three hold a token at once.
    peakBusy = 0;
    now = 0.0;
    for (int step = 0; step < 60 * 40; ++step) {
        now = step / 60.0;
        for (int k = 0; k < 3; ++k) {
            BrainInput in;
            in.now = now;
            in.others = { Player(1.2f) };
            in.others[0].heard = true;
            in.role = SquadRole::None;
            in.attackDenied = false;
            Brain_Step(bs[k], c, in, 1.0f / 60.0f);
        }
        int busyNow = 0;
        for (int k = 0; k < 3; ++k) if (Squad_Busy(bs[k].motor, now, c.cooldown)) ++busyNow;
        peakBusy = std::max(peakBusy, busyNow);
    }
    EXPECT_GE(peakBusy, 3);
}

// (#3252) Squad=0: the squad role and attackDenied fields change nothing.
TEST(Creatures, SquadOffIdentical) {
    if (Faction_Player() < 0 || Factions().find("scavenger") < 0) FAIL() << "factions.txt not found";
    CreatureSpec c; std::string err;
    ASSERT_TRUE(Creatures_ParseLine("no_squad_scav | scavenger | aggro=territorial range=16 chase=30 reach=1.6 windup=0.5 cooldown=1.3 "
                                    "mv_light=1 mv_circle=0.7 mv_back=0.4 mv_heavy=0.5 mv_feint=0.5 heavywind=1.8 heavydamage=1.7 feintgap=0.7", c, &err)) << err;
    c.factionIdx = Factions().find(c.faction);

    BrainState s1, s2;
    Brain_SeedFromId(s1, 1);
    Brain_SeedFromId(s2, 1);

    double now = 0.0;
    for (int step = 0; step < 1200; ++step) {
        now = step / 60.0;
        BrainInput in1, in2;
        in1.now = in2.now = now;
        in1.others = in2.others = { Player(1.2f) };
        in1.others[0].heard = true;
        in2.others[0].heard = true;
        in1.role = SquadRole::Flanker;
        in1.attackDenied = true;

        BrainOut o1 = Brain_Step(s1, c, in1, 1.0f / 60.0f);
        BrainOut o2 = Brain_Step(s2, c, in2, 1.0f / 60.0f);

        EXPECT_EQ(o1.mood, o2.mood);
        EXPECT_EQ(o1.windUpStarted, o2.windUpStarted);
        EXPECT_EQ(o1.strike, o2.strike);
        EXPECT_EQ(o1.picked, o2.picked);
        EXPECT_EQ(o1.moveKind, o2.moveKind);
        EXPECT_EQ(o1.strafe, o2.strafe);
    }
}

namespace {
// (#3265) Every tunable the difficulty may touch, plus the picker weights at three distances: one digest per row.
std::vector<float> DiffDigest(const CreatureSpec& c) {
    std::vector<float> d;
    d.push_back(c.sight); d.push_back(c.darkSight); d.push_back(c.hearing);
    d.push_back(c.aggroRange); d.push_back(c.chaseRange); d.push_back(c.damage);
    d.push_back(c.windUp); d.push_back(c.cooldown);
    d.push_back(c.mvLight); d.push_back(c.mvCircle); d.push_back(c.mvBack); d.push_back(c.mvHeavy); d.push_back(c.mvFeint);
    d.push_back(c.cunning); d.push_back((float)c.squadTokens);
    d.push_back(c.mt.circleRange); d.push_back(c.mt.backRange); d.push_back(c.mt.avoidHeavy); d.push_back(c.mt.calmAfter);
    d.push_back(c.cn.recoverAttack); d.push_back(c.cn.windBack); d.push_back(c.cn.hurtBelow);
    d.push_back(c.heavyWind); d.push_back(c.heavyDamage); d.push_back(c.feintGap);
    for (float dist : {1.0f, 2.0f, 3.0f}) {
        FightMemory m;
        float w[(int)MoveKind::Count];
        Move_Weights(c, m, dist, true, 10.0, w);
        for (float x : w) d.push_back(x);
    }
    return d;
}
}

// (#3265) A row without key@difficulty tokens resolves the same whatever the world difficulty is.
TEST(Creatures, DifficultyNoOverridesIdentical) {
    const char* row = "dz | beast | aggro=territorial damage=9 cooldown=1.3 sight=20 hearing=11 cunning=0.4 "
                      "mv_circle=0.7 mv_back=0.4 mv_heavy=0.5 mv_feint=0.5 mt_circlerange=4 cn_windback=3 squadtokens=3";
    std::string err;
    CreatureSpec base, peaceful, normal, hard;
    ASSERT_TRUE(Creatures_ParseLine(row, base, &err, -1)) << err;
    ASSERT_TRUE(Creatures_ParseLine(row, peaceful, &err, 0)) << err;
    ASSERT_TRUE(Creatures_ParseLine(row, normal, &err, 1)) << err;
    ASSERT_TRUE(Creatures_ParseLine(row, hard, &err, 2)) << err;
    const std::vector<float> baseD = DiffDigest(base);
    EXPECT_EQ(DiffDigest(peaceful), baseD);
    EXPECT_EQ(DiffDigest(normal), baseD);
    EXPECT_EQ(DiffDigest(hard), baseD);

    const std::vector<CreatureSpec>& all = Creature_All();
    if (all.empty()) FAIL() << "creatures.txt not found";
    int compared = 0;
    for (const CreatureSpec& c : all) {
        if (c.rowLine.find('@') != std::string::npos) continue; // (#3265) a row with overrides differs on purpose
        const std::vector<float> plain = DiffDigest(c); // parsed from the shipped row at difficulty -1
        for (int d = 0; d < kDifficulties; ++d) {
            CreatureSpec r;
            ASSERT_TRUE(Creatures_ParseLine(c.rowLine, r, &err, d)) << c.id << ": " << err;
            EXPECT_EQ(DiffDigest(r), plain) << c.id << " difficulty " << d;
        }
        ++compared;
    }
    EXPECT_GT(compared, 0) << "no row without an override to compare";
}

// (#3265) An override changes only its own difficulty; it may come before the plain key.
TEST(Creatures, DifficultyOverrideChangesOnlyItsDifficulty) {
    const char* row = "dz | beast | cunning@hard=0.9 cunning=0.2 mv_heavy=0.5 mv_heavy@peaceful=0.1 mt_backrange@normal=3.0";
    std::string err;
    CreatureSpec c;
    ASSERT_TRUE(Creatures_ParseLine(row, c, &err, -1)) << err;
    EXPECT_FLOAT_EQ(c.cunning, 0.2f);
    EXPECT_FLOAT_EQ(c.mvHeavy, 0.5f);
    EXPECT_FLOAT_EQ(c.mt.backRange, 2.5f); // the default
    ASSERT_TRUE(Creatures_ParseLine(row, c, &err, 0)) << err;
    EXPECT_FLOAT_EQ(c.cunning, 0.2f);
    EXPECT_FLOAT_EQ(c.mvHeavy, 0.1f);
    EXPECT_FLOAT_EQ(c.mt.backRange, 2.5f);
    ASSERT_TRUE(Creatures_ParseLine(row, c, &err, 1)) << err;
    EXPECT_FLOAT_EQ(c.cunning, 0.2f);
    EXPECT_FLOAT_EQ(c.mvHeavy, 0.5f);
    EXPECT_FLOAT_EQ(c.mt.backRange, 3.0f);
    ASSERT_TRUE(Creatures_ParseLine(row, c, &err, 2)) << err;
    EXPECT_FLOAT_EQ(c.cunning, 0.9f);
    EXPECT_FLOAT_EQ(c.mvHeavy, 0.5f);
    EXPECT_FLOAT_EQ(c.mt.backRange, 2.5f);
}

// (#3265) The shipped cave scavenger overrides: cunning by difficulty, and a shorter hard cooldown (s).
TEST(Creatures, DifficultyScavengerOverrides) {
    const std::vector<CreatureSpec>& all = Creature_All();
    if (all.empty()) FAIL() << "creatures.txt not found";
    const CreatureSpec* row = nullptr;
    for (const CreatureSpec& c : all) if (c.id == "cave_scavenger") row = &c;
    if (row == nullptr) FAIL() << "no cave_scavenger row in creatures.txt";
    std::string err;
    CreatureSpec base, peaceful, normal, hard;
    ASSERT_TRUE(Creatures_ParseLine(row->rowLine, base, &err, -1)) << err;
    ASSERT_TRUE(Creatures_ParseLine(row->rowLine, peaceful, &err, 0)) << err;
    ASSERT_TRUE(Creatures_ParseLine(row->rowLine, normal, &err, 1)) << err;
    ASSERT_TRUE(Creatures_ParseLine(row->rowLine, hard, &err, 2)) << err;
    EXPECT_FLOAT_EQ(peaceful.cunning, 0.0f);
    EXPECT_FLOAT_EQ(normal.cunning, 0.4f);
    EXPECT_FLOAT_EQ(hard.cunning, 0.7f);
    EXPECT_FLOAT_EQ(peaceful.cooldown, base.cooldown);
    EXPECT_FLOAT_EQ(normal.cooldown, base.cooldown);
    EXPECT_FLOAT_EQ(hard.cooldown, 1.1f); // s, the row's own override (the base is 1.3)
}

// (#3265) Only the three lowercase names, only known keys, and a bad value is rejected even for another difficulty.
TEST(Creatures, DifficultyRejectsUnknownSuffixAndBadOverrides) {
    std::string err;
    CreatureSpec c;
    EXPECT_FALSE(Creatures_ParseLine("x | beast | cunning@insane=0.5", c, &err, 0));
    EXPECT_NE(err.find("insane"), std::string::npos) << err;
    EXPECT_TRUE(Creatures_ParseLine("x | beast | cunning@easy=0.5", c, &err, 0)) << err;
    EXPECT_FALSE(Creatures_ParseLine("x | beast | mind@easy=cunning2", c, &err, 0));
    EXPECT_FALSE(Creatures_ParseLine("x | beast | cunning@=0.5", c, &err, 0));
    EXPECT_FALSE(Creatures_ParseLine("x | beast | cunning@Hard=0.5", c, &err, 0));
    EXPECT_FALSE(Creatures_ParseLine("x | beast | cunning@hard=2", c, &err, 0));
    EXPECT_FALSE(Creatures_ParseLine("x | beast | speed@hard=1", c, &err, 0));
    EXPECT_TRUE(Creatures_ParseLine("x | beast | cunning@hard=0.5", c, &err, 0)) << err;
    EXPECT_EQ(Difficulty_Index("hard"), 2);
    EXPECT_EQ(Difficulty_Index("peaceful"), 0);
    EXPECT_EQ(Difficulty_Index("normal"), 1);
    EXPECT_EQ(Difficulty_Index("Hard"), -1);
    EXPECT_EQ(Difficulty_Index("easy"), 3);
    EXPECT_EQ(Difficulty_Index("Easy"), -1);
}

// (#3265) The shipped reaction delays and the table's defaults; a table line touches only its own difficulty.
TEST(Creatures, DifficultyTableDefaultsMatchToday) {
    const DifficultyTable t;
    EXPECT_FLOAT_EQ(t.t[0].react, 0.25f);
    EXPECT_FLOAT_EQ(t.t[1].react, 0.18f);
    EXPECT_FLOAT_EQ(t.t[2].react, 0.12f);
    EXPECT_FLOAT_EQ(t.t[3].react, 0.30f);
    for (int d = 0; d < kDifficulties; ++d) {
        EXPECT_FLOAT_EQ(t.t[d].sight, 1.0f);
        EXPECT_FLOAT_EQ(t.t[d].hearing, 1.0f);
        EXPECT_FLOAT_EQ(t.t[d].cooldown, 1.0f);
    }
    EXPECT_FLOAT_EQ(Difficulty_ReactDelay(0), 0.25f);
    EXPECT_FLOAT_EQ(Difficulty_ReactDelay(1), 0.18f);
    EXPECT_FLOAT_EQ(Difficulty_ReactDelay(2), 0.12f);
    EXPECT_FLOAT_EQ(Difficulty_ReactDelay(3), 0.30f);
    EXPECT_FLOAT_EQ(Difficulty_ReactDelay(7), Difficulty_ReactDelay(3)); // clamped to easy
    for (int d = 0; d < kDifficulties; ++d) {
        const CreatureSpec c;
        const float sight = c.sight, hearing = c.hearing, cooldown = c.cooldown;
        CreatureSpec r = c;
        Difficulty_Apply(r, d);
        EXPECT_FLOAT_EQ(r.sight, sight) << "difficulty " << d;
        EXPECT_FLOAT_EQ(r.hearing, hearing) << "difficulty " << d;
        EXPECT_FLOAT_EQ(r.cooldown, cooldown * Difficulty_Tune(d).cooldown) << "difficulty " << d; // (#3278) easy's is x1.2
    }

    std::string err;
    DifficultyTable u;
    ASSERT_TRUE(Difficulty_ParseTable("hard | react=0.1 sight=1.2 hearing=1.1 cooldown=0.9", u, &err)) << err;
    EXPECT_FLOAT_EQ(u.t[2].react, 0.1f);
    EXPECT_FLOAT_EQ(u.t[2].sight, 1.2f);
    EXPECT_FLOAT_EQ(u.t[2].hearing, 1.1f);
    EXPECT_FLOAT_EQ(u.t[2].cooldown, 0.9f);
    EXPECT_FLOAT_EQ(u.t[0].react, t.t[0].react);
    EXPECT_FLOAT_EQ(u.t[0].sight, t.t[0].sight);
    EXPECT_FLOAT_EQ(u.t[0].hearing, t.t[0].hearing);
    EXPECT_FLOAT_EQ(u.t[0].cooldown, t.t[0].cooldown);
    EXPECT_FLOAT_EQ(u.t[1].react, t.t[1].react);
    EXPECT_FLOAT_EQ(u.t[1].sight, t.t[1].sight);
    EXPECT_FLOAT_EQ(u.t[1].hearing, t.t[1].hearing);
    EXPECT_FLOAT_EQ(u.t[1].cooldown, t.t[1].cooldown);
    for (const char* bad : { "insane | react=1", "hard | speed=2", "hard | react=-1", "hard | sight=0", "hard", "hard | react" }) {
        DifficultyTable v;
        EXPECT_FALSE(Difficulty_ParseTable(bad, v, &err)) << bad;
    }
}

TEST(Creatures, DifficultyEasyOverridesAndTable) { // (#3278)
    std::string err;
    const char* row = "dz | beast | cunning=0.5 damage=4 damage@easy=2";
    CreatureSpec easy, normal;
    ASSERT_TRUE(Creatures_ParseLine(row, easy, &err, 3)) << err;
    EXPECT_FLOAT_EQ(easy.damage, 2.0f);
    EXPECT_FLOAT_EQ(easy.cunning, 0.5f);
    ASSERT_TRUE(Creatures_ParseLine(row, normal, &err, 1)) << err;
    EXPECT_FLOAT_EQ(normal.damage, 4.0f);

    // Mind is the same on every difficulty (rule R4).
    for (int d = 0; d < kDifficulties; ++d) {
        CreatureSpec c;
        ASSERT_TRUE(Creatures_ParseLine("dz | beast | cunning=0.5", c, &err, d)) << err;
        EXPECT_EQ(c.mind, normal.mind) << "difficulty " << d;
    }

    DifficultyTable u;
    ASSERT_TRUE(Difficulty_ParseTable("easy | react=0.4 cooldown=1.2", u, &err)) << err;
    EXPECT_FLOAT_EQ(u.t[3].react, 0.4f);
    EXPECT_FLOAT_EQ(u.t[3].cooldown, 1.2f);
    EXPECT_FLOAT_EQ(u.t[3].sight, 1.0f);
    EXPECT_FLOAT_EQ(u.t[1].react, DifficultyTable().t[1].react);

    if (Creature_All().empty()) FAIL() << "creatures.txt not found";
    EXPECT_FLOAT_EQ(Difficulty_Tune(3).react, 0.30f);
    EXPECT_FLOAT_EQ(Difficulty_Tune(3).sight, 1.0f);
    EXPECT_FLOAT_EQ(Difficulty_Tune(3).hearing, 1.0f);
    EXPECT_FLOAT_EQ(Difficulty_Tune(3).cooldown, 1.2f);
    EXPECT_FLOAT_EQ(Difficulty_Tune(1).cooldown, 1.0f);
}

TEST(Creatures, EliteOptOut) {
    CreatureSpec c; std::string err;
    // Parse test cases
    ASSERT_TRUE(Creatures_ParseLine("x | beast | aggro=territorial range=12", c, &err)) << err;
    EXPECT_TRUE(Creature_CanBeElite(&c));
    
    ASSERT_TRUE(Creatures_ParseLine("y | beast | aggro=passive", c, &err)) << err;
    EXPECT_FALSE(Creature_CanBeElite(&c));
    
    ASSERT_TRUE(Creatures_ParseLine("z | beast | aggro=predator elite=0", c, &err)) << err;
    EXPECT_FALSE(c.elite);
    EXPECT_FALSE(Creature_CanBeElite(&c));
    
    ASSERT_TRUE(Creatures_ParseLine("w | beast | aggro=predator nests=1", c, &err)) << err;
    EXPECT_FALSE(Creature_CanBeElite(&c));
    
    EXPECT_FALSE(Creature_CanBeElite(nullptr));
    
    ASSERT_TRUE(Creatures_ParseLine("x | beast | elite=maybe", c, &err)) << err;
    EXPECT_TRUE(c.elite);
    
    // Parse every non-empty non-# line from creatures.txt
    std::ifstream file("resources/data/creatures.txt");
    ASSERT_TRUE(file.is_open());
    std::string line;
    while (std::getline(file, line)) {
        if (line.empty() || line[0] == '#') continue;
        CreatureSpec spec;
        ASSERT_TRUE(Creatures_ParseLine(line, spec, &err)) << "Failed to parse line: " << line << " error: " << err;
        
        // Check specific species
        if (spec.id == "ruin_sentinel" || spec.id == "shade") {
            EXPECT_FALSE(spec.elite) << spec.id << " should have elite=0";
        } else if (spec.id == "thornback" || spec.id == "dusk_stalker" || 
                   spec.id == "cave_scavenger" || spec.id == "lost_miner" || spec.id == "mineral_ooze") {
            EXPECT_TRUE(Creature_CanBeElite(&spec)) << spec.id << " should be able to be elite";
        }
    }
    file.close();
}

TEST(Creatures, MindPlanBudgetCutsAndTheCursorMoves) { // (#3689)
    uint8_t eng[100] = {};
    int runs[100] = {};
    MindPlanIn in;
    in.count = 100;
    in.engaged = eng;
    in.perMindMs = 1.0;
    in.budgetMs = 2.0;
    for (int f = 0; f < 50; ++f) {
        MindPlanOut out;
        Mind_Plan(in, &out);
        ASSERT_EQ((int)out.order.size(), 2);
        ASSERT_EQ(out.nextCursor, (in.cursor + 2) % 100);
        for (int m : out.order) ++runs[m];
        in.cursor = out.nextCursor;
    }
    for (int m = 0; m < 100; ++m) EXPECT_EQ(runs[m], 1) << "mind " << m;
}

TEST(Creatures, MindPlanEngagedRunFirstAndAreCapped) { // (#3689)
    uint8_t eng[300] = {};
    for (int k = 0; k < 300; ++k) eng[k] = (k % 6 == 0) ? 1 : 0;
    MindPlanIn in;
    in.count = 300;
    in.engaged = eng;
    in.perMindMs = 0.01;
    in.budgetMs = 10.0; // cursor 0
    MindPlanOut out;
    Mind_Plan(in, &out);
    ASSERT_EQ((int)out.order.size(), 200); // kMaxActive
    for (int i = 0; i < 30; ++i) EXPECT_EQ(eng[out.order[i]], 1) << "entry " << i; // kMaxEngaged, all engaged
    int nEngaged = 0;
    for (int m : out.order) if (eng[m]) ++nEngaged;
    EXPECT_EQ(nEngaged, 30);
}

TEST(Creatures, MindPlanFewMindsAllDecideEveryFrame) { // (#3689)
    uint8_t eng[12] = {};
    MindPlanIn in;
    in.count = 12;
    in.engaged = eng;
    in.perMindMs = 0.05;
    in.budgetMs = 2.0; // cursor 0
    MindPlanOut out;
    Mind_Plan(in, &out);
    ASSERT_EQ((int)out.order.size(), 12);
    for (int i = 0; i < 12; ++i) EXPECT_EQ(out.order[i], i) << "entry " << i;
    EXPECT_EQ(out.nextCursor, 0);
}

TEST(Creatures, MindPlanOverBudgetStillRunsOneMind) { // (#4746) else the price is never measured again
    uint8_t eng[3] = {};
    int runs[3] = {};
    MindPlanIn in;
    in.count = 3;
    in.engaged = eng;
    in.perMindMs = 50.0;
    in.budgetMs = 2.0;
    for (int f = 0; f < 3; ++f) {
        MindPlanOut out;
        Mind_Plan(in, &out);
        ASSERT_EQ((int)out.order.size(), 1);
        ++runs[out.order[0]];
        in.cursor = out.nextCursor;
    }
    for (int m = 0; m < 3; ++m) EXPECT_EQ(runs[m], 1) << "mind " << m;
}

TEST(Creatures, MindPlanOneMindSharesTurnsFairly) { // (#5278) idle minds still decide, engaged ones split evenly
    uint8_t eng[6] = { 1, 0, 0, 0, 0, 1 };
    int runs[6] = {};
    MindPlanIn in;
    in.count = 6;
    in.engaged = eng;
    in.perMindMs = 50.0;
    for (int f = 0; f < 80; ++f) {
        MindPlanOut out;
        Mind_Plan(in, &out);
        ASSERT_EQ((int)out.order.size(), 1);
        ++runs[out.order[0]];
        in.cursor = out.nextCursor;
        in.engagedCursor = out.nextEngagedCursor;
        in.idleCredit = out.nextIdleCredit;
    }
    EXPECT_EQ(runs[0], 32);
    EXPECT_EQ(runs[5], 32);
    for (int m = 1; m < 5; ++m) EXPECT_EQ(runs[m], 4) << "mind " << m;
}

TEST(Creatures, MemoryKeyParse) {
    CreatureSpec c; std::string err;
    ASSERT_TRUE(Creatures_ParseLine("thornback | beast | aggro=territorial range=12 chase=30 angry=20 retreat=0.35 sight=1000 darksight=1 damage=8 reach=1.8 windup=0.5 cooldown=1.2 knock=6 memory=1", c, &err)) << err;
    EXPECT_TRUE(c.memory);
}
TEST(Creatures, TargetMemorySearchThenGiveUp) {
    CreatureSpec c; std::string err;
    ASSERT_TRUE(Creatures_ParseLine("thornback | beast | aggro=territorial range=12 chase=30 angry=20 retreat=0.35 sight=1000 darksight=1 damage=8 reach=1.8 windup=0.5 cooldown=1.2 knock=6 memory=1", c, &err)) << err;
    c.factionIdx = Factions().find(c.faction);
    BrainState s;
    BrainOut o = Step(s, c, 1.0, { Player(5.0) });
    EXPECT_TRUE(s.tmem.has); EXPECT_EQ(s.tmem.id, 7u);
    o = Step(s, c, 2.0, {}); // target gone: it searches the last seen place, not idle
    EXPECT_EQ(o.mood, Mood::Alert); EXPECT_TRUE(o.move);
    for (double t = 2.0 + 1.0 / 60.0; t < 24.0; t += 1.0 / 60.0) o = Step(s, c, t, {});
    EXPECT_EQ(o.mood, Mood::Idle); // search timeout: gives up
    EXPECT_FALSE(s.tmem.has);
}
#endif
