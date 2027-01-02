// Ranged launchers as data (#3291): see rangedweapons.h.
#include "rangedweapons.h"

#include "projectiles.h" // the shot kinds a launcher names (kind=, dry=)

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>

namespace {
std::string Trim(const std::string& s) {
    const size_t a = s.find_first_not_of(" \t\r\n"), b = s.find_last_not_of(" \t\r\n");
    return a == std::string::npos ? std::string() : s.substr(a, b - a + 1);
}
std::vector<std::string> Split(const std::string& s, char c) {
    std::vector<std::string> out;
    size_t start = 0;
    for (size_t i = 0; i <= s.size(); ++i)
        if (i == s.size() || s[i] == c) { out.push_back(Trim(s.substr(start, i - start))); start = i + 1; }
    return out;
}
// A number is the whole value: strtof/strtol leave `*end == 0`, so "1.5" is no int and "5..x" no range.
bool Num(const std::string& s, float& out) {
    char* end = nullptr;
    out = strtof(s.c_str(), &end);
    return end && end != s.c_str() && *end == 0;
}
bool Int(const std::string& s, int& out) {
    char* end = nullptr;
    const long v = strtol(s.c_str(), &end, 10);
    if (!end || end == s.c_str() || *end != 0) return false;
    out = (int)v;
    return true;
}
// One number, or `a..b` for the fields with a low and a high end (a lone number sets both ends).
bool Range(const std::string& s, float& lo, float& hi) {
    const size_t dots = s.find("..");
    if (dots == std::string::npos) return Num(s, lo) && (hi = lo, true);
    return Num(s.substr(0, dots), lo) && Num(s.substr(dots + 2), hi);
}
bool Flag(const std::string& s, bool& out) {
    if (s == "yes" || s == "1") { out = true; return true; }
    if (s == "no" || s == "0") { out = false; return true; }
    return false;
}
}

bool Launcher_Parse(const std::string& line, Launcher& out, std::string* error) {
    Launcher l;
    std::istringstream in(line);
    for (std::string tok; in >> tok;) {
        const size_t eq = tok.find('=');
        // The row's own id when it has one, else '?': the reason names the launcher the file's reader is on.
        auto fail = [&](const std::string& why) { if (error) *error = (l.id.empty() ? std::string("?") : l.id) + ": " + why; return false; };
        if (eq == std::string::npos) return fail("expected key=value, got '" + tok + "'");
        const std::string key = tok.substr(0, eq), val = tok.substr(eq + 1);
        float f = 0.0f, lo = 0.0f, hi = 0.0f;
        int n = 0;
        // Every number is >= 0 (elev= is the one field that may go below it: a turret's mount tilts down).
        const std::string bad = "bad value for '" + key + "': '" + val + "'";
        if (key == "id") { l.id = val; if (val.empty()) return fail("no id"); }
        else if (key == "class") {
            if (val == "thrown") l.cls = LauncherClass::Thrown;
            else if (val == "sling") l.cls = LauncherClass::Sling;
            else if (val == "bow") l.cls = LauncherClass::Bow;
            else if (val == "crossbow") l.cls = LauncherClass::Crossbow;
            else if (val == "firearm") l.cls = LauncherClass::Firearm;
            else if (val == "energy") l.cls = LauncherClass::Energy;
            else if (val == "turret") l.cls = LauncherClass::Turret;
            else if (val == "cast") l.cls = LauncherClass::Cast;
            else return fail("class is thrown|sling|bow|crossbow|firearm|energy|turret|cast, not '" + val + "'");
        }
        else if (key == "tier") { if (!Int(val, n)) return fail(bad); l.tier = n; }
        else if (key == "item") l.item = val;
        else if (key == "ammo") {
            l.ammo.clear();
            for (const std::string& a : Split(val, ',')) { if (a.empty()) return fail("ammo is a comma list of item ids, an entry is empty"); l.ammo.push_back(a); }
        }
        else if (key == "kind") l.kind = val;
        else if (key == "dry") l.dryKind = val;
        else if (key == "draw") { if (!Num(val, f) || f < 0.0f) return fail(bad); l.draw = f; }
        else if (key == "drawmin") { if (!Num(val, f) || f < 0.0f) return fail(bad); l.drawMin = f; }
        else if (key == "speed") { if (!Range(val, lo, hi) || lo < 0.0f || hi < 0.0f) return fail(bad); l.speedMin = lo; l.speedFull = hi; }
        else if (key == "holdmax") { if (!Num(val, f) || f < 0.0f) return fail(bad); l.holdMax = f; }
        else if (key == "spread") { if (!Range(val, lo, hi) || lo < 0.0f || hi < 0.0f) return fail(bad); l.spreadStill = lo; l.spreadMoving = hi; }
        else if (key == "bloom") { if (!Range(val, lo, hi) || lo < 0.0f || hi < 0.0f) return fail(bad); l.bloomShot = lo; l.bloomRecover = hi; }
        else if (key == "mag") { if (!Int(val, n)) return fail(bad); l.mag = n; }
        else if (key == "reload") { if (!Num(val, f) || f < 0.0f) return fail(bad); l.reload = f; }
        else if (key == "reloadkind") {
            if (val == "single") l.reloadKind = ReloadKind::Single;
            else if (val == "mag") l.reloadKind = ReloadKind::Mag;
            else if (val == "perround") l.reloadKind = ReloadKind::PerRound;
            else return fail("reloadkind is single|mag|perround, not '" + val + "'");
        }
        else if (key == "rate") { if (!Num(val, f) || f < 0.0f) return fail(bad); l.rate = f; }
        else if (key == "pellets") { if (!Int(val, n) || n < 1) return fail(bad); l.pellets = n; }
        else if (key == "heat") { if (!Num(val, f) || f < 0.0f) return fail(bad); l.heat = f; }
        else if (key == "cool") { if (!Num(val, f) || f < 0.0f) return fail(bad); l.cool = f; }
        else if (key == "overheat") { if (!Num(val, f) || f < 0.0f) return fail(bad); l.overheat = f; }
        else if (key == "power") { if (!Num(val, f) || f < 0.0f) return fail(bad); l.power = f; }
        else if (key == "stamina") { if (!Num(val, f) || f < 0.0f) return fail(bad); l.stamina = f; }
        else if (key == "damage") { if (!Num(val, f) || f < 0.0f) return fail(bad); l.damage = f; }
        else if (key == "type") {
            bool known = false;
            for (int t = 0; t < (int)DamageType::Count; ++t)
                if (val == DamageType_Name((DamageType)t)) { l.type = (DamageType)t; l.hasType = true; known = true; }
            if (!known) return fail("type is blunt|slash|pierce|heat|cold|energy, not '" + val + "'");
        }
        else if (key == "pierce") { if (!Int(val, n)) return fail(bad); l.pierce = n; }
        else if (key == "armourpen") { if (!Num(val, f) || f < 0.0f || f > 1.0f) return fail(bad); l.armourPen = f; }
        else if (key == "parry") {
            if (val == "yes") l.parry = ParryRule::Yes;
            else if (val == "no") l.parry = ParryRule::No;
            else if (val == "deflect") l.parry = ParryRule::Deflect;
            else return fail("parry is yes|no|deflect, not '" + val + "'");
        }
        else if (key == "block") { if (!Num(val, f) || f < 0.0f) return fail(bad); l.block = f; }
        else if (key == "noise") { if (!Num(val, f) || f < 0.0f) return fail(bad); l.noise = f; }
        else if (key == "noisereload") { if (!Num(val, f) || f < 0.0f) return fail(bad); l.noiseReload = f; }
        else if (key == "flash") { if (!Num(val, f) || f < 0.0f) return fail(bad); l.flash = f; }
        else if (key == "tell") {
            l.tells.clear();
            for (const std::string& t : Split(val, ',')) {
                const size_t colon = t.find(':');
                if (colon == std::string::npos) return fail("tell is kind:id, not '" + t + "'");
                const std::string kind = Trim(t.substr(0, colon)), id = Trim(t.substr(colon + 1));
                if ((kind != "draw" && kind != "aim" && kind != "reload") || id.empty()) return fail("tell is draw|aim|reload:id, not '" + t + "'");
                l.tells.push_back({ kind, id });
            }
        }
        else if (key == "recover") l.recover = val;
        else if (key == "traverse") { if (!Num(val, f) || f < 0.0f) return fail(bad); l.traverse = f; }
        else if (key == "elev") { if (!Range(val, lo, hi)) return fail(bad); l.elevMin = lo; l.elevMax = hi; }
        else if (key == "sensor") { if (!Num(val, f) || f < 0.0f) return fail(bad); l.sensor = f; }
        else if (key == "zoom") { if (!Num(val, f) || f <= 0.0f) return fail("zoom is a view scale > 0, not '" + val + "'"); l.zoom = f; }
        else if (key == "aimrmb") { if (!Flag(val, l.aimRmb)) return fail("aimrmb is yes or no, not '" + val + "'"); }
        else if (key == "noammo") { l.noAmmo = val; std::replace(l.noAmmo.begin(), l.noAmmo.end(), '_', ' '); }
        else if (key == "shotdamage") { if (!Num(val, f) || f < 0.0f) return fail(bad); l.shotDamage = f; }
        else if (key == "range") { if (!Range(val, lo, hi) || lo < 0.0f || hi < 0.0f) return fail(bad); l.rangeMin = lo; l.rangeMax = hi; }
        else if (key == "windup") { if (!Num(val, f) || f < 0.0f) return fail(bad); l.windUp = f; }
        else return fail("unknown key '" + key + "'");
    }
    if (l.id.empty()) { if (error) *error = "? : no id"; return false; }
    out = l;
    return true;
}

const std::vector<Launcher>& Launchers() {
    static std::vector<Launcher> all;
    static bool loaded = false;
    if (loaded) return all;
    loaded = true;
    std::ifstream f("resources/data/ranged_weapons.txt");
    std::string line;
    while (f && std::getline(f, line)) {
        const std::string t = Trim(line);
        if (t.empty() || t[0] == '#') continue;
        Launcher l; std::string err;
        if (!Launcher_Parse(t, l, &err)) { fprintf(stderr, "ranged_weapons.txt: %s\n", err.c_str()); continue; }
        bool dup = false;
        for (const Launcher& o : all) if (o.id == l.id) dup = true;
        if (dup) { fprintf(stderr, "ranged_weapons.txt: %s: the id is used twice\n", l.id.c_str()); continue; }
        ProjKind k{};
        if (!l.kind.empty() && !Proj_KindNamed(l.kind, k)) { fprintf(stderr, "ranged_weapons.txt: %s: kind '%s' is no shot kind\n", l.id.c_str(), l.kind.c_str()); continue; }
        if (!l.dryKind.empty() && !Proj_KindNamed(l.dryKind, k)) { fprintf(stderr, "ranged_weapons.txt: %s: dry '%s' is no shot kind\n", l.id.c_str(), l.dryKind.c_str()); continue; }
        all.push_back(l);
    }
    return all;
}

const Launcher* Launcher_Find(const std::string& id) {
    for (const Launcher& l : Launchers()) if (l.id == id) return &l;
    return nullptr;
}

const Launcher* Launcher_ForItem(const std::string& item) {
    if (item.empty()) return nullptr;
    for (const Launcher& l : Launchers()) if (!l.item.empty() && l.item == item) return &l;
    return nullptr;
}

float Launcher_Speed(const Launcher& l, float rowSpeed, float draw01) {
    if (l.speedFull <= 0.0f) return rowSpeed;
    const float lo = l.speedMin > 0.0f ? l.speedMin : rowSpeed;
    const float d = std::clamp(draw01, 0.0f, 1.0f);
    return lo + (l.speedFull - lo) * d;
}

float Launcher_DamageShare(const Launcher& l, float draw01) {
    if (l.draw <= 0.0f) return 1.0f;
    const float d = std::clamp(draw01, 0.0f, 1.0f);
    return l.drawMin + (1.0f - l.drawMin) * d;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(RangedWeapons, TheParserAcceptsEveryField) {
    Launcher l;
    std::string err;
    const std::string row = "id=t class=firearm tier=3 item=x ammo=a,b kind=stone dry=dart draw=1.5 drawmin=0.25 speed=100..300 holdmax=2 spread=1..4 bloom=0.5..2 mag=6 reload=7 reloadkind=perround rate=0.9 pellets=8 heat=2 cool=1 overheat=3 power=5 stamina=11 damage=1.5 type=pierce pierce=2 armourpen=0.4 parry=deflect block=0.5 noise=4 noisereload=1 flash=2 tell=draw:p1,reload:s2 recover=arrow_iron traverse=90 elev=-10..60 sensor=30 zoom=0.8 aimrmb=yes noammo=No_ammo shotdamage=3 range=2..9 windup=0.7";
    
    EXPECT_TRUE(Launcher_Parse(row, l, &err)) << err;
    EXPECT_EQ(l.id, "t");
    EXPECT_EQ(l.cls, LauncherClass::Firearm);
    EXPECT_EQ(l.tier, 3);
    EXPECT_EQ(l.item, "x");
    ASSERT_EQ(l.ammo.size(), 2u);
    EXPECT_EQ(l.ammo[0], "a");
    EXPECT_EQ(l.ammo[1], "b");
    EXPECT_EQ(l.kind, "stone");
    EXPECT_EQ(l.dryKind, "dart");
    EXPECT_FLOAT_EQ(l.draw, 1.5f);
    EXPECT_FLOAT_EQ(l.drawMin, 0.25f);
    EXPECT_FLOAT_EQ(l.speedMin, 100.0f);
    EXPECT_FLOAT_EQ(l.speedFull, 300.0f);
    EXPECT_FLOAT_EQ(l.holdMax, 2.0f);
    EXPECT_FLOAT_EQ(l.spreadStill, 1.0f);
    EXPECT_FLOAT_EQ(l.spreadMoving, 4.0f);
    EXPECT_FLOAT_EQ(l.bloomShot, 0.5f);
    EXPECT_FLOAT_EQ(l.bloomRecover, 2.0f);
    EXPECT_EQ(l.mag, 6);
    EXPECT_FLOAT_EQ(l.reload, 7.0f);
    EXPECT_EQ(l.reloadKind, ReloadKind::PerRound);
    EXPECT_FLOAT_EQ(l.rate, 0.9f);
    EXPECT_EQ(l.pellets, 8);
    EXPECT_FLOAT_EQ(l.heat, 2.0f);
    EXPECT_FLOAT_EQ(l.cool, 1.0f);
    EXPECT_FLOAT_EQ(l.overheat, 3.0f);
    EXPECT_FLOAT_EQ(l.power, 5.0f);
    EXPECT_FLOAT_EQ(l.stamina, 11.0f);
    EXPECT_FLOAT_EQ(l.damage, 1.5f);
    EXPECT_TRUE(l.hasType);
    EXPECT_EQ(l.type, DamageType::Pierce);
    EXPECT_EQ(l.pierce, 2);
    EXPECT_FLOAT_EQ(l.armourPen, 0.4f);
    EXPECT_EQ(l.parry, ParryRule::Deflect);
    EXPECT_FLOAT_EQ(l.block, 0.5f);
    EXPECT_FLOAT_EQ(l.noise, 4.0f);
    EXPECT_FLOAT_EQ(l.noiseReload, 1.0f);
    EXPECT_FLOAT_EQ(l.flash, 2.0f);
    ASSERT_EQ(l.tells.size(), 2u);
    EXPECT_EQ(l.tells[0].first, "draw");
    EXPECT_EQ(l.tells[0].second, "p1");
    EXPECT_EQ(l.tells[1].first, "reload");
    EXPECT_EQ(l.tells[1].second, "s2");
    EXPECT_EQ(l.recover, "arrow_iron");
    EXPECT_FLOAT_EQ(l.traverse, 90.0f);
    EXPECT_FLOAT_EQ(l.elevMin, -10.0f);
    EXPECT_FLOAT_EQ(l.elevMax, 60.0f);
    EXPECT_FLOAT_EQ(l.sensor, 30.0f);
    EXPECT_FLOAT_EQ(l.zoom, 0.8f);
    EXPECT_TRUE(l.aimRmb);
    EXPECT_EQ(l.noAmmo, "No ammo");
    EXPECT_FLOAT_EQ(l.shotDamage, 3.0f);
    EXPECT_FLOAT_EQ(l.rangeMin, 2.0f);
    EXPECT_FLOAT_EQ(l.rangeMax, 9.0f);
    EXPECT_FLOAT_EQ(l.windUp, 0.7f);
    
    // Test single value for speed sets both min and full
    Launcher l2;
    EXPECT_TRUE(Launcher_Parse("id=s class=bow speed=45", l2, &err)) << err;
    EXPECT_FLOAT_EQ(l2.speedMin, 45.0f);
    EXPECT_FLOAT_EQ(l2.speedFull, 45.0f);
    
    // Test single value for spread sets both still and moving
    Launcher l3;
    EXPECT_TRUE(Launcher_Parse("id=s spread=2", l3, &err)) << err;
    EXPECT_FLOAT_EQ(l3.spreadStill, 2.0f);
    EXPECT_FLOAT_EQ(l3.spreadMoving, 2.0f);
}

TEST(RangedWeapons, TheParserRejectsBadInput) {
    Launcher l;
    std::string err;
    
    // Missing id
    EXPECT_FALSE(Launcher_Parse("class=bow", l, &err));
    EXPECT_FALSE(err.empty());
    
    // Invalid class
    EXPECT_FALSE(Launcher_Parse("id=a class=laser", l, &err));
    EXPECT_FALSE(err.empty());
    
    // Unknown key
    EXPECT_FALSE(Launcher_Parse("id=a bogus=1", l, &err));
    EXPECT_FALSE(err.empty());
    
    // Invalid draw (not a number)
    EXPECT_FALSE(Launcher_Parse("id=a draw=abc", l, &err));
    EXPECT_FALSE(err.empty());
    
    // Invalid draw (negative)
    EXPECT_FALSE(Launcher_Parse("id=a draw=-1", l, &err));
    EXPECT_FALSE(err.empty());
    
    // Invalid pellets (zero)
    EXPECT_FALSE(Launcher_Parse("id=a pellets=0", l, &err));
    EXPECT_FALSE(err.empty());
    
    // Invalid speed range
    EXPECT_FALSE(Launcher_Parse("id=a speed=5..x", l, &err));
    EXPECT_FALSE(err.empty());
    
    // Invalid tell (missing id)
    EXPECT_FALSE(Launcher_Parse("id=a tell=draw:", l, &err));
    EXPECT_FALSE(err.empty());
    
    // Invalid tell (unknown kind)
    EXPECT_FALSE(Launcher_Parse("id=a tell=wave:p", l, &err));
    EXPECT_FALSE(err.empty());
    
    // Invalid parry
    EXPECT_FALSE(Launcher_Parse("id=a parry=maybe", l, &err));
    EXPECT_FALSE(err.empty());
    
    // Invalid ammo (empty entry)
    EXPECT_FALSE(Launcher_Parse("id=a ammo=a,,b", l, &err));
    EXPECT_FALSE(err.empty());
    
    // Missing key=value
    EXPECT_FALSE(Launcher_Parse("id=a nokeyvalue", l, &err));
    EXPECT_FALSE(err.empty());
    
    // Invalid type
    EXPECT_FALSE(Launcher_Parse("id=a type=plasma", l, &err));
    EXPECT_FALSE(err.empty());
    
    // Invalid zoom (zero)
    EXPECT_FALSE(Launcher_Parse("id=a zoom=0", l, &err));
    EXPECT_FALSE(err.empty());
    
    // Invalid mag (not an integer)
    EXPECT_FALSE(Launcher_Parse("id=a mag=1.5", l, &err));
    EXPECT_FALSE(err.empty());
    
    // Invalid range (negative)
    EXPECT_FALSE(Launcher_Parse("id=a range=-1..4", l, &err));
    EXPECT_FALSE(err.empty());
}

TEST(RangedWeapons, TheShippedTableLoadsAndItsKindsResolve) {
    const auto& launchers = Launchers();
    EXPECT_EQ(launchers.size(), 7u);

    // Check that all seven ids are found. menace_test_gun is test-only:
    // it is used only by the creatures/menace scenario, no player holds it.
    EXPECT_NE(Launcher_Find("throw_stone"), nullptr);
    EXPECT_NE(Launcher_Find("throw_spear"), nullptr);
    EXPECT_NE(Launcher_Find("sling"), nullptr);
    EXPECT_NE(Launcher_Find("bow"), nullptr);
    EXPECT_NE(Launcher_Find("sentinel_dart"), nullptr);
    EXPECT_NE(Launcher_Find("scav_stone"), nullptr);
    EXPECT_NE(Launcher_Find("menace_test_gun"), nullptr);
    
    // Check item lookups
    EXPECT_NE(Launcher_ForItem("weapon_bow"), nullptr);
    EXPECT_EQ(Launcher_ForItem("weapon_bow")->id, "bow");
    EXPECT_NE(Launcher_ForItem("throwing_stone"), nullptr);
    EXPECT_EQ(Launcher_ForItem("throwing_stone")->id, "throw_stone");
    EXPECT_NE(Launcher_ForItem("weapon_spear"), nullptr);
    EXPECT_EQ(Launcher_ForItem("weapon_spear")->id, "throw_spear");
    EXPECT_NE(Launcher_ForItem("weapon_sling"), nullptr);
    EXPECT_EQ(Launcher_ForItem("weapon_sling")->id, "sling");
    
    // Check that unknown items return nullptr
    EXPECT_EQ(Launcher_ForItem("nothing"), nullptr);
    EXPECT_EQ(Launcher_ForItem(""), nullptr);
    
    // Check that all non-empty kinds resolve
    for (const auto& launcher : launchers) {
        if (!launcher.kind.empty()) {
            ProjKind kind{};
            EXPECT_TRUE(Proj_KindNamed(launcher.kind, kind)) << "Launcher " << launcher.id << " kind " << launcher.kind << " does not resolve";
        }
        if (!launcher.dryKind.empty()) {
            ProjKind kind{};
            EXPECT_TRUE(Proj_KindNamed(launcher.dryKind, kind)) << "Launcher " << launcher.id << " dryKind " << launcher.dryKind << " does not resolve";
        }
    }
    
    // Check that the bow's dryKind resolves
    const Launcher* bow = Launcher_Find("bow");
    ASSERT_NE(bow, nullptr);
    EXPECT_FALSE(bow->dryKind.empty());
    ProjKind kind{};
    EXPECT_TRUE(Proj_KindNamed(bow->dryKind, kind));
}

TEST(RangedWeapons, TheRowsMatchTheOldHardCodedValues) {
    // The literals are the old constants of src/space/ranged.cpp: the rows must still say them.
    const float kOldBowDraw = 0.8f, kOldBowFullSpeed = 60.0f, kOldBowQuickDamage = 0.5f, kOldBowZoom = 0.7f,
                 kOldSpearDamageScale = 1.25f, kOldCooldown = 0.6f, kOldStaminaCost = 8.0f;

    const Launcher* bow = Launcher_Find("bow");
    ASSERT_NE(bow, nullptr);
    EXPECT_FLOAT_EQ(bow->draw, kOldBowDraw);
    EXPECT_FLOAT_EQ(bow->speedFull, kOldBowFullSpeed);
    EXPECT_FLOAT_EQ(bow->drawMin, kOldBowQuickDamage);
    EXPECT_FLOAT_EQ(bow->zoom, kOldBowZoom);
    ASSERT_EQ(bow->ammo.size(), 3u);
    EXPECT_EQ(bow->ammo[0], "arrow_iron");
    EXPECT_EQ(bow->ammo[1], "arrow_bronze");
    EXPECT_EQ(bow->ammo[2], "arrow_flint");
    EXPECT_EQ(bow->kind, "");
    EXPECT_EQ(bow->dryKind, "arrow_flint");
    EXPECT_EQ(bow->noAmmo, "No arrows");
    EXPECT_TRUE(bow->aimRmb);
    EXPECT_EQ(bow->tier, 1);
    // Every arrow kind and draw 0..1: the speed ramps speedMin..speedFull, the damage drawMin..1.
    for (const std::string& arrowId : bow->ammo) {
        ProjKind kind{};
        ASSERT_TRUE(Proj_KindNamed(arrowId, kind)) << arrowId;
        const float rowSpeed = Proj_Kind(kind).speed;
        for (float d : { 0.0f, 0.25f, 0.5f, 1.0f }) {
            EXPECT_FLOAT_EQ(Launcher_Speed(*bow, rowSpeed, d), rowSpeed + (kOldBowFullSpeed - rowSpeed) * d) << arrowId << " draw " << d;
            EXPECT_FLOAT_EQ(Launcher_DamageShare(*bow, d), kOldBowQuickDamage + (1.0f - kOldBowQuickDamage) * d) << arrowId << " draw " << d;
        }
    }

    const Launcher* sling = Launcher_Find("sling");
    ASSERT_NE(sling, nullptr);
    ASSERT_EQ(sling->ammo.size(), 3u);
    EXPECT_EQ(sling->ammo[0], "throwing_stone");
    EXPECT_EQ(sling->ammo[1], "stone");
    EXPECT_EQ(sling->ammo[2], "gravel");
    EXPECT_EQ(sling->kind, "sling_stone");
    EXPECT_EQ(sling->noAmmo, "Nothing to sling: carry stones or gravel");
    EXPECT_TRUE(sling->aimRmb);

    const Launcher* stone = Launcher_Find("throw_stone");
    ASSERT_NE(stone, nullptr);
    ASSERT_EQ(stone->ammo.size(), 1u);
    EXPECT_EQ(stone->ammo[0], "self");
    EXPECT_EQ(stone->kind, "thrown_stone");
    EXPECT_TRUE(stone->aimRmb);
    const Launcher* spear = Launcher_Find("throw_spear");
    ASSERT_NE(spear, nullptr);
    ASSERT_EQ(spear->ammo.size(), 1u);
    EXPECT_EQ(spear->ammo[0], "self");
    EXPECT_EQ(spear->kind, "thrown_spear");
    EXPECT_FLOAT_EQ(spear->damage, kOldSpearDamageScale);
    EXPECT_FALSE(spear->aimRmb);

    // The four player launchers: the old cooldown and stamina cost.
    for (const std::string& id : { std::string("bow"), std::string("sling"), std::string("throw_stone"), std::string("throw_spear") }) {
        const Launcher* l = Launcher_Find(id);
        ASSERT_NE(l, nullptr) << id;
        EXPECT_FLOAT_EQ(l->rate, kOldCooldown) << id;
        EXPECT_FLOAT_EQ(l->stamina, kOldStaminaCost) << id;
        if (l->cls != LauncherClass::Bow) {
            EXPECT_FLOAT_EQ(Launcher_Speed(*l, 17.0f, 1.0f), 17.0f) << id;
            EXPECT_FLOAT_EQ(Launcher_DamageShare(*l, 1.0f), 1.0f) << id;
        }
    }

    const Launcher* dart = Launcher_Find("sentinel_dart");
    ASSERT_NE(dart, nullptr);
    EXPECT_EQ(dart->cls, LauncherClass::Turret);
    EXPECT_EQ(dart->kind, "dart");
    EXPECT_FLOAT_EQ(dart->shotDamage, 7.0f);
    EXPECT_FLOAT_EQ(dart->speedFull, 28.0f);
    EXPECT_FLOAT_EQ(dart->rangeMin, 0.0f);
    EXPECT_FLOAT_EQ(dart->rangeMax, 22.0f);
    EXPECT_FLOAT_EQ(dart->windUp, 1.2f);
    EXPECT_FLOAT_EQ(dart->rate, 2.5f);
    const Launcher* scav = Launcher_Find("scav_stone");
    ASSERT_NE(scav, nullptr);
    EXPECT_EQ(scav->cls, LauncherClass::Thrown);
    EXPECT_EQ(scav->kind, "stone");
    EXPECT_FLOAT_EQ(scav->shotDamage, 6.0f);
    EXPECT_FLOAT_EQ(scav->speedFull, 16.0f);
    EXPECT_FLOAT_EQ(scav->rangeMin, 5.0f);
    EXPECT_FLOAT_EQ(scav->rangeMax, 14.0f);
    EXPECT_FLOAT_EQ(scav->windUp, 0.6f);
    EXPECT_FLOAT_EQ(scav->rate, 2.8f);
}

#endif
