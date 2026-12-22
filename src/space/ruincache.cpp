#include "ruincache.h"
#include "buildtool.h"
#include "cacheopeners.h"
#include "gearloot.h"
#include "inventory.h"
#include "worldtypes.h"
#include "research.h"
#include "magic.h"
#include "tome.h"
#include "survival.h"
#include "uipalette.h"
#include "voxel.h"

#include <raylib.h>
#include <algorithm>
#include <cmath>

namespace {
std::vector<std::string> shown;   // the result lines on screen
CacheKind shownKind = CacheKind::Small;
double shownAt = -100.0;          // GetTime() when they were shown
constexpr double kShowSeconds = 7.0;
float hold = -1.0f;               // the hold ring's progress, <0 none
double holdAt = -100.0;           // when it was last set: a hold not kept up (E let go, looked away) stops drawing

uint64_t Mix(uint64_t x) {
    x ^= x >> 33; x *= 0xff51afd7ed558ccdull; x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ull; x ^= x >> 33;
    return x;
}
// The opener's own lock or item is there.
bool Has(const CacheOpener& o, const Planetoid& body, const Plot& plot, int part, const Inventory& inv) {
    if (o.kind == OpenerKind::Power) return CacheOpener_Charge(body, plot, part) >= 1.0f;
    return inv.count(o.item) >= (o.kind == OpenerKind::Part ? CacheOpener_Count(o, plot.parts[part]) : 1);
}
std::vector<const CacheOpener*> AlsoHere() { // the other routes' openers this world has
    std::vector<const CacheOpener*> out;
    for (const CacheOpener* o : CacheOpeners_Also()) if (!o->magic || Magic_Enabled()) out.push_back(o);
    return out;
}
} // namespace

const CacheOpener* CacheOpenerUsable(const Planetoid& body, const Plot& plot, int part, const Inventory& inv) {
    if (part < 0 || part >= (int)plot.parts.size()) return nullptr;
    const CacheOpener* own = CacheOpenerOf(plot.parts[part]);
    if (own && Has(*own, body, plot, part, inv)) return own;
    for (const CacheOpener* o : AlsoHere()) if (Has(*o, body, plot, part, inv)) return o;
    return nullptr;
}

const char* CacheKindName(CacheKind k) {
    switch (k) {
    case CacheKind::Vault: return "sealed vault";
    case CacheKind::DeepVault: return "deep vault";
    default: return "sealed cache";
    }
}

std::string CacheMissing(const Planetoid& body, const Plot& plot, int part, const Inventory& inv) {
    if (part < 0 || part >= (int)plot.parts.size()) return "";
    if (CacheOpenerUsable(body, plot, part, inv)) return "";
    const CacheOpener* o = CacheOpenerOf(plot.parts[part]);
    if (!o) return "Sealed: nothing opens it"; // an empty or broken cache_openers.txt (logged at load)
    std::string need;
    if (o->kind == OpenerKind::Power) {
        const float charge = CacheOpener_Charge(body, plot, part);
        need = charge > 0.0f ? TextFormat("Charging %d%%: ", (int)(charge * 100.0f)) : "Sealed: its lock ";
    } else need = "Sealed: it ";
    need += CacheOpener_NeedText(*o, CacheOpener_Count(*o, plot.parts[part]));
    for (const CacheOpener* a : AlsoHere())
        if (a != o) need += "; or " + CacheOpener_NeedText(*a, CacheOpener_Count(*a, plot.parts[part])).substr(6); // (without its "needs ")
    return need;
}

std::string CacheReadyText(const Planetoid& body, const Plot& plot, int part, const Inventory& inv) {
    const CacheOpener* use = CacheOpenerUsable(body, plot, part, inv);
    std::string text = "hold E to open it";
    if (!use || use->kind != OpenerKind::Part) return text;
    const CacheOpener* own = CacheOpenerOf(plot.parts[part]);
    if (own && own->kind == OpenerKind::Power)
        if (const float charge = CacheOpener_Charge(body, plot, part); charge > 0.0f) text = TextFormat("Charging %d%%: hold E to open it now", (int)(charge * 100.0f));
    const ItemDef* d = itemDB.find(use->item);
    const int n = CacheOpener_Count(*use, plot.parts[part]);
    return text + " (uses up: " + (n > 1 ? std::to_string(n) + " x " : "") + (d ? d->name : use->item) + ")";
}

uint64_t CacheId(const Planetoid& body, const Plot& plot, const Part& p) {
    // Where the cache's origin cell is on its body, to 0.5 m: ruins are built from the seed in the same place everywhere.
    const Vector3 at = plot.toBody({ (p.origin.x + 0.5f) * kCellSize, (p.origin.y + 0.5f) * kCellSize, (p.origin.z + 0.5f) * kCellSize });
    const PlanetField* pf = dynamic_cast<const PlanetField*>(body.field.get());
    const uint64_t seed = pf ? (uint64_t)pf->foliageSeed : 0;
    uint64_t h = Mix(seed ^ 0xCAC4E5ull);
    for (float v : { at.x, at.y, at.z }) h = Mix(h ^ (uint64_t)(int64_t)lroundf(v * 2.0f));
    return h;
}

CacheTeam CacheTeamOf(int team) {
    CacheTeam t;
    const ResearchState& rs = Research_Team(team);
    t.researched.assign(rs.done.begin(), rs.done.end());
    for (const std::string& id : rs.done)
        if (const ResearchNode* n = Research_Find(id)) t.tier = std::max(t.tier, n->tier);
    // (#2072) The ladder tier: the host's book (a dedicated server's teams have their own books: a known gap, their research
    // tier stands in from tier 3).
    t.tier = std::max(t.tier, QuestBook_Tier());
    for (const ResearchNode& n : Research_Nodes())
        if (Research_CanStart(rs, n)) t.frontier.push_back({ n.id, n.name, n.tier, n.units, n.core });
    t.alts.assign(Caches_TeamAlts(team).begin(), Caches_TeamAlts(team).end());
    // (#2405) Tome pages: only with magic on. One it could be given now is not owned, and its pages and research are done
    // (as Tome_CanUnlock asks, less the aspects: a found page costs none); the late burden pages are never found.
    t.magic = Magic_Enabled();
    if (t.magic) {
        const TomeState& tome = Tome_Team(team);
        for (const TomePage& pg : Tome_Pages()) {
            bool ok = !tome.Has(pg.id) && pg.minBurden <= 0.0f;
            for (const std::string& n : pg.needs) ok = ok && tome.Has(n);
            for (const std::string& n : pg.research) ok = ok && rs.Done(n);
            if (ok) t.pagesOpen.push_back(pg.id);
        }
    }
    return t;
}

bool Cache_Open(Planetoid& body, Plot& plot, int part, Inventory& inv, int team, std::vector<CacheRoll>& rolls,
                std::vector<std::pair<std::string, int>>& overflow, std::vector<PartEdit>* edits, std::string* why,
                CacheGear* gear, std::vector<CacheGear>* others) {
    auto no = [&](const std::string& w) { if (why) *why = w; return false; };
    if (part < 0 || part >= (int)plot.parts.size() || plot.parts[part].type != PartType::RuinCache) return no("");
    const Part p = plot.parts[part];
    if (CacheOpened(p)) return no("Opened already: empty");
    const CacheKind kind = CacheKindOf(p);
    const std::string missing = CacheMissing(body, plot, part, inv);
    if (!missing.empty()) return no(missing);
    if (const CacheOpener* o = CacheOpenerUsable(body, plot, part, inv)) { // a tool is kept
        if (o->kind == OpenerKind::Power) CacheOpener_Spend(body, plot, part); // the lock's charge, emptied
        else if (o->kind == OpenerKind::Part) {
            const int n = CacheOpener_Count(*o, p);
            inv.remove(o->item, n);
            if (!o->leaves.empty())
                if (const double left = inv.addAmount(o->leaves, n); left > 0.0) overflow.push_back({ o->leaves, (int)ceil(left) });
        }
    }
    const PlanetField* pf = dynamic_cast<const PlanetField*>(body.field.get());
    // (#1468) The band is the cache's depth under the ground over it: a mineshaft's or a vault's cache in the middle or
    // the deep band rolls that band's rewards; surface ruins and shallow sites roll as before.
    int band = 0;
    if (pf) {
        const Vector3 at = plot.toBody({ (p.origin.x + 0.5f) * kCellSize, (p.origin.y + 0.5f) * kCellSize, (p.origin.z + 0.5f) * kCellSize });
        const float r = Vector3Length(at);
        if (r > 1.0f) band = Caches_BandAtDepth(pf->radius + pf->elevation(Vector3Scale(at, 1.0f / r)) - r);
    }
    rolls = Caches_Roll(pf ? (uint64_t)pf->foliageSeed : 0, CacheId(body, plot, p), kind, band, CacheTeamOf(team));
    // (#3352) one gear drop each for the opener and (#3421) the players near: the kind names the source, the opening
    // team's tier lifts it in the deep band
    const std::string source = kind == CacheKind::Small ? "cache_small" : kind == CacheKind::Vault ? "cache_vault" : "cache_deep_vault";
    const int tier = CacheTeamOf(team).tier + (band >= 2 ? 1 : 0);
    const std::string key = "cache:" + std::to_string(CacheId(body, plot, p));
    auto rollFor = [&](CacheGear& g) {
        const GearDrop d = GearLoot_Roll(source, tier, pf ? (uint64_t)pf->foliageSeed : 0, key, g.player,
                                         LootOdds{ g.combatLevel, worldDifficulty });
        if (!d.cls.empty()) {
            InvSlot s;
            s.id = d.cls;
            s.centi = 100; // one unit
            s.data = d.data;
            g.found.push_back(s);
        }
        return d;
    };
    if (gear) {
        const GearDrop d = rollFor(*gear);
        if (!d.cls.empty()) {
            CacheRoll g;
            g.kind = CacheReward::Gear;
            g.text = GearLoot_Text(d);
            rolls.push_back(g);
        }
    }
    if (others)
        for (CacheGear& g : *others) rollFor(g);
    for (const CacheRoll& r : rolls) {
        if (r.kind != CacheReward::Parts) continue; // blueprints: with the team-library slice; alts and boosts: ApplyTeam
        for (const auto& [item, n] : r.items) {
            const double left = inv.addAmount(item, n);
            if (left > 0.0) overflow.push_back({ item, (int)ceil(left) });
        }
    }
    Caches_ApplyTeam(team, rolls);
    Part q = p;
    q.material = (uint8_t)(p.material | kCacheOpened);
    plot.remove(part);
    if (edits) edits->push_back({ true, part, {} });
    const int at = plot.place(q);
    if (edits) edits->push_back({ false, at, q });
    return true;
}

void RuinCache_ShowResult(CacheKind kind, const std::vector<std::string>& lines) { shown = lines; shownKind = kind; shownAt = GetTime(); }
void RuinCache_SetHold(float progress) { hold = progress; holdAt = GetTime(); }
const std::vector<std::string>& RuinCache_LastResult() { return shown; }
// A joined client's result comes from the host as chat lines: "Opened the <kind>:", then "  <reward>" for each.
static double hostResultAt = -1.0;
bool RuinCache_TakeHostLine(const std::string& text) {
    static const std::string kHead = "Opened the ";
    if (text.size() > kHead.size() + 1 && text.rfind(kHead, 0) == 0 && text.back() == ':') {
        const std::string name = text.substr(kHead.size(), text.size() - kHead.size() - 1);
        for (CacheKind k : { CacheKind::Small, CacheKind::Vault, CacheKind::DeepVault })
            if (name == CacheKindName(k)) { RuinCache_ShowResult(k, {}); hostResultAt = GetTime(); return true; }
        return false;
    }
    if (hostResultAt >= 0.0 && GetTime() - hostResultAt < 5.0 && text.size() > 2 && text.rfind("  ", 0) == 0) { // its rewards follow at once
        shown.push_back(text.substr(2));
        shownAt = GetTime();
        return true;
    }
    return false;
}

void RuinCache_DrawHUD() {
    const int sw = GetScreenWidth(), sh = GetScreenHeight();
    if (hold >= 0.0f && GetTime() - holdAt < 0.2) { // the hold ring round the crosshair
        const Vector2 c{ sw * 0.5f, sh * 0.5f };
        DrawRing(c, 22.0f, 27.0f, 0.0f, 360.0f, 48, Fade(BLACK, 0.45f));
        DrawRing(c, 22.0f, 27.0f, -90.0f, -90.0f + 360.0f * std::min(hold, 1.0f), 48, Ui().warn);
    }
    const double age = GetTime() - shownAt;
    if (shown.empty() || age > kShowSeconds) return;
    const float a = (float)std::min(1.0, (kShowSeconds - age) / 0.8); // fades out over its last 0.8 s
    const int fs = 20, pad = 14, lh = fs + 8;
    std::string title = std::string("Opened the ") + CacheKindName(shownKind);
    int w = MeasureText(title.c_str(), fs + 4);
    for (const std::string& l : shown) w = std::max(w, MeasureText(l.c_str(), fs));
    const int h = pad * 2 + (fs + 12) + lh * (int)shown.size();
    const int x = (sw - w) / 2 - pad, y = (int)(sh * 0.30f);
    DrawRectangle(x, y, w + pad * 2, h, Fade(BLACK, 0.70f * a));
    DrawRectangleLines(x, y, w + pad * 2, h, Fade(Ui().warn, a));
    DrawText(title.c_str(), x + pad, y + pad, fs + 4, Fade(Ui().warn, a));
    for (size_t i = 0; i < shown.size(); ++i)
        DrawText(shown[i].c_str(), x + pad, y + pad + fs + 12 + lh * (int)i, fs, Fade(RAYWHITE, a));
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

// (#3669) A charged lock is used before a held jar; the jar's count follows the cache's kind; the key opens too.
TEST(RuinCacheOpeners, LockBeforeJarAndTheCostByKind) {
    ASSERT_TRUE(itemDB.load("resources/data/items.txt", "resources/data/recipes.txt"));
    CacheOpeners_Reset(); // the game's own file
    static float charge; // the stand-in for the factory's lock charge
    static int spends;
    charge = 0.4f; spends = 0;
    CacheOpeners_SetPower({ [](const Planetoid&, const Plot&, int) { return charge; }, [](Planetoid&, Plot&, int) { ++spends; } });
    Planetoid body("cache-test", DVec3(0, 0, 0), std::make_shared<EmptyField>(1.0f), 1.0f);
    body.plots = std::make_unique<PlotSet>();
    Plot* plot = body.plots->plotFor({ 0.0f, 2.0f, 0.0f }, 0.0f, true);
    const int vault = plot->place({ PartType::RuinCache, { 0, 0, 0 }, 0, (uint8_t)CacheKind::Vault });
    ASSERT_GE(vault, 0);
    Inventory inv;
    inv.add("jar_storm", 1);
    const ItemDef* def = itemDB.find("jar_storm"); // (magic's items may not be loaded: then the id is shown)
    const std::string jars = "2 x " + (def ? def->name : std::string("jar_storm"));
    EXPECT_EQ(CacheOpenerUsable(body, *plot, vault, inv), nullptr) << "a vault takes two jars";
    EXPECT_NE(CacheMissing(body, *plot, vault, inv).find("; or " + jars), std::string::npos);
    inv.add("jar_storm", 2);
    EXPECT_EQ(CacheReadyText(body, *plot, vault, inv), "Charging 40%: hold E to open it now (uses up: " + jars + ")");
    charge = 1.0f;
    ASSERT_NE(CacheOpenerUsable(body, *plot, vault, inv), nullptr);
    EXPECT_EQ(CacheOpenerUsable(body, *plot, vault, inv)->kind, OpenerKind::Power);
    EXPECT_EQ(CacheReadyText(body, *plot, vault, inv), "hold E to open it");
    charge = 0.0f;
    std::vector<CacheRoll> rolls;
    std::vector<std::pair<std::string, int>> overflow;
    ASSERT_TRUE(Cache_Open(body, *plot, vault, inv, 0, rolls, overflow, nullptr, nullptr, nullptr));
    EXPECT_EQ(inv.count("jar_storm"), 1);
    EXPECT_GE(inv.count("mana_jar"), 2);
    EXPECT_EQ(spends, 0);
    const int small = plot->place({ PartType::RuinCache, { 3, 0, 0 }, 0, (uint8_t)CacheKind::Small });
    inv.remove("jar_storm", 1);
    inv.add("guardian_key", 1);
    ASSERT_TRUE(Cache_Open(body, *plot, small, inv, 0, rolls, overflow, nullptr, nullptr, nullptr));
    EXPECT_EQ(inv.count("guardian_key"), 0);
    CacheOpeners_SetPower({});
    CacheOpeners_Reset();
}
#endif
