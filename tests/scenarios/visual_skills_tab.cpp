// visual/skills-tab (#883): the Skills tab with a small fixture: two skills (Blades combat, Mining), a Blades tree of
// six tiers - passive, two keystones, an ability, a capstone and an infinite perk - and one keystone slotted at a station
// 2 m away, so Reaver shows a Slot button next to it.
// Checks: the window is open on the Skills screen. Shot: skills_tab.
#include "scenario.h"
#include "gameui.h"
#include "playersession.h"
#include "skills.h"
#include <raylib.h>

namespace {
// The fixture's table: Blades first, so the tab selects it (skillSelected starts at 0).
const char* const kSkillsTable =
    "skill blades \"Blades\" combat\n"
    "skill mining \"Mining\"\n"
    "perk keen blades 1 1 5 \"Keen Edge\" \"+3% blade damage a rank\"\n"
    "effect keen blade_damage 0.03\n"
    "perk flow blades 2 1 3 \"Combo Flow\" \"A third light attack in the chain\"\n"
    "perk counterstrike blades 3 1 3 \"Counterstrike\" \"After a parry the next light hit does +40%\"\n"
    "perk duellist blades 4 1 1 \"Duellist\" \"Parries refund all stamina; plain blocks give no protection\"\n"
    "kind duellist keystone\n"
    "perk reaver blades 4 1 1 \"Reaver\" \"Heavies bleed and heal; you cannot parry\"\n"
    "kind reaver keystone\n"
    "perk whirl blades 5 1 1 \"Whirlwind\" \"A spinning heavy\"\n"
    "kind whirl ability\n"
    "perk blademaster blades 6 1 1 \"Blademaster\" \"A perfect parry slows time for 1 s\"\n"
    "kind blademaster capstone\n"
    "perk inf_dmg blades 6 1 1 \"Blade Mastery\" \"Infinite: up to +15% blade damage\"\n"
    "kind inf_dmg infinite\n"
    "effect inf_dmg blade_damage 0.15\n"
    "perk vein mining 1 1 1 \"Vein\"  \"x\"\n";
// The XP of the steps to reach level n (n >= 1).
double XpTo(int n) { double t = 0.0; for (int k = 1; k <= n; ++k) t += Skills_XpForLevel(k); return t; }
// The local player's skills as they were before the fixture: "restore" puts them back.
SkillState gSaved;
}

SCENARIO("visual/skills-tab") {
    s.tags = { "visual", "skills", "ui" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 60.0;
    s.step("fixture", 10.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play");
        if (c.T < 1.0) return false;
        gSaved = LocalSession().skills; // (the player's own skills, as they were before the fixture: "restore" puts them back)
        Skills_LoadText(kSkillsTable);
        SkillState& sk = LocalSession().skills;
        sk.xp["blades"] = XpTo(60); // (level 60: every Blades tier open)
        sk.xp["mining"] = XpTo(10);
        sk.ranks = { { "keen", 3 }, { "flow", 1 }, { "duellist", 1 }, { "reaver", 1 } };
        gSkillNearestStation = []() { return 2.0; }; // (m: a bench within the 4 m swap range)
        Skills_Slot(sk, "duellist");
        c.check("duellist is slotted", Skills_IsSlotted(sk, "duellist"));
        return true;
    });
    s.step("tab", 10.0, [](ScenarioCtx& c) {
        static bool opened = false;
        if (!opened) { opened = true; GameUI_ShowTab("Skills"); }
        c.waitingFor("0.5 s of the Skills screen");
        if (c.t < 0.5) return false;
        c.check("the window is open", GameUI_InventoryOpen());
        c.shot("skills_tab", 100.0);
        return true;
    });
    for (float y : { 330.0f, 660.0f, 1e9f })
        s.step("scroll", 5.0, [y](ScenarioCtx& c) {
            GameUI_TestSkillsScroll(y);
            c.waitingFor("0.4 s at the scroll");
            if (c.t < 0.4) return false;
            c.shot(y > 1e8f ? "skills_loadouts" : y > 500.0f ? "skills_tiers_5_6" : "skills_tiers_3_4", 100.0);
            return true;
        });
    s.step("restore", 5.0, [](ScenarioCtx&) {
        GameUI_ShowTab("Inventory");
        GameUI_TestSkillsScroll(-1.0f);
        gSkillNearestStation = nullptr;
        LocalSession().skills = gSaved;
        Skills_Load("resources/data/skills.txt");
        return true;
    });
}
