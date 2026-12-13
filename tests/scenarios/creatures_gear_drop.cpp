// creatures/gear-drop (#3352): a creature's kill rolls its own gear - the loot table decides whether the fallen
// creature's gear list carries an item, and what rarity and affixes it rolls with.
#include "scenario.h"
#include "animals.h"
#include "combat.h"
#include "creatures.h"
#include "player.h"
#include "survival.h"
#include "world.h"
#include "gearloot.h"
#include "gear.h"
#include "inventory.h" // InvSlot: the gear a kill rolls
#include "itemdata.h"
#include <raymath.h>
#include <string>
#include <utility>
#include <vector>

namespace {
Vector3 FeetLocal(ScenarioCtx& c) { return c.body->toLocal((player.position - c.world.renderOrigin).toFloat()); }
Vector3 Ground(ScenarioCtx& c, Vector3 near, Vector3 dirFlat, float d) {
    const Vector3 dir = Vector3Normalize(Vector3Add(near, Vector3Scale(dirFlat, d)));
    return Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
}
Vector3 Flat(ScenarioCtx& c) {
    const Vector3 feet = FeetLocal(c), up = Vector3Normalize(feet), f = c.body->dirToLocal(player.forward);
    return Vector3Normalize(Vector3Subtract(f, Vector3Scale(up, Vector3DotProduct(f, up))));
}
// One cave scavenger 4 m ahead, killed by a 9999 hp melee hit: whether it fell and the gear its kill rolled.
bool kill(ScenarioCtx& c, uint32_t player, std::vector<InvSlot>& gear) {
    const Vector3 feet = FeetLocal(c), flat = Flat(c);
    if (!Animals_Spawn(c.world, *c.body, "cave_scavenger", Ground(c, feet, flat, 4.0f), 1, false, 0.01f)) return false;
    const uint64_t net = Animals_NetId(Animals_Count() - 1);
    DamageEvent e;
    e.amount = 9999.0f;
    e.kind = DamageKind::Melee;
    std::vector<std::pair<std::string, int>> drops;
    return Animals_HitNetEvent(net, e, drops, true, nullptr, player, 0, &gear);
}
}

SCENARIO("creatures/gear-drop") {
    s.tags = { "creatures" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 60.0;
    s.args = { "--day" };

    s.step("settle", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        Animals_SetNaturalSpawns(false); Animals_SetThreats(false); worldDifficulty = 1;
        player.flyMode = false;
        player.spawnOn(c.world, *c.body, c.spawnDirWorld());
        return true;
    });

    s.step("a kill rolls its own gear", 30.0, [](ScenarioCtx& c) {
        std::string err;
        if (!c.check("a table that always drops a Rare bronze sword", GearLoot_LoadText("source creature_t1 | chance 100 | weights 0 0 1 0 0 0\ncreature cave_scavenger | source creature_t1 | tier 1\npool 1 | weapon_sword bronze - -\n", err), err)) return true;
        std::vector<InvSlot> g1;
        if (!c.check("the kill returned true", kill(c, 7, g1))) return true;
        c.check("it dropped one item", g1.size() == 1);
        if (g1.size() != 1) return true;
        c.check("a bronze sword", g1[0].id == "weapon_sword");
        c.check("Rare", Gear_RarityOf(g1[0].data) == 2);
        c.check("two affixes", Gear_AffixesOf(g1[0].data).size() == 2);
        c.check("its head is bronze", ItemData::Get(g1[0].data, "h") == "bronze");

        if (!c.check("a table that never drops", GearLoot_LoadText("source creature_t1 | chance 0 | weights 0 0 1 0 0 0\ncreature cave_scavenger | source creature_t1 | tier 1\npool 1 | weapon_sword bronze - -\n", err), err)) return true;
        std::vector<InvSlot> g2;
        kill(c, 7, g2);
        c.check("chance 0 drops nothing", g2.empty());

        std::string id;
        c.check("the shipped table drops from a cave scavenger", GearLoot_Load() && GearLoot_CreatureTier("cave_scavenger", id) == 1);
        return true;
    });
}
