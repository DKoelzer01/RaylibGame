// magic/glyph-forbidden (#3799): the same drawn glyph cast twice at a transmutation circle. On an empty circle it is
// an ordinary ritual; with a creature standing in the circle it is forbidden magic: taint, the quest count, the
// creature flees and its faction remembers the caster.
#include "scenario.h"
#include "animals.h"
#include "buildtool.h"
#include "factionmemory.h"
#include "forbiddenmagic.h"
#include "glyphui.h"
#include "inventory.h"
#include "magicsight.h"
#include "playerrecord.h"
#include "playersession.h"
#include "plots.h"
#include "ritual.h"
#include "sealrecognizer.h"
#include "survival.h"
#include "terraintool.h"
#include "tome.h"
#include "world.h"
#include <raymath.h>
#include <random>

namespace {
struct State { long mark = 0; double casts = 0.0; DVec3 spot{}; } st;

void DrawAndCast() {
    const float side = 400.0f;
    std::mt19937 rng(42);
    LocalSession().inventory.add("essence_aether", 8);
    LocalSession().inventory.add("essence_life", 8);
    LocalSession().inventory.add("essence_rot", 1);
    for (const Stroke& k : SynthesizeSeal("aether", "mend", {}, 0, 0.05f, { side * 0.5f, side * 0.5f }, side * 0.42f, rng))
        GlyphUI_TestStroke(k);
    GlyphUI_TestCastDrawing();
}
}

SCENARIO("magic/glyph-forbidden") {
    s.tags = { "magic", "ritual", "factory" }; // "factory": the runner's part that carries the magic ones
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_MAGIC", "1" } };
    s.needsRender = true;
    s.timeout = 90.0;

    s.step("circle at spawn, no animals", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("2 s of play and an idle world");
        if (c.T < 2.0 || !WorldIdle()) return false;
        Animals_SetNaturalSpawns(false);
        Animals_Reset();
        const Vector3 up = Vector3Normalize(c.body->toLocalD(player.position).toFloat()); // under the player: within kRitualRange
        const Vector3 ground = Vector3Scale(up, c.field->radius + c.field->elevation(up) + 0.05f);
        terrainTool.creative = true;
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        Plot* plot = c.body->plots->plotFor(ground, 0.0f, true);
        c.check("the circle is placed", BuildTool_Place(*c.body, *plot, { PartType::TransmutationCircle, { 0, 0, 0 }, 0 }, false));
        int team = Teams_Of(PlayerId_Local());
        if (!team) team = Teams_CreateSolo(PlayerId_Local(), "Player");
        c.check("the tome and the rituals load", Tome_Load() && Ritual_Load());
        Tome_Team(team).Grant("circle_rituals");
        // The player spawns clear of the ground: stand them just over the circle.
        const Vector3 at = plot->toBody(Vector3{ 0, 0, 0 });
        c.camera(Vector3Add(at, Vector3Scale(up, 1.8f)), Vector3Add(at, Vector3Scale(plot->east, 2.0f)), up);
        st.mark = c.frame;
        return true;
    });
    s.step("cast on the empty circle", 10.0, [](ScenarioCtx& c) {
        if (c.frame - st.mark < 30) return false;
        c.metric("m from the player to the circle",
                 Vector3Distance(c.body->toLocalD(player.position).toFloat(), c.body->plots->plots[0]->toBody(Vector3{ 0, 0, 0 })), "m");
        c.check("the player stands at the circle",
                !Ritual_NearSite(*c.body->plots, c.body->toLocalD(player.position), &st.spot).empty());
        st.casts = QuestBook_CountOf("forbidden_cast");
        LocalSession().magic = MagicPlayerState{};
        LocalSession().magic.burden = 60.0f;
        DrawAndCast();
        c.lt("the ritual cured burden", LocalSession().magic.burden, 60.0);
        c.check("no taint", LocalSession().magic.forbidden.taint == 0.0f);
        c.check("no forbidden cast counted", QuestBook_CountOf("forbidden_cast") == st.casts);
        st.mark = c.frame;
        return true;
    });
    s.step("cast on a creature in the circle", 10.0, [](ScenarioCtx& c) {
        if (c.frame - st.mark < 5) return false;
        c.check("an animal is spawned",
                Animals_Spawn(c.world, *c.body, "thornback", st.spot.toFloat(), 1, false, 0.01f) == 1);
        if (Animals_Count() < 1) return true;
        const uint64_t id = Animals_NetId(0);
        c.lt("m from the circle", Vector3Distance(Animals_Position(0), st.spot.toFloat()), 1.5);
        LocalSession().magic.burden = 60.0f;
        DrawAndCast();
        c.gt("taint", LocalSession().magic.forbidden.taint, 0.0);
        c.check("one forbidden cast counted", QuestBook_CountOf("forbidden_cast") == st.casts + 1.0);
        c.gt("the creature flees, s", Animals_FleeTimerOf(id), 0.0);
        FactionMemory* m = ForbiddenMagic_FactionMemoryOf(Animals_FactionOf(id));
        const PlayerMemory* p = m ? FactionMemory_Find(*m, LocalSession().netId) : nullptr;
        c.check("its faction remembers the caster", p && p->forbiddenCasts == 1);
        return true;
    });
}
