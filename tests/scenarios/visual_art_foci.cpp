// visual/art-foci (#2780): the spell foci in the first-person hand, drawn by their .glb (models.txt "item:wand|staff|scepter",
// viewmodel.cpp), the "runes" band carved dark on a plain copy and lit in the item's colour on an inscribed one (record
// "b=<book>"). Magic on (RAYLIBGAME_MAGIC=1: a focus is only a focus then). Each copy is put in a hotbar cell and selected
// as a player would (a hotbar key); the check is that the focus drew by its model; the shots show the runes plain and lit.
#include "animals.h"
#include "artdraw.h"
#include "artmodel.h"
#include "artregistry.h"
#include "avatar.h"
#include "focusbooks.h"
#include "hotbar.h"
#include "inventory.h"
#include "player.h"
#include "playerinput.h"
#include "scenario.h"
#include "terraintool.h"
#include "viewmodel.h"
#include "world.h"
#include <raymath.h>
#include <cmath>
#include <string>

namespace {
// Third person (as visual/art-avatar-held): three avatars 1.2 m apart in a three-quarter view, holding the three foci.
const char* const kFoci[] = { "wand", "staff", "scepter" };
Vector3 mid{}, away{}, up{}, side{};
Vector3 Ground(ScenarioCtx& c, Vector3 near, Vector3 dirFlat, float d) {
    const Vector3 dir = Vector3Normalize(Vector3Add(near, Vector3Scale(dirFlat, d)));
    return Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
}
void Look(ScenarioCtx& c) { // 5 m back from the row, at chest height
    const Vector3 at = Vector3Add(mid, Vector3Scale(up, 1.0f));
    c.camera(Vector3Add(Vector3Add(at, Vector3Scale(away, -5.0f)), Vector3Scale(up, 0.3f)), at, up);
}
void Place(ScenarioCtx& c) { // each frame: the planet spins
    auto& list = Avatar_TestAvatars();
    list.clear();
    for (int k = 0; k < 3; ++k) {
        const Vector3 at = Ground(c, mid, side, 1.2f * k);
        AvatarState a;
        a.session = 2780 + k;
        a.position = c.world.renderOrigin + DVec3(c.body->toWorld(at));
        a.up = c.body->dirToWorld(Vector3Normalize(at));
        a.facing = c.body->dirToWorld(Vector3Normalize(Vector3Add(Vector3Negate(side), Vector3Scale(away, -0.8f))));
        a.held = kFoci[k];
        list.push_back(a);
    }
}

struct FociCase { const char* id; bool inscribed; const char* shot; };
const FociCase kCases[] = {
    { "wand", false, "art_foci_wand_plain" },
    { "wand", true, "art_foci_wand_inscribed" },
    { "staff", true, "art_foci_staff_inscribed" },
    { "scepter", false, "art_foci_scepter_plain" },
    { "scepter", true, "art_foci_scepter_inscribed" },
};
}

SCENARIO("visual/art-foci") {
    s.tags = { "visual", "art", "magic" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_MAGIC", "1" } };
    s.timeout = 90.0;
    s.needsRender = true;
    s.step("stand; the three focus models load", 30.0, [](ScenarioCtx& c) {
        if (c.t < 0.05) { player.flyMode = false; player.spawnOn(c.world, *c.body, c.spawnDirWorld()); terrainTool.creative = false; }
        c.waitingFor("an idle world and the wand, staff and scepter models");
        if (!(c.t > 1.0 && WorldIdle() && art::ArtModelFor("item:wand") && art::ArtModelFor("item:staff") && art::ArtModelFor("item:scepter"))) return false;
        for (const char* id : { "wand", "staff", "scepter" })
            c.check(std::string("the ") + id + " has a runes material", art::ArtModelFor(std::string("item:") + id)->materialIndex("runes") >= 0);
        return true;
    });
    int k = 0;
    for (const FociCase& fc : kCases) {
        const int slot = 4 + k++ % 5; // keys 5..9, each case its own cell
        s.step(std::string("select a ") + (fc.inscribed ? "n inscribed " : " plain ") + fc.id, 1.0, [fc, slot](ScenarioCtx&) {
            const uint32_t book = fc.inscribed ? FocusBooks_New() : 0;
            inventory.grid()[Inventory::kGrid + slot] = InvSlot{ fc.id, 100, 0.0f, book ? Focus_Record(book) : std::string() };
            gScenarioInput = true;
            gFakeSlot = slot;
            return true;
        });
        s.step(std::string("the ") + fc.id + " in hand by its model", 5.0, [fc, slot](ScenarioCtx& c) {
            player.flyMode = false;
            if (Hotbar_Selected() != slot) { c.waitingFor("the hotbar to select key " + std::to_string(slot + 1)); return false; }
            if (c.t < 1.5) return false; // selected and raised
            c.check(std::string("the ") + fc.id + " is the selected cell", Hotbar_Slot(Hotbar_Selected()) == fc.id, "selected '" + Hotbar_Slot(Hotbar_Selected()) + "'");
            c.check(std::string("the ") + fc.id + " drew by its art model", Viewmodel_FocusArtDrawn());
            c.shot(fc.shot, 100.0);
            return true;
        });
    }
    s.step("release the input; three avatars holding the foci", 5.0, [](ScenarioCtx& c) {
        gScenarioInput = false;
        Animals_SetNaturalSpawns(false);
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        up = Vector3Normalize(feet);
        away = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.z) < 0.9f ? Vector3{ 0, 0, 1 } : Vector3{ 1, 0, 0 }));
        side = Vector3CrossProduct(away, up);
        mid = Ground(c, feet, away, 6.0f);
        Look(c);
        Place(c);
        return true;
    });
    s.step("the foci drawn at the avatars' hands", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("the avatar model loaded and drawn, 1 s");
        Look(c);
        Place(c);
        if (!art::ArtModelFor("avatar:player") || c.t < 1.0) return false;
        c.gt("art instances drawn (three avatars and three foci)", ArtDraw_LastCount(), 6 - 0.5);
        c.shot("art_foci_avatars", 100.0);
        return true;
    });
    s.step("cleared", 5.0, [](ScenarioCtx&) { Avatar_TestAvatars().clear(); return true; });
}
