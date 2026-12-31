#pragma once

// Circle rituals (#1259, T2): performed at a TransmutationCircle or a Shrine. Data table plus pure rules; gating and
// the Strain_Add / Burden_Cure / Weather_CallRitual wiring come in later steps.

#include <map>
#include <string>
#include <utility>
#include <vector>
#include "dvec3.h"

class PlotSet;
class Scene;
class Inventory;
struct MagicPlayerState;

enum class RitualEffect { CureBurden, Weather };
struct RitualDef {
    std::string id;        // "purification", "weather_calling"
    std::string name;      // display name
    std::string aspect;    // glyph-resolution key, unused in v1 ("aether", "water")
    std::string verb;      // glyph-resolution key, unused in v1 ("mend", "shape")
    RitualEffect effect = RitualEffect::CureBurden;
    int amount = 0;        // burden cured, or WeatherKind as int (rain=2, clear=0)
    float duration = 0.0f; // seconds, weather only
    std::vector<std::pair<std::string, int>> reagents; // item id -> count
    float strain = 0.0f;   // Strain_Add amount on start
    bool daily = false;    // once per in-game day
    std::vector<std::string> sites; // "circle", "shrine"
};
bool Ritual_LoadText(const std::string& text, std::string& err);
bool Ritual_Load(const char* path = "resources/data/rituals.txt"); // reads the file, prints the error; false on failure
const std::vector<RitualDef>& Ritual_All();
const RitualDef* Ritual_Find(const std::string& id);
struct RitualCheck { bool ok = false; std::string why; };
// site: "circle" or "shrine". unlocked: the team knows this ritual (a later step gates it;
// pass true in tests). day/lastDay: in-game day and the day of the last call (daily
// rituals fail when lastDay == day). have: item id -> count in the starter's inventory.
// precision: 1.0 by hand (clamp [0.5, 1.5] GUESS).
RitualCheck Ritual_CheckStart(const RitualDef& r, const std::string& site, bool unlocked,
                              long long day, long long lastDay,
                              const std::map<std::string, int>& have, float precision);
float Ritual_Strain(const RitualDef& r, float precision); // def.strain in v1

// (#5443) Who starts a ritual: the local player, or the server's copy of a joined one. team: whose tome and daily record;
// day: the in-game day on the caster's body.
struct RitualCaster { MagicPlayerState& magic; float& health; Inventory& inv; int team = 0; long long day = 0; };
// The rules and their effects, without toasts or quest counts: gate, lookup, learned, site, daily, reagents, strain
// (a backlash, why == "backlash", consumes nothing), toll, reagents, effect (a weather call is this process's), record.
bool Ritual_Perform(const RitualCaster& by, const std::string& id, const std::string& site, float precision, std::string& why);
constexpr float kRitualPrecision = 0.5f; // the Rituals window's start; the server takes no precision from a client

// Starting a ritual (#1259 step 3): gate, check, strain (backlash consumes nothing), toll, reagents, effect,
// daily record, quest a11 count, toast. world unused in v1. why: failure reason.
bool Ritual_StartLocal(Scene& world, const std::string& id, const std::string& site, float precision, std::string& why);
bool Ritual_Unlocked(const std::string& id); // true when the local player's team owns a tome page listing "ritual:<id>", or no page lists it

constexpr float kRitualRange = 4.0f; // m from a circle or shrine that counts as standing at it (GUESS #1259)
void Ritual_Update(Scene& world, float dt);   // the ';' key; per frame, outside ImGui
void Ritual_DrawWindow(Scene& world);          // the open window; inside the ImGui frame
bool Ritual_IsOpen();                         // the cursor is free and game input is off
void Ritual_Close();
// The nearest "circle"/"shrine" part within kRitualRange, "" if none. spot (#3799): that part's centre, body-local.
std::string Ritual_NearSite(const PlotSet& plots, const DVec3& bodyLocal, DVec3* spot = nullptr);
long long Ritual_GameDay(); // the in-game day the daily rituals count by
