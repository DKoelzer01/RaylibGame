// world/s0-f5-save (#6244): the saves a player makes while S0 water flows, in the running game, each while a water
// step is in flight: the F5 key, the autosave's request, and F5 with Save & Quit in the same frame. Each save is
// checked on disk (world file and .s0 from one save, no .tmp) and for one write. The last one (Save & Quit) is loaded
// back: the sidecar's water must be what it was when the save was written, and the built site must hold that total.
// The autosave's five minute timer does not run in a bench, so its request is made here with the same message.
#include "scenario.h"
#include "gameui.h"
#include "menus.h"
#include "playerinput.h"
#include "s0save.h"
#include "s0sites.h"
#include "s0world.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <string>
#include <tuple>
#include <vector>

extern int gameState; // main.cpp: 0 the main menu, 1 in the game

namespace {

using Water = std::vector<std::tuple<uint64_t, int64_t, std::vector<uint8_t>>>; // body, um, the sidecar's words

struct State {
    std::string path;
    Water saved;             // as the last save wrote it
    int writes = 0, done = 0, toastsAtWrite = 0, toasts = 0, tries = 0;
    long asked = -1;         // the frame the save was asked on
    long at = -1;
    std::string toast, f5Toast;
    uint64_t waited = 0;
    bool loadAsked = false;
    void (*before)() = nullptr;
} S;

// What a save made now would put in the .s0 (the writer asks the same gHost.current).
Water Sites() {
    Water w;
    if (auto* all = static_cast<s0world::Saved*>(s0save::gHost.current ? s0save::gHost.current() : nullptr)) {
        all->finish(); // (#6368) the window's motion into the words, as the save worker does
        for (const auto& r : all->regions) w.emplace_back(r.body, r.um, r.words);
    }
    std::sort(w.begin(), w.end());
    return w;
}

std::string Text(const Water& w) {
    std::string s;
    for (const auto& [body, um, words] : w) {
        uint64_t h = 0xcbf29ce484222325ull;
        for (uint8_t v : words) h = (h ^ v) * 0x100000001b3ull;
        s += TextFormat("[body %llu: %.6f m3, %zu bytes, hash %016llx]", (unsigned long long)body, um * 1e-6, words.size(), (unsigned long long)h);
    }
    return s.empty() ? "no site" : s;
}

void OnWrite() {
    ++S.writes;
    S.toastsAtWrite = GameUI_TestToastCount();
    if (S.before) S.before();
    S.saved = Sites(); // the save that follows writes exactly this: no step runs in between
}

// Runs after the game's own callback, right after the write.
void Saved(bool ok) {
    S.done += ok;
    S.toasts = GameUI_TestToastCount() - S.toastsAtWrite;
    S.toast = GameUI_TestLastToast();
    S.f5Toast = TerrainTool_ToastText();
}

void Autosaved(bool ok) { if (ok) GameUI_Toast("Autosaved"); } // main.cpp's autosave

void ArmCounters() {
    S.writes = S.done = S.toasts = S.tries = 0;
    S.toast.clear();
    S.f5Toast.clear();
    S.saved.clear();
    S.asked = -1;
}

Vector3 Ground(ScenarioCtx& c, float x, float z) {
    const Vector3 dir = c.spawnDirLocal();
    Vector3 east = Vector3CrossProduct(dir, { 0.0f, 0.0f, 1.0f });
    east = Vector3Length(east) < 1e-6f ? Vector3{ 1.0f, 0.0f, 0.0f } : Vector3Normalize(east);
    const Vector3 d = Vector3Normalize(Vector3Add(dir, Vector3Scale(east, x / c.field->radius)));
    return Vector3Scale(d, c.field->radius + c.field->elevation(d) + z);
}

void AtSpawn(ScenarioCtx& c) { c.camera(Ground(c, 0.0f, 3.0f), Ground(c, 10.0f, 0.0f), c.spawnDirLocal()); }

uint64_t WorldSerial(const std::string& path) {
    std::ifstream in(path);
    std::string word;
    uint64_t serial = 0;
    while (in >> word)
        if (word == "s0serial") in >> serial;
    return serial;
}

uint64_t SidecarSerial(const std::string& path) {
    std::ifstream in(s0save::PathFor(path), std::ios::binary);
    uint64_t serial = 0;
    in.seekg(48); // s0save.cpp's Header
    in.read(reinterpret_cast<char*>(&serial), sizeof(serial));
    return in ? serial : 0;
}

void CheckFiles(ScenarioCtx& c, const std::string& who) {
    namespace fs = std::filesystem;
    std::error_code ec;
    const uint64_t world = WorldSerial(S.path), side = SidecarSerial(S.path);
    c.check(who + ": world file", fs::file_size(S.path, ec) > 0 && !ec, S.path);
    c.check(who + ": .s0 file", fs::file_size(s0save::PathFor(S.path), ec) > 56 && !ec);
    c.check(who + ": serials match", world != 0 && world == side,
            TextFormat("world %llu, .s0 %llu", (unsigned long long)world, (unsigned long long)side));
    std::string left;
    const fs::path dir = fs::path(S.path).has_parent_path() ? fs::path(S.path).parent_path() : fs::path(".");
    for (const auto& e : fs::recursive_directory_iterator(dir, ec))
        if (e.path().extension() == ".tmp") left += e.path().string() + " ";
    c.check(who + ": no .tmp left", left.empty() && !ec, left);
}

// A window over the spawn with a source running into it: water that flows and grows.
bool Flow(ScenarioCtx& c) {
    if (!c.body || gameState != 1) return false;
    AtSpawn(c);
    c.waitingForWall("an S0 window with water flowing");
    const s0world::World* w = s0world::Active();
    if (!w || !w->view().now) return false;
    if (S.at < 0) {
        s0world::SetSpeed(8); // more ticks a step: the steps take longer
        if (s0world::AddSource(*c.body, Ground(c, 8.0f, 0.3f), 0.5f, 6244) < 0) return false;
        S.at = (long)w->view().now->tick;
    }
    if ((long)w->view().now->tick < S.at + 400) return false;
    S.at = -1;
    return true;
}

// Loads the save through the menu's action and compares the sites before any water tick.
bool LoadAndCompare(ScenarioCtx& c, const std::string& who) {
    if (!S.loadAsked) {
        S.loadAsked = true;
        gMenuRequest = MenuResult{};
        gMenuRequest.action = MenuAction::LoadGame;
        gMenuRequest.path = S.path;
        S.at = c.frame;
        return false;
    }
    c.waitingForWall("the load");
    if (c.frame - S.at < 3 || gameState != 1 || !c.body || !s0world::Active()) return false;
    const Water w = Sites();
    if (w.empty()) return false;
    c.check(who + ": water in the loaded game as written", !S.saved.empty() && w == S.saved, "saved " + Text(S.saved) + " loaded " + Text(w));
    return true;
}

// A request that found no step in flight saves at once: ask again on a later frame.
void Deferred(ScenarioCtx& c, const std::string& who) {
    c.check(who + ": a step was in flight (the save was put off)", true,
            TextFormat("%d earlier request(s) saved at once", S.tries));
}

} // namespace

SCENARIO("world/s0-f5-save") {
    s.tags = { "world", "water" };
    s.world = ScenarioWorld::Planet;
    s.needsWorld = false;
    s.args = { "--day" };
    s.timeout = 540.0;
    s.step("turn S0 on by setting", 60.0, [](ScenarioCtx& c) {
        S = State{};
        if (!c.body || !WorldIdle() || c.t < 1.0) return false;
        s0world::StartWorldSetting(false, true); // the new-world path
        S.path = WorldSavePath();
        S.before = gBeforeSaveWorld;
        gBeforeSaveWorld = OnWrite;
        gScenarioInput = true;
        return c.check("S0 enabled", s0world::Enabled());
    });
    s.step("water flows", 300.0, Flow);

    // 1. the F5 key
    s.step("F5 while a step is in flight", 120.0, [](ScenarioCtx& c) {
        AtSpawn(c);
        c.waitingForWall("the F5 save");
        if (S.asked < 0) {
            ArmCounters();
            S.asked = -2;
        }
        if (S.asked == -2) { // press
            S.waited = s0world::Active()->waited();
            gFakeHeld = 1ull << (int)Act::Save;
            S.asked = c.frame;
            return false;
        }
        gFakeHeld = 0;
        if (c.frame == S.asked + 1) {
            if (S.writes != 0) { // saved at once: no step was in flight
                if (++S.tries > 50) { c.fail("F5 never met a step in flight"); return true; }
                S.writes = 0;
                S.asked = -2;
                return false;
            }
            Deferred(c, "F5");
            RequestSaveWorld(c.world, Saved); // joins F5's pending save: called right after its message
        }
        if (S.done == 0) return false;
        c.metric("F5 frames from key to save", (double)(c.frame - S.asked), "frames");
        c.eq("F5: writes", S.writes, 1);
        c.check("F5: the save did not block for the step", s0world::Active()->waited() == S.waited);
        c.check("F5: 'Saved to' shown", S.f5Toast == "Saved to " + S.path, S.f5Toast);
        c.note("F5 saved " + Text(S.saved));
        CheckFiles(c, "F5");
        S.asked = -1;
        return true;
    });
    s.step("F5: no second write", 30.0, [](ScenarioCtx& c) {
        AtSpawn(c);
        if (c.t < 1.5) return false;
        c.eq("F5: writes 1.5 s later", S.writes, 1);
        return c.check("F5: done once", S.done == 1);
    });
    s.step("water flows again", 300.0, Flow);

    // 2. the autosave's request
    s.step("autosave while water flows", 120.0, [](ScenarioCtx& c) {
        static Water first;
        AtSpawn(c);
        c.waitingForWall("the autosave");
        if (S.asked < 0) {
            if (S.asked == -1) { first = S.saved; ArmCounters(); }
            RequestSaveWorld(c.world, Autosaved);
            if (S.writes != 0) {
                if (++S.tries > 50) { c.fail("the autosave never met a step in flight"); return true; }
                S.writes = 0;
                S.asked = -2;
                return false;
            }
            S.asked = c.frame;
            Deferred(c, "autosave");
            RequestSaveWorld(c.world, Saved);
        }
        if (S.done == 0) return false;
        c.metric("autosave frames to save", (double)(c.frame - S.asked), "frames");
        c.eq("autosave: writes", S.writes, 1);
        c.eq("autosave: messages from the save", S.toasts, 1);
        c.check("autosave: 'Autosaved' shown", S.toast == "Autosaved", S.toast);
        c.check("autosave: the water had moved on since F5", S.saved != first, "F5 " + Text(first) + " now " + Text(S.saved));
        CheckFiles(c, "autosave");
        S.asked = -1;
        return true;
    });
    s.step("water flows a third time", 300.0, Flow);

    // 3. F5 and Save & Quit in one frame
    s.step("F5 then Save & Quit", 120.0, [](ScenarioCtx& c) {
        c.waitingForWall("Save & Quit");
        if (S.asked < 0) {
            AtSpawn(c);
            ArmCounters();
            gFakeHeld = 1ull << (int)Act::Save;
            gMenuRequest = MenuResult{};
            gMenuRequest.action = MenuAction::SaveAndQuit;
            S.asked = c.frame;
            return false;
        }
        gFakeHeld = 0;
        if (gameState != 0 || c.body) return false;
        // Two writes would mean F5 had saved at once: no step in flight. One: Save & Quit took F5's pending save.
        c.eq("quit: writes (1: F5 was still waiting for its step)", S.writes, 1);
        c.check("quit: 'Saved to' set by F5's save", TerrainTool_ToastText() == "Saved to " + S.path, TerrainTool_ToastText());
        c.eq("quit: game toasts after the write", GameUI_TestToastCount() - S.toastsAtWrite, 0);
        CheckFiles(c, "quit");
        return true;
    });
    s.step("quit: load", 300.0, [](ScenarioCtx& c) { return LoadAndCompare(c, "quit"); });
    s.step("quit: the built site holds the water", 300.0, [](ScenarioCtx& c) {
        AtSpawn(c);
        c.waitingForWall("the S0 window after load");
        const s0world::World* w = s0world::Active();
        if (!w || !w->view().now) return false;
        int64_t um = 0, was = 0;
        s0world::ForSave([&um](uint64_t, s0sites::Site& site) { um += site.savedTotalUm(); });
        for (const auto& r : S.saved) was += std::get<1>(r);
        // ticks have run by now (evaporation), and the source is not saved
        return c.near("quit: m3 in the built window", um * 1e-6, was * 1e-6, 0.05);
    });
    s.step("restore", 10.0, [](ScenarioCtx&) {
        gBeforeSaveWorld = S.before;
        gScenarioInput = false;
        gFakeHeld = 0;
        s0world::Reset();
        s0world::SetWorldSetting(false);
        return true;
    });
}
