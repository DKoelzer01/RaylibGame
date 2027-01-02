#include "menus.h"
#include "llm.h" // (#3123) LlmModeOn / LlmModeSetForTests
#include "gamesave.h" // (#6067)
#include "s0world.h"
#include "framepacer.h"
#include "utils/logger.h"
#include "textsafe.h" // (#3105) Settings_LocalNameOrDefault
#include "playerinput.h"
#include "presetknobs.h"
#include "magic.h" // (#1249) Magic_Enabled: the magic sight key only with magic on
#include "playerrecord.h"
#include "scene.h"
#include "scenetarget.h"
#include "slideshow.h"
#include "player.h"
#include "ship.h"
#include "telescope.h"
#include "audio.h"
#include "combat.h" // (#1218) gDoubleTapDodge
#include "subtitles.h"
#include "uipalette.h"
#include "uicues.h"
#include "foliage.h"
#include "terrainlayers.h"
#include "trees.h"
#include "voxel.h"
#include "world.h"
#include "headless.h"
#include "bugreport.h"
#include "voicechat.h"
#include "simclock.h"
#include "lanaddress.h"
#include "utils/logger.h"

#include <raylib.h>
#include <algorithm>
#include <cctype>
#include <cstdio>
#include <cstring>
#include <ctime>
#include <filesystem>
#include <vector>

namespace fs = std::filesystem;

GameSettings settings;

// (#3123) Stored LLM switch only; each gate applies its own env override on top.
bool LlmModeOn() { return settings.llmMode == 1; }
void LlmModeSetForTests(int mode) { settings.llmMode = mode; }

// (#1729) The cap in force: while the settings page is open a cap under 30 fps is held at 30, so a slip of the slider cannot make the menu unusable; 0 (uncapped) stays 0.
static int EffectiveFpsCap(int cap, bool settingsOpen) { cap = std::max(0, cap); if (settingsOpen && cap > 0 && cap < 30) return 30; return cap; }
static bool gSettingsOpen = false;
static bool gHudArrange = false, gHudArrangeStart = false; // (#575) the Arrange HUD mode (not saved); the Settings button's request, taken by Menu_Pause
static bool gInPauseMenu = false; // (#575) set by Menu_Pause / Menu_Main: whether the Settings page was opened from the pause menu

namespace {
    // (#2955) Calculate row height for a tab with N rows, shrinking if needed to fit above Back.
    float SettingsRowHeight(float avail, float s, int rows) { return std::min(52.0f * s, avail / (std::max(5, rows) * 1.12f + 0.5f)); }
    constexpr float kDefaultMouse = 0.003f, kDefaultShipMouse = 0.0025f;
    enum class Page { Main, Load, Settings, Multiplayer, Join, Host };
    Page mainPage = Page::Main, pausePage = Page::Main;
    // (#2245) A debug line when a menu shows another page (checked as it draws: the pages change in many places).
    const char* PageName(Page p) {
        switch (p) { case Page::Main: return "main"; case Page::Load: return "load"; case Page::Settings: return "settings";
                     case Page::Multiplayer: return "multiplayer"; case Page::Join: return "join"; case Page::Host: return "host"; }
        return "?";
    }
    void LogPage(const char* menu, Page p, int& last) {
        if ((int)p == last) return;
        last = (int)p;
        LOG_DEBUG("Menu", "%s menu: %s page", menu, PageName(p));
    }
    int loggedMain = -1, loggedPause = -1;

    struct SaveEntry { std::string path, name, when; fs::file_time_type time; bool s0 = false; }; // s0: (#6067) new water, and the rows are shown
    std::vector<SaveEntry> saves;
    float saveScroll = 0.0f;

    const Color kPanel = { 18, 24, 34, 230 }, kButton = { 44, 58, 80, 255 }, kHover = { 70, 96, 132, 255 }, kText = { 230, 236, 245, 255 };

    float Scale() { return std::max(1.0f, GetScreenHeight() / 1080.0f); }

    bool Button(Rectangle r, const char* label, bool enabled = true) {
        const bool hover = enabled && CheckCollisionPointRec(GetMousePosition(), r);
        DrawRectangleRounded(r, 0.18f, 6, enabled ? (hover ? kHover : kButton) : Fade(kButton, 0.4f));
        if (hover) DrawRectangleRoundedLinesEx(r, 0.18f, 6, 2.0f, Fade(SKYBLUE, 0.8f));
        const int fs = (int)(r.height * 0.45f);
        DrawText(label, (int)(r.x + (r.width - MeasureText(label, fs)) * 0.5f), (int)(r.y + (r.height - fs) * 0.5f), fs, enabled ? kText : Fade(kText, 0.4f));
        static UiHover arrival; // (#5256)
        if (hover && arrival.update(((uint64_t)(uint16_t)r.x << 16) | (uint16_t)r.y, GetTime())) UiCue_Play(UiCue::Hover);
        const bool clicked = hover && IsMouseButtonReleased(MOUSE_BUTTON_LEFT);
        if (clicked) UiCue_Play(UiCue::Click);
        return clicked;
    }
    // A slider row: label, bar, value text. Returns true while it changed.
    bool Slider(Rectangle r, const char* label, float& v, float lo, float hi, const char* fmt) {
        const int fs = (int)(r.height * 0.5f);
        DrawText(label, (int)r.x, (int)(r.y + (r.height - fs) * 0.5f), fs, kText);
        const Rectangle bar = { r.x + r.width * 0.38f, r.y + r.height * 0.4f, r.width * 0.44f, r.height * 0.2f };
        DrawRectangleRec(bar, kButton);
        const float f = (v - lo) / (hi - lo);
        DrawRectangle((int)bar.x, (int)bar.y, (int)(bar.width * f), (int)bar.height, SKYBLUE);
        DrawCircle((int)(bar.x + bar.width * f), (int)(bar.y + bar.height * 0.5f), r.height * 0.22f, kText);
        DrawText(TextFormat(fmt, v), (int)(bar.x + bar.width + 16), (int)(r.y + (r.height - fs) * 0.5f), fs, kText);
        const Rectangle hit = { bar.x - 10, r.y, bar.width + 20, r.height };
        if (IsMouseButtonDown(MOUSE_BUTTON_LEFT) && CheckCollisionPointRec(GetMousePosition(), hit)) {
            const float nf = std::clamp((GetMousePosition().x - bar.x) / bar.width, 0.0f, 1.0f);
            const float nv = lo + nf * (hi - lo);
            if (nv != v) UiCue_Play(UiCue::Slider); // (#5256) while it moves, not while it is held
            v = nv;
            return true;
        }
        return false;
    }
    // (#1624, the user) The frame cap: a slider whose lowest stop is Uncapped (0), then 1-240, and a number box beside it
    // that takes any value up to 1000 (click it, type, Enter or a click elsewhere). Returns true when the cap changed.
    bool FrameCapRow(Rectangle r, int& cap) {
        static bool editing = false;
        static char typed[8] = "";
        const int before = cap;
        const int fs = (int)(r.height * 0.5f);
        DrawText("Frame cap", (int)r.x, (int)(r.y + (r.height - fs) * 0.5f), fs, kText);
        const Rectangle bar = { r.x + r.width * 0.38f, r.y + r.height * 0.4f, r.width * 0.34f, r.height * 0.2f };
        const float f = std::clamp(cap / 240.0f, 0.0f, 1.0f);
        DrawRectangleRec(bar, kButton);
        DrawRectangle((int)bar.x, (int)bar.y, (int)(bar.width * f), (int)bar.height, SKYBLUE);
        DrawCircle((int)(bar.x + bar.width * f), (int)(bar.y + bar.height * 0.5f), r.height * 0.22f, kText);
        const Rectangle hit = { bar.x - 10, r.y, bar.width + 20, r.height };
        if (IsMouseButtonDown(MOUSE_BUTTON_LEFT) && CheckCollisionPointRec(GetMousePosition(), hit)) {
            cap = (int)lroundf(std::clamp((GetMousePosition().x - bar.x) / bar.width, 0.0f, 1.0f) * 240.0f); // the left end: 0, Uncapped
            editing = false;
        }
        const Rectangle box = { bar.x + bar.width + 16, r.y + r.height * 0.1f, r.width - (bar.x + bar.width + 16 - r.x), r.height * 0.8f };
        const bool overBox = CheckCollisionPointRec(GetMousePosition(), box);
        if (IsMouseButtonPressed(MOUSE_BUTTON_LEFT)) {
            if (overBox && !editing) { editing = true; snprintf(typed, sizeof typed, "%d", cap); while (GetCharPressed() != 0) {} }
            else if (!overBox && editing) { editing = false; cap = std::clamp(atoi(typed), 0, 1000); }
        }
        if (editing) {
            for (int ch = GetCharPressed(); ch != 0; ch = GetCharPressed())
                if (ch >= '0' && ch <= '9' && strlen(typed) < 4) { const size_t n = strlen(typed); typed[n] = (char)ch; typed[n + 1] = 0; }
            if (IsKeyPressed(KEY_BACKSPACE) && typed[0]) typed[strlen(typed) - 1] = 0;
            if (IsKeyPressed(KEY_ENTER) || IsKeyPressed(KEY_KP_ENTER)) { editing = false; cap = std::clamp(atoi(typed), 0, 1000); }
        }
        DrawRectangleRounded(box, 0.18f, 6, editing ? kHover : overBox ? Fade(kHover, 0.7f) : kButton);
        const char* text = editing ? TextFormat("%s_", typed) : cap == 0 ? "Uncapped" : TextFormat("%d fps", cap);
        const int bfs = (int)(box.height * 0.5f);
        DrawText(text, (int)(box.x + (box.width - MeasureText(text, bfs)) * 0.5f), (int)(box.y + (box.height - bfs) * 0.5f), bfs, kText);
        if (cap != before) UiCue_Play(UiCue::Slider); // (#5256)
        return cap != before;
    }
    bool Toggle(Rectangle r, const char* label, bool& v) {
        const int fs = (int)(r.height * 0.5f);
        DrawText(label, (int)r.x, (int)(r.y + (r.height - fs) * 0.5f), fs, kText);
        const Rectangle b = { r.x + r.width * 0.38f, r.y + r.height * 0.1f, r.height * 2.2f, r.height * 0.8f };
        if (Button(b, v ? "On" : "Off")) { v = !v; return true; }
        return false;
    }

    void Backdrop(const char* title) {
        const float s = Scale();
        DrawRectangleGradientV(0, 0, GetScreenWidth(), GetScreenHeight(), { 8, 12, 24, 255 }, { 20, 34, 56, 255 });
        Slideshow_Draw(0.4f); // screenshots behind the menu (#386; none: the gradient shows)
        const int fs = (int)(64 * s);
        DrawText(title, (GetScreenWidth() - MeasureText(title, fs)) / 2, (int)(GetScreenHeight() * 0.18f), fs, kText);
    }
    Rectangle Row(int i, float width = 420.0f, float top = 0.36f) {
        const float s = Scale(), w = width * s, h = 58.0f * s;
        return { (GetScreenWidth() - w) * 0.5f, GetScreenHeight() * top + i * (h + 14.0f * s), w, h };
    }

    // Save management (#279), from the main menu only (no world loaded). A save is every entry of saves/ named
    // "<name>.sav" or "<name>.sav.<something>": the file, its .regions folder and its .erosion bake cache.
    std::vector<fs::path> SaveParts(const std::string& name) {
        std::vector<fs::path> out;
        std::error_code ec;
        const std::string base = name + ".sav";
        for (const auto& e : fs::directory_iterator("saves", ec)) {
            const std::string f = e.path().filename().string();
            if (f == base || f.rfind(base + ".", 0) == 0) out.push_back(e.path());
        }
        return out;
    }
    bool SaveNameOk(const std::string& n) {
        if (n.empty() || n.size() > 40 || n == "bench") return false;
        for (char c : n) if (!(isalnum((unsigned char)c) || c == ' ' || c == '_' || c == '-')) return false;
        return SaveParts(n).empty(); // not taken
    }
    bool SaveRename(const std::string& from, const std::string& to) {
        std::error_code ec;
        std::vector<std::pair<fs::path, fs::path>> done;
        for (const fs::path& p : SaveParts(from)) {
            const std::string f = p.filename().string();
            const fs::path dest = fs::path("saves") / (to + f.substr(from.size()));
            fs::rename(p, dest, ec);
            if (ec) {
                std::error_code ec2;
                for (auto it = done.rbegin(); it != done.rend(); ++it) fs::rename(it->second, it->first, ec2);
                return false;
            }
            done.emplace_back(p, dest);
        }
        return true;
    }
    bool SaveCopy(const std::string& from, const std::string& to) {
        std::error_code ec;
        std::vector<fs::path> created;
        for (const fs::path& p : SaveParts(from)) {
            const std::string f = p.filename().string();
            const fs::path dest = fs::path("saves") / (to + f.substr(from.size()));
            std::error_code ec2;
            const bool existed = fs::exists(dest, ec2);
            if (!existed) created.push_back(dest);
            fs::copy(p, dest, fs::copy_options::recursive, ec);
            if (ec) {
                for (const fs::path& d : created) fs::remove_all(d, ec2);
                return false;
            }
        }
        return true;
    }
    bool SaveDelete(const std::string& name) {
        std::error_code ec;
        for (const fs::path& p : SaveParts(name)) fs::remove_all(p, ec);
        return SaveParts(name).empty();
    }
    bool TestSaveOps() {
        std::error_code ec;
        fs::create_directories("saves/zz_test.sav.regions", ec);
        { FILE* f = fopen("saves/zz_test.sav", "w"); if (f) { fputs("test", f); fclose(f); } }
        { FILE* f = fopen("saves/zz_test.sav.regions/b1_0_0_0.rgn", "w"); if (f) { fputs("region", f); fclose(f); } }
        { FILE* f = fopen("saves/zz_test.sav.erosion", "w"); if (f) { fputs("bake", f); fclose(f); } }
        bool ok = true;
        auto check = [&](bool c, const char* what) { if (!c) { printf("bench: saves: %s: NO\n", what); ok = false; } };
        check(SaveParts("zz_test").size() == 3, "a save is its file, regions and bake");
        check(!SaveNameOk("zz_test") && !SaveNameOk("bad/name") && !SaveNameOk("bench") && SaveNameOk("zz_test2"), "names: taken, bad characters and bench refused");
        check(SaveCopy("zz_test", "zz_test2") && fs::exists("saves/zz_test2.sav.regions/b1_0_0_0.rgn", ec) && fs::exists("saves/zz_test2.sav.erosion", ec), "copy takes all three");
        check(SaveRename("zz_test2", "zz_test3") && SaveParts("zz_test2").empty() && SaveParts("zz_test3").size() == 3, "rename moves all three");
        { FILE* f = fopen("saves/zz_test.sav.s0", "w"); if (f) { fputs("s0", f); fclose(f); } }
        auto blockLast = [&](bool forCopy) {
            const auto parts = SaveParts("zz_test");
            const fs::path target = fs::path("saves") / ("zz_test4" + parts.back().filename().string().substr(std::string("zz_test").size()));
            if (forCopy || fs::is_directory(parts.back(), ec)) {
                FILE* f = fopen(target.string().c_str(), "w"); if (f) { fputs("block", f); fclose(f); }
            } else {
                fs::create_directories(target, ec);
            }
            return target;
        };
        check(SaveParts("zz_test").size() == 4, "with .s0 a save is four parts");
        blockLast(true);
        check(!SaveCopy("zz_test", "zz_test4") && SaveParts("zz_test").size() == 4 && SaveParts("zz_test4").size() == 1, "failed copy leaves the original complete and no half copy");
        SaveDelete("zz_test4");
        blockLast(false);
        check(!SaveRename("zz_test", "zz_test4") && SaveParts("zz_test").size() == 4 && SaveParts("zz_test4").size() == 1, "failed rename leaves the original complete and no half copy");
        SaveDelete("zz_test4");
        check(SaveDelete("zz_test3") && SaveDelete("zz_test") && SaveParts("zz_test").empty(), "delete removes all of it");
        printf("bench: saves (#279): copy, rename, delete of a save with regions and bake -> %s\n", ok ? "PASS" : "FAIL");
        return ok;
    }

    // The Load page's row state: which save is being renamed (its text) or waits for a second click to delete. (#1841, #1842) By
    // the save's name, not its row: a copy, rename or delete re-sorts the list, and a row index then pointed at another save.
    std::string renaming, deleting;
    std::string renameText;
bool renameSelected = false; // (#2238) Ctrl+A selected the whole name
    double deleteAsked = 0.0;
    std::string saveMessage;
    std::string oldWaterAsk; // (#6067) the save (its name) waiting for Switch or Cancel

    void RefreshSaves() {
        saves.clear();
        std::error_code ec;
        if (!fs::exists("saves", ec)) return;
        for (const auto& e : fs::directory_iterator("saves", ec)) {
            if (!e.is_regular_file() || !Menu_IsWorldSave(e.path().string())) continue;
            SaveEntry s;
            s.path = "saves/" + e.path().filename().string();
            s.name = e.path().stem().string();
            s.time = e.last_write_time(ec);
            // file_time -> time_t (C++17: via the clocks' current times).
            const auto sys = std::chrono::time_point_cast<std::chrono::system_clock::duration>(s.time - fs::file_time_type::clock::now() + std::chrono::system_clock::now());
            const std::time_t tt = std::chrono::system_clock::to_time_t(sys);
            char buf[64];
            std::strftime(buf, sizeof buf, "%Y-%m-%d %H:%M", std::localtime(&tt));
            s.when = buf;
            s.s0 = s0world::MenuShown() && GameSave_UsesNewWater(s.path);
            saves.push_back(s);
        }
        std::sort(saves.begin(), saves.end(), [](const SaveEntry& a, const SaveEntry& b) { return a.time > b.time; });
        saveScroll = 0.0f;
    }

    // (#6067) The Load page while a save waits to be switched back to the old water. True: the list changed.
    bool OldWaterPage() {
        const auto e = std::find_if(saves.begin(), saves.end(), [](const SaveEntry& v) { return v.name == oldWaterAsk; });
        if (e == saves.end()) { oldWaterAsk.clear(); return false; }
        const float s = Scale();
        const int fs = (int)(26 * s);
        const char* const lines[] = { TextFormat("Switch \"%s\" to old water?", e->name.c_str()),
                                      "Water that moved while the new water was on may be missing or show up twice.",
                                      "The save is backed up first." };
        for (int i = 0; i < 3; ++i) DrawText(lines[i], (GetScreenWidth() - MeasureText(lines[i], fs)) / 2, (int)(GetScreenHeight() * 0.38f + i * 40 * s), fs, kText);
        bool changed = false;
        const float under = 0.38f + 130.0f * s / GetScreenHeight(); // clear of the three lines at any height
        if (Button(Row(0, 300.0f, under), "Switch")) {
            const std::string backup = GameSave_SetOldWater(e->path);
            saveMessage = backup.empty() ? TextFormat("Could not switch %s: nothing was changed", e->name.c_str()) : TextFormat("%s now uses old water (backup made)", e->name.c_str());
            changed = !backup.empty();
            oldWaterAsk.clear();
        }
        if (Button(Row(1, 300.0f, under), "Cancel") || IsKeyPressed(KEY_ESCAPE)) oldWaterAsk.clear();
        return changed;
    }

    // A row of choice buttons: label, then one button per option (the chosen one in brackets). True when one is picked.
    bool Choice(Rectangle r, const char* label, const char* const* names, int n, int& v) {
        const int fs = (int)(r.height * 0.5f);
        DrawText(label, (int)r.x, (int)(r.y + (r.height - fs) * 0.5f), fs, kText);
        bool picked = false;
        for (int k = 0; k < n; ++k) {
            const Rectangle b = { r.x + r.width * 0.38f + k * (r.height * 2.4f), r.y + r.height * 0.1f, r.height * 2.2f, r.height * 0.8f };
            if (Button(b, v == k ? TextFormat("[%s]", names[k]) : names[k])) { v = k; picked = true; }
        }
        return picked;
    }

    // (#5604) The post effects, one row: each button is its own switch.
    bool EffectsRow(Rectangle r, GameSettings& s) {
        const int fs = (int)(r.height * 0.5f);
        DrawText("Effects", (int)r.x, (int)(r.y + (r.height - fs) * 0.5f), fs, kText);
        bool* const on[] = { &s.ssao, &s.contactShadows, &s.bloom };
        const char* const names[] = { "SSAO", "Contact", "Bloom" };
        bool picked = false;
        for (int k = 0; k < 3; ++k) {
            const Rectangle b = { r.x + r.width * 0.38f + k * (r.height * 3.9f), r.y + r.height * 0.1f, r.height * 3.7f, r.height * 0.8f };
            if (Button(b, TextFormat("%s: %s", names[k], *on[k] ? "on" : "off"))) { *on[k] = !*on[k]; picked = true; }
        }
        return picked;
    }

    // (#575) HUD widget positions: hudpos_<name>_x|_y keys in settings.txt (screen fractions, clamped away from the edges).
    static const char* const kHudKeyNames[kHudCount] = { "hotbar", "vitals", "minimap", "toasts" };
    static bool HudPosApply(GameSettings& s, const char* key, float v) { // (#575) hudpos_<name>_x|_y keys; true when consumed
        const char* ax = strrchr(key, '_');
        if (!ax || (ax[1] != 'x' && ax[1] != 'y') || strncmp(key, "hudpos_", 7)) return false;
        const size_t nl = (size_t)(ax - key - 7);
        for (int i = 0; i < kHudCount; ++i) if (strlen(kHudKeyNames[i]) == nl && !strncmp(key + 7, kHudKeyNames[i], nl)) { s.hudPos[i][ax[1] == 'y'] = std::clamp(v, 0.005f, 0.955f); return true; }
        return false;
    }
    static void HudPosReset(GameSettings& s) { const GameSettings d{}; for (int i = 0; i < kHudCount; ++i) { s.hudPos[i][0] = d.hudPos[i][0]; s.hudPos[i][1] = d.hudPos[i][1]; } }

    // The settings page (shared by both menus), in tabs (#512: one long list ran its Back button off a 720p screen).
    // Back is pinned to the bottom edge; if a tab's rows still would not fit above it, they shrink. Returns true on Back.
    enum class SettingsTab { Graphics, Controls, Keys, Audio, Gameplay, Interface, Count };
    SettingsTab settingsTab = SettingsTab::Graphics;
    int settingsRows[(int)SettingsTab::Count] = { 5, 5, 5, 5, 5, 7 };
    std::vector<std::string> voiceDevices; bool voiceDevicesListed = false; // (#3134) listed when the Audio page opens
    float settingsContentBottom = 0.0f; Rectangle settingsBackRect{}; // the last frame's layout (--shot-settings checks it)
    bool SettingsPage() {
        if (!gSettingsOpen) { gSettingsOpen = true; voiceDevicesListed = false; Settings_Apply(); }
        const float s = Scale();
        const float sh = (float)GetScreenHeight(), sw = (float)GetScreenWidth();
        const float backH = 58 * s, backY = sh - backH - 28 * s;
        // Tabs under the menu's title (the main menu's at 18%, the pause menu's at 20% of the height).
        const char* tabNames[] = { "Graphics", "Controls", "Keys", "Audio", "Gameplay", "Interface" };
        const float tabW = 200 * s, tabH = 46 * s, tabGap = 10 * s, tabY = sh * 0.30f;
        const float tabsX = (sw - ((int)SettingsTab::Count * tabW + ((int)SettingsTab::Count - 1) * tabGap)) * 0.5f;
        for (int t = 0; t < (int)SettingsTab::Count; ++t) {
            const Rectangle r = { tabsX + t * (tabW + tabGap), tabY, tabW, tabH };
            const bool on = (int)settingsTab == t;
            if (on) DrawRectangleRounded({ r.x - 3, r.y - 3, r.width + 6, r.height + 6 }, 0.2f, 6, Fade(SKYBLUE, 0.7f));
            if (Button(r, tabNames[t])) settingsTab = (SettingsTab)t;
        }
        // The tallest tab holds 5 rows and a note: shrink the rows if that would reach the Back button.
        const float top = tabY + tabH + 24 * s;
        const float h = SettingsRowHeight(backY - 16 * s - top, s, settingsRows[(int)settingsTab]), gap = h * 0.12f;
        const float w = 760.0f * s, x = (sw - w) * 0.5f;
        float y = top;
        bool changed = false;
        int rowsDrawn = 0;
        auto next = [&] { y += h + gap; ++rowsDrawn; };
        if (settingsTab != SettingsTab::Audio) voiceDevicesListed = false;
        switch (settingsTab) {
        case SettingsTab::Graphics: {
            { // Quality preset: Low/High fill the covered fields; anything else is Custom (derived, never picked).
                const Rectangle r = { x, y, w, h };
                const int preset = Settings_QualityPresetOf(settings);
                const int fs = (int)(r.height * 0.5f);
                DrawText(preset == 2 ? "Quality preset (Custom)" : "Quality preset", (int)r.x, (int)(r.y + (r.height - fs) * 0.5f), fs, kText);
                static const char* const presetNames[] = { "Low", "High" };
                for (int k = 0; k < 2; ++k) {
                    const Rectangle b = { r.x + r.width * 0.38f + k * (r.height * 2.4f), r.y + r.height * 0.1f, r.height * 2.2f, r.height * 0.8f };
                    if (Button(b, preset == k ? TextFormat("[%s]", presetNames[k]) : presetNames[k])) { Settings_FillQualityPreset(settings, k); changed = true; }
                }
            }
            next();
            changed |= Slider({ x, y, w, h }, "Field of view", settings.fov, 30.0f, 100.0f, "%.0f deg"); next();
            // Terrain detail (#297): how far out the terrain keeps its finer levels (the LOD factor). Flying drops to Low.
            // (#1610) "Balanced": LOD factor 2.75, ~5% faster than High (name: user 2026-11-23).
            static const char* detail[] = { "Low", "Medium", "Balanced", "High", "Ultra" };
            changed |= Choice({ x, y, w, h }, "Terrain detail", detail, 5, settings.terrainDetail); next();
            // (#4881) Shadow quality: Low turns the wide terrain cascade off (the shadow pass costs 7-17 ms on an iGPU). Medium is High for now.
            // (#5604) Minimal (stored as -1): no sun shadow maps.
            static const char* shadowQ[] = { "Minimal", "Low", "Medium", "High" };
            int sq = settings.shadowQuality + 1;
            if (Choice({ x, y, w, h }, "Shadow quality", shadowQ, 4, sq)) { settings.shadowQuality = sq - 1; changed = true; }
            next();
            changed |= EffectsRow({ x, y, w, h }, settings); next(); // (#5604)
            static const int nears[] = { 100, 200, 400 };
            static const char* nearNames[] = { "100 m", "200 m", "400 m" };
            int tn = 2;
            for (int k = 0; k < 3; ++k) if (settings.treeNear == nears[k]) tn = k;
            if (Choice({ x, y, w, h }, "Detailed trees", nearNames, 3, tn)) { settings.treeNear = nears[tn]; changed = true; }
            next();
            static const char* anisoNames[] = { "1x", "2x", "4x", "8x" };
            int af = settings.terrainAniso >= 8 ? 3 : settings.terrainAniso >= 4 ? 2 : settings.terrainAniso >= 2 ? 1 : 0;
            if (Choice({ x, y, w, h }, "Ground filtering", anisoNames, 4, af)) { settings.terrainAniso = 1 << af; changed = true; }
            next();
            changed |= Toggle({ x, y, w, h }, "Grass", settings.foliage); next();
            { // (#6036) strands and fall landings on moving water; off: foam from speed alone (the Low preset's)
                bool detailedFoam = settings.waterFoam != 0;
                if (Toggle({ x, y, w, h }, "Detailed water foam", detailedFoam)) { settings.waterFoam = detailedFoam ? 2 : 0; changed = true; }
                next();
            }
            changed |= Toggle({ x, y, w, h }, "VSync (no tearing)", settings.vsync); next();
            changed |= Toggle({ x, y, w, h }, "Show FPS", settings.showFps); next(); // on every screen (#572)
            changed |= FrameCapRow({ x, y, w, h }, settings.fpsCap); next(); // (#1624) 0 = uncapped
            // #131: how bright light rolls off - Clip (hard white), Knee (today's look; highlights roll off), ACES (filmic).
            static const char* curves[] = { "Clip", "Knee", "ACES" };
            changed |= Choice({ x, y, w, h }, "Tonemap", curves, 3, settings.tonemap); next();
            // (#1610) Anti-aliasing of the world: MSAA 4x (sharpest edges, the most GPU), 2x, FXAA (a cheap filter after the
            // tonemap) or off. Live; Low keeps it off (#302).
            static const char* aaNames[] = { "Off", "FXAA", "MSAA 2x", "MSAA 4x" };
            changed |= Choice({ x, y, w, h }, "Anti-aliasing", aaNames, 4, settings.antiAliasing); next();
            // (#3383) Render scale: the 3D scene at 50-100 % per side, upscaled to the window; the HUD stays sharp. Live.
            static const int scales[] = { 50, 67, 75, 85, 100 };
            static const char* scaleNames[] = { "50%", "67%", "75%", "85%", "100%" };
            int rs = 4;
            for (int k = 0; k < 5; ++k) if (settings.renderScale == scales[k]) rs = k;
            if (Choice({ x, y, w, h }, "Render scale", scaleNames, 5, rs)) { settings.renderScale = scales[rs]; changed = true; }
            next();
            changed |= Slider({ x, y, w, h }, "Brightness", settings.brightness, -1.0f, 1.0f, "%+.1f EV"); next(); // (#1166)
            // #302: Low also turns anti-aliasing (MSAA) off to save video memory; that takes a restart.
            static const int startDetail = settings.terrainDetail;
            if ((startDetail == 0) != (settings.terrainDetail == 0))
                DrawText("Anti-aliasing changes after a restart (Low: off)", (int)x, (int)y, (int)(h * 0.4f), Fade(kText, 0.7f));
            break;
        }
        case SettingsTab::Controls: {
            changed |= Slider({ x, y, w, h }, "Mouse sensitivity", settings.mouseSensitivity, 0.2f, 3.0f, "%.2fx"); next();
            // Camera smoothing (#168): how much the eye's small bumps (collision push-out on rough ground) are filtered.
            static const char* smoothing[] = { "Off", "Low", "Default", "High" };
            changed |= Choice({ x, y, w, h }, "Camera smoothing", smoothing, 4, settings.cameraSmoothing); next();
            break;
        }
        case SettingsTab::Interface: {
            // Interface size (#821): the game window and panels; Auto follows the screen's height (1080 p is 100%).
            static const float sizes[] = { 0.0f, 0.75f, 1.0f, 1.25f, 1.5f };
            static const char* sizeNames[] = { "Auto", "75%", "100%", "125%", "150%" };
            int sz = 0;
            for (int k = 0; k < 5; ++k) if (fabsf(settings.uiScale - sizes[k]) < 0.01f) sz = k;
            if (Choice({ x, y, w, h }, "Interface size", sizeNames, 5, sz)) { settings.uiScale = sizes[sz]; changed = true; }
            next();
            // (#575) HUD widget visibility (honoured in a later change).
            changed |= Toggle({ x, y, w, h }, "Show hotbar", settings.showHotbar); next();
            changed |= Toggle({ x, y, w, h }, "Show vitals bars", settings.showVitals); next();
            changed |= Toggle({ x, y, w, h }, "Show minimap", settings.showMinimap); next();
            changed |= Toggle({ x, y, w, h }, "Show toasts", settings.showToasts); next();
            if (Button({ x, y, w, h }, "Reset positions")) { HudPosReset(settings); Settings_Save(); } // (#575)
            next();
            if (Button({ x, y, w, h }, gInPauseMenu ? "Arrange HUD" : "Arrange HUD (from the pause menu)") && gInPauseMenu) gHudArrangeStart = true; // (#575) the HUD is behind the pause menu
            next();
            break;
        }
        case SettingsTab::Keys: {
            // Key bindings (#821): every action; click one, then press its new key or mouse button (Esc keeps the old one).
            static int waiting = -1;   // the action waiting for a key
            static int waitFrames = 0; // frames it has waited (the click that started it is no binding)
            static float scroll = 0.0f;
            // (#3433) the four magic keys hide while magic is off; the ability key is always listed
            static_assert((int)Act::MagicSight == (int)Act::Count - 9 && (int)Act::Cast == (int)Act::Count - 8 && (int)Act::SpellPrev == (int)Act::Count - 7 && (int)Act::SpellNext == (int)Act::Count - 6 && (int)Act::Ability == (int)Act::Count - 5, "the magic actions sit just before the ability and nudge keys");
            std::vector<Act> acts; // (#1249, #1253, #2596, #3433) no keys for a feature that isn't there; the ability key always shows
            for (int a = 0; a < (int)Act::Count; ++a) {
                const Act act = (Act)a;
                if (!Magic_Enabled() && (act == Act::MagicSight || act == Act::Cast || act == Act::SpellPrev || act == Act::SpellNext)) continue;
                acts.push_back(act);
            }
            const int n = (int)acts.size();
            const float rowH = std::min(40.0f * s, h * 0.8f), colGap = 24 * s, colW = (std::min(sw - 64 * s, 1500.0f * s) - colGap) * 0.5f;
            const float x0 = (sw - (2 * colW + colGap)) * 0.5f, listTop = y, listBottom = backY - 70 * s;
            const int rowsPerCol = (n + 1) / 2;
            const float content = rowsPerCol * (rowH + 4 * s), view = listBottom - listTop;
            if (waiting < 0) scroll = std::clamp(scroll - GetMouseWheelMove() * rowH * 2.0f, 0.0f, std::max(0.0f, content - view));
            BeginScissorMode((int)x0, (int)listTop, (int)(2 * colW + colGap), (int)view);
            for (int i = 0; i < n; ++i) {
                const Act act = acts[i];
                const int col = i / rowsPerCol, row = i % rowsPerCol;
                const float rx = x0 + col * (colW + colGap), ry = listTop + row * (rowH + 4 * s) - scroll;
                if (ry + rowH < listTop || ry > listBottom) continue;
                const int fs = (int)(rowH * 0.45f);
                DrawText(PlayerInput_ActLabel(act), (int)rx, (int)(ry + (rowH - fs) * 0.5f), fs, kText);
                const Rectangle kb = { rx + colW * 0.62f, ry, colW * 0.38f, rowH };
                const bool isWaiting = waiting == (int)act;
                const int code = PlayerInput_Binding(act);
                const bool changedKey = code != PlayerInput_DefaultBinding(act);
                if (Button(kb, isWaiting ? "press a key..." : changedKey ? TextFormat("%s *", PlayerInput_KeyName(code)) : PlayerInput_KeyName(code)) && waiting < 0) {
                    waiting = (int)act; waitFrames = 0;
                }
            }
            EndScissorMode();
            const Rectangle reset = { (sw - 360 * s) * 0.5f, listBottom + 12 * s, 360 * s, 44 * s };
            if (waiting < 0 && Button(reset, "Reset all to defaults")) { PlayerInput_ResetBindings(); changed = true; }
            y = listBottom;
            if (waiting >= 0) {
                // Waiting for the key: Esc keeps the old one (and stays on the page); the starting click is skipped.
                bool done = false;
                if (IsKeyPressed(KEY_ESCAPE)) done = true;
                else if (const int code = PlayerInput_PressedCode(); code >= 0 && waitFrames > 0) { PlayerInput_SetBinding((Act)waiting, code); changed = true; done = true; }
                ++waitFrames;
                if (done) waiting = -1;
                settingsContentBottom = y;
                settingsBackRect = { (sw - 300 * s) * 0.5f, backY, 300 * s, backH };
                if (changed) { Settings_Apply(); Settings_Save(); }
                DrawText("Press the new key or mouse button (Esc keeps the old one)", (int)x0, (int)(listBottom + 20 * s), (int)(22 * s), Fade(kText, 0.8f));
                return false;
            }
            break;
        }
        case SettingsTab::Audio: {
            changed |= Slider({ x, y, w, h }, Audio_V2() ? "Master volume" : "Volume", settings.volume, 0.0f, 1.0f, "%.2f"); next();
            if (Audio_V2()) // (#1238) the buses; the old engine has only the master volume
                for (int b = 1; b < (int)AudioBus::Count; ++b) { changed |= Slider({ x, y, w, h }, AudioBus_Name((AudioBus)b), settings.busVolume[b], 0.0f, 1.0f, "%.2f"); next(); }
            { // (#1244) captions for sounds, with their direction; (#1635) with either audio engine (creature wind-ups and hits always)
                static const char* const kSub[] = { "Off", "Important", "All" };
                changed |= Choice({ x, y, w, h }, "Subtitles", kSub, 3, settings.subtitles); next();
            }
            // (#3134) voice chat: what we hear, the mic (off until turned on here), and the push-to-talk key or button
            changed |= Toggle({ x, y, w, h }, "Hear players", settings.voiceIncoming); next();
            changed |= Toggle({ x, y, w, h }, "Microphone", settings.voiceMicEnabled); next();
            { // (#3134) the input device, by name: a click goes to the next one
                if (!voiceDevicesListed) { voiceDevices = VoiceDevice_List(); voiceDevicesListed = true; }
                std::string label = settings.voiceDevice.empty() ? "Default" : settings.voiceDevice;
                if (label.size() > 32) { // clipped, not inside a UTF-8 character
                    size_t n = 32;
                    while (n > 0 && ((unsigned char)label[n] & 0xC0) == 0x80) --n;
                    label = label.substr(0, n) + "...";
                }
                const bool missing = !settings.voiceDevice.empty() && std::find(voiceDevices.begin(), voiceDevices.end(), settings.voiceDevice) == voiceDevices.end();
                if (Button({ x, y, w, h }, TextFormat("Input device: %s%s", label.c_str(), missing ? " (not found)" : ""))) {
                    voiceDevices = VoiceDevice_List(); // an explicit click looks again
                    settings.voiceDevice = VoiceDevice_NextName(settings.voiceDevice, voiceDevices);
                    changed = true;
                }
                next();
            }
            static bool waiting = false; // for the next key or button, as on the Keys tab (Back is not drawn meanwhile)
            const bool waited = waiting;
            if (Button({ x, y, w, h }, waiting ? "press a key... (Esc or click keeps the old one)" : TextFormat("Push to talk: %s", PlayerInput_KeyName(settings.voicePttKey)))) waiting = true;
            next();
            if (waited) { // (not the frame of the click that started it)
                const bool esc = IsKeyPressed(KEY_ESCAPE);
                const int code = esc ? -1 : PlayerInput_PressedCode();
                const bool bind = Menu_VoiceKeyAllowed(code);
                if (bind) { settings.voicePttKey = code; changed = true; }
                // A left click cancels, on its release: cancelled on the press, the release on this row would re-arm it.
                if (esc || bind || IsMouseButtonReleased(MOUSE_BUTTON_LEFT)) waiting = false;
                settingsContentBottom = y;
                if (changed) { Settings_Apply(); Settings_Save(); }
                return false;
            }
            break;
        }
        case SettingsTab::Gameplay: {
            // (Difficulty is chosen on the New World screen and kept by the world, #526: no setting here.)
            // Comfort (#168): motion-sickness options.
            changed |= Toggle({ x, y, w, h }, "Reduce motion", settings.reduceMotion); next();
            static const char* const hitstop[] = { "Off", "Low", "Normal", "High" }; // (#3684)
            changed |= Choice({ x, y, w, h }, "Hit stop", hitstop, 4, settings.hitStop); next();
            static const char* shake[] = { "Off", "Low", "Normal", "High" }; // (#3684) trauma shake strength
            changed |= Choice({ x, y, w, h }, "Camera shake", shake, 4, settings.shakeIntensity); next();
            changed |= Toggle({ x, y, w, h }, "Hold to cast", settings.holdToCast); next();
            changed |= Toggle({ x, y, w, h }, "Spell aim preview", settings.aimPreview); next();
            changed |= Toggle({ x, y, w, h }, "Show hands", settings.showHands); next();
            static const char* bob[] = { "Full", "Reduced", "Off" };
            changed |= Choice({ x, y, w, h }, "Hand bob", bob, 3, settings.handBob); next();
            changed |= Toggle({ x, y, w, h }, "Speed vignette", settings.speedVignette); next();
            changed |= Toggle({ x, y, w, h }, "Firelight flicker", settings.fireFlicker); next(); // torches and campfires (#558)
            changed |= Toggle({ x, y, w, h }, "Double-tap to dodge", settings.doubleTapDodge); next(); // (#1218)
            changed |= Toggle({ x, y, w, h }, "Damage numbers", settings.damageNumbers); next(); // (#3388)
            changed |= Toggle({ x, y, w, h }, "Reduce flashing", settings.reduceFlashing); next(); // lightning (#1162)
            static const char* vision[] = { "Normal", "Red-green", "Blue-yellow" }; // (#1432) colour-blind-safe meaning colours
            changed |= Choice({ x, y, w, h }, "Colour vision", vision, 3, settings.colorVision); next();
            static const char* hints[] = { "Auto", "Always", "Off" }; // (#827) Auto: fades after your first 2 hours of play
            changed |= Choice({ x, y, w, h }, "Key hints", hints, 3, settings.keyHints); next();
            changed |= Toggle({ x, y, w, h }, "Inventory scroll: up sends", settings.invertSlotWheel); next(); // (#862) off: down sends to the other side, up pulls in (Mouse Tweaks)
            break;
        }
        case SettingsTab::Count: break;
        }
        settingsContentBottom = y;
        settingsRows[(int)settingsTab] = rowsDrawn; // the next frame sizes this tab's rows for what it really holds (#2955)
        settingsBackRect = { (sw - 300 * s) * 0.5f, backY, 300 * s, backH };
        if (changed) Settings_Apply();
        const bool back = Button(settingsBackRect, "Back") || IsKeyPressed(KEY_ESCAPE);
        if (back) { gSettingsOpen = false; Settings_Apply(); Settings_Save(); }
        return back;
    }
}

std::string Settings_LocalNameOrDefault(const std::string& n) { // (#3105) the local twin of hostserver's NameAcceptable
    if (n.empty() || n.size() > 24 || n.front() == ' ' || n.back() == ' ') return "player";
    for (unsigned char ch : n) if (ch < 0x20 || ch == 0x7F || ch == '/' || ch == '\\') return "player";
    if (TextSafe_Sanitize(n, TextKind::Name) != n) return "player"; // invisible, bidi or foldable characters, doubled spaces
    if (TextSafe_HasProfanity(n)) return "player"; // the host's filter (on by default)
    return n; // acceptable: byte for byte, so an existing client_<name>.sav is still found
}

static std::string BlockNameEncode(const std::string& id, const std::string& name) { // (#3134) one token, at most 63 chars
    std::string out = id + ":";
    static const char* hex = "0123456789ABCDEF";
    for (unsigned char c : name) {
        const bool safe = (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || (c >= '0' && c <= '9') || c == '.' || c == '_' || c == '-';
        if (safe) { if (out.size() + 1 > 63) break; out += (char)c; }
        else { if (out.size() + 3 > 63) break; out += '%'; out += hex[c >> 4]; out += hex[c & 15]; }
    }
    return out;
}
static bool BlockNameSplit(const std::string& token, std::string& id, std::string& name) { // (#3134) first ':'; %XX decodes, other % kept
    const std::size_t colon = token.find(':');
    if (colon == std::string::npos || colon == 0) return false;
    id = token.substr(0, colon);
    name.clear();
    for (std::size_t i = colon + 1; i < token.size(); ++i) {
        if (token[i] == '%' && i + 2 < token.size() && std::isxdigit((unsigned char)token[i + 1]) && std::isxdigit((unsigned char)token[i + 2])) {
            name += (char)(std::stoi(token.substr(i + 1, 2), nullptr, 16));
            i += 2;
        } else name += token[i];
    }
    return true;
}
void Settings_Load() {
    FILE* f = fopen("settings.txt", "r");
    if (f) {
        settings.mpBlocked.clear(); // (#3134) rebuilt from the file below
        settings.mpRecent.clear(); // rebuilt from the file below, no duplicates
        bool haveFoam = false; // (#6036) a file from before the water foam setting has no line for it
        bool haveLook = false;
        char key[64], val[64];
        while (fscanf(f, " %63s", key) == 1) {
            if (!strcmp(key, "voicedevice")) { // (#3134) a device name: the rest of the line, spaces and all
                char line[512] = "";
                if (fgets(line, sizeof line, f)) { line[strcspn(line, "\r\n")] = '\0'; settings.voiceDevice = line[0] == ' ' ? line + 1 : line; }
                continue;
            }
            if (fscanf(f, " %63s", val) != 1) break; // values are numbers, except log_level's word (#514)
            const float v = strtof(val, nullptr);
            if (!strcmp(key, "log_level")) { settings.logLevel = val; continue; }
            if (!strcmp(key, "capture_dir")) { settings.captureDir = val; continue; } // (#2263)
            // Multiplayer (#341): words (a name, addresses), the suit colour in hex.
            if (!strcmp(key, "player_uuid")) { settings.playerUuid = val; continue; } // (#346)
            if (!strcmp(key, "mp_block")) { // (#3134) "kind:id"
                const char* colon = strchr(val, ':');
                if (colon && colon != val && colon[1]) BlockList_Block(settings, atoi(val), colon + 1, "");
                continue;
            }
            if (!strcmp(key, "mp_blockname")) { // (#3134) "<id>:<encoded lastName>", follows its mp_block line
                std::string id, decoded;
                if (BlockNameSplit(val, id, decoded) && !decoded.empty())
                    for (BlockEntry& e : settings.mpBlocked) if (e.id == id) { e.lastName = decoded; break; } // existing entry only
                continue;
            }
            if (!strncmp(key, "bind_", 5)) { Act a; if (PlayerInput_ActFromId(key + 5, a)) PlayerInput_SetBinding(a, atoi(val)); continue; } // (#821) a key binding
            if (!strcmp(key, "uiscale")) { settings.uiScale = std::clamp(v, 0.0f, 1.5f); continue; } // (#821) 0 auto
            if (!strncmp(key, "tabwin_", 7) && key[7] >= '0' && key[7] <= '3' && !key[8]) { settings.tabWin[key[7] - '0'] = std::clamp(v, 0.0f, 1.0f); continue; } // (#1080)
            if (HudPosApply(settings, key, v)) continue; // (#575)
            if (!strcmp(key, "subtitles")) { settings.subtitles = std::clamp((int)v, 0, 2); continue; } // (#1244)
            if (!strcmp(key, "voicemic")) { settings.voiceMicEnabled = v != 0.0f; continue; } // (#3134)
            if (!strcmp(key, "voicepttkey")) { settings.voicePttKey = Menu_VoiceKeyAllowed((int)v) ? (int)v : 0; continue; } // (#3134)
            if (!strcmp(key, "voicein")) { settings.voiceIncoming = v != 0.0f; continue; } // (#3134)
            if (!strcmp(key, "llm")) { settings.llmMode = std::clamp((int)v, 0, 2); continue; } // (#3116)
            if (!strncmp(key, "volume_", 7)) { // (#1238) a bus volume
                for (int b = 1; b < (int)AudioBus::Count; ++b) if (!strcmp(key + 7, AudioBus_Key((AudioBus)b))) settings.busVolume[b] = std::clamp(v, 0.0f, 1.0f);
                continue;
            }
            if (!strcmp(key, "mp_name")) { settings.mpName = val; continue; }
            if (!strcmp(key, "mp_address")) { settings.mpAddress = val; continue; }
            if (!strcmp(key, "mp_recent")) { if (settings.mpRecent.size() < 5 && std::find(settings.mpRecent.begin(), settings.mpRecent.end(), val) == settings.mpRecent.end()) settings.mpRecent.push_back(val); continue; }
            if (!strcmp(key, "mp_suit")) { settings.mpSuit = (uint32_t)strtoul(val, nullptr, 16) & 0xFFFFFFu; continue; }
            if (!strcmp(key, "mp_port")) { settings.mpPort = std::clamp((int)v, 1024, 65535); continue; }
            if (!strcmp(key, "mp_maxplayers")) { settings.mpMaxPlayers = std::clamp((int)v, 1, 64); continue; }
            if (!strcmp(key, "mouse")) settings.mouseSensitivity = std::clamp(v, 0.2f, 3.0f);
            else if (!strcmp(key, "fov")) settings.fov = std::clamp(v, 30.0f, 100.0f);
            else if (!strcmp(key, "volume")) settings.volume = std::clamp(v, 0.0f, 1.0f);
            else if (!strcmp(key, "foliage")) settings.foliage = v != 0.0f;
            else if (!strcmp(key, "fpscap")) settings.fpsCap = std::max(0, (int)v);
            else if (!strcmp(key, "vsync")) settings.vsync = v != 0.0f;
            else if (!strcmp(key, "showfps")) settings.showFps = v != 0.0f;
            else if (!strcmp(key, "showhotbar")) settings.showHotbar = v != 0.0f; // (#575)
            else if (!strcmp(key, "showvitals")) settings.showVitals = v != 0.0f;
            else if (!strcmp(key, "showminimap")) settings.showMinimap = v != 0.0f;
            else if (!strcmp(key, "showtoasts")) settings.showToasts = v != 0.0f;
            else if (!strcmp(key, "reducemotion")) settings.reduceMotion = v != 0.0f;
            else if (!strcmp(key, "hitstop")) settings.hitStop = std::clamp((int)v, 0, 3); // (#3684)
            else if (!strcmp(key, "shakeintensity")) settings.shakeIntensity = std::clamp((int)v, 0, 3); // (#3684) a missing line stays 2
            else if (!strcmp(key, "holdtocast")) settings.holdToCast = v != 0.0f; // (#2923)
            else if (!strcmp(key, "aimpreview")) settings.aimPreview = v != 0.0f; // (#2918)
            else if (!strcmp(key, "showhands")) settings.showHands = v != 0.0f;
            else if (!strcmp(key, "handbob")) settings.handBob = std::clamp((int)v, 0, 2);
            else if (!strcmp(key, "difficulty")) settings.difficulty = std::clamp((int)v, 0, 3);
            else if (!strcmp(key, "xprate")) settings.xpRate = std::clamp((float)v, 0.5f, 5.0f); // (#883)
            else if (!strcmp(key, "terraindetail")) { static const int kOld[] = { 0, 1, 3, 4 }; settings.terrainDetail = kOld[std::clamp((int)v, 0, 3)]; } // (the four-level numbering, before #1610)
            else if (!strcmp(key, "terraindetail5")) settings.terrainDetail = std::clamp((int)v, 0, 4); // (#1610) five levels (after the old key: it wins)
            else if (!strcmp(key, "shadowquality")) settings.shadowQuality = std::clamp((int)v, -1, 2); // (#4881) a missing line stays 2 (High)
            else if (!strcmp(key, "waterfoam")) { settings.waterFoam = v != 0.0f ? 2 : 0; haveFoam = true; }
            else if (!strcmp(key, "waterlook")) { settings.waterLook = v != 0.0f ? 1 : 0; haveLook = true; }
            else if (!strcmp(key, "ssao")) settings.ssao = v != 0.0f; // (#5604) these five: a missing line keeps the default
            else if (!strcmp(key, "contactshadows")) settings.contactShadows = v != 0.0f;
            else if (!strcmp(key, "bloom")) settings.bloom = v != 0.0f;
            else if (!strcmp(key, "treenear")) settings.treeNear = std::clamp((int)v, 100, 400);
            else if (!strcmp(key, "terrainaniso")) settings.terrainAniso = std::clamp((int)v, 1, 8);
            else if (!strcmp(key, "treedist")) settings.treeDist = std::clamp((int)v, 100, 10000);
            else if (!strcmp(key, "grassdist")) settings.grassDist = std::clamp((int)v, 10, 200);
            else if (!strcmp(key, "camerasmoothing")) settings.cameraSmoothing = std::clamp((int)v, 0, 3);
            else if (!strcmp(key, "tonemap")) settings.tonemap = std::clamp((int)v, 0, 2); // (#131)
            else if (!strcmp(key, "antialiasing")) settings.antiAliasing = std::clamp((int)v, 0, 4); // (#1610; 4 = TAA, #3430: set by hand until the menu row, B7)
            else if (!strcmp(key, "renderscale")) settings.renderScale = std::clamp((int)v, 50, 100); // (#3383) a missing line stays 100
            else if (!strcmp(key, "brightness")) settings.brightness = std::clamp(v, -1.0f, 1.0f); // (#1166)
            else if (!strcmp(key, "speedvignette")) settings.speedVignette = v != 0.0f;
            else if (!strcmp(key, "fireflicker")) settings.fireFlicker = v != 0.0f;
            else if (!strcmp(key, "reduceflashing")) settings.reduceFlashing = v != 0.0f;
            else if (!strcmp(key, "colorvision")) settings.colorVision = std::clamp((int)v, 0, 2); // (#1432)
            else if (!strcmp(key, "keyhints")) settings.keyHints = std::clamp((int)v, 0, 2); // (#827)
            else if (!strcmp(key, "invertslotwheel")) settings.invertSlotWheel = v != 0; // (#862)
            else if (!strcmp(key, "doubletapdodge")) settings.doubleTapDodge = v != 0; // (#1218)
            else if (!strcmp(key, "damagenumbers")) settings.damageNumbers = v != 0; // (#3388)
        }
        fclose(f);
        // (#6036) such a player on Low (the preset, or the lowest terrain detail) keeps the cheap foam; the player's own choice, once saved, sticks
        if (!haveFoam && (settings.terrainDetail == 0 || Settings_QualityPresetOf(settings) == 0)) settings.waterFoam = 0;
        if (!haveLook && (settings.terrainDetail == 0 || Settings_QualityPresetOf(settings) == 0)) settings.waterLook = 0;
    }
    if (!PlayerId_Valid(settings.playerUuid)) { settings.playerUuid = PlayerId_New(); Settings_Save(); } // (#346) made on the first start
    Settings_Apply();
}

bool BlockList_IsBlocked(const GameSettings& s, int kind, const std::string& id) {
    if (id.empty()) return false;
    for (const BlockEntry& e : s.mpBlocked) if (e.kind == kind && e.id == id) return true;
    return false;
}
void BlockList_Block(GameSettings& s, int kind, const std::string& id, const std::string& lastName) {
    if (kind != 0 && kind != 1) return; // (#3134) only public and Steam ids
    if (id.empty()) return;
    for (BlockEntry& e : s.mpBlocked) {
        if (e.kind == kind && e.id == id) { if (!lastName.empty()) e.lastName = lastName; return; }
    }
    s.mpBlocked.push_back({kind, id, lastName});
}
void BlockList_Unblock(GameSettings& s, int kind, const std::string& id) {
    s.mpBlocked.erase(std::remove_if(s.mpBlocked.begin(), s.mpBlocked.end(),
        [&](const BlockEntry& e) { return e.kind == kind && e.id == id; }), s.mpBlocked.end());
}

void Settings_Save() {
    FILE* f = fopen("settings.txt", "w");
    if (!f) return;
    fprintf(f, "mouse %.3f\nfov %.1f\nvolume %.3f\nfoliage %d\nfpscap %d\nvsync %d\nreducemotion %d\n", settings.mouseSensitivity, settings.fov, settings.volume,
            settings.foliage ? 1 : 0, settings.fpsCap, settings.vsync ? 1 : 0, settings.reduceMotion ? 1 : 0);
    fprintf(f, "shakeintensity %d\n", settings.shakeIntensity); // (#3684)
    for (int b = 1; b < (int)AudioBus::Count; ++b) fprintf(f, "volume_%s %.3f\n", AudioBus_Key((AudioBus)b), settings.busVolume[b]); // (#1238)
    fprintf(f, "subtitles %d\n", settings.subtitles); // (#1244)
    fprintf(f, "llm %d\n", settings.llmMode); // (#3116)
    fprintf(f, "showhands %d\nhandbob %d\n", settings.showHands ? 1 : 0, settings.handBob);
    fprintf(f, "difficulty %d\n", settings.difficulty);
    fprintf(f, "xprate %g\n", settings.xpRate); // (#883)
    fprintf(f, "showfps %d\n", settings.showFps ? 1 : 0);
    { static const int kOld[] = { 0, 1, 2, 2, 3 }; // (#1610) older builds read the four levels (Balanced -> High)
      fprintf(f, "terraindetail %d\ncamerasmoothing %d\nspeedvignette %d\n", kOld[std::clamp(settings.terrainDetail, 0, 4)], settings.cameraSmoothing, settings.speedVignette ? 1 : 0); } // (terrain detail was never saved, #297)
    fprintf(f, "terraindetail5 %d\n", settings.terrainDetail); // (#1610) the five levels; after terraindetail, so it wins on load
    fprintf(f, "shadowquality %d\n", settings.shadowQuality); // (#4881)
    fprintf(f, "waterfoam %d\n", settings.waterFoam); // (#6036)
    fprintf(f, "waterlook %d\n", settings.waterLook); // (#6036)
    fprintf(f, "ssao %d\ncontactshadows %d\nbloom %d\ntreenear %d\nterrainaniso %d\n", settings.ssao ? 1 : 0, settings.contactShadows ? 1 : 0,
            settings.bloom ? 1 : 0, settings.treeNear, settings.terrainAniso); // (#5604)
    fprintf(f, "treedist %d\ngrassdist %d\n", settings.treeDist, settings.grassDist);
    fprintf(f, "tonemap %d\n", settings.tonemap); // (#131)
    fprintf(f, "antialiasing %d\n", settings.antiAliasing); // (#1610)
    fprintf(f, "renderscale %d\n", settings.renderScale); // (#3383)
    fprintf(f, "brightness %.2f\n", settings.brightness); // (#1166)
    fprintf(f, "fireflicker %d\n", settings.fireFlicker ? 1 : 0);
    fprintf(f, "reduceflashing %d\n", settings.reduceFlashing ? 1 : 0);
    fprintf(f, "voicemic %d\nvoicepttkey %d\n", settings.voiceMicEnabled ? 1 : 0, settings.voicePttKey); // (#3134)
    fprintf(f, "voicein %d\n", settings.voiceIncoming ? 1 : 0); // (#3134)
    fprintf(f, "holdtocast %d\n", settings.holdToCast ? 1 : 0); // (#2923)
    fprintf(f, "aimpreview %d\n", settings.aimPreview ? 1 : 0); // (#2918)
    fprintf(f, "colorvision %d\n", settings.colorVision); // (#1432)
    fprintf(f, "uiscale %.2f\n", settings.uiScale); // (#821)
    fprintf(f, "showhotbar %d\nshowvitals %d\nshowminimap %d\nshowtoasts %d\n", // (#575)
            settings.showHotbar ? 1 : 0, settings.showVitals ? 1 : 0, settings.showMinimap ? 1 : 0, settings.showToasts ? 1 : 0);
    for (int k = 0; k < 4; ++k) fprintf(f, "tabwin_%d %.4f\n", k, settings.tabWin[k]); // (#1080) the Tab window's place and size
    for (int i = 0; i < kHudCount; ++i) fprintf(f, "hudpos_%s_x %.3f\nhudpos_%s_y %.3f\n", kHudKeyNames[i], settings.hudPos[i][0], kHudKeyNames[i], settings.hudPos[i][1]); // (#575)
    fprintf(f, "keyhints %d\n", settings.keyHints); // (#827)
    fprintf(f, "invertslotwheel %d\n", settings.invertSlotWheel ? 1 : 0); // (#862)
    fprintf(f, "doubletapdodge %d\n", settings.doubleTapDodge ? 1 : 0); // (#1218)
    fprintf(f, "damagenumbers %d\n", settings.damageNumbers ? 1 : 0); // (#3388)
    fprintf(f, "hitstop %d\n", settings.hitStop); // (#3684)
    for (int a = 0; a < (int)Act::Count; ++a) // (#821) only the key bindings changed from their defaults
        if (PlayerInput_Binding((Act)a) != PlayerInput_DefaultBinding((Act)a)) fprintf(f, "bind_%s %d\n", PlayerInput_ActId((Act)a), PlayerInput_Binding((Act)a));
    if (!settings.logLevel.empty()) fprintf(f, "log_level %s\n", settings.logLevel.c_str()); // set by hand in the file (#514)
    if (!settings.captureDir.empty()) fprintf(f, "capture_dir %s\n", settings.captureDir.c_str()); // (#2263) set by hand in the file
    // Multiplayer (#341; never the password).
    if (!settings.mpName.empty()) fprintf(f, "mp_name %s\n", settings.mpName.c_str());
    if (!settings.mpAddress.empty()) fprintf(f, "mp_address %s\n", settings.mpAddress.c_str());
    for (const std::string& a : settings.mpRecent) fprintf(f, "mp_recent %s\n", a.c_str());
    fprintf(f, "mp_suit %06x\nmp_port %d\nmp_maxplayers %d\n", settings.mpSuit, settings.mpPort, settings.mpMaxPlayers);
    if (!settings.playerUuid.empty()) fprintf(f, "player_uuid %s\n", settings.playerUuid.c_str()); // (#346)
    for (const BlockEntry& e : settings.mpBlocked) { // (#3134) by id, never by name
        if ((e.kind == 0 || e.kind == 1) && !e.id.empty()) {
            fprintf(f, "mp_block %d:%s\n", e.kind, e.id.c_str());
            if (!e.lastName.empty()) fprintf(f, "mp_blockname %s\n", BlockNameEncode(e.id, e.lastName).c_str());
        }
    }
    // (#3134) Last: the name may hold spaces, and an older build reads those as further pairs.
    if (!settings.voiceDevice.empty()) fprintf(f, "voicedevice %s\n", settings.voiceDevice.c_str());
    fclose(f);
}

int Display_MonitorHz() {
    // (#1624) The refresh rate of the monitor the window is on. The playtest's "Monitor" cap read 60 on a 144 Hz screen: every
    // reading went through max(60, ...), so a failed one (0) looked like 60. When the window's monitor reads nothing, the
    // fastest monitor's rate stands in; each new answer is logged with what every monitor reports, for the next look.
    const int current = GetCurrentMonitor(), count = GetMonitorCount();
    int hz = current >= 0 && current < count ? GetMonitorRefreshRate(current) : 0;
    int fastest = 0;
    for (int m = 0; m < count; ++m) fastest = std::max(fastest, GetMonitorRefreshRate(m));
    if (hz <= 0) hz = fastest;
    static int logged = -1;
    if (hz != logged) {
        logged = hz;
        std::string all;
        for (int m = 0; m < count; ++m) all += TextFormat("%s%d: %d Hz (%s)", m ? ", " : "", m, GetMonitorRefreshRate(m), GetMonitorName(m));
        LOG_INFO("Display", "refresh rate %d Hz (the window's monitor %d of %d; %s)", hz, current, count, all.c_str());
    }
    return hz > 0 ? hz : 60;
}

void Settings_FillMin(GameSettings& s) {
    s.terrainDetail = 0;     // Low
    s.waterFoam = 0;
    s.waterLook = 0;
    s.shadowQuality = -1;    // Minimal: no sun shadow maps (#5604, user 2026-12-22)
    s.ssao = false;
    s.contactShadows = false;
    s.bloom = false;
    s.treeNear = 100;
    s.terrainAniso = 1;
    s.antiAliasing = 0;      // Off: no MSAA, FXAA or TAA
    s.renderScale = 100;     // full resolution (ruling, #5170)
    s.grass = false;         // decorative only; trees, bushes and stones are harvestable and always drawn (#5170)
    s.cameraSmoothing = 0;   // Off
    s.treeDist = 2000; s.grassDist = 100; // today's defaults, overriding any saved value
}

// (#4888) Only the measured knob that is a setting; shadow map, tree and grass distance: presetknobs.h.
void Settings_FillLow(GameSettings& s) {
    s.bloom = false;         // user 2026-12-21
    s.waterFoam = 0;
    s.waterLook = 0;
    s.treeDist = kLowTreeDist; s.grassDist = kLowGrassDist;
}

void Settings_FillQualityPreset(GameSettings& s, int preset) {
    if (preset == 0) { // Low
        s.bloom = false; s.waterFoam = 0; s.waterLook = 0; s.treeDist = kLowTreeDist; s.grassDist = kLowGrassDist;
    } else { // High: today's defaults
        s.bloom = true; s.waterFoam = 2; s.waterLook = 1; s.treeDist = 2000; s.grassDist = 100;
    }
}

int Settings_QualityPresetOf(const GameSettings& s) {
    if (!s.bloom && s.treeDist == kLowTreeDist && s.grassDist == kLowGrassDist) return 0; // Low
    if (s.bloom && s.treeDist == 2000 && s.grassDist == 100) return 1; // High
    return 2; // Custom
}

bool Settings_MinPreset() {
    const char* e = getenv("RAYLIBGAME_SETTINGS");
    if (!e || !e[0]) return false;
    if (!strcmp(e, "min")) return true;
    if (strcmp(e, "low")) LOG_WARN("Settings", "RAYLIBGAME_SETTINGS=%s is unknown (only min or low): ignored", e);
    return false;
}

// (#5604) The shadow level in effect (-1 Minimal .. 2): RAYLIBGAME_SHADOW_QUALITY=N over the setting, then
// RAYLIBGAME_SHADOWS_MINIMAL: 1 forces Minimal, 0 forces at least Low (the A/B against a setting or preset that has Minimal).
static int ShadowLevelInEffect(int setting, const char* quality, const char* minimal) {
    int level = quality && quality[0] ? atoi(quality) : setting;
    if (minimal && minimal[0] == '1') return -1;
    if (minimal && minimal[0] == '0') level = std::max(level, 0);
    return std::clamp(level, -1, 2);
}

// (#4888) Low changes only what it names: applying every GameSettings default here would also move far_cheap_from and
// MSAA away from what a bench without the preset draws, and an A/B would credit Low with that.
void Settings_ApplyEnvPreset() {
    if (Settings_MinPreset()) { Settings_ApplyGraphics(); return; }
    if (!PresetKnobs_Low()) return;
    bool ssao = false, contact = false, bloom = false;
    SceneTarget_PostEffects(ssao, contact, bloom);
    GameSettings s;
    s.ssao = ssao; s.contactShadows = contact; s.bloom = bloom;
    Settings_FillLow(s);
    SceneTarget_SetPostEffects(s.ssao, s.contactShadows, s.bloom);
    if (const char* e = getenv("RAYLIBGAME_WATER_FOAM"); !e || !e[0]) gWaterFoam = s.waterFoam; // (#6036)
    if (const char* e = getenv("RAYLIBGAME_WATER_LOOK"); !e || !e[0]) gWaterLook = s.waterLook; // (#6036)
}

// The preset is laid over a copy: `settings` stays the player's, so settings.txt never holds the preset's values.
void Settings_ApplyGraphics() {
    GameSettings s = settings;
    if (Settings_MinPreset()) Settings_FillMin(s);
    if (PresetKnobs_Low()) Settings_FillLow(s);
    { const char* e = getenv("RAYLIBGAME_WATER_FOAM"); // (#6036) env wins, as shadow quality
      gWaterFoam = std::clamp(e && e[0] ? atoi(e) : s.waterFoam, 0, 2); }
    { const char* e = getenv("RAYLIBGAME_WATER_LOOK"); gWaterLook = std::clamp(e && e[0] ? atoi(e) : s.waterLook, 0, 1); }
    grassEnabled = s.foliage && s.grass; // (#5170) grass only: foliageEnabled (bench --no-foliage) is not a player option
    if (!kTreeDistFromFlag && (!getenv("RAYLIBGAME_TREE_DIST") || !getenv("RAYLIBGAME_TREE_DIST")[0])) kTreeDrawDistance = (float)s.treeDist;
    if (!kGrassDistFromFlag && (!getenv("RAYLIBGAME_GRASS_DIST") || !getenv("RAYLIBGAME_GRASS_DIST")[0])) kGrassDrawDistance = (float)s.grassDist;
    { const int level = ShadowLevelInEffect(s.shadowQuality, getenv("RAYLIBGAME_SHADOW_QUALITY"), getenv("RAYLIBGAME_SHADOWS_MINIMAL")); // (#4881)
      Scene_SetShadowQuality(level); Scene_SetShadowsMinimal(level < 0); }
    SceneTarget_SetPostEffects(s.ssao, s.contactShadows, s.bloom); // (#5604) their env switches win
    gTreeNearDistance = (float)s.treeNear;                         // (#5604) RAYLIBGAME_TREE_NEAR wins
    TerrainLayers_SetAniso(s.terrainAniso);                        // (#5604) RAYLIBGAME_TERRAIN_ANISO wins
    { const float kDetail[] = { 2.0f, 2.5f, 2.75f, 3.0f, 4.0f }; lodSettings.detailFactor = kDetail[std::clamp(s.terrainDetail, 0, 4)]; } // #297; (#1610) 2.75: Balanced
    lodSettings.preloadRadius = s.terrainDetail == 0 ? 150.0f : 300.0f; // #302 (user 2026-11-15): Low keeps a smaller spawn ring (VRAM)
    // (#1924) Low and Medium shade terrain past 150 m the cheap way (#1610 item 4; detail maps are gone by 120 m). GUESS:
    // the 2060-class laptop's terrain pass is pixel-bound at the horizon; Balanced and up keep the full shader.
    lodSettings.farCheapFrom = s.terrainDetail <= 1 ? 150.0f : 0.0f;
    { static const int kCurve[] = { 5, 0, 4 }; SceneTarget_SetTonemap(kCurve[std::clamp(s.tonemap, 0, 2)]); } // (#131, #3712) Clip, Knee, ACES -> the renumbered shader modes
    SceneTarget_SetBrightness(s.brightness); // (#1166)
    { const int aa = s.terrainDetail == 0 ? 0 : std::clamp(s.antiAliasing, 0, 4); SceneTarget_SetAntiAliasing(aa == 3 ? 4 : aa == 2 ? 2 : 0, aa == 1, aa == 4); } // (#1610; #302: Low = off)
    SceneTarget_SetRenderScale(std::clamp(s.renderScale, 50, 100) / 100.0f); // (#3383)
    { const float kScale[] = { 1.0f, 0.5f, 1.0f, 2.4f }; const int k = std::clamp(s.cameraSmoothing, 0, 3); player.eyeSmoothing = k > 0; player.eyeSmoothScale = kScale[k]; } // #168
}

// Read back from what draws, so a bench (no settings.txt), the env overrides and the command line's flags show as they are.
void Settings_PrintInEffect() {
    int samples = 0; bool fxaa = false, taa = false; float scale = 1.0f; int tonemap = 0;
    SceneTarget_InEffect(samples, fxaa, taa, scale, tonemap);
    bool ssao = false, contact = false, bloom = false;
    SceneTarget_PostEffects(ssao, contact, bloom);
    printf("settings: preset=%s terrain_lod=%g preload=%g far_cheap_from=%g shadow_quality=%d foliage=%d grass=%d msaa_samples=%d fxaa=%d taa=%d render_scale=%d%% camera_smoothing=%g tonemap=%d ssao=%d contact_shadows=%d bloom=%d tree_near=%g terrain_aniso=%d\n",
           Settings_MinPreset() ? "min" : PresetKnobs_Low() ? "low" : "none", lodSettings.detailFactor, lodSettings.preloadRadius, lodSettings.farCheapFrom, Scene_ShadowsMinimal() ? -1 : Scene_ShadowQuality(),
           foliageEnabled ? 1 : 0, grassEnabled ? 1 : 0, samples, fxaa ? 1 : 0, taa ? 1 : 0, (int)lroundf(scale * 100.0f),
           player.eyeSmoothing ? player.eyeSmoothScale : 0.0f, tonemap,
           ssao ? 1 : 0, contact ? 1 : 0, bloom ? 1 : 0, Trees_NearDistance(), TerrainLayers_Aniso());
    fflush(stdout);
}

void Settings_Apply() {
    player.mouseSensitivity = kDefaultMouse * settings.mouseSensitivity;
    ship.mouseSensitivity = kDefaultShipMouse * settings.mouseSensitivity;
    telescope.baseFov = settings.fov; // the camera's fov is set by the game each frame it is not zoomed
    Audio_SetMasterVolume(settings.volume);
    static_assert(sizeof(settings.busVolume) / sizeof(settings.busVolume[0]) == (int)AudioBus::Count, "one volume per audio bus");
    for (int b = 1; b < (int)AudioBus::Count; ++b) Audio_SetBusVolume((AudioBus)b, settings.busVolume[b]); // (#1238)
    Subtitles_SetLevel((SubtitleLevel)std::clamp(settings.subtitles, 0, 2)); // (#1244)
    VoiceDevice_SetName(settings.voiceDevice.c_str()); // (#3134) voicewiring reopens the mic if it changed
    UiPalette_Set((ColorVision)std::clamp(settings.colorVision, 0, 2)); // (#1432)
    Settings_ApplyGraphics();
    if (Headless()) { FramePacer_SetTarget(kSimHz); SetFrameTarget(kSimHz); } // #326: a server (hidden window) ticks at the sim rate: vsync never throttles a hidden window, so "uncapped" spun a core
    else {
    if (settings.vsync) SetWindowState(FLAG_VSYNC_HINT); else ClearWindowState(FLAG_VSYNC_HINT);
    // (#1624) The cap as set: 0 = uncapped (VSync, when on, still holds it to the monitor). It was "Monitor" for 0, which read
    // 60 on a 144 Hz screen (any failed read became 60): Display_MonitorHz falls back and logs what each monitor reports.
    { const int fps = EffectiveFpsCap(settings.fpsCap, gSettingsOpen);
      FramePacer_SetTarget(fps); SetFrameTarget(fps, settings.vsync ? Display_MonitorHz() : 0); } // (#545) the budget's target
    }
    player.smoothMotion = settings.reduceMotion;
    gDoubleTapDodge = settings.doubleTapDodge; // (#1218)
    player.speedVignette = settings.speedVignette;
}

bool Menu_IsWorldSave(const std::string& path) {
    const fs::path p(path);
    std::error_code ec;
    const std::string name = p.filename().string();
    const bool benchSave = name == "bench.sav" || name.rfind("bench-", 0) == 0; // (#1387) bench-<seed>.sav too
    return p.extension() == ".sav" && !benchSave && !fs::exists(path + ".synced", ec);
}

std::string Menu_NewSavePath() {
    std::error_code ec;
    fs::create_directories("saves", ec);
    if (!fs::exists("saves/world.sav", ec)) return "saves/world.sav";
    for (int n = 2;; ++n) {
        const std::string p = "saves/world_" + std::to_string(n) + ".sav";
        if (!fs::exists(p, ec)) return p;
    }
}

extern const char* kGameVersion; // "<branch> <commit>", generated at build time (#501)

// ---- Multiplayer (#341): host a game (others join while you play), join by IP ----
namespace {
    // Suit colours (0xRRGGBB): the default first, then ten that read apart from each other on a grey suit and at a distance.
    constexpr uint32_t kSuits[] = { 0x000000, 0xD8452F, 0xE8902A, 0xE3C93B, 0x58B548, 0x2FA39A, 0x3E86D8, 0x6B5BD6, 0xB04FC2, 0xE06FA4, 0xEDEDED };
    constexpr int kSuitCount = (int)(sizeof(kSuits) / sizeof(kSuits[0]));
    int focus = -1;                       // the text field being typed in
    std::string mpPassword, mpMessage;    // (the password is never saved)
    bool mpMessageBad = false;
    int hostWorld = -1;                   // the save to host: an index into `saves`, -1 a new world
    std::string portText, maxText;
    int selectedField = -1;               // (#2238) the field whose whole text Ctrl+A selected
    constexpr size_t kAddrMax = 64;       // the Join page's address field

    // (#2238) This frame's keys for the focused field. Ctrl+letter brings no character (GLFW drops codepoints below 32),
    // so the shortcuts are read as keys.
    MenuTextKeys ReadTextKeys() {
        MenuTextKeys k;
        for (int c = GetCharPressed(); c > 0; c = GetCharPressed()) if (c < 128) k.typed += (char)c;
        const bool ctrl = IsKeyDown(KEY_LEFT_CONTROL) || IsKeyDown(KEY_RIGHT_CONTROL);
        const bool shift = IsKeyDown(KEY_LEFT_SHIFT) || IsKeyDown(KEY_RIGHT_SHIFT);
        const bool back = IsKeyPressed(KEY_BACKSPACE) || IsKeyPressedRepeat(KEY_BACKSPACE);
        k.selectAll = ctrl && IsKeyPressed(KEY_A);
        k.paste = (ctrl && IsKeyPressed(KEY_V)) || (shift && IsKeyPressed(KEY_INSERT));
        k.backWord = ctrl && back;
        k.backspace = !ctrl && back;
        k.deselect = IsKeyPressed(KEY_LEFT) || IsKeyPressed(KEY_RIGHT) || IsKeyPressed(KEY_HOME) || IsKeyPressed(KEY_END);
        if (k.paste) {
            const char* clip = GetClipboardText(); // (null: nothing that is text)
            k.clipboard = clip ? clip : "";
            LOG_DEBUG("Menu", "clipboard read: %s, %zu bytes", clip ? "text" : "no text", k.clipboard.size()); // (#2245) not the text
        }
        return k;
    }

    // One line of text: click to type; `allowed` the characters it takes.
    void TextField(Rectangle r, const char* label, std::string& value, int id, size_t maxLen, const char* allowed, bool hidden = false) {
        const float s = Scale();
        const int fs = (int)(r.height * 0.45f);
        DrawText(label, (int)r.x, (int)(r.y + (r.height - fs) * 0.5f), fs, kText);
        const Rectangle box = { r.x + r.width * 0.34f, r.y, r.width * 0.66f, r.height };
        const bool hover = CheckCollisionPointRec(GetMousePosition(), box);
        if (IsMouseButtonPressed(MOUSE_BUTTON_LEFT)) {
            if (hover) { if (focus != id) LOG_DEBUG("Menu", "field '%s' focused", label); focus = id; } // (#2245)
            else if (focus == id) { LOG_DEBUG("Menu", "field '%s' unfocused", label); focus = -1; }
        }
        if (focus != id && selectedField == id) selectedField = -1; // (#2238) a selection ends with the field's focus
        DrawRectangleRounded(box, 0.18f, 6, focus == id ? kHover : kButton);
        const int tx = (int)(box.x + 12 * s), ty = (int)(box.y + (box.height - fs) * 0.5f);
        if (focus == id) {
            DrawRectangleRoundedLinesEx(box, 0.18f, 6, 2.0f, Fade(SKYBLUE, 0.8f));
            MenuTextKeys k = ReadTextKeys();
            bool selected = selectedField == id;
            Menu_EditText(value, selected, maxLen, allowed, k);
            selectedField = selected ? id : -1;
        }
        const std::string now = hidden ? std::string(value.size(), '*') : value;
        if (selectedField == id && !now.empty()) DrawRectangle(tx - 2, ty - 2, MeasureText(now.c_str(), fs) + 4, fs + 4, Fade(SKYBLUE, 0.45f));
        DrawText(TextFormat("%s%s", now.c_str(), focus == id && selectedField != id && fmodf((float)GetTime(), 1.0f) < 0.5f ? "_" : ""), tx, ty, fs, kText);
    }
    // The suit colour swatches; returns true when one was picked.
    bool SuitPicker(Rectangle r, uint32_t& suit) {
        const int fs = (int)(r.height * 0.45f);
        DrawText("Suit colour", (int)r.x, (int)(r.y + (r.height - fs) * 0.5f), fs, kText);
        const float x0 = r.x + r.width * 0.34f, w = r.width * 0.66f, gap = 6.0f * Scale();
        const float side = std::min(r.height, (w - gap * (kSuitCount - 1)) / kSuitCount);
        bool picked = false;
        for (int i = 0; i < kSuitCount; ++i) {
            const Rectangle b = { x0 + i * (side + gap), r.y + (r.height - side) * 0.5f, side, side };
            const uint32_t c = kSuits[i];
            const Color col = c ? Color{ (unsigned char)(c >> 16), (unsigned char)(c >> 8), (unsigned char)c, 255 } : Color{ 150, 154, 160, 255 }; // (the default suit's grey)
            DrawRectangleRounded(b, 0.25f, 6, col);
            if (c == 0) DrawText("-", (int)(b.x + side * 0.38f), (int)(b.y + side * 0.18f), (int)(side * 0.6f), Fade(BLACK, 0.6f));
            const bool hover = CheckCollisionPointRec(GetMousePosition(), b);
            if (suit == c) DrawRectangleRoundedLinesEx(b, 0.25f, 6, 3.0f, WHITE);
            else if (hover) DrawRectangleRoundedLinesEx(b, 0.25f, 6, 2.0f, Fade(SKYBLUE, 0.8f));
            if (hover && IsMouseButtonReleased(MOUSE_BUTTON_LEFT)) { suit = c; picked = true; }
        }
        return picked;
    }
    void Message(float y) {
        if (mpMessage.empty()) return;
        const int fs = (int)(24 * Scale());
        DrawText(mpMessage.c_str(), (GetScreenWidth() - MeasureText(mpMessage.c_str(), fs)) / 2, (int)y, fs, mpMessageBad ? Color{ 255, 140, 110, 255 } : Fade(kText, 0.85f));
    }
    const char* kNameChars = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_-";
    const char* kAddrChars = "0123456789.:abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ-";
    const char* kDigits = "0123456789";
    const char* kPassChars = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_-.!@#$%^&*+=?";

    MenuResult hostAsk; // (#6380) the Host click waiting for Host or Cancel (action None: none)

    // (#6380) The Host page while it asks about an S0 world.
    void HostAskPage(MenuResult& r) {
        const float s = Scale();
        const int fs = (int)(26 * s);
        const std::string name = std::filesystem::path(hostAsk.path).filename().string();
        const char* const lines[] = { "Multiplayer still uses the old water. This world will switch to it,",
                                      "and water you moved with the new water will be lost.",
                                      TextFormat("A backup of the world is kept: %s.backups/pre-oldwater-...", name.c_str()) };
        for (int i = 0; i < 3; ++i) DrawText(lines[i], (GetScreenWidth() - MeasureText(lines[i], fs)) / 2, (int)(GetScreenHeight() * 0.38f + i * 40 * s), fs, kText);
        const float under = 0.38f + 130.0f * s / GetScreenHeight(); // clear of the three lines at any height
        if (Button(Row(0, 300.0f, under), "Host")) {
            mpMessage = "Opening your world to others ..."; mpMessageBad = false;
            Menu_HostAnswer(true, r);
        } else if (Button(Row(1, 300.0f, under), "Cancel") || IsKeyPressed(KEY_ESCAPE)) Menu_HostAnswer(false, r);
    }

    void MultiplayerPage(MenuResult& r) {
        const float s = Scale();
        const float w = 760.0f;
        auto row = [&](int i) { return Row(i, w, 0.30f); };
        if (mainPage == Page::Multiplayer) {
            if (Button(Row(0), "Host game")) { RefreshSaves(); hostWorld = saves.empty() ? -1 : 0; portText = std::to_string(settings.mpPort); maxText = std::to_string(settings.mpMaxPlayers); mpMessage.clear(); hostAsk = {}; mainPage = Page::Host; }
            if (Button(Row(1), "Join game")) { mpMessage.clear(); mainPage = Page::Join; }
            const int fs = (int)(20 * s);
            // Hosting here is not a dedicated server (#806): the world lives in this game and closes with it.
            const char* note = "Host game: others can join while you play; the world closes when you leave.";
            const char* note2 = "Players join by IP address; outside your network they need your port forwarded.";
            DrawText(note, (GetScreenWidth() - MeasureText(note, fs)) / 2, (int)(Row(2).y + 2 * s), fs, Fade(kText, 0.8f));
            DrawText(note2, (GetScreenWidth() - MeasureText(note2, fs)) / 2, (int)(Row(2).y + 2 * s + fs * 1.4f), fs, Fade(kText, 0.6f));
            if (Button(Row(3), "Back") || IsKeyPressed(KEY_ESCAPE)) mainPage = Page::Main;
            return;
        }
        const bool join = mainPage == Page::Join;
        if (!join && Menu_HostAsking()) { HostAskPage(r); return; }
        int i = 0;
        TextField(row(i++), "Your name", settings.mpName, 1, 24, kNameChars);
        if (join) {
            TextField(row(i++), "Address", settings.mpAddress, 2, kAddrMax, kAddrChars);
            TextField(row(i++), "Password", mpPassword, 3, 32, kPassChars, true);
        } else {
            { // the world to host: the saves, or a new one
                const Rectangle rw = row(i++);
                const int fs = (int)(rw.height * 0.45f);
                DrawText("World", (int)rw.x, (int)(rw.y + (rw.height - fs) * 0.5f), fs, kText);
                const float bx = rw.x + rw.width * 0.34f, bw = rw.width * 0.66f, side = rw.height;
                if (Button({ bx, rw.y, side, side }, "<")) hostWorld = hostWorld < 0 ? (int)saves.size() - 1 : hostWorld - 1;
                if (Button({ bx + bw - side, rw.y, side, side }, ">")) hostWorld = hostWorld + 1 >= (int)saves.size() ? -1 : hostWorld + 1;
                const char* name = hostWorld >= 0 && hostWorld < (int)saves.size() ? saves[hostWorld].name.c_str() : "A new world";
                DrawText(name, (int)(bx + side + 12 * s), (int)(rw.y + (rw.height - fs) * 0.5f), fs, kText);
            }
            TextField(row(i++), "Port", portText, 4, 5, kDigits);
            TextField(row(i++), "Max players", maxText, 5, 2, kDigits);
            TextField(row(i++), "Password (optional)", mpPassword, 3, 32, kPassChars, true);
        }
        SuitPicker(row(i++), settings.mpSuit);
        std::string hostAddrLine; // host only, drawn on the message row below, never consuming a row
        if (!join) { // the address friends on this network use; cached, the port follows portText edits
            static const std::string lan = LanAddress_Best();
            const std::string portSuffix = portText.empty() ? "" : ":" + portText;
            hostAddrLine = lan.empty()
                ? "No network address found - friends join at 127.0.0.1" + portSuffix + " (this computer only)"
                : "Friends on your network join at: " + lan + portSuffix;
        }
        if (join && !settings.mpRecent.empty()) { // recent addresses: click to fill it in
            const Rectangle rr = row(i++);
            const int fs = (int)(rr.height * 0.4f);
            DrawText("Recent", (int)rr.x, (int)(rr.y + (rr.height - fs) * 0.5f), fs, Fade(kText, 0.8f));
            const size_t shown = std::min(settings.mpRecent.size(), size_t{5});
            const int lines = (int)((shown + 1) / 2); // 2 per line, up to 3 lines
            const float gap = 8 * s;
            const float bw = (rr.width * 0.66f - gap) * 0.5f;
            for (size_t k = 0; k < shown; ++k) {
                const std::string& a = settings.mpRecent[k];
                const float x = rr.x + rr.width * 0.34f + (float)(k % 2) * (bw + gap);
                const float y = rr.y + (float)(k / 2) * (rr.height + 14 * s);
                const std::string label = MpRecent_Label(a, bw, fs, [](const char* t, int sz) { return MeasureText(t, sz); });
                if (Button({ x, y + rr.height * 0.1f, bw, rr.height * 0.8f }, label.c_str())) settings.mpAddress = a; // full address, not the shortened label
            }
            i += lines - 1; // Message and the Join/Back rows move below the grid
        }
        const Rectangle go = row(i + 1);
        if (!join && mpMessage.empty() && !hostAddrLine.empty()) {
            const int fs = (int)(24 * s);
            DrawText(hostAddrLine.c_str(), (GetScreenWidth() - MeasureText(hostAddrLine.c_str(), fs)) / 2, (int)(row(i).y + 8 * s), fs, Fade(kText, 0.8f));
        } else Message(row(i).y + 8 * s);
        const bool nameOk = !settings.mpName.empty();
        const Rectangle bGo = { go.x, go.y, go.width * 0.49f, go.height }, bBack = { go.x + go.width * 0.51f, go.y, go.width * 0.49f, go.height };
        if (join) {
            const bool ok = nameOk && !settings.mpAddress.empty();
            if (Button(bGo, "Join", ok) || (ok && focus >= 0 && IsKeyPressed(KEY_ENTER))) {
                r.action = MenuAction::JoinGame; r.address = settings.mpAddress; r.name = Settings_LocalNameOrDefault(settings.mpName); r.password = mpPassword; r.suitColor = settings.mpSuit;
                LOG_DEBUG("Menu", "join %s as '%s'%s", r.address.c_str(), r.name.c_str(), r.password.empty() ? "" : " (with a password)"); // (#2245)
                mpMessage = TextFormat("Joining %s ...", settings.mpAddress.c_str()); mpMessageBad = false; focus = -1;
                Settings_Save();
            }
        } else {
            const int port = atoi(portText.c_str()), maxp = atoi(maxText.c_str());
            const bool ok = nameOk && port >= 1024 && port <= 65535 && maxp >= 1 && maxp <= 64;
            if (!ok && !portText.empty() && !maxText.empty()) { mpMessage = "Port 1024-65535, 1-64 players, and a name"; mpMessageBad = true; }
            if (Button(bGo, "Host", ok)) {
                settings.mpPort = port; settings.mpMaxPlayers = maxp;
                MenuResult want;
                want.action = MenuAction::HostGame; want.path = hostWorld >= 0 && hostWorld < (int)saves.size() ? saves[hostWorld].path : std::string();
                want.port = port; want.maxPlayers = maxp; want.password = mpPassword; want.name = Settings_LocalNameOrDefault(settings.mpName); want.suitColor = settings.mpSuit;
                Menu_HostClicked(want, r);
                mpMessage = Menu_HostAsking() ? "" : "Opening your world to others ..."; mpMessageBad = false; focus = -1;
                Settings_Save();
            }
        }
        if (Button(bBack, "Back") || (focus < 0 && IsKeyPressed(KEY_ESCAPE))) { mainPage = Page::Multiplayer; mpMessage.clear(); focus = -1; }
    }
}

void Menu_HostClicked(const MenuResult& want, MenuResult& r) {
    if (!want.path.empty() && GameSave_UsesNewWater(want.path)) hostAsk = want;
    else r = want;
}
bool Menu_HostAsking() { return hostAsk.action != MenuAction::None; }
void Menu_HostAnswer(bool host, MenuResult& r) {
    if (host && Menu_HostAsking()) r = hostAsk;
    hostAsk = {};
}
void Menu_MultiplayerFailed(bool host, const std::string& why) { mainPage = host ? Page::Host : Page::Join; mpMessage = why; mpMessageBad = true; }
std::string MpRecent_Label(const std::string& address, float maxWidth, int fontSize, int (*measure)(const char*, int)) {
    if (measure(address.c_str(), fontSize) <= maxWidth) return address;
    std::string out = address;
    while (!out.empty() && measure((out + "...").c_str(), fontSize) > maxWidth) out.pop_back();
    return out + "...";
}
void MpRecent_Add(std::vector<std::string>& recent, const std::string& address) {
    if (address.empty()) return;
    recent.erase(std::remove(recent.begin(), recent.end(), address), recent.end());
    recent.insert(recent.begin(), address);
    if (recent.size() > 5) recent.resize(5);
}
void Menu_RememberServer(const std::string& address) {
    MpRecent_Add(settings.mpRecent, address);
    Settings_Save();
}
void Menu_TestMultiplayer(int page) { mainPage = page == 1 ? Page::Join : page == 2 ? Page::Host : Page::Multiplayer; if (page == 2) { RefreshSaves(); hostWorld = -1; portText = std::to_string(settings.mpPort); maxText = std::to_string(settings.mpMaxPlayers); } }
void Menu_EditText(std::string& value, bool& selected, size_t maxLen, const char* allowed, const MenuTextKeys& k) {
    auto ok = [&](char c) { return c != 0 && strchr(allowed, c) != nullptr; };
    // (#2245) Each frame with a key: what came in, never the characters (a password field uses this too).
    if (!k.typed.empty() || k.selectAll || k.paste || k.backspace || k.backWord || k.deselect)
        LOG_DEBUG("Menu", "text keys: %zu typed%s%s%s%s%s (field %zu chars%s)", k.typed.size(), k.selectAll ? ", Ctrl+A" : "",
                  k.paste ? ", paste" : "", k.backspace ? ", Backspace" : "", k.backWord ? ", Ctrl+Backspace" : "", k.deselect ? ", arrow/Home/End" : "",
                  value.size(), selected ? ", all selected" : "");
    if (k.selectAll) { selected = !value.empty(); return; }
    if (k.deselect) selected = false;
    std::string in;
    for (char c : k.typed) if (ok(c)) in += c;
    if (k.paste) for (char c : k.clipboard) if (c > ' ' && ok(c)) in += c; // whitespace (a copied line's newline) dropped
    if (selected && (k.backspace || k.backWord || !in.empty())) { value.clear(); selected = false; }
    else if (k.backWord) { // the last run of letters and digits, or the separator before it
        size_t n = value.size();
        while (n > 0 && !isalnum((unsigned char)value[n - 1])) --n;
        while (n > 0 && isalnum((unsigned char)value[n - 1])) --n;
        value.resize(n);
    } else if (k.backspace && !value.empty()) value.pop_back();
    for (char c : in) if (value.size() < maxLen) value += c;
}

std::string Menu_TestJoinAddress(const std::string& start, const std::vector<MenuTextKeys>& frames) {
    std::string value = start;
    bool selected = false;
    for (const MenuTextKeys& k : frames) Menu_EditText(value, selected, kAddrMax, kAddrChars, k);
    return value;
}

MenuTextKeys Menu_ReadTextKeys() { return ReadTextKeys(); }
const char* const kSeedChars = "0123456789";
// Printable ASCII (SaveNameOk rejects the ones a file name can't hold, and shows the name orange).
const char* const kSaveNameChars = " !\"#$%&'()*+,-./0123456789:;<=>?@ABCDEFGHIJKLMNOPQRSTUVWXYZ[\\]^_`abcdefghijklmnopqrstuvwxyz{|}~";

std::string Menu_TestEditText(const std::string& start, size_t maxLen, const char* allowed, const std::vector<MenuTextKeys>& frames) {
    std::string value = start;
    bool selected = false;
    for (const MenuTextKeys& k : frames) Menu_EditText(value, selected, maxLen, allowed, k);
    return value;
}

int Menu_SuitColorCount() { return kSuitCount; }
uint32_t Menu_SuitColor(int i) { return i >= 0 && i < kSuitCount ? kSuits[i] : 0; }

MenuResult Menu_Main() {
    gInPauseMenu = false;
    MenuResult r;
    LogPage("main", mainPage, loggedMain);
    Backdrop("PLANETOID");
    const float s = Scale();
    { // #501: which build this is (branch + commit), bottom right, on every main-menu page
        const int vfs = (int)(18 * s), pad = (int)(12 * s);
        const int vx = GetScreenWidth() - MeasureText(kGameVersion, vfs) - pad, vy = GetScreenHeight() - vfs - pad;
        DrawText(kGameVersion, vx + 1, vy + 1, vfs, Fade(BLACK, 0.6f)); // shadow: readable over bright slideshow shots
        DrawText(kGameVersion, vx, vy, vfs, Fade(kText, 0.75f));
    }
    if (mainPage == Page::Main) {
        if (Button(Row(0), "New Game")) r.action = MenuAction::NewGame;
        if (Button(Row(1), "Load Game")) { RefreshSaves(); mainPage = Page::Load; }
        if (Button(Row(2), "Multiplayer")) mainPage = Page::Multiplayer; // (#341)
        if (Button(Row(3), "Settings")) mainPage = Page::Settings;
        if (Button(Row(4), "Exit")) r.action = MenuAction::Exit;
    } else if (mainPage == Page::Load && !oldWaterAsk.empty()) {
        if (OldWaterPage()) RefreshSaves();
    } else if (mainPage == Page::Load) {
        const int fs = (int)(26 * s);
        if (saves.empty()) DrawText("No saves yet", (GetScreenWidth() - MeasureText("No saves yet", fs)) / 2, (int)(GetScreenHeight() * 0.38f), fs, Fade(kText, 0.7f));
        saveScroll = std::clamp(saveScroll - GetMouseWheelMove(), 0.0f, std::max(0.0f, (float)saves.size() - 7.0f));
        const int first = (int)saveScroll;
        bool changed = false;
        // (#6067) With a "To old water" button the rows widen: by the button, and by what the longest name and date need.
        float oldW = 0.0f, longest = 0.0f;
        for (const SaveEntry& v : saves) {
            if (v.s0) oldW = (float)MeasureText("To old water", (int)(58.0f * s * 0.45f)) + 36.0f * s; // the label, its padding and the gap
            longest = std::max(longest, (float)MeasureText(TextFormat("%s   %s", v.name.c_str(), v.when.c_str()), (int)(58.0f * s * 0.45f)));
        }
        const float wide = oldW > 0.0f ? oldW + std::max(0.0f, longest + (24.0f - 520.0f) * s) : 0.0f;
        for (int i = first; i < (int)saves.size() && i < first + 7; ++i) {
            const SaveEntry& e = saves[i];
            // The row: the save (click to load), then Rename, Copy and Delete (#279).
            const Rectangle row = Row(i - first, 820.0f + wide / s, 0.32f);
            const float sw = 92.0f * s, gap = 8.0f * s;
            const float ow = e.s0 ? oldW : 0.0f; // (#6067)
            const Rectangle main = { row.x, row.y, row.width - 3 * (sw + gap) - ow, row.height };
            const Rectangle bRen = { main.x + main.width + gap + ow, row.y, sw, row.height }, bCopy = { bRen.x + sw + gap, row.y, sw, row.height }, bDel = { bCopy.x + sw + gap, row.y, sw, row.height };
            if (renaming == e.name) { // the name being typed
                DrawRectangleRounded(main, 0.18f, 6, kHover);
                const bool ok = SaveNameOk(renameText);
                const int tfs = (int)(main.height * 0.45f);
                if (renameSelected && !renameText.empty()) DrawRectangle((int)(main.x + 14 * s) - 2, (int)(main.y + (main.height - tfs) * 0.5f) - 2, MeasureText(renameText.c_str(), tfs) + 4, tfs + 4, Fade(SKYBLUE, 0.45f));
                DrawText(TextFormat("%s%s", renameText.c_str(), !renameSelected && fmodf((float)GetTime(), 1.0f) < 0.5f ? "_" : ""), (int)(main.x + 14 * s), (int)(main.y + (main.height - tfs) * 0.5f), tfs, ok || renameText == e.name ? kText : ORANGE);
                Menu_EditText(renameText, renameSelected, 40, kSaveNameChars, Menu_ReadTextKeys());
                if ((IsKeyPressed(KEY_ENTER) || Button(bRen, "OK")) && ok) {
                    saveMessage = SaveRename(e.name, renameText) ? TextFormat("Renamed to %s", renameText.c_str()) : "Rename failed";
                    renaming.clear(); changed = true;
                }
                if (Button(bCopy, "Cancel") || IsKeyPressed(KEY_ESCAPE)) renaming.clear();
                continue;
            }
            if (Button(main, TextFormat("%s   %s", e.name.c_str(), e.when.c_str()))) { r.action = MenuAction::LoadGame; r.path = e.path; mainPage = Page::Main; }
            if (e.s0 && Button({ main.x + main.width + gap, row.y, ow - gap, row.height }, "To old water")) { oldWaterAsk = e.name; saveMessage.clear(); deleting.clear(); }
            if (Button(bRen, "Rename")) { renaming = e.name; renameText = e.name; renameSelected = false; deleting.clear(); }
            if (Button(bCopy, "Copy")) {
                std::string to = e.name + " copy";
                for (int k = 2; !SaveNameOk(to) && k < 100; ++k) to = TextFormat("%s copy %d", e.name.c_str(), k);
                saveMessage = SaveCopy(e.name, to) ? TextFormat("Copied to %s", to.c_str()) : "Copy failed";
                changed = true;
            }
            const bool sure = deleting == e.name && GetTime() - deleteAsked < 4.0;
            if (Button(bDel, sure ? "Sure?" : "Delete")) {
                if (sure) { saveMessage = SaveDelete(e.name) ? TextFormat("Deleted %s", e.name.c_str()) : "Delete failed"; deleting.clear(); changed = true; }
                else { deleting = e.name; deleteAsked = GetTime(); }
            }
        }
        if (!saveMessage.empty()) DrawText(saveMessage.c_str(), (GetScreenWidth() - MeasureText(saveMessage.c_str(), fs)) / 2, (int)(Row(7, 300.0f, 0.32f).y - 34 * s), fs, Fade(kText, 0.8f));
        if (changed) { const float keep = saveScroll; RefreshSaves(); saveScroll = std::min(keep, std::max(0.0f, (float)saves.size() - 7.0f)); }
        if (renaming.empty() && (Button(Row(7, 300.0f, 0.32f), "Back") || IsKeyPressed(KEY_ESCAPE))) { mainPage = Page::Main; deleting.clear(); saveMessage.clear(); }
    } else if (mainPage == Page::Multiplayer || mainPage == Page::Join || mainPage == Page::Host) {
        MultiplayerPage(r);
    } else if (SettingsPage()) {
        mainPage = Page::Main;
    }
    return r;
}

bool Menu_SettingsOpen() { return gSettingsOpen; }
bool Menu_VoiceKeyAllowed(int code) { return code > 0 && code != kMouseBinding + MOUSE_BUTTON_LEFT; }
void Menu_ResetPause() { pausePage = Page::Main; }
bool Hud_ArrangeOn() { return gHudArrange; }
void Hud_ArrangeSet(bool on) { const bool was = gHudArrange; gHudArrange = on; if (was && !on) Settings_Save(); }
float Hud_FractionAfterDrag(float startFrac, float deltaPx, float screenPx) {
    if (screenPx <= 0.0f) return startFrac;
    return std::clamp(startFrac + deltaPx / screenPx, 0.005f, 0.955f);
}
void Menu_TestSettings(int tab, bool pause) {
    settingsTab = (SettingsTab)std::clamp(tab, 0, (int)SettingsTab::Count - 1);
    if (pause) pausePage = Page::Settings; else mainPage = Page::Settings;
}
void Menu_SettingsLayout(float& contentBottom, Rectangle& back) { contentBottom = settingsContentBottom; back = settingsBackRect; }
bool Menu_TestSaves() { return TestSaveOps(); }
void Menu_TestLoadPage(const std::string& askOldWater) { RefreshSaves(); mainPage = Page::Load; oldWaterAsk = askOldWater; saveMessage.clear(); }

MenuResult Menu_Pause() {
    MenuResult r;
    gInPauseMenu = true;
    LogPage("pause", pausePage, loggedPause);
    DrawRectangle(0, 0, GetScreenWidth(), GetScreenHeight(), Fade(BLACK, 0.65f));
    const float s = Scale();
    const int fs = (int)(52 * s);
    DrawText("Paused", (GetScreenWidth() - MeasureText("Paused", fs)) / 2, (int)(GetScreenHeight() * 0.2f), fs, kText);
    if (pausePage == Page::Settings) {
        if (SettingsPage()) pausePage = Page::Main;
        if (gHudArrangeStart) { // (#575) close Settings and the pause menu so the HUD is visible, then drag
            gHudArrangeStart = false; gSettingsOpen = false; Settings_Apply(); Settings_Save();
            pausePage = Page::Main; gHudArrange = true; r.action = MenuAction::Resume;
        }
        return r;
    }
    const Rectangle panel = { Row(0).x - 30 * s, Row(0).y - 30 * s, Row(0).width + 60 * s, Row(4).y + Row(4).height - Row(0).y + 60 * s };
    DrawRectangleRounded(panel, 0.06f, 6, kPanel);
    if (Button(Row(0), "Resume") || IsKeyPressed(KEY_ESCAPE)) r.action = MenuAction::Resume;
    if (Button(Row(1), "Save")) r.action = MenuAction::Save;
    if (Button(Row(2), "Settings")) pausePage = Page::Settings;
    if (Button(Row(3), "Report a bug")) r.action = MenuAction::ReportBug; // #169
    if (const int n = BugReport_Unsent(); n > 0) { // (#617) beside the button: reports still waiting for the relay
        const char* t = TextFormat(n == 1 ? "1 unsent bug report" : "%d unsent bug reports", n);
        const int tfs = (int)(18 * s);
        DrawText(t, (int)(Row(3).x + Row(3).width + 16 * s), (int)(Row(3).y + (Row(3).height - tfs) * 0.5f), tfs, Color{ 255, 190, 90, 255 });
    }
    if (Button(Row(4), "Save & Quit to Menu")) r.action = MenuAction::SaveAndQuit;
    return r;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"
TEST(Settings, LocalNameOrDefault) { // (#3105)
    EXPECT_EQ(Settings_LocalNameOrDefault("alice"), "alice");
    EXPECT_EQ(Settings_LocalNameOrDefault(""), "player");
    EXPECT_EQ(Settings_LocalNameOrDefault(std::string(25, 'a')), "player");
    EXPECT_EQ(Settings_LocalNameOrDefault(" alice"), "player");
    EXPECT_EQ(Settings_LocalNameOrDefault("a/b"), "player");
    EXPECT_EQ(Settings_LocalNameOrDefault("a\\b"), "player");
    EXPECT_EQ(Settings_LocalNameOrDefault("a..b"), "a..b"); // the host accepts it too
    EXPECT_EQ(Settings_LocalNameOrDefault("b\xE2\x80\x8B" "ad"), "player"); // zero-width space
    TextSafe_SetFilter(true);
    TextSafe_LoadWords("bad\n");
    EXPECT_EQ(Settings_LocalNameOrDefault("bad"), "player"); // filtered word
    EXPECT_EQ(Settings_LocalNameOrDefault("badge"), "badge"); // a longer word is not the filtered one
    TextSafe_LoadWordsFile("resources/data/profanity.txt"); // restore the real word list
    TextSafe_SetFilter(true);
}
TEST(Settings, QualityPresetLowHighAndCustom) {
    GameSettings d;
    EXPECT_EQ(Settings_QualityPresetOf(d), 1);
    GameSettings s = d;
    Settings_FillQualityPreset(s, 0);
    EXPECT_FALSE(s.bloom); EXPECT_EQ(s.treeDist, kLowTreeDist); EXPECT_EQ(s.grassDist, kLowGrassDist);
    EXPECT_EQ(Settings_QualityPresetOf(s), 0);
    EXPECT_EQ(s.ssao, d.ssao); EXPECT_EQ(s.shadowQuality, d.shadowQuality); EXPECT_EQ(s.terrainDetail, d.terrainDetail);
    EXPECT_EQ(s.treeNear, d.treeNear); EXPECT_EQ(s.terrainAniso, d.terrainAniso);
    s.bloom = true;
    EXPECT_EQ(Settings_QualityPresetOf(s), 2);
    Settings_FillQualityPreset(s, 1);
    EXPECT_EQ(s.bloom, d.bloom); EXPECT_EQ(s.treeDist, d.treeDist); EXPECT_EQ(s.grassDist, d.grassDist);
    EXPECT_EQ(Settings_QualityPresetOf(s), 1);
}
TEST(Settings, TheMinimumPresetIsEveryQualityOptionAtItsLowest) { // (#5170)
    GameSettings s; s.terrainDetail = 4; s.shadowQuality = 2; s.antiAliasing = 4; s.renderScale = 50; s.fov = 90.0f; s.volume = 0.7f; s.vsync = false;
    Settings_FillMin(s);
    EXPECT_EQ(s.terrainDetail, 0); EXPECT_EQ(s.shadowQuality, -1); EXPECT_EQ(s.antiAliasing, 0);
    EXPECT_FALSE(s.ssao); EXPECT_FALSE(s.contactShadows); EXPECT_FALSE(s.bloom); // (#5604)
    EXPECT_EQ(s.treeNear, 100); EXPECT_EQ(s.terrainAniso, 1);
    EXPECT_EQ(s.renderScale, 100); EXPECT_EQ(s.cameraSmoothing, 0); EXPECT_FALSE(s.grass);
    EXPECT_TRUE(s.foliage); // the player's option is left alone
    EXPECT_EQ(s.fov, 90.0f); EXPECT_EQ(s.volume, 0.7f); EXPECT_FALSE(s.vsync); // not quality options
}
TEST(Settings, TheLowPresetOnlyTurnsBloomOff) { // (#4888) its other knobs: PresetKnobs.LowPreset...
    GameSettings s;
    Settings_FillLow(s);
    const GameSettings d;
    EXPECT_FALSE(s.bloom);
    EXPECT_EQ(s.ssao, d.ssao); EXPECT_EQ(s.contactShadows, d.contactShadows); EXPECT_EQ(s.terrainAniso, d.terrainAniso);
    EXPECT_EQ(s.shadowQuality, d.shadowQuality); EXPECT_EQ(s.treeNear, d.treeNear); EXPECT_EQ(s.terrainDetail, d.terrainDetail);
    EXPECT_EQ(s.antiAliasing, d.antiAliasing); EXPECT_EQ(s.renderScale, d.renderScale); EXPECT_EQ(s.grass, d.grass);
}
TEST(Settings, TheLowPresetTurnsBloomOffAndLeavesTheRestAlone) { // (#4888)
    auto setEnv = [](const char* name, const char* value) { // nullptr removes the variable
#ifdef _WIN32
        _putenv_s(name, value ? value : "");
#else
        if (value) setenv(name, value, 1);
        else unsetenv(name);
#endif
    };
    const char* wasPreset = getenv("RAYLIBGAME_SETTINGS");
    const char* wasBloom = getenv("RAYLIBGAME_BLOOM");
    const std::string preset = wasPreset ? wasPreset : "", bloomEnv = wasBloom ? wasBloom : "";
    const GameSettings saved = settings;
    const auto savedLod = lodSettings;
    const int savedShadows = Scene_ShadowQuality();
    const bool savedGrass = grassEnabled, savedShutFlags = gSunShutFlags;
    bool ssao = false, contact = false, bloom = false;
    SceneTarget_PostEffects(ssao, contact, bloom);
    const bool savedSsao = ssao, savedContact = contact, savedBloom = bloom;
    setEnv("RAYLIBGAME_SETTINGS", "low");
    setEnv("RAYLIBGAME_BLOOM", nullptr);

    // A bench or scenario: no settings.txt, so only Low's own change.
    SceneTarget_SetPostEffects(true, true, true);
    lodSettings.farCheapFrom = 0.0f;
    Settings_ApplyEnvPreset();
    SceneTarget_PostEffects(ssao, contact, bloom);
    EXPECT_FALSE(bloom); EXPECT_TRUE(ssao); EXPECT_TRUE(contact);
    EXPECT_EQ(lodSettings.farCheapFrom, 0.0f);

    // A player's run: bloom off on screen, still on in the settings that get saved.
    settings.bloom = true;
    SceneTarget_SetPostEffects(true, true, true);
    Settings_ApplyGraphics();
    SceneTarget_PostEffects(ssao, contact, bloom);
    EXPECT_FALSE(bloom);
    EXPECT_TRUE(settings.bloom);

    setEnv("RAYLIBGAME_SETTINGS", wasPreset ? preset.c_str() : nullptr);
    setEnv("RAYLIBGAME_BLOOM", wasBloom ? bloomEnv.c_str() : nullptr);
    settings = saved; Settings_ApplyGraphics();
    SceneTarget_SetPostEffects(savedSsao, savedContact, savedBloom);
    lodSettings = savedLod; Scene_SetShadowQuality(savedShadows); grassEnabled = savedGrass; gSunShutFlags = savedShutFlags;
}
TEST(Settings, EnvLowWithoutDistVarsAppliesLowDistances) {
    auto setEnv = [](const char* name, const char* value) {
#ifdef _WIN32
        _putenv_s(name, value ? value : "");
#else
        if (value) setenv(name, value, 1);
        else unsetenv(name);
#endif
    };
    const char* wasSettings = getenv("RAYLIBGAME_SETTINGS");
    const char* wasTree = getenv("RAYLIBGAME_TREE_DIST");
    const char* wasGrass = getenv("RAYLIBGAME_GRASS_DIST");
    const std::string settingsEnv = wasSettings ? wasSettings : "", treeEnv = wasTree ? wasTree : "", grassEnv = wasGrass ? wasGrass : "";
    const GameSettings saved = settings;
    const float savedTree = kTreeDrawDistance, savedGrass = kGrassDrawDistance;
    const bool savedTreeFlag = kTreeDistFromFlag, savedGrassFlag = kGrassDistFromFlag;
    setEnv("RAYLIBGAME_SETTINGS", "low"); setEnv("RAYLIBGAME_TREE_DIST", nullptr); setEnv("RAYLIBGAME_GRASS_DIST", nullptr);
    kTreeDistFromFlag = false; kGrassDistFromFlag = false;
    settings.treeDist = 2000; settings.grassDist = 100;
    Settings_ApplyGraphics();
    EXPECT_FLOAT_EQ(kTreeDrawDistance, 1400.0f); EXPECT_FLOAT_EQ(kGrassDrawDistance, 60.0f);
    setEnv("RAYLIBGAME_SETTINGS", wasSettings ? settingsEnv.c_str() : nullptr);
    setEnv("RAYLIBGAME_TREE_DIST", wasTree ? treeEnv.c_str() : nullptr);
    setEnv("RAYLIBGAME_GRASS_DIST", wasGrass ? grassEnv.c_str() : nullptr);
    settings = saved; kTreeDrawDistance = savedTree; kGrassDrawDistance = savedGrass;
    kTreeDistFromFlag = savedTreeFlag; kGrassDistFromFlag = savedGrassFlag;
    Settings_ApplyGraphics();
}
TEST(Settings, MinPresetKeepsDefaultDistancesOverSavedLow) {
    auto setEnv = [](const char* name, const char* value) {
#ifdef _WIN32
        _putenv_s(name, value ? value : "");
#else
        if (value) setenv(name, value, 1);
        else unsetenv(name);
#endif
    };
    const char* wasSettings = getenv("RAYLIBGAME_SETTINGS");
    const char* wasTree = getenv("RAYLIBGAME_TREE_DIST");
    const char* wasGrass = getenv("RAYLIBGAME_GRASS_DIST");
    const std::string settingsEnv = wasSettings ? wasSettings : "", treeEnv = wasTree ? wasTree : "", grassEnv = wasGrass ? wasGrass : "";
    const GameSettings saved = settings;
    const float savedTree = kTreeDrawDistance, savedGrass = kGrassDrawDistance;
    const bool savedTreeFlag = kTreeDistFromFlag, savedGrassFlag = kGrassDistFromFlag;
    setEnv("RAYLIBGAME_SETTINGS", "min"); setEnv("RAYLIBGAME_TREE_DIST", nullptr); setEnv("RAYLIBGAME_GRASS_DIST", nullptr);
    kTreeDistFromFlag = false; kGrassDistFromFlag = false;
    settings.treeDist = kLowTreeDist; settings.grassDist = kLowGrassDist;
    Settings_ApplyGraphics();
    EXPECT_FLOAT_EQ(kTreeDrawDistance, 2000.0f); EXPECT_FLOAT_EQ(kGrassDrawDistance, 100.0f);
    setEnv("RAYLIBGAME_SETTINGS", wasSettings ? settingsEnv.c_str() : nullptr);
    setEnv("RAYLIBGAME_TREE_DIST", wasTree ? treeEnv.c_str() : nullptr);
    setEnv("RAYLIBGAME_GRASS_DIST", wasGrass ? grassEnv.c_str() : nullptr);
    settings = saved; kTreeDrawDistance = savedTree; kGrassDrawDistance = savedGrass;
    kTreeDistFromFlag = savedTreeFlag; kGrassDistFromFlag = savedGrassFlag;
    Settings_ApplyGraphics();
}
TEST(Settings, FlagDistancesWinOverSaved) {
    auto setEnv = [](const char* name, const char* value) {
#ifdef _WIN32
        _putenv_s(name, value ? value : "");
#else
        if (value) setenv(name, value, 1);
        else unsetenv(name);
#endif
    };
    const char* wasSettings = getenv("RAYLIBGAME_SETTINGS");
    const char* wasTree = getenv("RAYLIBGAME_TREE_DIST");
    const char* wasGrass = getenv("RAYLIBGAME_GRASS_DIST");
    const std::string settingsEnv = wasSettings ? wasSettings : "", treeEnv = wasTree ? wasTree : "", grassEnv = wasGrass ? wasGrass : "";
    const GameSettings saved = settings;
    const float savedTree = kTreeDrawDistance, savedGrass = kGrassDrawDistance;
    const bool savedTreeFlag = kTreeDistFromFlag, savedGrassFlag = kGrassDistFromFlag;
    setEnv("RAYLIBGAME_SETTINGS", nullptr); setEnv("RAYLIBGAME_TREE_DIST", nullptr); setEnv("RAYLIBGAME_GRASS_DIST", nullptr);
    kTreeDistFromFlag = true; kGrassDistFromFlag = true;
    kTreeDrawDistance = 3333.0f; kGrassDrawDistance = 42.0f;
    settings.treeDist = 2000; settings.grassDist = 100;
    Settings_ApplyGraphics();
    EXPECT_FLOAT_EQ(kTreeDrawDistance, 3333.0f); EXPECT_FLOAT_EQ(kGrassDrawDistance, 42.0f);
    setEnv("RAYLIBGAME_SETTINGS", wasSettings ? settingsEnv.c_str() : nullptr);
    setEnv("RAYLIBGAME_TREE_DIST", wasTree ? treeEnv.c_str() : nullptr);
    setEnv("RAYLIBGAME_GRASS_DIST", wasGrass ? grassEnv.c_str() : nullptr);
    settings = saved; kTreeDrawDistance = savedTree; kGrassDrawDistance = savedGrass;
    kTreeDistFromFlag = savedTreeFlag; kGrassDistFromFlag = savedGrassFlag;
    Settings_ApplyGraphics();
}
TEST(Settings, TheFoliageOptionHidesOnlyGrass) { // (#5170) trees, bushes and stones follow foliageEnabled
    const GameSettings saved = settings;
    const auto savedLod = lodSettings;
    const int savedShadows = Scene_ShadowQuality();
    const bool savedGrass = grassEnabled, savedFoliage = foliageEnabled;
    foliageEnabled = true; settings.foliage = false;
    Settings_ApplyGraphics();
    EXPECT_TRUE(foliageEnabled);
    EXPECT_FALSE(grassEnabled);
    settings = saved; Settings_ApplyGraphics();
    lodSettings = savedLod; Scene_SetShadowQuality(savedShadows); grassEnabled = savedGrass; foliageEnabled = savedFoliage;
}
TEST(Settings, TheNewQualityOptionsDefaultToOn) { // (#5604) without the preset nothing changes
    const GameSettings s;
    EXPECT_TRUE(s.ssao); EXPECT_TRUE(s.contactShadows); EXPECT_TRUE(s.bloom);
    EXPECT_EQ(s.treeNear, 400); EXPECT_EQ(s.terrainAniso, 8); EXPECT_EQ(s.shadowQuality, 2);
}
TEST(Settings, VoiceDeviceNameSurvivesSaveAndLoad) { // (#3134) digit-leading names with spaces; the lines around stay whole
    namespace fs = std::filesystem;
    const GameSettings saved = settings;
    const fs::path old = fs::current_path(), dir = fs::temp_directory_path() / "rg_settings_voice_device";
    fs::create_directories(dir);
    fs::current_path(dir); // Settings_Save and Settings_Load use settings.txt where they are run
    settings.vsync = false; // Settings_Load applies it, and there is no window here
    settings.voiceDevice = "3 Mic (USB Audio) volume 0"; settings.volume = 0.5f;
    Settings_Save();
    settings = GameSettings{};
    Settings_Load();
    EXPECT_EQ(settings.voiceDevice, "3 Mic (USB Audio) volume 0");
    EXPECT_EQ(VoiceDevice_Name(), settings.voiceDevice);
    EXPECT_FLOAT_EQ(settings.volume, 0.5f);
    settings.voiceDevice.clear();
    Settings_Save();
    settings = GameSettings{};
    Settings_Load();
    EXPECT_TRUE(settings.voiceDevice.empty());
    fs::current_path(old);
    fs::remove_all(dir);
    settings = saved;
    VoiceDevice_SetName(settings.voiceDevice.c_str());
}
TEST(Settings, CustomGraphicsSettingsSurviveApplyingAndReloading) { // (#5604)
    namespace fs = std::filesystem;
    const GameSettings saved = settings;
    const bool savedFlags = gSunShutFlags; // applying Minimal below asks for the sun flags
    const fs::path old = fs::current_path(), dir = fs::temp_directory_path() / "rg_settings_5604";
    fs::create_directories(dir);
    fs::current_path(dir); // Settings_Save and Settings_Load use settings.txt where they are run
    settings.shadowQuality = -1; settings.ssao = false; settings.contactShadows = true; settings.bloom = false; settings.treeNear = 200; settings.terrainAniso = 4;
    settings.vsync = false; // Settings_Load applies it, and there is no window here
    Settings_ApplyGraphics();
    EXPECT_EQ(settings.shadowQuality, -1); EXPECT_EQ(settings.treeNear, 200); // applying never writes back into the settings
    Settings_Save();
    settings = GameSettings{};
    Settings_Load();
    EXPECT_EQ(settings.shadowQuality, -1); EXPECT_FALSE(settings.ssao); EXPECT_TRUE(settings.contactShadows); EXPECT_FALSE(settings.bloom);
    EXPECT_EQ(settings.treeNear, 200); EXPECT_EQ(settings.terrainAniso, 4);
    fs::current_path(old);
    fs::remove_all(dir);
    settings = saved; Settings_ApplyGraphics();
    gSunShutFlags = savedFlags;
}
TEST(Settings, QualityPresetSurvivesSaveAndLoad) {
    namespace fs = std::filesystem;
    const GameSettings saved = settings;
    const float savedTreeDist = kTreeDrawDistance;
    const float savedGrassDist = kGrassDrawDistance;
    const fs::path old = fs::current_path(), dir = fs::temp_directory_path() / "rg_settings_quality_preset";
    fs::create_directories(dir);
    fs::current_path(dir); // Settings_Save and Settings_Load use settings.txt where they are run
    settings.bloom = false; settings.treeDist = kLowTreeDist; settings.grassDist = kLowGrassDist;
    settings.vsync = false; // Settings_Load applies it, and there is no window here
    Settings_Save();
    settings = GameSettings{};
    Settings_Load();
    EXPECT_FALSE(settings.bloom); EXPECT_EQ(settings.treeDist, kLowTreeDist); EXPECT_EQ(settings.grassDist, kLowGrassDist);
    EXPECT_EQ(Settings_QualityPresetOf(settings), 0);
    fs::current_path(old);
    fs::remove_all(dir);
    settings = saved; Settings_ApplyGraphics();
    kTreeDrawDistance = savedTreeDist; kGrassDrawDistance = savedGrassDist;
}
TEST(Settings, BlockListSurvivesSaveAndLoad) { // (#3134)
    namespace fs = std::filesystem;
    const GameSettings saved = settings;
    const fs::path old = fs::current_path(), dir = fs::temp_directory_path() / "rg_settings_blocklist";
    fs::create_directories(dir);
    fs::current_path(dir);
    settings = GameSettings{};
    BlockList_Block(settings, 0, "pub-1", "Alice");
    BlockList_Block(settings, 0, "pub-1", "Alice");
    EXPECT_EQ(settings.mpBlocked.size(), 1u);
    EXPECT_TRUE(BlockList_IsBlocked(settings, 0, "pub-1"));
    EXPECT_FALSE(BlockList_IsBlocked(settings, 0, "Alice")); // id, not name
    EXPECT_FALSE(BlockList_IsBlocked(settings, 1, "pub-1"));
    BlockList_Block(settings, 9, "x");
    BlockList_Block(settings, 0, "");
    EXPECT_EQ(settings.mpBlocked.size(), 1u);
    BlockList_Unblock(settings, 0, "pub-1");
    EXPECT_TRUE(settings.mpBlocked.empty());
    BlockList_Block(settings, 0, "pub-1", "Alice");
    BlockList_Block(settings, 1, "steam-9", "Bob");
    settings.vsync = false; // Settings_Load applies it, and there is no window here
    Settings_Save();
    settings = GameSettings{};
    Settings_Load();
    EXPECT_EQ(settings.mpBlocked.size(), 2u);
    EXPECT_TRUE(BlockList_IsBlocked(settings, 0, "pub-1"));
    EXPECT_TRUE(BlockList_IsBlocked(settings, 1, "steam-9"));
    { FILE* f = fopen("settings.txt", "a"); if (f) { fputs("mp_block 9:zzz\nmp_block 0:\nmp_block 0:pub-1\n", f); fclose(f); } }
    settings = GameSettings{};
    Settings_Load();
    EXPECT_EQ(settings.mpBlocked.size(), 2u);
    for (const BlockEntry& e : settings.mpBlocked) EXPECT_NE(e.id, "zzz");
    fs::current_path(old);
    fs::remove_all(dir);
    settings = saved;
}
TEST(Settings, BlockListLastNameRoundTrip) { // (#3134)
    namespace fs = std::filesystem;
    const GameSettings saved = settings;
    const fs::path old = fs::current_path(), dir = fs::temp_directory_path() / "rg_settings_blocklist_name";
    fs::create_directories(dir);
    fs::current_path(dir);
    std::string longName;
    for (int i = 0; i < 30; ++i) longName += "Zo\xC3\xAB "; // UTF-8 ë, one escape per byte
    settings = GameSettings{};
    BlockList_Block(settings, 0, "pub-spaces", "Alice Bob");
    BlockList_Block(settings, 0, "pub-long", longName);
    settings.vsync = false; // Settings_Load applies it, and there is no window here
    Settings_Save();
    { FILE* f = fopen("settings.txt", "a"); if (f) { fputs("fpscap 7\nmp_blockname ghost:Ghost\n", f); fclose(f); } }
    settings = GameSettings{};
    Settings_Load();
    EXPECT_EQ(settings.mpBlocked.size(), 2u);
    EXPECT_EQ(settings.mpBlocked[0].lastName, "Alice Bob");
    EXPECT_FALSE(settings.mpBlocked[1].lastName.empty());
    EXPECT_LT(settings.mpBlocked[1].lastName.size(), longName.size());
    EXPECT_EQ(longName.compare(0, settings.mpBlocked[1].lastName.size(), settings.mpBlocked[1].lastName), 0); // byte-prefix, whole escapes only
    EXPECT_EQ(settings.fpsCap, 7);
    for (const BlockEntry& e : settings.mpBlocked) EXPECT_NE(e.id, "ghost");
    fs::current_path(old);
    fs::remove_all(dir);
    settings = saved;
}
TEST(Settings, WaterFoamByGraphicsSettingAndEnv) {
    auto setEnv = [](const char* name, const char* value) {
#ifdef _WIN32
        _putenv_s(name, value ? value : "");
#else
        if (value) setenv(name, value, 1);
        else unsetenv(name);
#endif
    };
    const char* wasSettings = getenv("RAYLIBGAME_SETTINGS");
    const char* wasFoam = getenv("RAYLIBGAME_WATER_FOAM");
    const std::string settingsEnv = wasSettings ? wasSettings : "", foamEnv = wasFoam ? wasFoam : "";
    const GameSettings saved = settings;
    const int savedFoam = gWaterFoam;
    setEnv("RAYLIBGAME_SETTINGS", nullptr); setEnv("RAYLIBGAME_WATER_FOAM", nullptr);
    settings = GameSettings{};
    settings.terrainDetail = 1; Settings_ApplyGraphics(); EXPECT_EQ(gWaterFoam, 2);
    settings.terrainDetail = 3; Settings_ApplyGraphics(); EXPECT_EQ(gWaterFoam, 2);
    settings.terrainDetail = 0; settings.waterFoam = 2; Settings_ApplyGraphics(); EXPECT_EQ(gWaterFoam, 2); // the player's own choice
    settings = GameSettings{}; Settings_FillQualityPreset(settings, 0); settings.waterFoam = 2; Settings_ApplyGraphics(); EXPECT_EQ(gWaterFoam, 2);
    settings = GameSettings{}; Settings_FillQualityPreset(settings, 0); Settings_ApplyGraphics(); EXPECT_EQ(gWaterFoam, 0);
    settings = GameSettings{}; Settings_FillQualityPreset(settings, 1); Settings_ApplyGraphics(); EXPECT_EQ(gWaterFoam, 2);
    setEnv("RAYLIBGAME_SETTINGS", "min"); settings = GameSettings{}; Settings_ApplyGraphics(); EXPECT_EQ(gWaterFoam, 0);
    setEnv("RAYLIBGAME_SETTINGS", "low"); gWaterFoam = 2; Settings_ApplyEnvPreset(); EXPECT_EQ(gWaterFoam, 0); // a bench, which reads no file
    setEnv("RAYLIBGAME_SETTINGS", nullptr);
    setEnv("RAYLIBGAME_WATER_FOAM", "0"); settings = GameSettings{}; settings.terrainDetail = 3; Settings_ApplyGraphics(); EXPECT_EQ(gWaterFoam, 0);
    setEnv("RAYLIBGAME_WATER_FOAM", "2"); settings.terrainDetail = 0; Settings_ApplyGraphics(); EXPECT_EQ(gWaterFoam, 2);
    setEnv("RAYLIBGAME_SETTINGS", wasSettings ? settingsEnv.c_str() : nullptr);
    setEnv("RAYLIBGAME_WATER_FOAM", wasFoam ? foamEnv.c_str() : nullptr);
    settings = saved; Settings_ApplyGraphics();
    gWaterFoam = savedFoam;
}
TEST(Settings, WaterFoamSurvivesSaveAndLoad) {
    namespace fs = std::filesystem;
    const GameSettings saved = settings;
    const int savedFoam = gWaterFoam;
    const fs::path old = fs::current_path(), dir = fs::temp_directory_path() / "rg_settings_water_foam";
    fs::create_directories(dir);
    fs::current_path(dir);
    settings = GameSettings{}; settings.vsync = false;
    Settings_FillQualityPreset(settings, 0);
    Settings_Save();
    settings = GameSettings{}; Settings_Load(); Settings_ApplyGraphics(); EXPECT_EQ(gWaterFoam, 0);
    Settings_FillQualityPreset(settings, 1);
    Settings_Save();
    settings = GameSettings{}; Settings_Load(); Settings_ApplyGraphics(); EXPECT_EQ(gWaterFoam, 2);
    Settings_FillQualityPreset(settings, 0);
    settings.waterFoam = 2; // turned on under Low: it sticks
    Settings_Save();
    settings = GameSettings{}; Settings_Load(); EXPECT_EQ(gWaterFoam, 2);
    // files from before the setting: Low (the preset, or the lowest terrain detail) gets today's foam, others the new
    const auto loadOld = [](const char* text) {
        FILE* f = fopen("settings.txt", "w");
        if (f) { fputs("vsync 0\n", f); fputs(text, f); fclose(f); } // no window to set vsync on
        settings = GameSettings{};
        Settings_Load();
        return gWaterFoam;
    };
    EXPECT_EQ(loadOld(TextFormat("bloom 0\ntreedist %d\ngrassdist %d\n", kLowTreeDist, kLowGrassDist)), 0);
    EXPECT_EQ(loadOld("terraindetail5 0\n"), 0);
    EXPECT_EQ(loadOld("terraindetail5 1\nbloom 1\n"), 2);
    fs::current_path(old);
    fs::remove_all(dir);
    settings = saved; Settings_ApplyGraphics();
    gWaterFoam = savedFoam;
}
TEST(Settings, WaterLookByGraphicsSettingAndEnv) {
    auto setEnv = [](const char* name, const char* value) {
#ifdef _WIN32
        _putenv_s(name, value ? value : "");
#else
        if (value) setenv(name, value, 1);
        else unsetenv(name);
#endif
    };
    const char* wasSettings = getenv("RAYLIBGAME_SETTINGS");
    const char* wasLook = getenv("RAYLIBGAME_WATER_LOOK");
    const std::string settingsEnv = wasSettings ? wasSettings : "", lookEnv = wasLook ? wasLook : "";
    const GameSettings saved = settings;
    const int savedLook = gWaterLook;
    setEnv("RAYLIBGAME_SETTINGS", nullptr); setEnv("RAYLIBGAME_WATER_LOOK", nullptr);
    settings = GameSettings{};
    settings.terrainDetail = 1; Settings_ApplyGraphics(); EXPECT_EQ(gWaterLook, 1);
    settings.terrainDetail = 3; Settings_ApplyGraphics(); EXPECT_EQ(gWaterLook, 1);
    settings.terrainDetail = 0; settings.waterLook = 1; Settings_ApplyGraphics(); EXPECT_EQ(gWaterLook, 1); // the player's own choice
    settings = GameSettings{}; Settings_FillQualityPreset(settings, 0); Settings_ApplyGraphics(); EXPECT_EQ(gWaterLook, 0);
    settings = GameSettings{}; Settings_FillQualityPreset(settings, 1); Settings_ApplyGraphics(); EXPECT_EQ(gWaterLook, 1);
    setEnv("RAYLIBGAME_SETTINGS", "min"); settings = GameSettings{}; Settings_ApplyGraphics(); EXPECT_EQ(gWaterLook, 0);
    setEnv("RAYLIBGAME_SETTINGS", "low"); gWaterLook = 1; Settings_ApplyEnvPreset(); EXPECT_EQ(gWaterLook, 0); // a bench, which reads no file
    setEnv("RAYLIBGAME_SETTINGS", nullptr);
    setEnv("RAYLIBGAME_WATER_LOOK", "0"); settings = GameSettings{}; settings.terrainDetail = 3; Settings_ApplyGraphics(); EXPECT_EQ(gWaterLook, 0);
    setEnv("RAYLIBGAME_WATER_LOOK", "1"); settings = GameSettings{}; Settings_FillQualityPreset(settings, 0); Settings_ApplyGraphics(); EXPECT_EQ(gWaterLook, 1);
    setEnv("RAYLIBGAME_SETTINGS", wasSettings ? settingsEnv.c_str() : nullptr);
    setEnv("RAYLIBGAME_WATER_LOOK", wasLook ? lookEnv.c_str() : nullptr);
    settings = saved; Settings_ApplyGraphics();
    gWaterLook = savedLook;
}
TEST(Settings, WaterLookSurvivesSaveAndLoad) {
    namespace fs = std::filesystem;
    const GameSettings saved = settings;
    const int savedLook = gWaterLook;
    const fs::path old = fs::current_path(), dir = fs::temp_directory_path() / "rg_settings_water_look";
    fs::create_directories(dir);
    fs::current_path(dir);
    settings = GameSettings{}; settings.vsync = false;
    Settings_FillQualityPreset(settings, 0);
    Settings_Save();
    settings = GameSettings{}; Settings_Load(); Settings_ApplyGraphics(); EXPECT_EQ(gWaterLook, 0);
    Settings_FillQualityPreset(settings, 1);
    Settings_Save();
    settings = GameSettings{}; Settings_Load(); Settings_ApplyGraphics(); EXPECT_EQ(gWaterLook, 1);
    Settings_FillQualityPreset(settings, 0);
    settings.waterLook = 1; // turned on under Low: it sticks
    Settings_Save();
    settings = GameSettings{}; Settings_Load(); EXPECT_EQ(gWaterLook, 1);
    // files from before the setting: Low (the preset, or the lowest terrain detail) gets today's water, others look C
    const auto loadOld = [](const char* text) {
        FILE* f = fopen("settings.txt", "w");
        if (f) { fputs("vsync 0\n", f); fputs(text, f); fclose(f); } // no window to set vsync on
        settings = GameSettings{};
        Settings_Load();
        return gWaterLook;
    };
    EXPECT_EQ(loadOld(TextFormat("bloom 0\ntreedist %d\ngrassdist %d\n", kLowTreeDist, kLowGrassDist)), 0);
    EXPECT_EQ(loadOld("terraindetail5 0\n"), 0);
    EXPECT_EQ(loadOld("terraindetail5 1\nbloom 1\n"), 1);
    fs::current_path(old);
    fs::remove_all(dir);
    settings = saved; Settings_ApplyGraphics();
    gWaterLook = savedLook;
}
TEST(Settings, ShadowLevelSwitchesMinimalOnAndOffAndAsksForOneRemesh) { // (#5604)
    EXPECT_EQ(ShadowLevelInEffect(-1, nullptr, nullptr), -1);
    EXPECT_EQ(ShadowLevelInEffect(-1, nullptr, "0"), 0);
    EXPECT_EQ(ShadowLevelInEffect(2, nullptr, "1"), -1);
    EXPECT_EQ(ShadowLevelInEffect(-1, "2", nullptr), 2);
    EXPECT_EQ(ShadowLevelInEffect(2, "-1", nullptr), -1);
    const GameSettings saved = settings;
    const bool savedFlags = gSunShutFlags;
    gSunShutFlags = false;
    const uint32_t before = gSunShutRefresh;
    settings.shadowQuality = -1; Settings_ApplyGraphics();
    EXPECT_TRUE(Scene_ShadowsMinimal()); EXPECT_TRUE(gSunShutFlags.load()); EXPECT_EQ(gSunShutRefresh.load(), before + 1);
    settings.shadowQuality = 2; Settings_ApplyGraphics();
    EXPECT_FALSE(Scene_ShadowsMinimal()); EXPECT_EQ(Scene_ShadowQuality(), 2);
    settings.shadowQuality = -1; Settings_ApplyGraphics();
    EXPECT_EQ(gSunShutRefresh.load(), before + 1); // the flags stay baked: no second remesh
    settings = saved; Settings_ApplyGraphics();
    gSunShutFlags = savedFlags;
}
TEST(Settings, GrassIsOnByDefault) { EXPECT_TRUE(GameSettings{}.grass); } // (#5170)
TEST(Menus, TheAimPreviewIsOffByDefault) { EXPECT_FALSE(GameSettings{}.aimPreview); }
TEST(Menus, PushToTalkIsNeverTheLeftMouseButton) { // (#3134)
    EXPECT_FALSE(Menu_VoiceKeyAllowed(kMouseBinding + MOUSE_BUTTON_LEFT));
    EXPECT_FALSE(Menu_VoiceKeyAllowed(0)); EXPECT_FALSE(Menu_VoiceKeyAllowed(-1));
    EXPECT_TRUE(Menu_VoiceKeyAllowed(KEY_LEFT_ALT)); EXPECT_TRUE(Menu_VoiceKeyAllowed(kMouseBinding + MOUSE_BUTTON_SIDE));
}
TEST(Menus, LlmModeIsOffByDefault) { EXPECT_EQ(GameSettings{}.llmMode, 0); }
TEST(Menus, LlmModeOnOnlyForStoredOne) { // (#3123) only exactly 1 is on; restores the global
    const int saved = settings.llmMode;
    LlmModeSetForTests(0); EXPECT_FALSE(LlmModeOn());
    LlmModeSetForTests(1); EXPECT_TRUE(LlmModeOn());
    LlmModeSetForTests(2); EXPECT_FALSE(LlmModeOn());
    LlmModeSetForTests(99); EXPECT_FALSE(LlmModeOn());
    LlmModeSetForTests(-1); EXPECT_FALSE(LlmModeOn());
    settings.llmMode = saved;
    EXPECT_EQ(settings.llmMode, saved);
}
TEST(Menus, HudWidgetTogglesDefaultToOn) { EXPECT_TRUE(GameSettings{}.showHotbar); EXPECT_TRUE(GameSettings{}.showVitals); EXPECT_TRUE(GameSettings{}.showMinimap); EXPECT_TRUE(GameSettings{}.showToasts); } // (#575)
TEST(Menus, ShadowQualityDefaultsToHighAndLowDropsTheWideCascade) { // (#4881)
    EXPECT_EQ(GameSettings{}.shadowQuality, 2);
    EXPECT_FALSE(Scene_WideShadowsWanted(0)); EXPECT_TRUE(Scene_WideShadowsWanted(1)); EXPECT_TRUE(Scene_WideShadowsWanted(2));
    Scene_SetShadowQuality(-5); EXPECT_EQ(Scene_ShadowQuality(), 0);
    Scene_SetShadowQuality(9); EXPECT_EQ(Scene_ShadowQuality(), 2);
    Scene_SetShadowQuality(2);
}
TEST(Menus, HitStopSettingDefaultsToNormal) { EXPECT_EQ(GameSettings{}.hitStop, 2); } // (#3684)
TEST(Menus, HudPosDefaultsAndReset) { // (#575)
    const float want[kHudCount][2] = { { 0.5f, 0.93f }, { 0.0104f, 0.8222f }, { 0.92f, 0.20f }, { 0.5f, 0.70f } };
    GameSettings s{}; s.hudPos[kHudToasts][0] = 0.1f; HudPosReset(s);
    EXPECT_EQ(memcmp(s.hudPos, want, sizeof(want)), 0);
}
TEST(Menus, HudDragFractionMovesAndClamps) { // (#575)
    EXPECT_FLOAT_EQ(Hud_FractionAfterDrag(0.5f, 100.0f, 1000.0f), 0.6f);
    EXPECT_FLOAT_EQ(Hud_FractionAfterDrag(0.5f, -900.0f, 1000.0f), 0.005f);
    EXPECT_FLOAT_EQ(Hud_FractionAfterDrag(0.5f, 900.0f, 1000.0f), 0.955f);
    EXPECT_FLOAT_EQ(Hud_FractionAfterDrag(0.3f, 50.0f, 0.0f), 0.3f); // no screen: unchanged
}
TEST(Menus, HudArrangeIsOffAtStartup) { EXPECT_FALSE(Hud_ArrangeOn()); } // (#575) never saved, never loaded
TEST(Menus, HudPosApplyClampsAndConsumes) { // (#575)
    GameSettings s{};
    EXPECT_TRUE(HudPosApply(s, "hudpos_hotbar_x", 2.0f)); EXPECT_FLOAT_EQ(s.hudPos[kHudHotbar][0], 0.955f);
    EXPECT_TRUE(HudPosApply(s, "hudpos_vitals_y", -3.0f)); EXPECT_FLOAT_EQ(s.hudPos[kHudVitals][1], 0.005f);
    EXPECT_FALSE(HudPosApply(s, "hudpos_bogus_x", 0.5f)); EXPECT_FALSE(HudPosApply(s, "hudpos_hotbar", 0.5f));
}
TEST(Menus, AJoinedGamesCacheIsNotAWorldToHost) { // (#1110: hosting the client's cache started a fresh world and player)
    const fs::path dir = fs::temp_directory_path() / "raylibgame_1110";
    std::error_code ec;
    fs::remove_all(dir, ec); fs::create_directories(dir, ec);
    auto touch = [&](const char* name) { if (FILE* f = fopen((dir / name).string().c_str(), "w")) fclose(f); };
    touch("world_25.sav"); touch("client_player.sav"); touch("client_player.sav.synced"); touch("bench.sav");
    EXPECT_TRUE(Menu_IsWorldSave((dir / "world_25.sav").string())) << "a world";
    EXPECT_FALSE(Menu_IsWorldSave((dir / "client_player.sav").string())) << "a joined game's cache (a .synced beside it)";
    EXPECT_FALSE(Menu_IsWorldSave((dir / "bench.sav").string())) << "the bench's";
    touch("bench-7.sav");
    EXPECT_FALSE(Menu_IsWorldSave((dir / "bench-7.sav").string())) << "(#1387) a bench save for another seed";
    EXPECT_FALSE(Menu_IsWorldSave((dir / "world_25.sav.synced").string())) << "not a .sav";
    fs::remove_all(dir, ec);
}
TEST(Menus, TheFrameCapIsHeldAt30WhileTheSettingsPageIsOpen) { EXPECT_EQ(EffectiveFpsCap(5, true), 30); EXPECT_EQ(EffectiveFpsCap(5, false), 5); EXPECT_EQ(EffectiveFpsCap(0, true), 0); EXPECT_EQ(EffectiveFpsCap(144, true), 144); EXPECT_EQ(EffectiveFpsCap(29, true), 30); EXPECT_EQ(EffectiveFpsCap(30, true), 30); EXPECT_EQ(EffectiveFpsCap(-3, true), 0); }
TEST(Menus, SettingsRowsShrinkSoTheTallestTabFitsAboveBack) { const float s = 1.0f, avail = 994.0f - 16.0f - 394.0f; /* 1080p: Back at 994, rows from 394 */ for (int rows : { 5, 8, 11, 14, 15 }) { const float h = SettingsRowHeight(avail, s, rows); EXPECT_LE((float)rows * h * 1.12f, avail) << rows; } EXPECT_FLOAT_EQ(SettingsRowHeight(avail, s, 3), SettingsRowHeight(avail, s, 5)); EXPECT_FLOAT_EQ(SettingsRowHeight(avail, s, 5), 52.0f); }
TEST(Menus, RecentServersList) {
    std::vector<std::string> recent;
    MpRecent_Add(recent, "a:1"); MpRecent_Add(recent, "b:2");
    EXPECT_EQ(recent, (std::vector<std::string>{"b:2", "a:1"}));
    MpRecent_Add(recent, "a:1");
    EXPECT_EQ(recent, (std::vector<std::string>{"a:1", "b:2"}));
    for (int i = 0; i < 6; ++i) MpRecent_Add(recent, "s" + std::to_string(i) + ":1");
    EXPECT_EQ(recent.size(), size_t{5});
    EXPECT_EQ(recent.front(), std::string("s5:1"));
    EXPECT_EQ(std::find(recent.begin(), recent.end(), "a:1"), recent.end()); // oldest dropped
    const std::vector<std::string> before = recent;
    MpRecent_Add(recent, "");
    EXPECT_EQ(recent, before);
}
TEST(Menus, RecentServersSettingsRoundTrip) {
    namespace fs = std::filesystem;
    const GameSettings saved = settings;
    const fs::path old = fs::current_path(), dir = fs::temp_directory_path() / "rg_settings_recent_servers";
    fs::create_directories(dir);
    fs::current_path(dir);
    settings = GameSettings{};
    settings.mpRecent = {"b:2", "a:1"};
    Settings_Save();
    settings = GameSettings{};
    Settings_Load();
    EXPECT_EQ(settings.mpRecent, (std::vector<std::string>{"b:2", "a:1"}));
    settings = saved; Settings_Save(); // leave a clean file
    fs::current_path(old);
    fs::remove_all(dir);
}
TEST(Menus, RecentServersLoadDedupesAndCaps) {
    namespace fs = std::filesystem;
    const GameSettings saved = settings;
    const fs::path old = fs::current_path(), dir = fs::temp_directory_path() / "rg_settings_recent_dedupe";
    fs::create_directories(dir);
    fs::current_path(dir);
    { // hand-written file: a duplicate, and more than 5 mp_recent lines
        FILE* f = fopen("settings.txt", "w");
        for (const char* a : { "a:1", "b:2", "a:1", "c:3", "d:4", "e:5", "f:6", "b:2" }) fprintf(f, "mp_recent %s\n", a);
        fclose(f);
    }
    settings = GameSettings{};
    Settings_Load();
    EXPECT_EQ(settings.mpRecent, (std::vector<std::string>{"a:1", "b:2", "c:3", "d:4", "e:5"}));
    Settings_Load(); // loaded twice: no re-accumulation
    EXPECT_EQ(settings.mpRecent, (std::vector<std::string>{"a:1", "b:2", "c:3", "d:4", "e:5"}));
    settings = saved; Settings_Save(); // leave a clean file
    fs::current_path(old);
    fs::remove_all(dir);
}
TEST(Menus, RecentLabelShortensWithDots) {
    auto fake = [](const char* t, int) { return (int)strlen(t) * 10; }; // 10 px per byte
    EXPECT_EQ(MpRecent_Label("a:1", 1000.0f, 20, fake), std::string("a:1"));
    EXPECT_EQ(MpRecent_Label("192.168.100.200:27015", 120.0f, 20, fake), std::string("192.168.1..."));
    EXPECT_EQ(MpRecent_Label("host.example.com:27015", 10.0f, 20, fake), std::string("..."));
}
#endif
