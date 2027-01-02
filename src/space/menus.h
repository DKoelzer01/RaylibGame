#ifndef MENUS_H
#define MENUS_H

// Main and pause menus: clickable buttons (raylib immediate mode), a save list, and settings.
//
// Main menu: New Game, Load Game (the saves in saves/, newest first), Multiplayer (#341: host a world, join by IP),
// Settings, Exit.
// Pause menu (Esc in game): Resume, Save, Settings, Save & Quit to Menu; Esc resumes (or backs
// out of Settings). Settings (mouse sensitivity, field of view, volume, foliage, frame cap) are
// kept in settings.txt.

#include "raylib.h"
#include <cstdint>
#include <string>
#include <vector>

enum class MenuAction { None, NewGame, LoadGame, Resume, Save, SaveAndQuit, Exit, ReportBug, HostGame, JoinGame, CancelLoad }; // ReportBug: the bug report window (#169); CancelLoad: the loading screen's Cancel (#2249)
struct MenuResult {
    MenuAction action = MenuAction::None;
    std::string path;            // LoadGame: the save file; HostGame: the world to host ("": a new one)
    // Multiplayer (#341). JoinGame: the server ("ip[:port]"), our name, its password, our suit colour (0xRRGGBB, 0 the
    // default). HostGame: the port, the password, max players; then it joins its own server under name/suitColor.
    std::string address, name, password;
    int port = 27015, maxPlayers = 8;
    uint32_t suitColor = 0;
};

// (#2249) Tests: a menu action as if its button were clicked (the main loop takes it next frame, when no click is pending);
// a load from it shows the loading screen, as the player's does.
inline MenuResult gMenuRequest;

// (#6380) The Host page's Host click and the answer to its question. A saved world with the new water asks first: `r` is
// left alone until Menu_HostAnswer(true, r). Neither touches the save (main.cpp switches it as hosting starts).
void Menu_HostClicked(const MenuResult& want, MenuResult& r);
bool Menu_HostAsking();
void Menu_HostAnswer(bool host, MenuResult& r);

enum HudWidget { kHudHotbar = 0, kHudVitals, kHudMinimap, kHudToasts, kHudCount }; // (#575)

struct BlockEntry { int kind = 0; std::string id; std::string lastName; }; // (#3134) kind 0 = public id, 1 = Steam id (reserved)

struct GameSettings {
    float mouseSensitivity = 1.0f;  // multiplier on the default look speed
    float fov = 65.0f;              // degrees (vertical; narrow views are a motion-sickness trigger)
    float volume = 0.35f;
    float busVolume[8] = { 1, 1, 1, 1, 1, 1, 1, 1 }; // (#1238) per AudioBus (audiomixer.h); [0] Master is `volume`. Audio v2 only
    bool voiceMicEnabled = false;  // (#3134) voice chat: the mic is OFF until the player enables it (user decision 2026-12-17)
    std::string voiceDevice;       // (#3134) voice capture device by name; empty or missing: the default device
    int voicePttKey = 0;           // (#3134) push-to-talk key or mouse binding code (playerinput.h); 0: none bound
    bool voiceIncoming = true;     // (#3134) hear other players (ruling 2026-12-17: on by default)
    int subtitles = 1;              // (#1244) sound subtitles: 0 off, 1 important (default, user decision), 2 all. Audio v2 only
    int llmMode = 0; // (#3123) in-game LLM: 0 off (default), 1 on; any other stored value counts as off
    bool foliage = true;
    bool grass = true;              // (#5170) no menu row, not in settings.txt: the minimum preset turns it off (`foliage` is the player's grass option)
    int fpsCap = 0;                 // (#1624) frames a second at most; 0: uncapped (VSync, when on, holds it to the monitor)
    bool vsync = true;              // no tearing (caps at the monitor's refresh rate)
    bool showFps = false;           // the FPS counter, on every screen (#572)
    bool reduceMotion = false;      // eased walking starts/stops and a smoothed camera up (motion sickness)
    int hitStop = 2; // (#3684) hit-stop intensity: 0 Off, 1 Low, 2 Normal (default), 3 High; scales the local view's pause on hits
    int shakeIntensity = 2;         // (#3684) camera shake strength: 0 Off, 1 Low, 2 Normal (default), 3 High (trauma shake; Reduce motion still turns it off)
    bool holdToCast = false;        // (#2923) holding the cast key casts again each time the wait ends (accessibility; off: one cast a press)
    bool aimPreview = false;        // (#2918) a dotted arc shows where the held spell's first bolt will fly (off: nothing drawn)
    bool doubleTapDodge = true;     // (#1218) double-tapping a direction dodges
    bool damageNumbers = true;      // (#3388) floating damage numbers
    bool showHands = true;          // the hands and held tool (a fixed reference in view: motion sickness)
    int handBob = 0;                // 0 full, 1 reduced, 2 off
    int terrainDetail = 1;          // 0 Low, 1 Medium, 2 Balanced, 3 High, 4 Ultra: LOD factor 2 / 2.5 / 2.75 / 3 / 4 (#297, #1610)
    int shadowQuality = 2;          // (#4881) -1 Minimal (no sun shadow maps, #5604), 0 Low (no wide terrain cascade), 1 Medium, 2 High (default: old saves read High)
    int waterFoam = 2;              // (#6036) 2 new foam (strands and fall landings), 0 today's foam from speed alone; Graphics menu row, the Low/High presets set it
    int waterLook = 1; // (#6036) 1 look C, 0 today's water; the Low/Min presets set it
    bool ssao = true;               // (#5604) ambient occlusion in the post pass
    bool contactShadows = true;     // (#5604)
    bool bloom = true;              // (#5604)
    int treeNear = 400;             // (#5604) m: full tree meshes inside, simple ones beyond (100, 200 or 400)
    int terrainAniso = 8;           // (#5604) anisotropic filtering of the terrain textures: 1, 2, 4 or 8
    int treeDist = 2000;            // tree draw distance, m (100..10000); RAYLIBGAME_TREE_DIST wins
    int grassDist = 100;            // grass draw distance, m (10..200); RAYLIBGAME_GRASS_DIST wins
    int cameraSmoothing = 2;        // 0 Off, 1 Low, 2 Default, 3 High: eye smoothing strength (#168)
    bool speedVignette = false;     // darken the screen edges when moving or turning fast (#168)
    bool fireFlicker = true;        // torches and campfires flicker their light (#558: off = a steady glow)
    bool reduceFlashing = false;    // (#1162) lightning: a soft single glow, about a third as bright, no flicker
    int colorVision = 0;            // (#1432) 0 normal, 1 red-green, 2 blue-yellow: the colours that carry a meaning (uipalette.h)
    float uiScale = 0.0f;            // (#821) the interface size: 0 auto (by the screen's height), else 0.75-1.5
    bool showHotbar = true;   // (#575) HUD widget toggles: all four default on
    bool showVitals = true;
    bool showMinimap = true;
    bool showToasts = true;
    float tabWin[4] = { 0.15f, 0.15f, 0.7f, 0.7f }; // (#1080) the Tab window: x, y, width, height as fractions of the screen
    float hudPos[kHudCount][2] = { { 0.5f, 0.93f }, { 0.0104f, 0.8222f }, { 0.92f, 0.20f }, { 0.5f, 0.70f } }; // (#575) anchor screen fractions [fx,fy]
    int keyHints = 0;                // (#827) the key hints line: 0 auto (fades after the first 2 hours played), 1 always, 2 off
    float xpRate = 1.0f;              // (#883) the last New World screen's skill XP rate (the next one's default)
    bool invertSlotWheel = false;     // (#862) the inventory's scroll wheel: false = down sends one to the other side, up pulls one in
    int tonemap = 1;                // #131: the HDR curve, as the Graphics tab lists them: 0 Clip, 1 Knee (the default: today's look), 2 ACES
    int antiAliasing = 2;           // (#1610) 0 Off, 1 FXAA, 2 MSAA 2x (the default, user 2026-11-23), 3 MSAA 4x (the scene; Low turns it off, #302), 4 TAA (#3430: the file only, no menu row yet)
    int renderScale = 100;          // (#3383) the 3D scene's size, percent per side (50..100; settings.txt "renderscale"); the HUD stays native
    float brightness = 0.0f;        // (#1166) an exposure offset in stops, -1..+1 (0: as tuned): nights darker or brighter
    int difficulty = 1;             // new worlds: 0 peaceful (no threats, slower hunger, extra food), 1 normal, 2 hard (no Map, hungrier, fiercer nights), 3 easy (hostiles on, threat x0.6, hunger x0.8)
    std::string logLevel;           // settings.txt "log_level trace|debug|info|warn|error|fatal|off" (#514; --log-level wins); empty: the build default
    std::string captureDir;         // (#2263) settings.txt "capture_dir <folder>" (one word, no spaces): where F10 and F2 captures go; empty: the default order (recorder.cpp)
    // Multiplayer (#341): what the Host and Join pages last used (passwords are never kept).
    std::string mpName = "player", mpAddress = "127.0.0.1:27015";
    uint32_t mpSuit = 0;            // 0xRRGGBB; 0 the default suit
    std::vector<std::string> mpRecent; // servers joined, newest first (at most 5)
    int mpPort = 27015, mpMaxPlayers = 8;
    std::string playerUuid;          // (#346) this install's player id on every server (made once; a name is only what others see)
    std::vector<BlockEntry> mpBlocked; // (#3134) blocked players, by id
};
extern GameSettings settings;
// (#5170) The minimum graphics preset, which perf runs measure: every quality option at its lowest or off. A new quality knob
// (#4888) joins here and is applied in Settings_ApplyGraphics.
void Settings_FillMin(GameSettings& s);
bool Settings_MinPreset();       // RAYLIBGAME_SETTINGS=min
void Settings_FillLow(GameSettings& s); // (#4888) RAYLIBGAME_SETTINGS=low and the "Quality preset" row in the Graphics menu; see presetknobs.h
void Settings_FillQualityPreset(GameSettings& s, int preset); // 0 = Low, 1 = High; overwrites only the covered fields
int Settings_QualityPresetOf(const GameSettings& s); // 0 = Low, 1 = High, 2 = Custom
void Settings_ApplyGraphics();   // the graphics options only (benches, which read no settings.txt); a preset laid over `settings`
void Settings_ApplyEnvPreset();  // at start, before settings.txt: Minimum applies every graphics option, Low only bloom off
void Settings_PrintInEffect();   // one line: the graphics values the run draws with
std::string Settings_LocalNameOrDefault(const std::string& n); // (#3105) n unchanged if acceptable, else "player"
void Settings_Load();            // settings.txt (missing: defaults)
void Settings_Save();
bool BlockList_IsBlocked(const GameSettings& s, int kind, const std::string& id);
void BlockList_Block(GameSettings& s, int kind, const std::string& id, const std::string& lastName = "");
void BlockList_Unblock(GameSettings& s, int kind, const std::string& id);
void Settings_Apply();           // to the player, ship, camera, audio, foliage and frame cap
int Display_MonitorHz();         // (#1624) the window's monitor's refresh rate (the fastest monitor's if it reads nothing; logged)

// Draw (between BeginDrawing/EndDrawing) and handle clicks. Esc is handled here too.
MenuResult Menu_Main();
MenuResult Menu_Pause();
// (#575) "Arrange HUD": a runtime-only mode (never saved, off at startup) in which the HUD widgets can be dragged.
bool Hud_ArrangeOn();
void Hud_ArrangeSet(bool on);                    // leaving the mode saves the settings
float Hud_FractionAfterDrag(float startFrac, float deltaPx, float screenPx); // a dragged anchor as a screen fraction, clamped to 0.005..0.955
bool Menu_VoiceKeyAllowed(int code); // what push-to-talk may be bound to: not the left mouse button (every click would transmit)
bool Menu_SettingsOpen();        // the settings page is up (nothing drawn beside it takes clicks)
void Menu_ResetPause();          // back to the pause menu's first page when it opens
void Menu_TestLoadPage(const std::string& askOldWater); // (#6067) tests: the Load page, with that save (its name, or "") asked to switch
bool Menu_TestSaves();           // --test-saves (#279): copy, rename and delete a scratch save with regions and bake
void Menu_TestSettings(int tab, bool pause); // --shot-settings (#512): open the settings page on a tab (0 Graphics .. 3 Gameplay)
void Menu_SettingsLayout(float& contentBottom, Rectangle& back); // the last drawn page: its rows' bottom and the Back button
// A new save's file: saves/world.sav, else the first free saves/world_N.sav.
std::string Menu_NewSavePath();
// (#1110) A world the menus offer to load or host: a .sav that isn't the bench's and isn't a joined game's cache of a
// server's world (a .synced beside it; hosting one started a fresh world and player).
bool Menu_IsWorldSave(const std::string& path);
// Multiplayer (#341): back on the Join (or Host) page with why it failed (refused, timed out, the server didn't start).
void Menu_MultiplayerFailed(bool host, const std::string& why);
void Menu_RememberServer(const std::string& address); // a server joined: first in the recent list
void MpRecent_Add(std::vector<std::string>& recent, const std::string& address); // put address newest-first, no duplicates, at most 5; an empty address is ignored.
// A recent address's button label, shortened with "..." to fit maxWidth (measured at fontSize); the full address is kept for the click.
std::string MpRecent_Label(const std::string& address, float maxWidth, int fontSize, int (*measure)(const char*, int));
// Tests (--test-mp-menu): open a multiplayer page (0 the Multiplayer page, 1 Join, 2 Host).
void Menu_TestMultiplayer(int page);
// (#2238) One frame of keys for a menu text field (name, address, password, port): what was typed, and the shortcuts.
struct MenuTextKeys {
    std::string typed;        // GetCharPressed's characters (GLFW sends none for Ctrl+letter)
    bool selectAll = false;   // Ctrl+A: the whole text selected; typing, a paste or Backspace replaces it
    bool paste = false;       // Ctrl+V (or Shift+Insert): the clipboard's allowed characters, whitespace dropped
    bool backspace = false;   // Backspace (or its repeat): one character, or the selection
    bool backWord = false;    // Ctrl+Backspace: back to the previous separator (an address's '.' or ':')
    bool deselect = false;    // an arrow, Home or End: the selection ends, the text stays
    std::string clipboard;    // what a paste reads
};
// Applies one frame's keys to a field's text; `selected` is the Ctrl+A state, kept per field by the caller.
void Menu_EditText(std::string& value, bool& selected, size_t maxLen, const char* allowed, const MenuTextKeys& k);
// This frame's keys from the keyboard, for the field that has focus (every menu field reads them here, #2238).
MenuTextKeys Menu_ReadTextKeys();
// The characters the seed field and the save-rename field take.
extern const char* const kSeedChars;
extern const char* const kSaveNameChars;
// Tests: run any field (its characters and length limit) on these frames, from `start`; returns what it holds after.
std::string Menu_TestEditText(const std::string& start, size_t maxLen, const char* allowed, const std::vector<MenuTextKeys>& frames);
// Tests (ui/join-field): run the Join page's address field on these frames, from `start`; returns what it holds after.
std::string Menu_TestJoinAddress(const std::string& start, const std::vector<MenuTextKeys>& frames);
// The suit colours the Join page offers (0xRRGGBB; the first, 0, is the default suit).
int Menu_SuitColorCount();
uint32_t Menu_SuitColor(int i);

#endif
