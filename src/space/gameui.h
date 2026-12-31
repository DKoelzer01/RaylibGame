#ifndef GAMEUI_H
#define GAMEUI_H

#include <raylib.h>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

class Scene;

// The game window (#821, Dear ImGui for now): one window filling the screen, its screens switched by large tabs across
// the top (Inventory, Crafting, Quests, Skills, Team). Tab or E opens it at the screen last used.
enum class GameScreen { Inventory, Crafting, Quests, Skills, Team, Catalog, Research, Statistics, Tome, Spells, Count }; // Catalog: only in creative (#823); Research: #1192; Spells: the spell editor (#2598)
bool GameUI_InventoryOpen();              // the game window is open (any screen)
int GameUI_TestTabsTruncated();           // tab labels shortened with ".." in the last frame of the game window (#2841)
void GameUI_ToggleInventory();
void GameUI_ShowScreen(GameScreen s);     // open the window on a screen
GameScreen GameUI_Screen();               // the screen shown (or shown last)
void GameUI_ShowTab(const char* tab);     // older names: "Crafting", "Quest tree" (Quests, tree view), "Suit" (Inventory), "Help"
bool GameUI_TextInputActive();            // a text field in the window has the keyboard (the window's keys don't apply)
float GameUI_Scale();                     // the interface size (Settings; auto by the screen's height)
void GameUI_TestDrawnCells(float& inventoryCell, float& catalogCell); // (#887 tests) the slot size each page last drew with
Rectangle GameUI_MapCaptionRect();        // the text under the minimap as last drawn (position, speed, biome); zero before that
float GameUI_HudScale();                  // (#925) the HUD outside the game window: the pre-#891 size (half the menus')
void GameUI_ApplyStyleScale();             // (#891) before each ImGui frame: fonts, padding and spacing at the interface scale
void GameUI_PrepareFrame(Scene& world);  // (#822) before ImGui, after the world: renders the inventory screen's player preview
bool GameUI_PreviewDrawn();              // (#822) the preview was rendered this frame (tests)
void GameUI_QueueCraft(int recipe, int count);   // (#824) into the crafting queue (one every 0.3 s, through Crafting_Request)
bool GameUI_QueueRecursive(int recipe, int count, int* steps = nullptr); // (#928) with its missing intermediates first; false: can't
// (#1429 PR 5) Queue what it takes to hold each (item, count), in the list's order, each planned (recursively) on what the
// ones before leave: put items that others are made from last. Returns the items it can't plan (no known hand recipe, or
// not enough raw material).
std::vector<std::string> GameUI_QueueToHold(const std::vector<std::pair<std::string, int>>& hold);
int GameUI_CraftQueueLength();                    // crafts still queued
void GameUI_SelectRecipe(int recipe);             // the Crafting screen's selected recipe
bool GameUI_ClosePopout();                     // (#921) Esc: closes an open pop-out (a recipe's page, a quest tier); false: none was open
void GameUI_TierBanner(int tier);              // (#226) a tier reached: its banner across the HUD for a few seconds
#include <string>
#include <functional>
// (#866) Set while joined (main.cpp): creative items from the server (the Catalog, a creative middle-click; "" clears the inventory).
inline std::function<void(const std::string& item, int count)> gCreativeGive;
// (#1219) Joined: set a gem in the copy of `item` whose record is `data` (the server checks and answers with inventory deltas).
inline std::function<void(const std::string& item, const std::string& data, const std::string& gem)> gSetGemRequest;
void GameUI_OpenDatabase(const std::string& itemId); // (#826) the database pop-up, at an item's page ("" where it was)
bool GameUI_DatabaseOpen();
void GameUI_Draw(Scene& world);  // inside rlImGuiBegin()/rlImGuiEnd()
void GameUI_DrawHudArrange(); // (#575) the Arrange HUD overlay: outlines, drag handling and the Done button (call after every HUD widget)
void GameUI_DrawHUD(Scene& world); // plain raylib 2D HUD (status, toasts)
Rectangle ToastReserveRectFor(float W, float H, float ax, float ay, int fs, float textW); // (#6513) pure: one line at the anchor, width max(half the screen, textW), centred
Rectangle GameUI_ToastReserveRect(); // (#6513) the toast's place, reserved even when no toast is up; zero when toasts are off
void GameUI_Toast(const char* text);
bool GameUI_ToastReady(); // (#3780) toasts are on and none is up: one shown now is neither dropped nor replaces another
void GameUI_TestExpireToast(); // (#3780) tests: the toast that is up has run out
void GameUI_InitPickupFeed(); // #208: "+N item" lines in the bottom right for everything that enters the inventory
void GameUI_InstallKeyHints(); // (#827) the key hints line (the terrain tool's hook): bindings, size, fade
void GameUI_TestHover(int cell); // (#1449) scenarios: show that inventory cell as hovered (its tooltip); -1 = off
void GameUI_TestSkillsScroll(float y);  // (#167 scenarios) scroll the Skills tree to y px (1e9 = the end); < 0 = leave it
void GameUI_TestHoverArmour(int slot); // (#1220) scenarios: show that armour slot (0 head..3 feet) as hovered (its tooltip); -1 = off
int GameUI_TestToastCount(); // (#4024) tests: GameUI_Toast calls since process start
const std::string& GameUI_TestLastToast(); // (#3780) tests: the text of the last toast shown
struct InvSlot;
InvSlot GameUI_TestClickHolding(const InvSlot& held, int cell); // (#1219 tests) a left click on an inventory cell holding that stack; the cursor after
bool GameUI_TestCursorStack();  // --test-inv-cursor (#192): pick up, put down, halves, ones, merge, swap, quick-move, return
bool GameUI_TestContainerCursor(Scene& world, uint64_t body, uint32_t plot, int part, int partType); // --test-container-cursor (#192)
// A machine's or chest's screen (RMB on it): its slots in the inventory window's right column.
// Clicking an inventory cell puts that stack in; clicking one of its slots takes it out.
void GameUI_OpenContainer(uint64_t body, uint32_t plot, int part, int partType);
bool GameUI_ContainerOpen();
void GameUI_CloseContainer();
// (#1695) The tube filter window of tube run `run` (RMB on a laid tube with the tube tool): 16 item slots and an item picker.
void GameUI_OpenTubeFilter(uint64_t body, uint32_t plot, int run);
bool GameUI_TubeFilterOpen();

#endif
