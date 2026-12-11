#ifndef SPELLTAB_H
#define SPELLTAB_H

// (#2598, the spell grammar #2578; spec build/spec-spell-phase1.md section 6.1) The Spells tab of the game window: the
// node-graph editor of a focus's spells. Left: the focus copies carried, their slots, Inscribe / Revert / Clear slot and the
// focus's budgets. Centre: the canvas. Right: the palette. Bottom: what each step costs and does, and the issues. The rules
// (pins, wires, hit-testing, drafts) are spelleditor.h's; this file draws them (the look: spellstyle.h, spellicons.h) and
// turns the mouse into its calls. Edits go to a local draft; only Inscribe and Clear slot reach the host: a direct
// SpellHost_ApplyEdit offline and on a host, a FocusEdit message on a joined client (#2595).

#include <cstdint>
#include <string>
#include <vector>

struct SpellGraph;

bool SpellTab_Shown();   // the tab is in the window: magic is on
void SpellTab_Draw();    // inside the game window's screen (ImGui)

// Tests and scenarios: the tab's state without the mouse.
int SpellTab_TestFrames();                                               // frames the tab has drawn
bool SpellTab_TestSelect(const std::string& item, uint32_t book, int slot);   // the copy and slot edited; false: not a focus slot
void SpellTab_TestSelection(std::string& item, uint32_t& book, int& slot);    // what is selected now ("" none)
SpellGraph* SpellTab_TestGraph();                                        // the selected slot's draft (nullptr: nothing selected)
bool SpellTab_TestCanInscribe();                                         // the Inscribe button is enabled
bool SpellTab_TestInscribe();                                            // the Inscribe button's action; false: disabled or refused
bool SpellTab_TestClearSlot();                                           // the Clear slot button's action
int SpellTab_TestNodesDrawn();                                           // node cards drawn by the last frame
void SpellTab_TestCanvasEm(float& w, float& h); // the canvas's size in em, as the last frame drew it
void SpellTab_TestBox(float x0, float y0, float x1, float y1);
std::vector<int> SpellTab_TestSelectedNodes();
bool SpellTab_TestDeleteSelection();
bool SpellTab_TestUndo();
bool SpellTab_TestArrow(int dx, int dy, bool ctrl); // (#2917) an arrow key's action on the current draft; true when the graph changed
void SpellTab_TestWheel(float wheel, bool shift, bool ctrl); // (#3032) a wheel notch over the canvas's centre (+ zooms in / pans left or up)
void SpellTab_TestView(float& zoom, float& panX, float& panY); // (#3032) the canvas's zoom and its top left in cells

#endif
