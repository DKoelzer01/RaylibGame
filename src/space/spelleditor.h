#ifndef SPELLEDITOR_H
#define SPELLEDITOR_H

// (#2598, the spell grammar #2578; spec build/spec-spell-phase1.md section 6.1) The spell editor's model, pure: no ImGui, no
// world. The Spells tab (spelltab.cpp) draws what this file decides: where a node's pins are, what the mouse is on, whether
// a wire may be made, what a delete takes with it, which wires close a loop, and the drafts kept per (item, book, slot).
// Positions and sizes are in grid cells (1 cell = 1 em); a node's position is its top left cell, 0..255.

#include "spellcompile.h"
#include "spellgraph.h"
#include "spelltokens.h"

#include <cstdint>
#include <string>
#include <utility>
#include <vector>

// ---- Pins ----
enum class PinKind : int8_t { None = -1, Flow, Deliver, Event };
PinKind SpellEditor_OutKind(const SpellToken& t, int pin);   // None: the token has no such output pin (spec 2.2)
PinKind SpellEditor_InKind(const SpellToken& t);             // None: the root
int SpellEditor_OutPins(const SpellToken& t);                // root 8, multi `outs`, carrier 2 (deliver, event), an if 2, echo and effects 0
inline bool SpellEditor_OneWire(PinKind k) { return k == PinKind::Flow; }   // a Flow output holds one wire; Deliver and Event any number

// ---- Geometry (cells) ----
constexpr float kEditorNodeW = 9.0f, kEditorNodeH = 3.0f;    // a node; taller when its pins need it (the root: 8 pins)
constexpr float kEditorPinStep = 1.25f;                      // between output pins
constexpr float kEditorPinHit = 0.6f;                        // a pin's hit radius
constexpr float kEditorWireHit = 0.4f;                       // a click this near a wire selects it
constexpr int kEditorWireSamples = 16;
float SpellEditor_NodeHeight(const SpellToken& t);           // max(3, ceil(pins x 1.25)): hit circles never overlap
void SpellEditor_InPin(const SpellGraph& g, int node, float& x, float& y);            // the middle of the left edge
void SpellEditor_OutPin(const SpellGraph& g, int node, int pin, float& x, float& y);  // stacked on the right edge
// A wire's cubic bezier (4 points, x then y), from its output pin to the target's input pin; handles per SpellStyle::kWireTangent.
void SpellEditor_WireCurve(const SpellGraph& g, int wire, float pts[8]);
void SpellEditor_Curve(float x0, float y0, float x1, float y1, float pts[8]);
void SpellEditor_CurvePoint(const float pts[8], float t, float& x, float& y);

struct EditorHit {
    enum Kind { None, Node, InPin, OutPin, Wire } kind = None;
    int node = -1, pin = -1, wire = -1;
};
// What a point is on: pins first (the topmost node's), then nodes (the last drawn wins), then wires.
EditorHit SpellEditor_HitTest(const SpellGraph& g, float x, float y);

// ---- Edits (each returns true when the graph changed) ----
int SpellEditor_Snap(float cells);                           // the nearest cell, clamped to 0..255
bool SpellEditor_MoveNode(SpellGraph& g, int node, float x, float y);
// A new node of `token` with its default parameter, its centre at (x, y). The index, or -1: the root, an unknown token, 32 nodes.
int SpellEditor_AddNode(SpellGraph& g, int token, float x, float y);
bool SpellEditor_DeleteNode(SpellGraph& g, int node);        // with its wires; the root (node 0) cannot be deleted
bool SpellEditor_DeleteWire(SpellGraph& g, int wire);
// (#2917) Deletes the nodes with their wires (the root stays); returns how many were deleted.
int SpellEditor_DeleteNodes(SpellGraph& g, const std::vector<int>& nodes);
// (#2917) Moves the nodes together by (dx, dy) cells, rounded to whole cells; the step is cut so none leaves 0..255. True when any moved.
bool SpellEditor_MoveNodes(SpellGraph& g, const std::vector<int>& nodes, float dx, float dy);
// (#2917) Box select: every node whose rectangle overlaps the box (corners in any order, cells), in index order; the root too.
std::vector<int> SpellEditor_NodesInRect(const SpellGraph& g, float x0, float y0, float x1, float y1);
// (#2917) Keyboard navigation: the node nearest `from` in the direction (dx, dy) (one of them +-1, the other 0): among the
// positioned nodes (x >= 0) other than `from` that lie ahead (along > 0) and within 45 degrees (|side| <= along),
// the lowest along + 2 * |side| (cells, top-left corners); ties: the lower index. from out of range: the root (0) if any. -1: none.
int SpellEditor_NeighbourNode(const SpellGraph& g, int from, int dx, int dy);
enum class WireCheck : uint8_t { Ok, NoPin, SameNode, WrongType, Duplicate, Full };
WireCheck SpellEditor_CanWire(const SpellGraph& g, int from, int pin, int to);   // Full: 64 wires and nothing to replace
// Makes the wire; on a one-wire pin it replaces the old one. False (nothing changed) unless CanWire says Ok.
bool SpellEditor_Connect(SpellGraph& g, int from, int pin, int to);
bool SpellEditor_SetParam(SpellGraph& g, int node, int value);   // clamped to the token's range
// Nodes without a position (x < 0) get one: the root at (1, 4), the others in columns by their distance from the root.
void SpellEditor_Layout(SpellGraph& g);
// (#3698) Ready-made spells the editor can load into a draft; all fit a wand. The first needs no tome page.
struct SpellTemplate { const char* name; const char* program; };
const std::vector<SpellTemplate>& SpellEditor_Templates();
// A slot's program as a graph to edit: parsed and laid out; "" or unreadable text: the root alone.
SpellGraph SpellEditor_FromProgram(const std::string& program);
// What Inscribe sends: the canonical text; "" for the root alone (an empty slot).
std::string SpellEditor_ProgramText(const SpellGraph& g);
// Copy the steps of source (its nodes 1..) onto dest's root, on dest's free Cast pins; dest unchanged on refusal.
bool SpellEditor_InsertGraph(SpellGraph& dest, const SpellGraph& source, std::string* why = nullptr);
// Per wire: is it part of a loop (drawn red)? A graph may hold one while it is edited; it cannot be inscribed.
std::vector<bool> SpellEditor_CycleWires(const SpellGraph& g);

// ---- The check after every change ----
struct EditorCheck {
    bool ok = false;                     // compiles: Inscribe may be offered
    SpellPlan plan;                      // when ok
    std::vector<SpellIssue> issues;      // errors first, then warnings
    std::vector<int> nodeIssue, wireIssue;   // per node / wire: the index of its first error in `issues`, -1 none
    std::vector<bool> unreachable;       // per node: dimmed
    std::vector<bool> cycleWire;         // per wire
};
EditorCheck SpellEditor_Check(const SpellGraph& g, const FocusType& focus, const std::vector<bool>* unlocked, int poolMaxTenths = 1000);

// ---- Texts (the left column, the bottom strip, the HUD) ----
// "Touch Burn": the first carrier fired by the step and its first effect; "" for a bad step.
std::string SpellEditor_AutoName(const SpellPlan& p, int step);
bool SpellEditor_StepTokens(const SpellPlan& p, int step, int& carrier, int& effect);   // the tokens AutoName names (-1: none)
int SpellEditor_MissRefundTenths(const SpellPlan& p, int step);   // what comes back when no trigger of the step ever fires
// "Step 1: 31.6 mana (14.8 back on a miss), 2 casts, wind-up 0.49 s, strain 0, burden 0"; costFactor: Burden_CostFactor.
std::string SpellEditor_StepLine(const SpellPlan& p, int step, float costFactor = 1.0f);
// (#3694) The step's expanded cast for the bottom pane: one row per plan node the cast fires (depth 0), then each kept
// trigger (depth + 1) and the trigger's children (depth + 2) - the same nodes and words as SpellPlan_Describe.
struct CastRow { int depth; std::string text; int graphNode; };   // graphNode: the graph node a click centres on; -1: a trigger row
std::vector<CastRow> SpellEditor_CastTree(const SpellPlan& p, int step);
// "Parts 5/10, casts 2/12, depth 1/2, delay 0.35 s, wait 1.2 s" (the longer of delay and recharge, #3695); plan nullptr (errors): casts and depth show "-".
// delayScale, rechargeScale: the copy's focus affixes (#3675), rounded as the cast rounds them.
std::string SpellEditor_BudgetLine(const SpellGraph& g, const SpellPlan* plan, const FocusType& focus, float delayScale = 1.0f, float rechargeScale = 1.0f);
// The HUD line beside the mana bar: "2 Touch Burn" (slot shown from 1), the tokens for its icons, the pips.
struct SpellHudLine { std::string text; int carrier = -1, effect = -1; int steps = 0, next = 0; };
SpellHudLine SpellEditor_HudLine(int slot, const SpellPlan* plan, int deckPos);

// ---- Drafts: one per (item, book, slot), kept while the game runs and that copy is in the inventory ----
struct SpellDraft {
    SpellGraph graph;
    std::string inscribed;               // the slot's text when the draft was last matched against the book
    std::string baseText;                // SpellEditor_ProgramText of that text as the editor opens it
    std::vector<std::string> undo, redo; // canonical texts (SpellEditor_ProgramText), oldest first; undo = states before the current one
};
// The draft of that slot, made from `inscribed` (the book's text now) on first use. When the book's text changed since
// (an inscription landed, the server sent the slot) a draft without changes follows it; one with changes is kept.
SpellDraft& SpellEditor_Draft(const std::string& item, uint32_t book, int slot, const std::string& inscribed);
bool SpellEditor_HasDraft(const std::string& item, uint32_t book, int slot);
bool SpellEditor_Dirty(const SpellDraft& d);                 // differs from what is inscribed
constexpr int kEditorUndoMax = 50;
// Insert a program's steps into a draft; one undo entry on success, nothing on refusal.
bool SpellEditor_Insert(SpellDraft& d, const std::string& program, std::string* why = nullptr);
void SpellEditor_Snapshot(SpellDraft& d);
bool SpellEditor_Undo(SpellDraft& d);
bool SpellEditor_Redo(SpellDraft& d);
void SpellEditor_Revert(SpellDraft& d);
// Drops the drafts of copies that left: `held` lists the (item, book) focus copies in the inventory (book 0: a plain one).
// Returns how many dropped drafts had changes (the caller toasts "Unsaved spell changes dropped.").
int SpellEditor_DropMissing(const std::vector<std::pair<std::string, uint32_t>>& held);
// A plain copy became an inscribed one (its first inscription): its drafts move to the new book.
void SpellEditor_Rekey(const std::string& item, uint32_t fromBook, uint32_t toBook);
void SpellEditor_ClearDrafts();
int SpellEditor_DraftCount();

#endif
