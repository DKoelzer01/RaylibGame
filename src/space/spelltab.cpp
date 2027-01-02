#include "spelltab.h"

#include "burden.h"
#include "envflag.h"
#include "foci.h"
#include "focusbooks.h"
#include "gameui.h"
#include "gear.h"
#include "hotbar.h"
#include "inventory.h"
#include "magic.h"
#include "menus.h"
#include "net.h"
#include "netclient.h"
#include "playerrecord.h"
#include "playersession.h"
#include "researchtab.h"
#include "simclock.h"
#include "spelleditor.h"
#include "spellhost.h"
#include "spellicons.h"
#include "spelllibrary.h"
#include "spellplans.h"
#include "spellstyle.h"
#include "teamstore.h"
#include "tome.h"

#include "imgui.h"
#include <raylib.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace {
namespace S = SpellStyle;

struct Copy { std::string item; uint32_t book = 0; int type = -1; bool held = false; };

// What is edited: a focus copy (item + book; book 0 a plain one) and one of its slots.
bool haveSel = false;
std::string selItem;
uint32_t selBook = 0;
int selSlot = 0;
// The canvas: its top left in cells, the selection, the drag under way.
float panX = 0.0f, panY = 0.0f, canvasW = 30.0f, canvasH = 16.0f;
// (#3032) The canvas zoom: a cell is zoom x the font size (canvasBase, px, the unzoomed size from the last frame). It opens
// at 80% so the nodes sit nearer the size of the window's other text (GUESS).
constexpr float kZoomDefault = 0.8f, kZoomMin = 0.4f, kZoomMax = 1.6f, kZoomStep = 1.15f, kWheelPan = 3.0f; // zoom per wheel notch; cells per notch
float zoom = kZoomDefault, canvasBase = 16.0f;
bool dragSnapped = false, paramSnapped = false; // (#2917) one undo step per drag / per number-field drag, not one per frame
int selNode = -1, selWire = -1;
std::vector<int> selNodes; // (#2917) box selection: node indices; 2+ of them move and delete as a group
enum class Drag { None, Node, Wire, Box, Group } drag = Drag::None;
int dragNode = -1, wireFrom = -1, wirePin = -1;
float dragDX = 0.0f, dragDY = 0.0f;
float boxX0 = 0.0f, boxY0 = 0.0f, grabX = 0.0f, grabY = 0.0f;
bool rightDown = false, rightDragged = false, midDown = false;
float popupX = 0.0f, popupY = 0.0f;
// A joined client's inscription waits for the server's FocusSlot (the acknowledgement, #2595).
struct Pending { bool on = false; std::string item; uint32_t book = 0; int slot = 0; int msgs0 = 0; double until = 0.0; bool clear = false; } pending;
int frames = 0, nodesDrawn = 0;
// (#2920) The right column's tabs: parts, the player's own kept spells (scope 0), the team spellbook (scope 1).
char keepName[kSpellEntryNameMax + 1] = "";
int paneWanted = -1;     // a tab to switch to at the next draw (tests), -1 none
int libraryRows = 0;     // kept spells listed by the last frame

bool AllTokens() { return EnvFlag("RAYLIBGAME_MAGIC_ALL"); }   // as the host's check (hostserver.cpp, spellhost.cpp)
ImU32 Alpha(ImU32 c, float a) { return (c & 0x00FFFFFFu) | ((ImU32)(((c >> 24) & 255) * a) << 24); }
ImU32 WireColour(PinKind k) { return k == PinKind::Deliver ? S::kDeliver : k == PinKind::Event ? S::kEvent : S::kFlow; }
const char* PinIcon(PinKind k) { return k == PinKind::Deliver ? "pin:deliver" : k == PinKind::Event ? "pin:event" : "pin:flow"; }
bool InSel(int i) { return std::find(selNodes.begin(), selNodes.end(), i) != selNodes.end(); }

void Icon(ImDrawList* dl, const std::string& key, ImVec2 centre, float size, ImU32 tint) {
    std::string key2 = key;
    if (!SpellIcons_Has(key2)) {
        int t = SpellTokens_Find(key2);
        if (t >= 0 && SpellTokens_All()[t].cls != TokenClass::Root) {
            key2 = std::string("class:") + S::kClassLetters[(int)SpellTokens_All()[t].cls];
        }
    }
    float uv0[2], uv1[2];
    SpellIcons_UV(key2, uv0, uv1);
    dl->AddImage((ImTextureID)(intptr_t)SpellIcons_Texture().id, ImVec2(centre.x - size * 0.5f, centre.y - size * 0.5f),
                 ImVec2(centre.x + size * 0.5f, centre.y + size * 0.5f), ImVec2(uv0[0], uv0[1]), ImVec2(uv1[0], uv1[1]), tint);
}

// A pin's outline by wire type: Flow a circle, Deliver a square, Event a triangle (apex up).
void PinShape(ImDrawList* dl, PinKind k, ImVec2 c, float r, ImU32 fill, ImU32 edge) {
    if (k == PinKind::Deliver) {
        dl->AddRectFilled(ImVec2(c.x - r, c.y - r), ImVec2(c.x + r, c.y + r), fill, 1.5f);
        dl->AddRect(ImVec2(c.x - r, c.y - r), ImVec2(c.x + r, c.y + r), edge, 1.5f, 0, S::kPinEdgePx);
    } else if (k == PinKind::Event) {
        const ImVec2 a(c.x - 1.15f * r, c.y + 0.9f * r), b(c.x + 1.15f * r, c.y + 0.9f * r), t(c.x, c.y - 1.25f * r);
        dl->AddTriangleFilled(a, b, t, fill);
        dl->AddTriangle(a, b, t, edge, S::kPinEdgePx);
    } else {
        dl->AddCircleFilled(c, r, fill);
        dl->AddCircle(c, r, edge, 0, S::kPinEdgePx);
    }
}

// The focus copies in the inventory: each inscribed copy, and one entry for the plain copies of a focus type.
std::vector<Copy> Copies() {
    std::vector<Copy> out;
    PlayerSession& ses = LocalSession();
    const std::vector<InvSlot>& grid = ses.inventory.grid();
    const int heldCell = Inventory::kGrid + ses.hotbar.selected;
    for (int cell = 0; cell < (int)grid.size(); ++cell) {
        const InvSlot& s = grid[cell];
        if (s.empty()) continue;
        const int type = Foci_Find(s.id);
        if (type < 0) continue;
        const uint32_t book = Focus_BookId(s.data);
        auto it = std::find_if(out.begin(), out.end(), [&](const Copy& c) { return c.item == s.id && c.book == book; });
        if (it == out.end()) { Copy c; c.item = s.id; c.book = book; c.type = type; out.push_back(c); it = out.end() - 1; }
        if (cell == heldCell) it->held = true;
    }
    return out;
}

std::string CopyLabel(const Copy& c) {
    const FocusType& ft = Foci_Types()[c.type];
    return c.book ? ft.name + " #" + Focus_Record(c.book).substr(2) : ft.name + " (plain)";
}

const FocusType* SelFocus() {
    if (!haveSel) return nullptr;
    const int type = Foci_Find(selItem);
    return type < 0 ? nullptr : &Foci_Types()[type];
}

SpellDraft* CurrentDraft() {
    const FocusType* ft = SelFocus();
    if (!ft || ft->slots <= 0) return nullptr;
    selSlot = std::clamp(selSlot, 0, ft->slots - 1);
    return &SpellEditor_Draft(selItem, selBook, selSlot, Focus_Program(*ft, selBook, selSlot));
}

void Select(const std::string& item, uint32_t book, int slot) {
    if (!haveSel || item != selItem || book != selBook || slot != selSlot) { selNode = selWire = -1; selNodes.clear(); drag = Drag::None; }
    haveSel = true; selItem = item; selBook = book; selSlot = slot;
}

const TomeState& Team() { return Tome_Team(ResearchTab_Team()); }

EditorCheck CheckOf(const SpellDraft& d, const FocusType& ft) {
    const std::vector<bool> unlocked = SpellTokens_UnlockedMask(Team(), AllTokens());
    return SpellEditor_Check(d.graph, ft, &unlocked, (int)std::lround(LocalSession().magic.poolMax * 10.0f));
}

// Inscribe (`program` the draft's text) or Clear slot (""): a message on a joined client, else the host's rules directly.
bool SendEdit(const std::string& program) {
    if (!SelFocus()) return false;
    if (gNetRole == NetRole::Client) {
        if (!gNetClient || !NetClient_SendFocusEdit(*gNetClient, selItem, selBook, selSlot, program)) { GameUI_Toast("Inscribing failed: not connected."); return false; }
        pending.on = true; pending.item = selItem; pending.book = selBook; pending.slot = selSlot;
        pending.msgs0 = gNetClient->focusSlotMsgs; pending.until = GetTime() + 5.0; pending.clear = program.empty();
        return true;
    }
    PlayerSession& ses = LocalSession();
    const int heldCell = Inventory::kGrid + ses.hotbar.selected;
    const bool wasHeld = selBook == 0 && ses.inventory.grid()[heldCell].id == selItem && !ses.inventory.grid()[heldCell].hasData();
    float fill = 0.0f;
    const bool winding = SpellHost_Winding(kSpellLocalCaster, SimTick(), fill);
    const SpellEditResult r = SpellHost_ApplyEdit(ses.inventory, selItem, selBook, selSlot, program, Team(), AllTokens(), winding);
    if (!r.ok) { GameUI_Toast(TextFormat("Inscribing failed: %s", r.error.c_str())); return false; }
    if (r.converted) {
        // The plain copy became an inscribed one in another cell: back into the hand it was in, and its drafts follow it.
        const int cell = Focus_FindCell(ses.inventory, selItem, r.book);
        if (wasHeld && cell >= 0 && cell != heldCell && ses.inventory.grid()[heldCell].empty()) ses.inventory.swapSlots(cell, heldCell);
        SpellEditor_Rekey(selItem, 0, r.book);
        selBook = r.book;
    }
    if (!program.empty()) QuestBook_Count("spell_inscribe");
    GameUI_Toast(program.empty() ? "Slot cleared." : "Inscribed.");
    return true;
}

void PollPending() {
    if (!pending.on) return;
    if (gNetClient && gNetClient->focusSlotMsgs > pending.msgs0) {
        const uint32_t book = gNetClient->lastFocusSlot.book;
        const bool mine = pending.book ? book == pending.book : Focus_FindCell(LocalSession().inventory, pending.item, book) >= 0;
        if (mine) {
            if (pending.book == 0) {
                SpellEditor_Rekey(pending.item, 0, book);
                if (haveSel && selItem == pending.item && selBook == 0) selBook = book;
            }
            if (!pending.clear) QuestBook_Count("spell_inscribe");
            GameUI_Toast(pending.clear ? "Slot cleared." : "Inscribed.");
            pending.on = false;
            return;
        }
    }
    if (GetTime() > pending.until) pending.on = false;   // (a refusal is the server's chat line)
}

bool CanInscribe(const SpellDraft& d, const EditorCheck& chk) { return chk.ok && SpellEditor_Dirty(d) && !pending.on; }

// (#3698) The named one-line issue: "(x) NoEffect: Touch carries no effect."; "(!)" for a warning; the name alone when the text is empty.
std::string IssueLine(const SpellIssue& is) {
    std::string s = std::string(is.warning ? "(!) " : "(x) ") + SpellError_Name(is.code);
    if (!is.text.empty()) s += ": " + is.text;
    return s;
}

// ---- The palette (the right column, and the canvas's right-click popup): the token clicked, or -1 ----
int Palette(const std::vector<bool>& unlocked) {
    static const TokenClass kOrder[] = { TokenClass::Carrier, TokenClass::Effect, TokenClass::Modifier, TokenClass::Trigger, TokenClass::Multi, TokenClass::Control };
    static const char* kNames[] = { "Cast", "Carriers", "Effects", "Modifiers", "Triggers", "Multi", "Control" };
    const float em = ImGui::GetFontSize();
    const auto& all = SpellTokens_All();
    int clicked = -1;
    for (const TokenClass cls : kOrder) {
        if (!ImGui::CollapsingHeader(TextFormat("%s  %c", kNames[(int)cls], S::kClassLetters[(int)cls]), ImGuiTreeNodeFlags_DefaultOpen)) continue;
        for (int t = 0; t < (int)all.size(); ++t) {
            const SpellToken& tok = all[t];
            if (tok.cls != cls) continue;
            const bool open = t >= (int)unlocked.size() || unlocked[t];
            const float a = open ? 1.0f : S::kDimAlpha;
            const ImVec2 p = ImGui::GetCursorScreenPos(), size(std::max(6.0f * em, ImGui::GetContentRegionAvail().x), 1.6f * em);
            ImGui::PushID(t);
            const bool press = ImGui::InvisibleButton("tok", size);
            ImGui::PopID();
            ImDrawList* dl = ImGui::GetWindowDrawList();
            const ImVec2 q(p.x + size.x, p.y + size.y);
            dl->AddRectFilled(p, q, Alpha(S::kParch, a), S::kNodeRounding * em);
            if (open && ImGui::IsItemHovered()) dl->AddRect(p, q, S::kSelected, S::kNodeRounding * em);
            Icon(dl, tok.id, ImVec2(p.x + 0.25f * em + S::kTokenIcon * em * 0.5f, p.y + size.y * 0.5f), S::kTokenIcon * em, Alpha(S::kInk, a));
            dl->AddText(ImVec2(p.x + (0.6f + S::kTokenIcon) * em, p.y + (size.y - em) * 0.5f), Alpha(S::kInk, a), tok.name.c_str());
            if (!open) {
                Icon(dl, "lock", ImVec2(q.x - 0.8f * em, p.y + size.y * 0.5f), 0.9f * em, S::kInk);
                if (ImGui::IsItemHovered()) {
                    const TomePage* page = Tome_PageFor("spell:" + tok.id);
                    ImGui::SetTooltip("%s is not in your tome yet.\nTome page: %s", tok.name.c_str(), page ? page->name.c_str() : "none");
                }
            } else {
                if (ImGui::IsItemHovered() && tok.cost > 0) ImGui::SetTooltip("%s: %.1f mana", tok.name.c_str(), tok.cost / 10.0f);
                if (press) clicked = t;
            }
        }
    }
    return clicked;
}

// A new node at (x, y), moved down and right while it would sit exactly on another.
bool AddAt(SpellGraph& g, int token, float x, float y) {
    const int n = SpellEditor_AddNode(g, token, x, y);
    if (n < 0) { GameUI_Toast("A spell holds 32 parts at most."); return false; }
    for (int tries = 0; tries < 32; ++tries) {
        bool same = false;
        for (int j = 0; j < n; ++j) same = same || (g.nodes[j].x == g.nodes[n].x && g.nodes[j].y == g.nodes[n].y);
        if (!same) break;
        SpellEditor_MoveNode(g, n, (float)g.nodes[n].x + 1.0f, (float)g.nodes[n].y + 1.0f);
    }
    selNode = n; selWire = -1;
    return true;
}

// ---- Kept spells (#2920) ----
// The list of a scope as this process has it (a joined client's mirrors of the server's); nullptr: a team list with no team.
const SpellLibrary* Library(int scope) {
    if (scope == 0) return &SpellLibrary_Personal(PlayerId_Local());
    const int team = gNetRole == NetRole::Client ? TeamStore_LocalTeam() : ResearchTab_Team();
    return team ? &SpellLibrary_Team(team) : nullptr;
}

const SpellEntry* FindKept(int scope, const std::string& name) {
    const SpellLibrary* lib = Library(scope);
    if (!lib) return nullptr;
    for (const SpellEntry& e : lib->entries) if (e.name == name) return &e;
    return nullptr;
}

// Keep (op 0) or remove (op 1): a message on a joined client (a refusal is the server's chat line), else the list directly.
bool LibraryEdit(int scope, int op, const std::string& name, const std::string& program) {
    if (gNetRole == NetRole::Client) {
        if (gNetClient && NetClient_SendSpellLibraryEdit(*gNetClient, scope, op, name, program)) return true;
        GameUI_Toast("Spell library: not connected.");
        return false;
    }
    if (!Library(scope)) return false;
    SpellLibrary& lib = scope ? SpellLibrary_Team(ResearchTab_Team()) : SpellLibrary_Personal(PlayerId_Local());
    const std::string error = op ? SpellLibrary_Remove(lib, name)
        : SpellLibrary_Put(lib, scope ? kSpellbookTeamMax : kSpellLibraryMax, name, program, settings.mpName[0] ? settings.mpName : "player");
    if (!error.empty()) GameUI_Toast(TextFormat("Spell library: %s", error.c_str()));
    return error.empty();
}

bool KeepDraft(const SpellDraft& d, int scope, const std::string& name) {
    const std::string program = SpellEditor_ProgramText(d.graph);
    const std::string clean = SpellLibrary_CleanName(name);
    return !program.empty() && !clean.empty() && LibraryEdit(scope, 0, clean, program);
}

// (#3698) Appends a kept spell's non-root nodes (and their wires) onto the draft, a copy: the source root's wires
// re-root onto the draft's root. Snapshot first so undo brings the draft back; on failure nothing changes.
bool SpellEditor_Insert(SpellDraft& d, const std::string& program, std::string* why) {
    const SpellGraph src = SpellEditor_FromProgram(program);
    if (src.nodes.size() <= 1) { if (why) *why = "This spell can't be read."; return false; }
    if ((int)d.graph.nodes.size() + (int)src.nodes.size() - 1 > kGraphMaxNodes) { if (why) *why = "Too many parts."; return false; }
    if ((int)d.graph.wires.size() + (int)src.wires.size() > kGraphMaxWires) { if (why) *why = "Too many wires."; return false; }
    SpellEditor_Snapshot(d);
    int dy = 0;
    for (const GraphNode& n : d.graph.nodes) if (n.y >= 0) dy = std::max(dy, n.y + 4);
    const int off = (int)d.graph.nodes.size();
    for (size_t i = 1; i < src.nodes.size(); ++i) {
        GraphNode n = src.nodes[i];
        if (n.y >= 0) n.y = std::min(kGraphMaxCell, n.y + dy);
        d.graph.nodes.push_back(n);
    }
    for (const GraphWire& w : src.wires) {
        if (w.to <= 0 || w.to >= (int)src.nodes.size()) continue;
        GraphWire nw; nw.pin = w.pin; nw.to = off + w.to; nw.from = w.from == 0 ? 0 : off + w.from;
        if (nw.from < 0 || nw.from >= (int)d.graph.nodes.size()) continue;
        bool dup = false;
        for (const GraphWire& e : d.graph.wires) if (e.from == nw.from && e.pin == nw.pin && e.to == nw.to) dup = true;
        if (!dup) d.graph.wires.push_back(nw);
    }
    return true;
}

// A kept spell replaces the draft (undo brings it back); what is inscribed changes only on Inscribe.
bool LoadKept(SpellDraft& d, int scope, const std::string& name) {
    const SpellEntry* e = FindKept(scope, name);
    if (!e) return false;
    SpellGraph g = SpellEditor_FromProgram(e->program);
    if (g.nodes.size() <= 1) { GameUI_Toast("This spell can't be read."); return false; }
    SpellEditor_Snapshot(d);
    d.graph = g;
    selNode = selWire = -1; selNodes.clear(); drag = Drag::None;
    return true;
}

// (#3698) A kept spell is appended to the draft as a copy, like the core insert; the draft itself stays.
bool InsertKept(SpellDraft& d, int scope, const std::string& name) {
    const SpellEntry* e = FindKept(scope, name);
    if (!e) { GameUI_Toast("This spell can't be read."); return false; }
    std::string why;
    if (!SpellEditor_Insert(d, e->program, &why)) { GameUI_Toast(why.empty() ? "This spell can't be read." : why.c_str()); return false; }
    selNode = selWire = -1; selNodes.clear(); drag = Drag::None;
    return true;
}

// One tab's body: keep the draft under a name; the list, where a click loads and x removes. True: the draft was replaced.
bool LibraryPane(SpellDraft& d, int scope) {
    const SpellLibrary* lib = Library(scope);
    if (!lib) { ImGui::TextWrapped("No team yet."); return false; }
    const float em = ImGui::GetFontSize();
    ImGui::SetNextItemWidth(-1.0f);
    ImGui::InputTextWithHint("##keepname", "a name", keepName, sizeof(keepName));
    const std::string cleanName = SpellLibrary_CleanName(keepName);
    const bool replaces = !cleanName.empty() && FindKept(scope, cleanName) != nullptr;
    ImGui::BeginDisabled(cleanName.empty() || SpellEditor_ProgramText(d.graph).empty());
    if (ImGui::Button(replaces ? "Replace" : "Keep draft", ImVec2(-1.0f, 0.0f))) KeepDraft(d, scope, keepName);
    ImGui::EndDisabled();
    ImGui::TextDisabled("%d of %d", (int)lib->entries.size(), scope ? kSpellbookTeamMax : kSpellLibraryMax);
    std::string load, remove, insert; // (applied after the loop: all may change the list)
    for (int i = 0; i < (int)lib->entries.size(); ++i) {
        const SpellEntry& e = lib->entries[i];
        ImGui::PushID(i);
        const ImVec2 p = ImGui::GetCursorScreenPos(), size(std::max(4.0f * em, ImGui::GetContentRegionAvail().x - 1.8f * em), 2.0f * ImGui::GetTextLineHeight());
        if (ImGui::Selectable("##load", false, 0, size)) load = e.name;
        if (ImGui::IsItemHovered()) ImGui::SetTooltip("%s\nby %s\nClick: load into the draft.", e.name.c_str(), e.author.c_str());
        ImDrawList* dl = ImGui::GetWindowDrawList(); // (drawn, not a label: a name may hold "##")
        dl->PushClipRect(p, ImVec2(p.x + size.x, p.y + size.y), true);
        dl->AddText(p, ImGui::GetColorU32(ImGuiCol_Text), e.name.c_str());
        dl->AddText(ImVec2(p.x + em, p.y + ImGui::GetTextLineHeight()), ImGui::GetColorU32(ImGuiCol_TextDisabled), e.author.c_str());
        dl->PopClipRect();
        ImGui::SameLine();
        if (ImGui::Button("+", ImVec2(1.4f * em, 0.0f))) insert = e.name;
        if (ImGui::IsItemHovered()) ImGui::SetTooltip("Insert into the draft (a copy)");
        ImGui::SameLine();
        if (ImGui::Button("x", ImVec2(1.4f * em, 0.0f))) remove = e.name;
        if (ImGui::IsItemHovered()) ImGui::SetTooltip("Remove");
        ImGui::PopID();
        ++libraryRows;
    }
    if (!remove.empty()) LibraryEdit(scope, 1, remove, "");
    bool changed = !load.empty() && LoadKept(d, scope, load);
    if (!insert.empty()) changed = InsertKept(d, scope, insert) || changed;
    return changed;
}

// ---- The canvas ----
void DrawWire(ImDrawList* dl, const float pts[8], ImVec2 o, float em, PinKind kind, ImU32 col, float width) {
    auto P = [&](int i, float dy) { return ImVec2(o.x + (pts[i * 2] - panX) * em, o.y + (pts[i * 2 + 1] - panY) * em + dy); };
    if (kind == PinKind::Deliver) {   // a double line
        const float half = S::kDeliverGap * em * 0.5f + width * 0.35f;
        dl->AddBezierCubic(P(0, -half), P(1, -half), P(2, -half), P(3, -half), col, width * 0.7f);
        dl->AddBezierCubic(P(0, half), P(1, half), P(2, half), P(3, half), col, width * 0.7f);
    } else if (kind == PinKind::Event) {   // dashed: every other segment
        const int segs = S::kEventDashes * 2;
        for (int s = 0; s < segs; s += 2) {
            float ax, ay, bx, by;
            SpellEditor_CurvePoint(pts, (float)s / segs, ax, ay);
            SpellEditor_CurvePoint(pts, (float)(s + 1) / segs, bx, by);
            dl->AddLine(ImVec2(o.x + (ax - panX) * em, o.y + (ay - panY) * em), ImVec2(o.x + (bx - panX) * em, o.y + (by - panY) * em), col, width);
        }
    } else dl->AddBezierCubic(P(0, 0), P(1, 0), P(2, 0), P(3, 0), col, width);
}

void Cross(ImDrawList* dl, ImVec2 c, float r, ImU32 col, float width) {
    dl->AddLine(ImVec2(c.x - r, c.y - r), ImVec2(c.x + r, c.y + r), col, width);
    dl->AddLine(ImVec2(c.x - r, c.y + r), ImVec2(c.x + r, c.y - r), col, width);
}

// (#2917) The Delete key's action: the box selection (2+ nodes; the root stays) or the single node/wire. True: something went.
bool DeleteSelection(SpellGraph& g, const std::vector<int>& nodes, int sel, int wire) {
    if (nodes.size() >= 2) return SpellEditor_DeleteNodes(g, nodes) > 0;
    return sel > 0 ? SpellEditor_DeleteNode(g, sel) : (wire >= 0 ? SpellEditor_DeleteWire(g, wire) : false);
}

// (#2917) A box release: 2+ nodes the box overlaps become the box selection; else the one node under it, if any.
void ApplyBox(SpellGraph& g, float x0, float y0, float x1, float y1, std::vector<int>& nodes, int& sel) {
    const std::vector<int> n = SpellEditor_NodesInRect(g, x0, y0, x1, y1);
    if (n.size() >= 2) { nodes = n; sel = -1; }
    else { nodes.clear(); sel = n.empty() ? -1 : n[0]; }
}

// (#2917) Pans just enough that the node is on the canvas, with a one-cell margin.
void KeepInView(const SpellGraph& g, int node) {
    if (node < 0 || node >= (int)g.nodes.size() || g.nodes[node].x < 0) return;
    const float x = (float)g.nodes[node].x, y = (float)g.nodes[node].y;
    if (x - 1.0f < panX) panX = x - 1.0f; else if (x + kEditorNodeW + 1.0f > panX + canvasW) panX = x + kEditorNodeW + 1.0f - canvasW;
    if (y - 1.0f < panY) panY = y - 1.0f; else if (y + kEditorNodeH + 1.0f > panY + canvasH) panY = y + kEditorNodeH + 1.0f - canvasH;
}
// (#2917) An arrow key: Ctrl nudges the selection one cell (one undo step); else the selection moves to the nearest node
// that way (nothing selected: the root) and stays in view. True when the graph changed.
bool ArrowKey(SpellDraft& d, int kx, int ky, bool ctrl) {
    SpellGraph& g = d.graph;
    if (ctrl) {
        std::vector<int> move = selNodes;
        if (move.empty() && selNode >= 0) move.push_back(selNode);
        const SpellGraph before = g;
        if (move.empty() || !SpellEditor_MoveNodes(g, move, (float)kx, (float)ky)) return false;
        const SpellGraph after = g; g = before; SpellEditor_Snapshot(d); g = after;
        return true;
    }
    const int next = SpellEditor_NeighbourNode(g, selNode, kx, ky);
    if (next >= 0) { selNodes.clear(); selNode = next; selWire = -1; KeepInView(g, next); }
    return false;
}
// (#3032, the user: zoom on the wheel, a modifier with the wheel pans) The wheel zooms about the cursor (the cell under it
// stays put); Shift+wheel or a sideways wheel pans left and right, Ctrl+wheel up and down. cx, cy: the cursor in px from the
// canvas's top left. Wheel up zooms in, or pans left / up.
void Wheel(float wheel, float wheelH, bool shift, bool ctrl, float cx, float cy) {
    const float side = wheelH + (shift ? wheel : 0.0f);
    if (side != 0.0f) panX -= side * kWheelPan;
    if (ctrl && wheel != 0.0f) panY -= wheel * kWheelPan;
    if (shift || ctrl || wheel == 0.0f) return;
    const float z = std::clamp(zoom * std::pow(kZoomStep, wheel), kZoomMin, kZoomMax);
    const float before = canvasBase * zoom, after = canvasBase * z; // px per cell
    panX += cx / before - cx / after;
    panY += cy / before - cy / after;
    zoom = z;
}

void Canvas(SpellDraft& d, const FocusType& ft, EditorCheck& chk, const std::vector<bool>& unlocked) {
    SpellGraph& g = d.graph;
    const SpellGraph before = g;
    auto snap = [&] { const SpellGraph after = g; g = before; SpellEditor_Snapshot(d); g = after; };
    ImGuiIO& io = ImGui::GetIO();
    const ImVec2 o = ImGui::GetCursorScreenPos(), size = ImGui::GetContentRegionAvail();
    const ImVec2 end(o.x + size.x, o.y + size.y);
    canvasBase = ImGui::GetFontSize();
    // (#3032) The wheel first, so this frame draws and hit-tests at the new zoom and pan.
    if ((io.MouseWheel != 0.0f || io.MouseWheelH != 0.0f) && ImGui::IsWindowHovered(ImGuiHoveredFlags_ChildWindows) && ImGui::IsMouseHoveringRect(o, end))
        Wheel(io.MouseWheel, io.MouseWheelH, io.KeyShift, io.KeyCtrl, io.MousePos.x - o.x, io.MousePos.y - o.y);
    const float em = canvasBase * zoom; // px per cell; the cards' text is drawn at this size too
    if (size.x < em || size.y < em) return;
    canvasW = size.x / em; canvasH = size.y / em;
    ImDrawList* dl = ImGui::GetWindowDrawList();
    dl->AddRectFilled(o, end, S::kCanvas);
    for (float x = o.x - std::fmod(panX, 1.0f) * em; x < end.x; x += em) if (x >= o.x) dl->AddLine(ImVec2(x, o.y), ImVec2(x, end.y), S::kGrid);
    for (float y = o.y - std::fmod(panY, 1.0f) * em; y < end.y; y += em) if (y >= o.y) dl->AddLine(ImVec2(o.x, y), ImVec2(end.x, y), S::kGrid);
    auto At = [&](float cx, float cy) { return ImVec2(o.x + (cx - panX) * em, o.y + (cy - panY) * em); };
    const float mx = (io.MousePos.x - o.x) / em + panX, my = (io.MousePos.y - o.y) / em + panY;

    // One button under everything takes the mouse (the game window is not dragged by the canvas); the parameter fields overlap it.
    ImGui::SetNextItemAllowOverlap();
    ImGui::InvisibleButton("canvas_bg", size, ImGuiButtonFlags_MouseButtonLeft | ImGuiButtonFlags_MouseButtonRight | ImGuiButtonFlags_MouseButtonMiddle);
    ImGui::SetItemKeyOwner(ImGuiKey_MouseWheelY); // (#3032) the wheel zooms the canvas, not scrolls the window under it
    ImGui::SetItemKeyOwner(ImGuiKey_MouseWheelX);
    const bool hovered = ImGui::IsItemHovered();
    const EditorHit hit = SpellEditor_HitTest(g, mx, my);
    bool changed = false;

    if (hovered && ImGui::IsMouseClicked(ImGuiMouseButton_Left)) {
        dragSnapped = false;
        if (selNodes.size() >= 2 && (hit.kind == EditorHit::Node || hit.kind == EditorHit::InPin) && InSel(hit.node)) {
            drag = Drag::Group; grabX = mx; grabY = my;
        } else {
            selNodes.clear();
            selNode = selWire = -1; drag = Drag::None;
            if (hit.kind == EditorHit::OutPin) { drag = Drag::Wire; wireFrom = hit.node; wirePin = hit.pin; }
            else if (hit.kind == EditorHit::Node || hit.kind == EditorHit::InPin) {
                selNode = hit.node; drag = Drag::Node; dragNode = hit.node;
                dragDX = mx - (float)g.nodes[hit.node].x; dragDY = my - (float)g.nodes[hit.node].y;
            } else if (hit.kind == EditorHit::Wire) selWire = hit.wire;
            else { drag = Drag::Box; boxX0 = mx; boxY0 = my; }
        }
    }
    if (drag == Drag::Node) {
        if (!ImGui::IsMouseDown(ImGuiMouseButton_Left) || dragNode >= (int)g.nodes.size()) drag = Drag::None;
        else { const bool moved = SpellEditor_MoveNode(g, dragNode, mx - dragDX, my - dragDY); if (moved && !dragSnapped) { snap(); dragSnapped = true; } changed = moved || changed; }
    }
    if (drag == Drag::Box && !ImGui::IsMouseDown(ImGuiMouseButton_Left)) { ApplyBox(g, boxX0, boxY0, mx, my, selNodes, selNode); drag = Drag::None; }
    if (drag == Drag::Group) { if (!ImGui::IsMouseDown(ImGuiMouseButton_Left)) drag = Drag::None; else { const int ax = g.nodes[selNodes[0]].x, ay = g.nodes[selNodes[0]].y; if (SpellEditor_MoveNodes(g, selNodes, mx - grabX, my - grabY)) { if (!dragSnapped) { snap(); dragSnapped = true; } grabX += g.nodes[selNodes[0]].x - ax; grabY += g.nodes[selNodes[0]].y - ay; changed = true; } } }
    // A wire being drawn: over a node it would not fit the band is red and the release does nothing.
    int wireTo = -1;
    WireCheck wireOk = WireCheck::NoPin;
    if (drag == Drag::Wire) {
        if (wireFrom >= (int)g.nodes.size()) drag = Drag::None;
        else {
            if ((hit.kind == EditorHit::InPin || hit.kind == EditorHit::Node) && hit.node != wireFrom) { wireTo = hit.node; wireOk = SpellEditor_CanWire(g, wireFrom, wirePin, wireTo); }
            if (!ImGui::IsMouseDown(ImGuiMouseButton_Left)) {
                if (wireTo >= 0 && wireOk == WireCheck::Ok) { const bool made = SpellEditor_Connect(g, wireFrom, wirePin, wireTo); if (made) snap(); changed = made || changed; }
                drag = Drag::None;
            }
        }
    }
    // Pan: the middle button, or the right one past 4 px; a right click that did not drag, on empty canvas, opens the palette.
    if (hovered && ImGui::IsMouseClicked(ImGuiMouseButton_Middle)) midDown = true;
    if (midDown) { if (ImGui::IsMouseDown(ImGuiMouseButton_Middle)) { panX -= io.MouseDelta.x / em; panY -= io.MouseDelta.y / em; } else midDown = false; }
    if (hovered && ImGui::IsMouseClicked(ImGuiMouseButton_Right)) { rightDown = true; rightDragged = false; }
    if (rightDown) {
        if (ImGui::IsMouseDragging(ImGuiMouseButton_Right, 4.0f)) { rightDragged = true; panX -= io.MouseDelta.x / em; panY -= io.MouseDelta.y / em; }
        if (!ImGui::IsMouseDown(ImGuiMouseButton_Right)) {
            if (!rightDragged && hit.kind == EditorHit::None) { popupX = mx; popupY = my; ImGui::OpenPopup("spell_palette_popup"); }
            rightDown = false;
        }
    }
    panX = std::clamp(panX, -40.0f, 270.0f); panY = std::clamp(panY, -40.0f, 270.0f);
    if (ImGui::BeginPopup("spell_palette_popup")) {
        const int t = Palette(unlocked);
        if (t >= 0) { const bool added = AddAt(g, t, popupX, popupY); if (added) snap(); changed = added || changed; ImGui::CloseCurrentPopup(); }
        ImGui::EndPopup();
    }
    // Delete: the selection (a node takes its wires, the root stays), unless a text field has the keyboard.
    if (ImGui::IsKeyPressed(ImGuiKey_Delete, false) && !io.WantTextInput) {
        const bool gone = DeleteSelection(g, selNodes, selNode, selWire); // (#2917) the box selection goes as a group
        if (gone) snap();
        changed = gone || changed;
        selNode = selWire = -1; selNodes.clear(); drag = Drag::None;
    }
    if (io.KeyCtrl && !io.WantTextInput) { const bool undoKey = ImGui::IsKeyPressed(ImGuiKey_Z, false) && !io.KeyShift; const bool redoKey = ImGui::IsKeyPressed(ImGuiKey_Y, false) || (ImGui::IsKeyPressed(ImGuiKey_Z, false) && io.KeyShift); if ((undoKey && SpellEditor_Undo(d)) || (redoKey && SpellEditor_Redo(d))) { selNode = selWire = -1; selNodes.clear(); drag = Drag::None; changed = true; } }
    // (#2917) Arrows walk the selection between nodes, Ctrl+arrows nudge it; not while a text field or a drag has the input.
    if (!io.WantTextInput && drag == Drag::None && ImGui::IsWindowFocused(ImGuiFocusedFlags_RootAndChildWindows)) {
        const int kx = ImGui::IsKeyPressed(ImGuiKey_RightArrow) ? 1 : ImGui::IsKeyPressed(ImGuiKey_LeftArrow) ? -1 : 0;
        const int ky = kx != 0 ? 0 : ImGui::IsKeyPressed(ImGuiKey_DownArrow) ? 1 : ImGui::IsKeyPressed(ImGuiKey_UpArrow) ? -1 : 0;
        if ((kx != 0 || ky != 0) && ArrowKey(d, kx, ky, io.KeyCtrl)) changed = true;
    }
    if (changed) chk = CheckOf(d, ft);
    if (selNode >= (int)g.nodes.size()) selNode = -1;
    if (selWire >= (int)g.wires.size()) selWire = -1;
    selNodes.erase(std::remove_if(selNodes.begin(), selNodes.end(), [&](int i) { return i >= (int)g.nodes.size(); }), selNodes.end()); // (#2917) stale indices after an undo

    dl->PushClipRect(o, end, true);
    const auto& all = SpellTokens_All();
    auto Tok = [&](int node) -> const SpellToken* { const int t = g.nodes[node].token; return t >= 0 && t < (int)all.size() ? &all[t] : nullptr; };
    const float wireW = std::max(1.0f, S::kWire * em);
    // Wires, under the nodes.
    std::vector<int> wiredIn(g.nodes.size(), 0);
    for (int w = 0; w < (int)g.wires.size(); ++w) {
        const GraphWire& wr = g.wires[w];
        if (wr.from < 0 || wr.from >= (int)g.nodes.size() || wr.to < 0 || wr.to >= (int)g.nodes.size() || !Tok(wr.from)) continue;
        ++wiredIn[wr.to];
        const PinKind kind = SpellEditor_OutKind(*Tok(wr.from), wr.pin);
        const bool bad = chk.cycleWire[w] || chk.wireIssue[w] >= 0;
        const bool over = hovered && drag == Drag::None && hit.kind == EditorHit::Wire && hit.wire == w;
        float pts[8];
        SpellEditor_WireCurve(g, w, pts);
        const float width = wireW * (bad || over || w == selWire ? 1.5f : 1.0f);
        if (w == selWire) DrawWire(dl, pts, o, em, PinKind::Flow, S::kSelected, width + 4.0f);   // the halo
        DrawWire(dl, pts, o, em, kind == PinKind::None ? PinKind::Flow : kind, bad ? S::kBadWire : WireColour(kind), width);
        if (bad) {
            float cx, cy;
            SpellEditor_CurvePoint(pts, 0.5f, cx, cy);
            Cross(dl, At(cx, cy), 0.3f * em, S::kBadWire, width);
            if (over) ImGui::SetTooltip("%s", chk.wireIssue[w] >= 0 ? chk.issues[chk.wireIssue[w]].text.c_str() : "These parts form a loop. Use Repeat or Echo to loop.");
        }
    }
    // Nodes: a parchment card with its class seal, the token's icon and name, a parameter field, its pins.
    nodesDrawn = 0;
    for (int i = 0; i < (int)g.nodes.size(); ++i) {
        const SpellToken* t = Tok(i);
        if (!t) continue;
        ++nodesDrawn;
        const GraphNode& nd = g.nodes[i];
        const float h = SpellEditor_NodeHeight(*t), a = chk.unreachable[i] ? S::kDimAlpha : 1.0f, round = S::kNodeRounding * em;
        const ImVec2 p = At((float)nd.x, (float)nd.y), q = At((float)nd.x + kEditorNodeW, (float)nd.y + h);
        const int issue = chk.nodeIssue[i];
        if (i == selNode || InSel(i)) dl->AddRect(ImVec2(p.x - 2.5f, p.y - 2.5f), ImVec2(q.x + 2.5f, q.y + 2.5f), S::kSelected, round + 2.0f, 0, 2.0f);
        dl->AddRectFilled(p, q, Alpha(S::kParch, a), round);
        dl->AddRectFilled(p, ImVec2(p.x + S::kSealW * em, q.y), Alpha(S::Wash(S::kClassColour[(int)t->cls]), a), round, ImDrawFlags_RoundCornersLeft);
        const bool tall = h > kEditorNodeH;
        Icon(dl, std::string("class:") + S::kClassLetters[(int)t->cls], ImVec2(p.x + (0.3f + S::kClassIcon * 0.5f) * em, p.y + ((tall ? 1.0f : 0.35f) + S::kClassIcon * 0.5f) * em), S::kClassIcon * em, Alpha(S::kInk, a));
        const char letter[2] = { S::kClassLetters[(int)t->cls], 0 };
        const float ls = std::max(8.0f, S::kLetterSize * em * 1.2f);
        const ImVec2 lsz = ImGui::GetFont()->CalcTextSizeA(ls, FLT_MAX, 0.0f, letter);
        dl->AddText(ImGui::GetFont(), ls, ImVec2(p.x + 1.4f * em - lsz.x, q.y - lsz.y - 0.1f * em), Alpha(S::kInk, a), letter);
        dl->AddRect(p, q, issue >= 0 ? S::kError : Alpha(S::kInkEdge, a), round, 0, issue >= 0 ? 2.0f : S::kCardEdgePx);
        const float midY = tall ? p.y + 1.5f * em : (p.y + q.y) * 0.5f;
        float nameX = p.x + 1.9f * em;
        if (!t->hasParam) { Icon(dl, t->id, ImVec2(nameX + S::kTokenIcon * em * 0.5f, midY), S::kTokenIcon * em, Alpha(S::kInk, a)); nameX = p.x + 3.4f * em; }
        dl->AddText(ImGui::GetFont(), em, ImVec2(nameX, midY - em * 0.5f), Alpha(S::kInk, a), t->name.c_str());
        if (issue >= 0) {   // the badge on the top right corner
            dl->AddCircleFilled(ImVec2(q.x, p.y), 0.55f * em, S::kError);
            Cross(dl, ImVec2(q.x, p.y), 0.22f * em, S::kSelected, 2.0f);
        }
        if (t->hasParam) {
            // The number: a drag field (no typing: Tab and the game's keys never meet a text field here; spike S6).
            ImGui::PushID(i);
            ImGui::PushStyleColor(ImGuiCol_FrameBg, S::kParchDim); ImGui::PushStyleColor(ImGuiCol_FrameBgHovered, S::kParchDim);
            ImGui::PushStyleColor(ImGuiCol_FrameBgActive, S::kParchDim); ImGui::PushStyleColor(ImGuiCol_Text, S::kInk);
            ImGui::PushStyleColor(ImGuiCol_Border, S::kInkEdge);
            ImGui::PushStyleVar(ImGuiStyleVar_FrameBorderSize, 1.0f);
            ImGui::PushStyleVar(ImGuiStyleVar_FramePadding, ImVec2(0.2f * em, 0.15f * em));
            ImGui::PushFont(nullptr, ImGui::GetStyle().FontSizeBase * zoom); // (#3032) the field's number at the canvas's zoom
            ImGui::SetCursorScreenPos(ImVec2(p.x + 5.3f * em, midY - 0.65f * em));
            ImGui::SetNextItemWidth(3.0f * em);
            int v = nd.param;
            char shown[24];
            if (t->cls == TokenClass::Trigger) snprintf(shown, sizeof(shown), "%d.%d s", v / 10, v % 10);   // tenths of a second
            else snprintf(shown, sizeof(shown), "%d", v);
            if (ImGui::DragInt("##param", &v, 0.05f, t->paramMin, t->paramMax, shown, ImGuiSliderFlags_AlwaysClamp | ImGuiSliderFlags_NoInput) && SpellEditor_SetParam(g, i, v)) { changed = true; if (!paramSnapped) { snap(); paramSnapped = true; } }
            if (ImGui::IsItemDeactivated()) paramSnapped = false;
            ImGui::PopFont();
            ImGui::PopStyleVar(2);
            ImGui::PopStyleColor(5);
            ImGui::PopID();
        }
        // Pins: the input on the left edge (filled when wired), the outputs on the right: a seal with the icon of what it leads to.
        const PinKind in = SpellEditor_InKind(*t);
        if (in != PinKind::None) {
            float x, y;
            SpellEditor_InPin(g, i, x, y);
            PinShape(dl, in, At(x, y), S::kInPin * em * 0.5f, wiredIn[i] ? Alpha(WireColour(in), a) : S::kCanvas, Alpha(WireColour(in), a));
        }
        for (int pin = 0; pin < SpellEditor_OutPins(*t); ++pin) {
            float x, y;
            SpellEditor_OutPin(g, i, pin, x, y);
            const PinKind kind = SpellEditor_OutKind(*t, pin);
            const ImVec2 c = At(x, y);
            PinShape(dl, kind, c, S::kOutPin * em * 0.5f, Alpha(S::kParch, a), Alpha(WireColour(kind), a));
            int target = -1;
            for (const GraphWire& wr : g.wires) if (wr.from == i && wr.pin == pin && wr.to >= 0 && wr.to < (int)g.nodes.size() && Tok(wr.to)) { target = wr.to; break; }
            Icon(dl, target >= 0 ? Tok(target)->id : std::string(PinIcon(kind)), ImVec2(c.x, c.y + (kind == PinKind::Event ? 0.1f * em : 0.0f)), S::kPinIcon * em, Alpha(S::kInk, a));
            if (t->cls == TokenClass::Root) {
                const char num[2] = { (char)('1' + pin), 0 };
                dl->AddText(ImGui::GetFont(), em, ImVec2(c.x - 0.75f * em - ImGui::GetFont()->CalcTextSizeA(em, FLT_MAX, 0.0f, num).x, c.y - em * 0.5f), S::kInkEdge, num);
            }
        }
        if (hovered && drag == Drag::None && hit.kind == EditorHit::Node && hit.node == i) {
            if (issue >= 0) ImGui::SetTooltip("%s", chk.issues[issue].text.c_str());
            else if (chk.unreachable[i]) ImGui::SetTooltip("Not connected to Cast.");
        }
    }
    if (drag == Drag::Box) { const ImVec2 a = At(std::min(boxX0, mx), std::min(boxY0, my)), b = At(std::max(boxX0, mx), std::max(boxY0, my)); dl->AddRectFilled(a, b, Alpha(S::kSelected, 0.12f)); dl->AddRect(a, b, S::kSelected, 0.0f, 0, 1.5f); }
    if (drag == Drag::Wire && wireFrom < (int)g.nodes.size() && Tok(wireFrom)) {   // the rubber band
        float x, y, pts[8];
        SpellEditor_OutPin(g, wireFrom, wirePin, x, y);
        SpellEditor_Curve(x, y, mx, my, pts);
        const bool bad = wireTo >= 0 && wireOk != WireCheck::Ok;
        const PinKind kind = SpellEditor_OutKind(*Tok(wireFrom), wirePin);
        DrawWire(dl, pts, o, em, kind, bad ? S::kBadWire : WireColour(kind), wireW * (bad ? 1.5f : 1.0f));
        if (bad) Cross(dl, At(mx, my), 0.4f * em, S::kBadWire, wireW * 1.5f);
    }
    dl->PopClipRect();
    if (changed) chk = CheckOf(d, ft);
}

void CentreOn(const SpellGraph& g, int node) {
    if (node < 0 || node >= (int)g.nodes.size()) return;
    panX = (float)g.nodes[node].x + kEditorNodeW * 0.5f - canvasW * 0.5f;
    panY = (float)g.nodes[node].y + kEditorNodeH * 0.5f - canvasH * 0.5f;
    selNode = node; selWire = -1;
}
}

bool SpellTab_Shown() { return Magic_Enabled(); }

void SpellTab_Draw() {
    ++frames;
    nodesDrawn = 0;
    libraryRows = 0;
    if (!SpellHost_EnsureTables()) { ImGui::TextDisabled("Spells are not available."); return; }
    if (Tome_Pages().empty()) Tome_Load();
    PollPending();
    const std::vector<Copy> copies = Copies();
    if (!pending.on) {   // (a first inscription swaps the plain copy for an inscribed one: its drafts wait for the answer)
        std::vector<std::pair<std::string, uint32_t>> held;
        for (const Copy& c : copies) held.emplace_back(c.item, c.book);
        if (SpellEditor_DropMissing(held) > 0) GameUI_Toast("Unsaved spell changes dropped.");
    }
    if (copies.empty()) { haveSel = false; ImGui::TextDisabled("Hold or carry a wand, staff or scepter."); return; }
    auto has = [&](const std::string& item, uint32_t book) { return std::any_of(copies.begin(), copies.end(), [&](const Copy& c) { return c.item == item && c.book == book; }); };
    if (!haveSel || !has(selItem, selBook)) {   // the held one, else the first
        const auto it = std::find_if(copies.begin(), copies.end(), [](const Copy& c) { return c.held; });
        const Copy& c = it != copies.end() ? *it : copies[0];
        Select(c.item, c.book, 0);
    }
    const FocusType& ft = *SelFocus();
    SpellDraft* draft = CurrentDraft();
    if (!draft) return;
    const std::vector<bool> unlocked = SpellTokens_UnlockedMask(Team(), AllTokens());
    EditorCheck chk = CheckOf(*draft, ft);

    const float em = ImGui::GetFontSize(), gap = ImGui::GetStyle().ItemSpacing.x;
    const ImVec2 avail = ImGui::GetContentRegionAvail();
    const float bottomH = std::min(avail.y * 0.25f, 6.0f * ImGui::GetTextLineHeightWithSpacing()), topH = std::max(4.0f * em, avail.y - bottomH - ImGui::GetStyle().ItemSpacing.y);
    const float leftW = std::clamp(avail.x * 0.2f, 8.0f * em, 12.0f * em), rightW = std::clamp(avail.x * 0.22f, 9.0f * em, 14.0f * em), midW = std::max(6.0f * em, avail.x - leftW - rightW - 2.0f * gap);

    // Left: the focus, its slots, the buttons, the budgets.
    ImGui::BeginChild("spell_left", ImVec2(leftW, topH));
    ImGui::SetNextItemWidth(-1.0f);
    if (ImGui::BeginCombo("##focus", CopyLabel(Copy{ selItem, selBook, Foci_Find(selItem), false }).c_str())) {
        for (const Copy& c : copies)
            if (ImGui::Selectable((CopyLabel(c) + (c.held ? "  (held)" : "")).c_str(), c.item == selItem && c.book == selBook)) Select(c.item, c.book, 0);
        ImGui::EndCombo();
    }
    for (int s = 0; s < ft.slots; ++s) {
        const std::string program = Focus_Program(ft, selBook, s);
        std::string name = "(empty)", cost;
        if (s == selSlot && chk.ok) { name = SpellEditor_AutoName(chk.plan, 0); cost = TextFormat("%.1f", chk.plan.steps[0].costTenths / 10.0f); }
        else if (s != selSlot || draft->graph.nodes.size() <= 1) {
            if (const auto plan = program.empty() ? nullptr : SpellPlans_Get(Foci_Find(selItem), program, Team(), AllTokens())) {
                name = SpellEditor_AutoName(*plan, 0); cost = TextFormat("%.1f", plan->steps[0].costTenths / 10.0f);
            } else if (!program.empty()) name = "(needs your tome)";
        } else name = "(unfinished)";
        const bool dirty = SpellEditor_HasDraft(selItem, selBook, s) && SpellEditor_Dirty(SpellEditor_Draft(selItem, selBook, s, program));
        if (ImGui::Selectable(TextFormat("%d  %s  %s%s##slot%d", s + 1, name.c_str(), cost.c_str(), dirty ? " *" : "", s), s == selSlot)) Select(selItem, selBook, s);
    }
    if (selSlot != std::clamp(selSlot, 0, ft.slots - 1) || draft != CurrentDraft()) { ImGui::EndChild(); return; }   // (another slot: the next frame draws it)
    ImGui::Separator();
    const bool dirty = SpellEditor_Dirty(*draft);
    ImGui::BeginDisabled(!CanInscribe(*draft, chk));
    if (ImGui::Button("Inscribe", ImVec2(-1.0f, 0.0f))) SendEdit(SpellEditor_ProgramText(draft->graph));
    ImGui::EndDisabled();
    if (ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled) && !chk.ok && !chk.issues.empty()) ImGui::SetTooltip("%s", IssueLine(chk.issues[0]).c_str());
    ImGui::BeginDisabled(!dirty);
    if (ImGui::Button("Revert", ImVec2(-1.0f, 0.0f))) { SpellEditor_Revert(*draft); selNode = selWire = -1; drag = Drag::None; chk = CheckOf(*draft, ft); }
    ImGui::EndDisabled();
    ImGui::BeginDisabled(draft->inscribed.empty() || pending.on);
    if (ImGui::Button("Clear slot", ImVec2(-1.0f, 0.0f))) SendEdit("");
    ImGui::EndDisabled();
    // (#3698) A template replaces the draft (undo brings it back); one that needs a locked part or a bigger focus is greyed.
    ImGui::SetNextItemWidth(-1.0f);
    if (ImGui::BeginCombo("##template", "Templates")) {
        for (const SpellTemplate& t : SpellEditor_Templates()) {
            const SpellGraph g = SpellEditor_FromProgram(t.program);
            const EditorCheck fit = SpellEditor_Check(g, ft, &unlocked);
            ImGui::BeginDisabled(!fit.ok);
            if (ImGui::Selectable(t.name)) { SpellEditor_Snapshot(*draft); draft->graph = g; selNode = selWire = -1; selNodes.clear(); drag = Drag::None; chk = CheckOf(*draft, ft); }
            ImGui::EndDisabled();
            if (!fit.ok && !fit.issues.empty() && ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled)) ImGui::SetTooltip("%s", IssueLine(fit.issues[0]).c_str());
        }
        ImGui::EndCombo();
    }
    if (pending.on) ImGui::TextDisabled("Inscribing...");
    ImGui::Separator();
    const Inventory& inv = LocalSession().inventory;
    const int copyCell = Focus_FindCell(inv, selItem, selBook);   // (#3675) a plain copy has no record, so no affixes
    const GearMods mods = Gear_ModsOf(selItem, copyCell < 0 ? std::string() : inv.grid()[copyCell].data);
    ImGui::TextWrapped("%s", SpellEditor_BudgetLine(draft->graph, chk.ok ? &chk.plan : nullptr, ft, 1.0f - mods.get("focus_delay"), 1.0f - mods.get("focus_recharge")).c_str());
    ImGui::EndChild();
    if (!SelFocus() || draft != CurrentDraft()) return;   // (the first inscription moved the copy to its new book)

    // Centre: the canvas.
    ImGui::SameLine();
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(0.0f, 0.0f));
    ImGui::BeginChild("spell_canvas", ImVec2(midW, topH), false, ImGuiWindowFlags_NoScrollbar | ImGuiWindowFlags_NoScrollWithMouse | ImGuiWindowFlags_NoMove);
    Canvas(*draft, ft, chk, unlocked);
    ImGui::EndChild();
    ImGui::PopStyleVar();

    // Right: the palette (a click adds the part at the canvas centre) and the kept spells (#2920).
    ImGui::SameLine();
    ImGui::BeginChild("spell_palette", ImVec2(rightW, topH));
    if (ImGui::BeginTabBar("spell_side")) {
        static const char* kPanes[] = { "Parts", "Mine", "Team" };
        for (int pane = 0; pane < 3; ++pane) {
            if (!ImGui::BeginTabItem(kPanes[pane], nullptr, pane == paneWanted ? ImGuiTabItemFlags_SetSelected : 0)) continue;
            ImGui::BeginChild("spell_side_body"); // (the list scrolls under the tabs: a scrollbar beside them would hide one)
            if (pane == 0) {
                if (const int t = Palette(unlocked); t >= 0 && AddAt(draft->graph, t, panX + canvasW * 0.5f, panY + canvasH * 0.5f)) chk = CheckOf(*draft, ft);
            } else if (LibraryPane(*draft, pane - 1)) chk = CheckOf(*draft, ft);
            ImGui::EndChild();
            ImGui::EndTabItem();
        }
        paneWanted = -1;
        ImGui::EndTabBar();
    }
    ImGui::EndChild();

    // Bottom: each step's cost and sentence, then the issues (errors first); a click on one centres its part.
    ImGui::BeginChild("spell_bottom", ImVec2(0.0f, 0.0f));
    if (chk.ok) {
        const float factor = Burden_CostFactor(LocalSession().magic.burden);
        for (int s = 0; s < (int)chk.plan.steps.size(); ++s) {
            ImGui::TextWrapped("%s", SpellEditor_StepLine(chk.plan, s, factor).c_str());
            ImGui::PushStyleColor(ImGuiCol_Text, ImGui::GetStyleColorVec4(ImGuiCol_TextDisabled));
            ImGui::TextWrapped("    %s", SpellPlan_Describe(chk.plan, s).c_str());
            ImGui::PopStyleColor();
            const std::vector<CastRow> tree = SpellEditor_CastTree(chk.plan, s);
            for (int r = 0; r < (int)tree.size(); ++r) {
                if (tree[r].depth > 0) ImGui::SetCursorPosX(ImGui::GetCursorPosX() + tree[r].depth * em);
                ImGui::PushStyleColor(ImGuiCol_Text, ImGui::GetStyleColorVec4(ImGuiCol_TextDisabled));
                const bool clicked = ImGui::Selectable(TextFormat("%s##cast%d_%d", tree[r].text.c_str(), s, r));
                ImGui::PopStyleColor();
                if (clicked && tree[r].graphNode >= 0) CentreOn(draft->graph, tree[r].graphNode);
            }
        }
    }
    for (int i = 0; i < (int)chk.issues.size(); ++i) {
        const SpellIssue& is = chk.issues[i];
        if (!is.warning) ImGui::PushStyleColor(ImGuiCol_Text, S::kBadWire);
        const bool click = ImGui::Selectable(TextFormat("%s##issue%d", IssueLine(is).c_str(), i));
        if (!is.warning) ImGui::PopStyleColor();
        if (click) {
            const int wire = is.wire >= 0 && is.wire < (int)draft->graph.wires.size() ? is.wire : -1;
            CentreOn(draft->graph, is.node >= 0 ? is.node : wire >= 0 ? draft->graph.wires[wire].from : -1);
        }
    }
    ImGui::EndChild();
}

// ---- Tests and scenarios ----
int SpellTab_TestFrames() { return frames; }
int SpellTab_TestNodesDrawn() { return nodesDrawn; }
void SpellTab_TestCanvasEm(float& w, float& h) { w = canvasW; h = canvasH; }
bool SpellTab_TestSelect(const std::string& item, uint32_t book, int slot) {
    if (!SpellHost_EnsureTables()) return false;
    const int type = Foci_Find(item);
    if (type < 0 || slot < 0 || slot >= Foci_Types()[type].slots) return false;
    Select(item, book, slot);
    return true;
}
void SpellTab_TestSelection(std::string& item, uint32_t& book, int& slot) { item = haveSel ? selItem : std::string(); book = haveSel ? selBook : 0; slot = haveSel ? selSlot : 0; }
SpellGraph* SpellTab_TestGraph() { SpellDraft* d = CurrentDraft(); return d ? &d->graph : nullptr; }
bool SpellTab_TestCanInscribe() {
    SpellDraft* d = CurrentDraft();
    return d && CanInscribe(*d, CheckOf(*d, *SelFocus()));
}
bool SpellTab_TestInscribe() {
    SpellDraft* d = CurrentDraft();
    return d && CanInscribe(*d, CheckOf(*d, *SelFocus())) && SendEdit(SpellEditor_ProgramText(d->graph));
}
bool SpellTab_TestClearSlot() {
    SpellDraft* d = CurrentDraft();
    return d && !d->inscribed.empty() && !pending.on && SendEdit("");
}
void SpellTab_TestBox(float x0, float y0, float x1, float y1) {   // (#2917) the box selection a drag release would make
    SpellDraft* d = CurrentDraft();
    if (d) ApplyBox(d->graph, x0, y0, x1, y1, selNodes, selNode);
}
std::vector<int> SpellTab_TestSelectedNodes() {   // (#2917) the box selection, or {selNode} for a single pick, else {}
    if (!selNodes.empty()) return selNodes;
    if (selNode >= 0) return { selNode };
    return {};
}
bool SpellTab_TestDeleteSelection() {   // (#2917) the Delete key's action on the selection, snapshotted like the key's snap()
    SpellDraft* d = CurrentDraft();
    if (!d) return false;
    const SpellGraph before = d->graph;
    const bool gone = DeleteSelection(d->graph, selNodes, selNode, selWire);
    if (gone) { const SpellGraph after = d->graph; d->graph = before; SpellEditor_Snapshot(*d); d->graph = after; }
    selNode = selWire = -1; selNodes.clear(); drag = Drag::None;
    return gone;
}
bool SpellTab_TestUndo() {   // (#2917) one undo step on the current draft
    SpellDraft* d = CurrentDraft();
    return d && SpellEditor_Undo(*d);
}
void SpellTab_TestShowPane(int pane) { paneWanted = pane; }
int SpellTab_TestLibraryRows() { return libraryRows; }
bool SpellTab_TestKeep(int scope, const std::string& name) { SpellDraft* d = CurrentDraft(); return d && KeepDraft(*d, scope, name); }
bool SpellTab_TestLoad(int scope, const std::string& name) { SpellDraft* d = CurrentDraft(); return d && LoadKept(*d, scope, name); }
bool SpellTab_TestInsert(int scope, const std::string& name) { SpellDraft* d = CurrentDraft(); return d && InsertKept(*d, scope, name); }
bool SpellTab_TestRemove(int scope, const std::string& name) { return LibraryEdit(scope, 1, name, ""); }
bool SpellTab_TestArrow(int dx, int dy, bool ctrl) { SpellDraft* d = CurrentDraft(); return d && ArrowKey(*d, dx, dy, ctrl); }   // (#2917)
void SpellTab_TestWheel(float wheel, bool shift, bool ctrl) { const float px = canvasBase * zoom; Wheel(wheel, 0.0f, shift, ctrl, canvasW * px * 0.5f, canvasH * px * 0.5f); } // (#3032)
void SpellTab_TestView(float& z, float& x, float& y) { z = zoom; x = panX; y = panY; }

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#2598): the tab draws without a window, and its Inscribe reaches the book ----
#include <gtest/gtest.h>

#include "spellgraph.h"
#include "playerrecord.h"
#include "unit_helpers.h"

TEST(SpellTab, DrawsAndInscribesAWand) {
    UnitTest::EnsureItemDB();
    ASSERT_TRUE(SpellHost_EnsureTables());
    ASSERT_TRUE(Tome_Load());
    ImGuiContext* prev = ImGui::GetCurrentContext();
    ImGuiContext* ctx = ImGui::CreateContext();
    ImGui::SetCurrentContext(ctx);
    ImGuiIO& io = ImGui::GetIO();
    io.DisplaySize = ImVec2(1600.0f, 900.0f); io.DeltaTime = 1.0f / 60.0f; io.IniFilename = nullptr;
    io.BackendFlags |= ImGuiBackendFlags_RendererHasTextures;
    io.Fonts->AddFontDefault();
    Teams_Reset();
    FocusBooks_Clear();
    SpellEditor_ClearDrafts();
    haveSel = false;
    PlayerSession& ses = LocalSession();
    const std::vector<InvSlot> savedGrid = ses.inventory.grid();
    for (InvSlot& s : ses.inventory.grid()) s = InvSlot{};
    const int heldCell = Inventory::kGrid + ses.hotbar.selected;
    ses.inventory.grid()[heldCell] = InvSlot{ "wand", 100, 0.0f };
    TomeState& tome = Tome_Team(ResearchTab_Team());
    const TomeState savedTome = tome;
    tome.pages.insert("spellcraft");   // Heal
    auto frame = [&]() {
        io.AddMousePosEvent(5.0f, 5.0f);
        ImGui::NewFrame();
        ImGui::SetNextWindowPos(ImVec2(0.0f, 0.0f)); ImGui::SetNextWindowSize(ImVec2(1600.0f, 900.0f));
        ImGui::Begin("game window", nullptr, ImGuiWindowFlags_NoDecoration);
        SpellTab_Draw();
        ImGui::End();
        ImGui::Render();
    };
    const int f0 = SpellTab_TestFrames();
    frame(); frame();
    EXPECT_EQ(SpellTab_TestFrames(), f0 + 2);
    std::string item; uint32_t book = 9; int slot = 9;
    SpellTab_TestSelection(item, book, slot);
    EXPECT_EQ(item, "wand"); EXPECT_EQ(book, 0u); EXPECT_EQ(slot, 0) << "the held copy is selected";
    EXPECT_EQ(SpellTab_TestNodesDrawn(), 3) << "the starter: Cast, Touch, Burn";
    EXPECT_FALSE(SpellTab_TestCanInscribe()) << "nothing changed";
    // slot 2: Cast -> Self -> Heal, built with the model's calls
    ASSERT_TRUE(SpellTab_TestSelect("wand", 0, 1));
    SpellGraph* g = SpellTab_TestGraph();
    ASSERT_NE(g, nullptr);
    ASSERT_EQ(g->nodes.size(), 1u);
    EXPECT_FALSE(SpellTab_TestCanInscribe()) << "Cast alone is an error";
    const int self = SpellEditor_AddNode(*g, SpellTokens_Find("self"), 25, 6), heal = SpellEditor_AddNode(*g, SpellTokens_Find("heal"), 40, 6);
    ASSERT_TRUE(SpellEditor_Connect(*g, 0, 0, self));
    ASSERT_TRUE(SpellEditor_Connect(*g, self, 0, heal));
    frame();
    EXPECT_EQ(SpellTab_TestNodesDrawn(), 3);
    ASSERT_TRUE(SpellTab_TestCanInscribe());
    const std::string text = SpellEditor_ProgramText(*g);
    ASSERT_TRUE(SpellTab_TestInscribe());
    SpellTab_TestSelection(item, book, slot);
    ASSERT_GT(book, 0u) << "the plain wand became an inscribed one, and the tab follows it";
    EXPECT_EQ(slot, 1);
    EXPECT_EQ(FocusBooks_Get(book, 1), text);
    EXPECT_EQ(FocusBooks_Get(book, 0), SpellGraph_Text(SpellGraph_Starter()));
    EXPECT_EQ(ses.inventory.grid()[heldCell].data, Focus_Record(book)) << "still in the hand it was in";
    frame();
    EXPECT_FALSE(SpellTab_TestCanInscribe()) << "inscribed: no change left";
    EXPECT_EQ(SpellEditor_DraftCount(), 2) << "both drafts moved to the new book";
    // a locked part: Chill is on a page the team has not written
    g = SpellTab_TestGraph();
    ASSERT_NE(g, nullptr);
    ASSERT_TRUE(SpellEditor_DeleteNode(*g, heal));
    const int chill = SpellEditor_AddNode(*g, SpellTokens_Find("chill"), 40, 6);
    ASSERT_TRUE(SpellEditor_Connect(*g, self, 0, chill));
    frame();
    EXPECT_FALSE(SpellTab_TestCanInscribe());
    // clear the slot
    ASSERT_TRUE(SpellTab_TestClearSlot());
    EXPECT_EQ(FocusBooks_Get(book, 1), "");
    // the wand leaves: its drafts go
    ses.inventory.grid()[heldCell] = InvSlot{};
    frame();
    EXPECT_EQ(SpellEditor_DraftCount(), 0);
    EXPECT_EQ(SpellTab_TestGraph(), nullptr);
    ses.inventory.grid() = savedGrid;
    tome = savedTome;
    FocusBooks_Clear();
    haveSel = false;
    ImGui::DestroyContext(ctx);
    ImGui::SetCurrentContext(prev);
}

TEST(SpellTab, InsertKeptAppendsSteps) {
    UnitTest::EnsureItemDB();
    ASSERT_TRUE(SpellHost_EnsureTables());
    ASSERT_TRUE(Tome_Load());
    ImGuiContext* prev = ImGui::GetCurrentContext();
    ImGuiContext* ctx = ImGui::CreateContext();
    ImGui::SetCurrentContext(ctx);
    ImGuiIO& io = ImGui::GetIO();
    io.DisplaySize = ImVec2(1600.0f, 900.0f); io.DeltaTime = 1.0f / 60.0f; io.IniFilename = nullptr;
    io.BackendFlags |= ImGuiBackendFlags_RendererHasTextures;
    io.Fonts->AddFontDefault();
    Teams_Reset();
    FocusBooks_Clear();
    SpellEditor_ClearDrafts();
    haveSel = false;
    PlayerSession& ses = LocalSession();
    const std::vector<InvSlot> savedGrid = ses.inventory.grid();
    for (InvSlot& s : ses.inventory.grid()) s = InvSlot{};
    const int heldCell = Inventory::kGrid + ses.hotbar.selected;
    ses.inventory.grid()[heldCell] = InvSlot{ "wand", 100, 0.0f };
    auto frame = [&]() {
        io.AddMousePosEvent(5.0f, 5.0f);
        ImGui::NewFrame();
        ImGui::SetNextWindowPos(ImVec2(0.0f, 0.0f)); ImGui::SetNextWindowSize(ImVec2(1600.0f, 900.0f));
        ImGui::Begin("game window", nullptr, ImGuiWindowFlags_NoDecoration);
        SpellTab_Draw();
        ImGui::End();
        ImGui::Render();
    };
    frame(); frame();
    ASSERT_TRUE(SpellTab_TestSelect("wand", 0, 0));
    ASSERT_TRUE(SpellTab_TestKeep(0, "zap"));
    ASSERT_TRUE(SpellTab_TestSelect("wand", 0, 1)); // slot 2: Cast alone
    SpellGraph* g = SpellTab_TestGraph();
    ASSERT_NE(g, nullptr);
    ASSERT_EQ(g->nodes.size(), 1u);
    ASSERT_TRUE(SpellTab_TestInsert(0, "zap"));
    EXPECT_EQ(SpellTab_TestGraph()->nodes.size(), 3u) << "the starter (3 nodes) appended";
    ASSERT_TRUE(SpellTab_TestUndo());
    EXPECT_EQ(SpellTab_TestGraph()->nodes.size(), 1u);
    EXPECT_FALSE(SpellTab_TestInsert(0, "no-such-spell"));
    ses.inventory.grid() = savedGrid;
    FocusBooks_Clear();
    haveSel = false;
    ImGui::DestroyContext(ctx);
    ImGui::SetCurrentContext(prev);
}

TEST(SpellTab, DeleteSelectionGroupKeepsRoot) {
    SpellGraph g = SpellEditor_FromProgram("g1/rt@1_4,to@8_4,bu@15_4/0.0-1,1.0-2");
    ASSERT_EQ((int)g.nodes.size(), 3);
    EXPECT_FALSE(DeleteSelection(g, {}, 0, -1));           // the root does not go
    EXPECT_TRUE(DeleteSelection(g, { 0, 1, 2 }, -1, -1));  // the box selection: the root stays
    EXPECT_EQ((int)g.nodes.size(), 1);
    EXPECT_TRUE(g.wires.empty());
}

TEST(SpellTab, ArrowKeysWalkAndNudge) {
    SpellDraft d;
    d.graph = SpellEditor_FromProgram("g1/rt@1_4,to@14_4,bu@28_4/0.0-1,1.0-2");
    ASSERT_EQ((int)d.graph.nodes.size(), 3);
    const int x2 = d.graph.nodes[2].x, y1 = d.graph.nodes[1].y, y2 = d.graph.nodes[2].y;
    selNodes.clear(); selNode = -1;
    EXPECT_FALSE(ArrowKey(d, 1, 0, false)); EXPECT_EQ(selNode, 0); // nothing selected: the root
    EXPECT_FALSE(ArrowKey(d, 1, 0, false)); EXPECT_EQ(selNode, 1);
    EXPECT_FALSE(ArrowKey(d, 1, 0, false)); EXPECT_EQ(selNode, 2);
    EXPECT_TRUE(ArrowKey(d, 1, 0, true)); EXPECT_EQ(d.graph.nodes[2].x, x2 + 1);
    EXPECT_TRUE(SpellEditor_Undo(d)); EXPECT_EQ(d.graph.nodes[2].x, x2);
    selNodes = { 1, 2 };
    EXPECT_TRUE(ArrowKey(d, 0, 1, true));
    EXPECT_EQ(d.graph.nodes[1].y, y1 + 1); EXPECT_EQ(d.graph.nodes[2].y, y2 + 1);
    selNodes.clear(); selNode = -1;
}

TEST(SpellTab, WheelZoomsAboutTheCursorAndPans) {
    panX = 2.0f; panY = 3.0f; zoom = 1.0f; canvasBase = 20.0f;
    // The cell under the cursor (160, 100) px is (2 + 8, 3 + 5): zooming in keeps it there.
    Wheel(1.0f, 0.0f, false, false, 160.0f, 100.0f);
    EXPECT_FLOAT_EQ(zoom, kZoomStep);
    EXPECT_NEAR(panX + 160.0f / (canvasBase * zoom), 10.0f, 1e-4f);
    EXPECT_NEAR(panY + 100.0f / (canvasBase * zoom), 8.0f, 1e-4f);
    for (int i = 0; i < 40; ++i) Wheel(-1.0f, 0.0f, false, false, 0.0f, 0.0f);
    EXPECT_FLOAT_EQ(zoom, kZoomMin); // clamped; at the corner the pan stays
    const float px = panX, py = panY;
    Wheel(1.0f, 0.0f, true, false, 0.0f, 0.0f); // Shift: left, the zoom kept
    EXPECT_FLOAT_EQ(panX, px - kWheelPan); EXPECT_FLOAT_EQ(panY, py); EXPECT_FLOAT_EQ(zoom, kZoomMin);
    Wheel(-1.0f, 0.0f, false, true, 0.0f, 0.0f); // Ctrl: down
    EXPECT_FLOAT_EQ(panY, py + kWheelPan); EXPECT_FLOAT_EQ(panX, px - kWheelPan);
    Wheel(0.0f, -1.0f, false, false, 0.0f, 0.0f); // a sideways wheel pans right
    EXPECT_FLOAT_EQ(panX, px);
    panX = panY = 0.0f; zoom = kZoomDefault;
}

TEST(SpellTab, ABadGraphGetsANamedLine) {
    ASSERT_TRUE(SpellHost_EnsureTables());
    SpellGraph g; std::string e;
    ASSERT_TRUE(SpellGraph_Parse("g1/rt,to/0.0-1", g, &e)) << e;
    const EditorCheck c = SpellEditor_Check(g, Foci_Types()[Foci_Find("staff")], nullptr, 1000);
    ASSERT_FALSE(c.ok);
    ASSERT_FALSE(c.issues.empty());
    EXPECT_EQ(IssueLine(c.issues[0]), "(x) NoEffect: Touch carries no effect.");
}
#endif
