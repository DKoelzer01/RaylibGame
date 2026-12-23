#include "pickupui.h"
#include "inventory.h"
#include "survival.h"
#include "uipalette.h"
#include <imgui.h>
#include <algorithm>
#include <cmath>
#include <map>

namespace {
    std::string target;            // the material being set; "" = the list alone
    bool wantOpen = false, wantClose = false, shown = false;
    constexpr const char* kPopup = "Pickup rule";
    const char* NameOf(const std::string& id) { const ItemDef* d = itemDB.find(id); return d ? d->name.c_str() : id.c_str(); }
    void Hint(const std::string& id) { // a tracked quest needs what the rule would leave behind
        const auto it = inventory.pickup.keepUpTo.find(id);
        if (it == inventory.pickup.keepUpTo.end()) return;
        const std::string task = QuestBook_PinnedNeed(id, it->second);
        if (task.empty()) return;
        const Color w = Ui().warn;
        ImGui::PushStyleColor(ImGuiCol_Text, ImVec4(w.r / 255.0f, w.g / 255.0f, w.b / 255.0f, 1.0f));
        ImGui::TextWrapped("A tracked quest needs %s: %s", NameOf(id), task.c_str());
        ImGui::PopStyleColor();
    }
    void DrawRule(const std::string& id) {
        PickupFilter& f = inventory.pickup;
        const auto it = f.keepUpTo.find(id);
        const int mode = it == f.keepUpTo.end() ? 0 : it->second > 0 ? 1 : 2;
        const int first = KindOf(id) == ItemKind::Resource ? 200 : 64; // where "keep up to" starts
        ImGui::Text("%s  (carrying %.0f)", NameOf(id), std::floor(inventory.carried(id)));
        if (ImGui::RadioButton("Collect", mode == 0)) f.collect(id);
        if (ImGui::RadioButton("Keep up to", mode == 1) && mode != 1) f.keep(id, first);
        if (mode == 1) {
            int n = f.keepUpTo.count(id) ? f.keepUpTo[id] : first;
            ImGui::SameLine();
            ImGui::SetNextItemWidth(ImGui::GetFontSize() * 8.0f);
            if (ImGui::InputInt("##keep", &n, 10, 100)) f.keep(id, std::max(1, n)); // (0 would read as Leave)
        }
        if (ImGui::RadioButton("Leave", mode == 2)) f.leave(id);
        Hint(id);
    }
}

void PickupUI_Open(const std::string& item) { target = item; wantOpen = true; wantClose = false; }

bool PickupUI_CtrlRightClick(int cell, const InvSlot& held) {
    if (!held.empty() || cell < 0 || cell >= (int)inventory.grid().size() || inventory.grid()[cell].empty()) return false;
    PickupUI_Open(inventory.grid()[cell].id);
    return true;
}

bool PickupUI_IsOpen() { return shown || wantOpen; }
void PickupUI_Close() { if (shown) wantClose = true; wantOpen = false; }

void PickupUI_Draw() {
    if (wantOpen) { ImGui::OpenPopup(kPopup); wantOpen = false; }
    shown = ImGui::BeginPopup(kPopup, ImGuiWindowFlags_AlwaysAutoResize);
    if (!shown) { wantClose = false; return; }
    if (!target.empty()) { DrawRule(target); ImGui::Separator(); }
    ImGui::TextDisabled("Pickup rules");
    const std::map<std::string, int> rules(inventory.pickup.keepUpTo.begin(), inventory.pickup.keepUpTo.end()); // (a copy, by id: the buttons change the rules)
    if (rules.empty()) ImGui::TextUnformatted("None: everything is collected.\nCtrl+right-click an item to set one.");
    for (const auto& [id, n] : rules) {
        ImGui::PushID(id.c_str());
        if (ImGui::SmallButton("Collect")) inventory.pickup.collect(id);
        ImGui::SameLine();
        if (ImGui::Selectable(n > 0 ? TextFormat("%s: keep up to %d", NameOf(id), n) : TextFormat("%s: leave", NameOf(id)), id == target,
                              ImGuiSelectableFlags_DontClosePopups, ImVec2(ImGui::GetFontSize() * 16.0f, 0.0f))) target = id;
        if (id != target) Hint(id);
        ImGui::PopID();
    }
    if (wantClose) { ImGui::CloseCurrentPopup(); wantClose = false; shown = false; }
    ImGui::EndPopup();
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"

TEST(PickupUI, CtrlRightClickOpensOnlyOnAnItem) { // (#5637)
    UnitTest::EnsureItemDB();
    inventory.clear();
    inventory.grid()[0] = InvSlot{ "stone", 100 };
    EXPECT_FALSE(PickupUI_CtrlRightClick(-1, InvSlot{})) << "not over one of your cells";
    EXPECT_FALSE(PickupUI_CtrlRightClick(1, InvSlot{})) << "an empty cell";
    EXPECT_FALSE(PickupUI_CtrlRightClick(0, InvSlot{ "dirt", 100 })) << "a held stack over another item: a plain right-click";
    EXPECT_FALSE(PickupUI_CtrlRightClick(1, InvSlot{ "stone", 100 })) << "a held stack over an empty cell: a plain right-click";
    EXPECT_FALSE(PickupUI_IsOpen());
    EXPECT_TRUE(PickupUI_CtrlRightClick(0, InvSlot{}));
    EXPECT_TRUE(PickupUI_IsOpen());
    PickupUI_Close();
    EXPECT_FALSE(PickupUI_IsOpen());
    inventory.clear();
}
#endif
