#include "scenario.h"
#include "commandline.h"
#include "textsafe.h"
#include "world.h"
#include "imgui.h"
#include "imgui_internal.h"
#include <string>
#include <tuple>

SCENARIO("ui/glyph-picture") {
    s.tags = { "world", "ui" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.step("settle", 30.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); return c.T >= 1.0 && WorldIdle(); });
    s.step("Cyrillic, Chinese and Latin chat lines, then the line opened again", 10.0, [](ScenarioCtx& c) {
        static const std::string kCyrillicName = "\xD0\x90\xD0\xBD\xD0\xBD\xD0\xB0";
        static const std::string kChineseName = "\xE5\xB0\x8F\xE6\x98\x8E";
        static const std::string kLatinName = "Alice";
        static const std::string kCyrillicLine = "\xD0\x90\xD0\xBD\xD0\xBD\xD0\xB0: \xD0\x9F\xD1\x80\xD0\xB8\xD0\xB2\xD0\xB5\xD1\x82, \xD0\xBA\xD0\xB0\xD0\xBA \xD0\xB4\xD0\xB5\xD0\xBB\xD0\xB0";
        static const std::string kChineseLine = "\xE5\xB0\x8F\xE6\x98\x8E: \xE4\xBD\xA0\xE5\xA5\xBD\xE4\xB8\x96\xE7\x95\x8C";
        static const std::string kLatinLine = "Alice: hello, world";
        static int n0 = 0;
        if (c.t < 0.05) {
            n0 = CommandLine_HistoryCount();
            CommandLine_Submit(kCyrillicLine);
            CommandLine_Submit(kChineseLine);
            CommandLine_Submit(kLatinLine);
            CommandLine_TestOpen("");
            return false;
        }
        if (c.t < 0.5) return false;
        c.check("the Cyrillic line kept", CommandLine_HistoryLine(n0) == kCyrillicLine, CommandLine_HistoryLine(n0));
        c.check("the Chinese line kept", CommandLine_HistoryLine(n0 + 2) == kChineseLine, CommandLine_HistoryLine(n0 + 2));
        c.check("the Latin line kept", CommandLine_HistoryLine(n0 + 4) == kLatinLine, CommandLine_HistoryLine(n0 + 4));
        for (const auto& [label, name, line] : { std::tuple<std::string, std::string, std::string>{"Cyrillic", kCyrillicName, kCyrillicLine},
                                                 std::tuple<std::string, std::string, std::string>{"Chinese", kChineseName, kChineseLine},
                                                 std::tuple<std::string, std::string, std::string>{"Latin", kLatinName, kLatinLine} }) {
            const std::string cleanName = TextSafe_Sanitize(name, TextKind::Name);
            const std::string cleanLine = TextSafe_Sanitize(line, TextKind::Chat);
            c.check(label + " name: sanitiser unchanged", cleanName == name, cleanName);
            c.check(label + " chat: sanitiser unchanged", cleanLine == line, cleanLine);
            c.check(label + " name: no profanity flag", !TextSafe_HasProfanity(name), cleanName);
            c.check(label + " chat: no profanity flag", !TextSafe_HasProfanity(line), cleanLine);
        }
        const ImGuiWindow* w = ImGui::FindWindowByName("##cmdline");
        c.check("the chat window shows", w != nullptr && w->Pos.y >= 0.0f && w->Pos.y + w->Size.y <= ImGui::GetIO().DisplaySize.y + 0.5f);
        c.grab("glyph-picture");
        CommandLine_Submit("");
        return true;
    });
}
