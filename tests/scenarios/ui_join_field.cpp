// ui/join-field (#2238): the menu's text fields edit as a player expects. The user, joining a game, pressed Ctrl+A in the
// Join page's address field to select it, then Backspace, then Ctrl+V: Ctrl+A did nothing and Ctrl+V pasted nothing (GLFW
// sends no character for Ctrl+letter, and the field read characters only). The address field (its characters and length
// limit) is run here on those keys, frame by frame, through Menu_EditText, the code every menu field uses.
#include "scenario.h"
#include "menus.h"
#include <string>
#include <vector>

namespace {
MenuTextKeys Typed(const std::string& s) { MenuTextKeys k; k.typed = s; return k; }
MenuTextKeys SelectAll() { MenuTextKeys k; k.selectAll = true; return k; }
MenuTextKeys Back() { MenuTextKeys k; k.backspace = true; return k; }
MenuTextKeys BackWord() { MenuTextKeys k; k.backWord = true; return k; }
MenuTextKeys Left() { MenuTextKeys k; k.deselect = true; return k; }
MenuTextKeys Paste(const std::string& clip) { MenuTextKeys k; k.paste = true; k.clipboard = clip; return k; }
void Same(ScenarioCtx& c, const char* name, const std::string& got, const std::string& want) {
    c.check(name, got == want, "\"" + got + "\", want \"" + want + "\"");
}
}

SCENARIO("ui/join-field") {
    s.tags = { "world", "ui" };
    s.world = ScenarioWorld::Sandbox;
    s.lod = 1.5;
    s.step("Ctrl+A, Backspace, Ctrl+V: the address replaced by the pasted one", 5.0, [](ScenarioCtx& c) {
        const std::string old = "192.168.1.20:27950";
        Same(c, "Ctrl+A then Backspace clears the field", Menu_TestJoinAddress(old, { SelectAll(), Back() }), "");
        Same(c, "Ctrl+A, Backspace, Ctrl+V pastes the new address",
             Menu_TestJoinAddress(old, { SelectAll(), Back(), Paste("10.0.0.7:27950") }), "10.0.0.7:27950");
        Same(c, "Ctrl+A then Ctrl+V replaces the selection",
             Menu_TestJoinAddress(old, { SelectAll(), Paste("10.0.0.7") }), "10.0.0.7");
        Same(c, "Ctrl+A then typing replaces the selection", Menu_TestJoinAddress(old, { SelectAll(), Typed("lan-host") }), "lan-host");
        Same(c, "Ctrl+A, an arrow, then Backspace removes one character", Menu_TestJoinAddress(old, { SelectAll(), Left(), Back() }),
             "192.168.1.20:2795");
        Same(c, "Ctrl+A on an empty field, then typing", Menu_TestJoinAddress("", { SelectAll(), Typed("1.2.3.4") }), "1.2.3.4");
        return true;
    });
    s.step("a paste keeps what an address takes", 5.0, [](ScenarioCtx& c) {
        Same(c, "a copied line's spaces and newline are dropped", Menu_TestJoinAddress("", { Paste("  10.0.0.7:27950\r\n") }), "10.0.0.7:27950");
        Same(c, "characters an address can't hold are dropped", Menu_TestJoinAddress("", { Paste("host_1/?x=1") }), "host1x1");
        Same(c, "an empty clipboard pastes nothing", Menu_TestJoinAddress("abc", { Paste("") }), "abc");
        Same(c, "a paste stops at the field's 64 characters", Menu_TestJoinAddress("", { Paste(std::string(100, '9')) }), std::string(64, '9'));
        Same(c, "a paste appends at the end without a selection", Menu_TestJoinAddress("10.0.0.", { Paste("7") }), "10.0.0.7");
        return true;
    });
    s.step("Ctrl+Backspace takes back the last part", 5.0, [](ScenarioCtx& c) {
        Same(c, "the port", Menu_TestJoinAddress("10.0.0.7:27950", { BackWord() }), "10.0.0.7:");
        Same(c, "then the separator and the part before it", Menu_TestJoinAddress("10.0.0.7:", { BackWord() }), "10.0.0.");
        Same(c, "a plain Backspace still takes one character", Menu_TestJoinAddress("10.0.0.7", { Back(), Back() }), "10.0.0");
        Same(c, "Backspace on an empty field is harmless", Menu_TestJoinAddress("", { Back(), BackWord(), SelectAll(), Back() }), "");
        return true;
    });
    // The playtest of 2026-11-29: the world seed field and the save-rename field had none of the shortcuts.
    s.step("the world seed field (10 digits) takes Ctrl+A, Ctrl+V and Backspace", 5.0, [](ScenarioCtx& c) {
        auto seed = [](const std::string& start, const std::vector<MenuTextKeys>& f) { return Menu_TestEditText(start, 10, kSeedChars, f); };
        Same(c, "Ctrl+A, Backspace clears", seed("123456", { SelectAll(), Back() }), "");
        Same(c, "Ctrl+A, Ctrl+V replaces with the pasted seed", seed("123456", { SelectAll(), Paste("987\n") }), "987");
        Same(c, "a paste keeps only digits", seed("", { Paste("seed 42!") }), "42");
        Same(c, "a paste stops at 10 digits", seed("", { Paste("123456789012345") }), "1234567890");
        Same(c, "Ctrl+Backspace takes the whole number", seed("123456", { BackWord() }), "");
        Same(c, "typing a letter adds nothing", seed("12", { Typed("a3") }), "123");
        return true;
    });
    s.step("the save-rename field (40 characters) takes Ctrl+A, Ctrl+V and Backspace", 5.0, [](ScenarioCtx& c) {
        auto name = [](const std::string& start, const std::vector<MenuTextKeys>& f) { return Menu_TestEditText(start, 40, kSaveNameChars, f); };
        Same(c, "Ctrl+A, Backspace clears", name("My world", { SelectAll(), Back() }), "");
        Same(c, "Ctrl+A, Ctrl+V replaces with the pasted name", name("My world", { SelectAll(), Paste("Base_2") }), "Base_2");
        Same(c, "typing a name with a space", name("", { Typed("My world") }), "My world");
        Same(c, "Ctrl+Backspace takes the last word", name("My world", { BackWord() }), "My ");
        Same(c, "a paste stops at 40 characters", name("", { Paste(std::string(60, 'x')) }), std::string(40, 'x'));
        return true;
    });
}
