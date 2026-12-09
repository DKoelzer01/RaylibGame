#ifndef HELPMANUAL_H
#define HELPMANUAL_H

// In-game database (#354): the inventory's Help tab, like Factorio's Factoriopedia. Hand-written guides from
// resources/data/help.txt ("# Title" lines, then text; "##" comments) and a page per item built from the data files
// (hand and machine recipes, uses, fuels), with links between pages, Back, search, and "Discovered only".

#include <cstdio>
#include <string>
#include <vector>

void HelpManual_DrawTab();               // inside the inventory's ImGui tab bar
int HelpManual_TopicCount();             // tests: guides loaded, plus the item database
void HelpManual_OpenItem(const std::string& id); // opens an item's page (the next time the tab draws)
const std::string& HelpManual_PageItem(); // the item page shown ("" a guide) (tests)
void HelpManual_Save(FILE* f);           // "Discovered only", with the world
bool HelpManual_LoadLine(const char* tok, FILE* f);
// (#3201) the same pages as plain text, so a test or the AI playtester reads exactly what a player reads.
std::vector<std::string> HelpManual_TopicTitles();            // the help.txt guide titles, in file order
bool HelpManual_TopicText(const std::string& query, std::string& title, std::string& text); // case-insensitive; '_' counts as ' '
std::string HelpManual_ItemText(const std::string& id);       // an item's page as text; "" unknown, "Not discovered yet." hidden

#endif
