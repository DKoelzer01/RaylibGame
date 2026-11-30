#pragma once

// Aspects and the tome (#1251, magic step 4; the magic doc sections 2 and 7). Things are made of aspects
// (resources/data/aspects.txt); studying them with magic sight (or, later, spending them at the research table) gives the
// player their aspects. Tome pages (resources/data/tome.txt) cost aspect combinations and are kept per team; aspects are
// per player (decided). Pages cross-link with the research tree both ways: a research node may need a page (research.txt
// "tome"), a page may need a research node. Behind RAYLIBGAME_MAGIC like the rest of magic.

#include <cstdint>
#include <functional>
#include <map>
#include <set>
#include <string>
#include <vector>

struct MagicPlayerState;
struct ResearchState;
struct ResearchNode;

struct AspectDef { std::string id, name, latin; unsigned colour = 0xFFFFFF; };

struct TomePage {
    std::string id, name, latin, branch, text;
    std::map<std::string, int> cost;     // aspect -> amount
    std::vector<std::string> needs;      // pages
    std::vector<std::string> research;   // research nodes (the cross link)
    std::vector<std::string> unlocks;    // "machine:<id>", "recipe:<id>" (later steps), "spell:<token id>" (#2595)
    int sightTier = -1;                  // effect: magic sight's range tier (-1 none)
    bool throughRock = false;            // effect: lines seen through rock
    float minBurden = 0.0f;              // (#1255) shown and writable only at this burden or more (the late Void and Rot pages: 20)
};

// The tables. Load replaces a table only on success.
bool Aspects_LoadText(const std::string& text, std::string& error);
bool Tome_LoadText(const std::string& text, std::string& error);
bool Tome_Load(const char* aspectsPath = "resources/data/aspects.txt", const char* tomePath = "resources/data/tome.txt");
const std::vector<AspectDef>& Aspects_All();
const AspectDef* Aspects_Find(const std::string& id);
const std::map<std::string, int>* Aspects_Of(const std::string& type); // "item:iron_ingot", "creature:..", "rock:..", "node:.."
const std::map<std::string, std::map<std::string, int>>& Aspects_Sources(); // (#1254) every "of" line: type -> aspect -> amount
const std::vector<TomePage>& Tome_Pages();
const TomePage* Tome_Find(const std::string& id);
// Checks: known aspects in every source and cost, unique ids, pages' needs exist and have no cycle, research links exist,
// and every research node's "tome" page exists (when the research table is loaded). The problems, one a line ("" none).
std::string Tome_Validate();

// A team's tome.
struct TomeState {
    std::set<std::string> pages;
    uint32_t version = 0; // (#2592) bumped on every change (Grant, FromText); the server's TomePages carries it, a client ignores an older one
    bool Grant(const std::string& page) { if (!pages.insert(page).second) return false; ++version; return true; } // false: already written
    std::string Text() const;
    bool FromText(const std::string& text);
    bool Has(const std::string& page) const { return pages.count(page) > 0; }
};
TomeState& Tome_Team(int team);
// (#2592) On a joined client the pages are the server's: writing one sends this request (set by main.cpp's join; the page
// shows as written when the server's TomePages arrives). Offline and on a host the tab calls Tome_Unlock directly.
inline std::function<void(const std::string& page)> gTomeUnlockRequest;
void Tome_Reset();
std::string Tome_TeamText(int team);
void Tome_SetTeamText(int team, const std::string& text);

// The rules (pure).
// Studying a thing of this type with this value (1 the first time, less after: MagicSight_StudyValue) gives its aspects.
void Tome_GrantStudy(MagicPlayerState& me, const std::string& type, float value);
// Can the reader buy the page for the team? Not owned, its pages and research done, the aspects in hand; why not in `why`.
bool Tome_CanUnlock(const TomeState& team, const MagicPlayerState& me, const ResearchState& research, const TomePage& p, std::string* why = nullptr);
bool Tome_Unlock(TomeState& team, MagicPlayerState& me, const ResearchState& research, const std::string& page); // spends the aspects
// (#2592) What the server does for a member's TomeUnlock: Tome_Unlock on the team's tome and research with the member's
// server-side magic state, then its effects on that member. False (nothing changed, version too) when the page is unknown
// or can't be bought (owned, burden, pages or research missing, aspects short).
bool Tome_ServerUnlock(int team, MagicPlayerState& me, const std::string& page);
// The team's pages' effects on a member's sight (range tier, through rock): never lowers what the member has.
void Tome_ApplyEffects(const TomeState& team, MagicPlayerState& me);
// (#2595) Is a spell token (by id) usable by the team? True when no page lists "spell:<token>" (root, touch, self, burn: a wand's
// starter always casts) or the team owns a page that does; `all` (creative, RAYLIBGAME_MAGIC_ALL=1) opens every token.
bool SpellTokens_Unlocked(const TomeState& team, const std::string& token, bool all);
// (#1348) Machines and recipes a page lists ("machine:<item>", "recipe:<output>") need the team to own such a page; one no page
// lists is free (as spell tokens). Pure rules: the callers apply them with RAYLIBGAME_MAGIC on and not in creative.
bool Tome_Unlocked(const TomeState& team, const std::string& key);   // key: "machine:<item>", "recipe:<output>" or "spell:<token>"
const TomePage* Tome_PageFor(const std::string& key);                // the first page that lists the key, nullptr when none
bool Tome_MachineAllowed(const TomeState& team, const std::string& item); // the machine's item (a part's PartItem)
bool Tome_RecipeAllowed(const TomeState& team, const std::string& output); // crafting the output: its recipe page and, for a machine's own item, its machine page
// The cross link: a research node that needs a tome page may start only once the team owns it.
bool Tome_ResearchAllowed(const ResearchNode& n, const TomeState& team);
// Spending an item for its aspects (the research table's job; until the table is a placeable machine, owning its page is
// enough): one unit leaves the inventory and gives its aspects in full. False (nothing spent) without the page, without
// the item, or for an item made of nothing known.
bool Tome_SpendItem(const TomeState& team, MagicPlayerState& me, class Inventory& inv, const std::string& item);
