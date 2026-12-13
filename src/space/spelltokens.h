#ifndef SPELLTOKENS_H
#define SPELLTOKENS_H

// (#2591, the spell grammar #2578) The token table: every part a spell program can hold (resources/data/spelltokens.txt), as
// data. A token is one node of the spell graph (spellgraph.h): a carrier delivers, an effect acts, a modifier scales, a trigger
// hangs a payload on an event, a multi fans out, a control repeats or branches. The 2-letter `code` is what saved programs
// store: unique, never reused, never renamed. The index is the token's id in memory only (never on the wire or in a save).
// Costs are tenths of a mana measure and factors permille (as v1's spells.txt had them; it went with #2596).

#include <cstdint>
#include <string>
#include <vector>

enum class TokenClass : uint8_t { Root, Carrier, Effect, Modifier, Trigger, Multi, Control };
// (#2902) Ground: the caster stands on something; Wet: in water; Dark: it is night where it stands (the sun is down; no light
// grid, which a dedicated server lacks); Ley: within 40 m of a ley line. All sampled when the scope starts, as Hurt is.
enum class SpellCond : uint8_t { None, Hurt, Creature, Ground, Wet, Dark, Ley };
inline const char* SpellCond_Word(SpellCond c) {   // what a plan dump and a tooltip call it
    switch (c) {
    case SpellCond::Hurt: return "hurt";
    case SpellCond::Creature: return "creature";
    case SpellCond::Ground: return "on the ground";
    case SpellCond::Wet: return "wet";
    case SpellCond::Dark: return "dark";
    case SpellCond::Ley: return "on a ley line";
    default: return "?";
    }
}
enum : uint8_t { kFindCreature = 1, kFindPlayer = 2, kFindPoint = 4 };
enum class CarrierShape : uint8_t { Self, Touch, Bolt, Burst };

struct SpellToken {
    std::string id, code, name;
    TokenClass cls = TokenClass::Root;
    int cost = 0, reachDm = 0;     // tenths of a mana measure; carrier reach in decimetres (30 = 3 m)
    uint8_t finds = 0;             // carrier: kFind* bits it can deliver to; effect: the bits it does something to
    int kind = -1;                 // effect: mana kind index
    int damageType = -1, damage = 0, status = 0;   // DamageType / StatusKind as ints (0 = StatusKind::None)
    int heal = 0, lightDm = 0, lightTenths = 0;    // heal: health given; light: radius in decimetres, seconds in tenths
    int factor = 1000, powerMul = 1000, reachMul = 1000;   // modifier, permille
    std::vector<int> carriers;     // trigger: allowed carrier tokens (empty = any); indices, resolved after the load
    bool hasParam = false; int paramMin = 0, paramMax = 0, paramDefault = 0;
    int outs = 1;                  // multi: output pins
    SpellCond cond = SpellCond::None;
    std::string flies;            // carrier: flies row id (1-31 chars of [a-z0-9_])
    int speedDm = 0;              // carrier: speed in decimetres per second
    int area = 0;                 // carrier: area in decimetres
    // (#2898, #2899; phase 3) The static multipliers. A `pulse n ticks` trigger releases its payload n times while its carrier
    // flies, `ticks` apart (the first one `ticks` after the launch); a `fan n tenths` modifier casts the carrier after it n
    // times, `tenths` of a degree between neighbours. 0: the token is neither.
    int pulses = 0, pulseTicks = 0;
    int split = 0, fanTenths = 0;
    // (#2899; phase 3B) Flight modifiers: `speed` scales the carrier's flight speed (permille), `area` adds targets to a burst.
    int speedMul = 1000, areaAdd = 0;
    int durationMul = 1000;                 // `duration`: how long an effect lasts, permille
    int pierceAdd = 0; bool flat = false;   // `pierce` (creatures a bolt flies through), `flat` (no gravity)
    // (#2899; #2786) `bounce n`: surfaces a bolt bounces off. `eachbounce`: a trigger that releases its payload once per bounce the
    // bolt is allowed (a static multiplier like pulse).
    int bounceAdd = 0; bool eachBounce = false;
    // (#2900) `seek m`: every 6 ticks the server turns a bolt toward its hint or the nearest hostile creature within m metres;
    // `chain n`: an effect that strikes a creature jumps to the next creature within 6 m, at most n times.
    int seekM = 0, chainAdd = 0;
    CarrierShape Shape() const;   // carrier: Self, Touch, Bolt, or Burst
    bool Is(const char* key) const;   // has an effect key ("damage", "heal", "light", "status"): how effect handlers pick tokens
};

// Replaces the table only on success; on failure `error` names the line.
bool SpellTokens_LoadText(const std::string& text, std::string& error);
bool SpellTokens_Load(const char* path = "resources/data/spelltokens.txt"); // Mana_Load() first (effects name a mana kind)
const std::vector<SpellToken>& SpellTokens_All();
int SpellTokens_Find(const std::string& id);        // -1
int SpellTokens_FindCode(const std::string& code);  // -1
int SpellTokens_Root();                             // -1 if the table has none
std::string SpellTokens_Validate();                 // "" = fine: kinds exist, trigger carriers exist

#endif
