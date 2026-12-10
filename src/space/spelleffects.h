#ifndef SPELLEFFECTS_H
#define SPELLEFFECTS_H

// (#2594, the spell grammar #2578; spec 4.3) Effects as hooks. The interpreter never names an effect: the world side of
// SpellWorldApi::Apply runs SpellEffects_Run, which calls every handler registered for a key the effect's token carries
// ("damage", "heal", "light", ...; SpellToken::Is). A later phase adds a key and its handler without touching the compiler
// or the interpreter. The handlers themselves arrive with the server side (spellhost).

#include "spellrun.h"
#include "spelltokens.h"

struct SpellCaster;   // the casting player's state (spellhost.h)
class Scene;

struct SpellEffectArgs {
    const SpellToken* token = nullptr;
    SpellCtx ctx;
    SpellTarget target;
    DVec3 at{};
    int powerPermille = 1000;
    uint32_t castId = 0;
    SpellCaster* caster = nullptr;
    Scene* world = nullptr;
};
using SpellEffectFn = void (*)(SpellEffectArgs&);

// Registers `fn` for every token that has `key`. The same (key, fn) twice is registered once.
void SpellEffects_Register(const char* key, SpellEffectFn fn);
// Runs the handlers whose key the token has, in registration order.
void SpellEffects_Run(SpellEffectArgs& a);
void SpellEffects_Clear();   // for tests
// (#2596) The three handlers of phase 1 (spec 4.3): "damage", "heal", "light", registered in that order. Called by the cast
// host before its first cast; calling it again changes nothing.
void SpellEffects_RegisterBuiltins();
// (#2596) The pure parts of the builtin handlers (tests).
struct DamageEvent;
DamageEvent SpellEffects_DamageOf(const SpellToken& t, int powerPermille);
float SpellEffects_Healed(float health, const SpellToken& t, int powerPermille);   // never above 100

#endif
