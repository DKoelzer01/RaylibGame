#ifndef SPELLWORLD_H
#define SPELLWORLD_H

// (#2596, the spell grammar #2578; spec build/spec-spell-phase1.md 4.4) The world side of a cast: who the casters are and what a
// spell does to the world. spellhost.cpp uses these unless a test rig is set (SpellHost_TestRig); nothing else calls them.
// Positions and directions in a SpellCtx are body-local on the body the caster stands on (Player::nearest) at that moment.

#include "spellhost.h"

constexpr float kSpellEyeHeightM = 1.6f;    // the aim leaves from the feet + this along the body's up (as a remote's shot, hostserver.cpp)
constexpr float kIfCreatureRangeM = 30.0f;  // GUESS (#2767): at the cast press, `if creature` is true when the aimed creature is this near
constexpr float kSpellTouchSlackM = 1.5f;  // GUESS: added to a touch's reach for the creature's size and its motion (kAnimalReach is 3 + 1.5)

// The caster `id` now. kSpellLocalCaster: the local session (LocalSession(): magic, survival, inventory, player; team
// Teams_Of(PlayerId_Local()); conn 0) holding the selected hotbar cell's item (its id and record). Any other id: the host's remote
// player of that session (Host_SpellCaster, hostserver.h). False: no such player.
bool SpellWorld_Caster(Scene& world, uint64_t id, SpellCaster& out, std::string& heldItem, std::string& heldData);

// (#2597, spec 5.1) One SpellFx message for an effect of `caster`'s cast at `at` (body-local on the caster's body), through
// Host_SpellFx: to the joined players within 150 m and the caster. kind kNetSpellFxDeliver (the particles of `code`) or
// kNetSpellFxLight (a: radius dm, b: tenths of a second; the colour is `code`'s mana kind). Nothing when nobody is joined.
void SpellWorld_SendFx(uint64_t caster, uint32_t castId, int kind, const std::string& code, const DVec3& at, uint64_t target, int a, int b);

class SpellWorld : public SpellWorldApi {
public:
    explicit SpellWorld(Scene& world) : world_(world) {}
    bool Alive(uint64_t caster) override;
    void Aim(uint64_t caster, DVec3& eye, Vector3& dir) override;
    bool Touch(const SpellCtx& from, float reachM, SpellTarget& hit, DVec3& at) override;
    bool Test(const SpellCtx& ctx, SpellCond cond) override;
    void Apply(const SpellCtx& ctx, const SpellTarget& target, const DVec3& at, int effectToken, int powerPermille, uint32_t castId) override;
    void Refund(uint64_t caster, int tenths, float costFactor, uint32_t castId, int reason) override;   // nothing: spellhost.cpp pays refunds itself
    // (#2767) A bolt: a shot of the projectile core on the caster's body (spellcarriers.h); its end comes back through
    // SpellHost_OnCarrier.
    uint32_t Launch(const SpellCtx& from, int carrierToken, int manaKind, uint8_t finds, uint32_t castId) override;
    DVec3 EndCarrier(uint32_t carrier) override;

private:
    Scene& world_;
};

#endif
