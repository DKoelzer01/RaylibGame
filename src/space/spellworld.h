#ifndef SPELLWORLD_H
#define SPELLWORLD_H

// (#2596, the spell grammar #2578; spec build/spec-spell-phase1.md 4.4) The world side of a cast: who the casters are and what a
// spell does to the world. spellhost.cpp uses these unless a test rig is set (SpellHost_TestRig); nothing else calls them.
// Positions and directions in a SpellCtx are body-local on the body the caster stands on (Player::nearest) at that moment.

#include "spellhost.h"
#include "spellrun.h"

#include <string>
#include <vector>

constexpr float kSpellEyeHeightM = 1.6f;    // the aim leaves from the feet + this along the body's up (as a remote's shot, hostserver.cpp)
constexpr float kIfCreatureRangeM = 30.0f;  // GUESS (#2767): at the cast press, `if creature` is true when the aimed creature is this near
constexpr float kSpellTouchSlackM = 1.5f;  // GUESS: added to a touch's reach for the creature's size and its motion (kAnimalReach is 3 + 1.5)

// The caster `id` now. kSpellLocalCaster: the local session (LocalSession(): magic, survival, inventory, player; team
// Teams_Of(PlayerId_Local()); conn 0) holding the selected hotbar cell's item (its id and record). Any other id: the host's remote
// player of that session (Host_SpellCaster, hostserver.h). False: no such player.
bool SpellWorld_Caster(Scene& world, uint64_t id, SpellCaster& out, std::string& heldItem, std::string& heldData);

// (#2597, spec 5.1) One SpellFx message for an effect of `caster`'s cast at `at` (body-local on the caster's body), through
// Host_SpellFx: to the joined players within 150 m and the caster. kind kNetSpellFxDeliver (the particles of `code`) or
// kNetSpellFxLight (a: radius dm, b: tenths of a second; the colour is `code`'s mana kind) or kNetSpellFxBurst (#2808; a: the
// ring's radius dm, the colour is `code`'s mana kind). Nothing when nobody is joined.
void SpellWorld_SendFx(uint64_t caster, uint32_t castId, int kind, const std::string& code, const DVec3& at, uint64_t target, int a, int b);

// ---- P6 (#2820; spec build/spec-spell-phase2.md 4.4): spells that find and affect other players. The server decides all of it. ----

// May a caster's damage reach a player (pure): only when the server plays pvp, the two are not teammates (team 0 is no team:
// nobody's teammate), and no claim protects the target where it stands. Heals ask nothing: they reach any player they meet.
bool SpellWorld_HostileRule(bool pvp, int casterTeam, int targetTeam, bool claimProtects);
// Does a claim protect a player of `targetTeam` standing at `local` on `body` from `casterTeam`'s damage: the target's own team's
// claim always does, from that team's allies too (decisions.md 2026-11-30: "never inside the target's own claim"), and so does
// any claim the caster's team may not act in (the rule a touch on a creature follows, hostserver.cpp ClaimBlocks; ops are not
// exempt here).
bool SpellWorld_ClaimProtects(const std::string& body, Vector3 local, int casterTeam, int targetTeam);
// (#2902) The conditions on the caster's state (pure): Ground = standing on something, Wet = in water, Dark = the sun is below the
// horizon there (sunUp: the sun direction dotted with the up at the caster's feet, as magic.cpp has it), Ley = near a ley line.
constexpr float kSpellLeyRangeM = 40.0f;   // `if_ley`: a ley line this near (the first sight's reach, magicdiscovery.cpp)
bool SpellWorld_StateHolds(SpellCond cond, bool grounded, bool inWater, float sunUp, bool nearLey);
// A player's body (NetId) and feet (body-local) as the server has them. False: no such player, or on no body.
bool SpellWorld_Feet(Scene& world, uint64_t id, uint64_t& body, Vector3& feet);
// (#2918) The caster's cast context as a cast press builds it: body, eye (feet + kSpellEyeHeightM along the body's up) and view direction, body-local; false when the caster is not on a body.
bool SpellWorld_AimCtx(Scene& world, uint64_t caster, SpellCtx& out);
// SpellWorldApi::Hostile for the real world: Host_Pvp(), the two players' teams, the claim at the target's feet. False for the
// caster itself, an unknown or dead player, or one on no body.
bool SpellWorld_Hostile(Scene& world, uint64_t caster, uint64_t player);

// A player a spell can find: its caster id, the body it stands on (NetId), its feet (body-local).
struct SpellPlayerAt { uint64_t id = 0, body = 0; Vector3 feet{}; };
// The players on `body` a spell can find now: the local one (not on a client, not flying, alive) and a host's remote ones (as
// the creatures and the projectile core see them: online, not flying, alive), each at the feet the server has for it.
void SpellWorld_Players(Scene& world, uint64_t body, std::vector<SpellPlayerAt>& out);
// The player half of a touch (pure): the nearest player of `players` on `body`, other than `caster`, whose capsule
// (kProjPlayerRadius, kProjPlayerHeight above its feet along the body's up) the aim segment origin .. origin + dir x reachM
// crosses. Nearest: along the aim; ties: the lower id. at: the point of the aim nearest to it. False: none.
bool SpellWorld_PickPlayer(const std::vector<SpellPlayerAt>& players, uint64_t caster, uint64_t body, Vector3 origin, Vector3 dir,
                           float reachM, uint64_t& id, Vector3& at);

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
    bool Steer(uint32_t carrier, uint64_t hint, float rangeM) override;   // (#2900) `seek`
    bool Where(uint32_t carrier, DVec3& at) override;   // (#2898) a pulse releases its payload from where the carrier is
    // (#2808) A burst: the creatures on the caster's body within radiusM of from.origin (spellcarriers.h). Its ring (SpellFx
    // kind 2) is shown and sent with the code of the first effect it applies: the interpreter applies a burst's effects right
    // after this call, so the ring waits for that Apply (or, when nothing applies, for the next call or the end of the step).
    int Burst(const SpellCtx& from, float radiusM, int max, std::vector<SpellTarget>& hits, std::vector<DVec3>& at) override;
    ~SpellWorld() override;
    bool Hostile(uint64_t caster, uint64_t player) override;   // (#2820) SpellWorld_Hostile

private:
    struct PendingRing { bool on = false; uint64_t caster = 0; DVec3 at{}; int radiusDm = 0; };
    void FlushRing(const std::string& code, uint32_t castId);
    PendingRing ring_;
    Scene& world_;
};

#endif
