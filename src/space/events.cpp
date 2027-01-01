#include "events.h"
#include "audio.h"
#include "playercues.h"
#include "buildtool.h"
#include "gamerng.h"
#include "gameui.h"
#include "net.h"
#include "particles.h"
#include "player.h"
#include "plots.h"
#include "scene.h"
#include "subtitles.h"
#include "trees.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"

#include <raymath.h>
#include <rlgl.h>
#include <algorithm>
#include <cmath>
#include <cstring>
#include <map>
#include <memory>
#include <string>
#include <thread>
#include <vector>

namespace {
    constexpr double kShowerLength = 120.0;
    // (#2716) The players' shower timers: a key per player (a session for a remote player, InterestCentre::who; 0 for a
    // centre with no session: tests) -> the world time (s) of their next shower. kAnyPlayer: a forced shower's meteors.
    constexpr uint32_t kLocalPlayer = 0xFFFFFFFFu, kAnyPlayer = 0xFFFFFFFEu;
    std::map<uint32_t, double> nextShower;
    uint32_t showerFor = kAnyPlayer;
    bool localTimer = true;
    double showerEnd = -1.0, showerStart = -1.0;
    int impactsDone = 0;
    uint32_t showerId = 0, seenShower = 0;   // showers so far (the host's count on a client); the last one this viewer saw
    int impactsAtPlayer = 0, impactsAtCentres = 0; // where the meteorites came down (tests)
    long long lastImpactTick = -1; // the sim tick of the last meteorite that came down (the server soak, #2735)
    bool force = false;
    int streaksDrawn = 0;

    struct Streak { Vector3 from, dir; float life, len; };
    std::vector<Streak> streaks;
    float nextStreak = 0.0f;
    struct Glow { std::string body; Vector3 local; double at; };    // impact flashes and hot meteorites (real seconds)
    std::vector<Glow> glows;

    float Rand() { return (float)GetRandomValue(0, 1000000) / 1000000.0f; } // cosmetic only (streaks); impacts roll GameRng (#316)

    // Metres over the ground below (mountains reach 600 m and more over the sea-level radius).
    float AboveGround(const PlanetField& pf, Vector3 local) {
        const float r = Vector3Length(local);
        return r < 1.0f ? 0.0f : r - pf.radius - std::max(pf.elevation(Vector3Scale(local, 1.0f / r)), 0.0f);
    }

    bool DarkAt(Scene& world, const Planetoid& body, Vector3 local) {
        return Vector3DotProduct(Vector3Normalize(world.sunDirection), body.dirToWorld(Vector3Normalize(local))) < -0.1f;
    }

    // (#2732) A crater's terrain, folded on a worker: the carve took 130-170 ms on the main thread (-O1), each impact.
    // Stage Crater: the bowl folds; once it is in, the meteorite is placed and its foundation folds (Stage Foundation).
    struct Landing {
        uint64_t body = 0; Vector3 bottom; uint8_t rot = 0;
        enum class Stage { Crater, Foundation } stage = Stage::Crater;
        std::shared_ptr<TerrainFold> fold;
    };
    std::vector<Landing> landings;
    int landedLater = 0; // landings finished over later frames, off the main thread (tests)

    void PlaceMeteorite(Planetoid& body, Vector3 bottom, uint8_t rot, std::vector<TerrainEdit>* foundation) {
        if (!body.plots) body.plots = std::make_unique<PlotSet>();
        Plot* plot = body.plots->plotFor(bottom, 0.0f, true);
        if (!plot) return;
        const Part m{ PartType::Meteorite, plot->cellAt(plot->toPlot(bottom)), rot, 0 };
        if (plot->place(m) < 0) return;
        if (!foundation) { BuildTool_LayFoundation(body, *plot, m); return; }
        BuildTool_BeginFoundationBatch();
        BuildTool_LayFoundation(body, *plot, m);
        BuildTool_TakeFoundationBatch(*foundation);
    }

    // Moves each landing on when its fold is done (now: all of them, waiting; for a save). Folded again from the new
    // snapshot when another edit landed meanwhile (PublishTerrainFold refuses a stale base).
    void AdvanceLandings(bool now) {
        for (auto it = landings.begin(); it != landings.end();) {
            Planetoid* body = Planetoid::find(it->body);
            if (!body) { it = landings.erase(it); continue; } // the world changed
            if (!now && !it->fold->done.load(std::memory_order_acquire)) { ++it; continue; }
            if (now) while (!it->fold->done.load(std::memory_order_acquire)) std::this_thread::yield();
            if (!PublishTerrainFold(*body, *it->fold)) {
                if (now) ApplyTerrainEdits(*body, it->fold->edits.data(), it->fold->edits.size(), EditCause::Crater);
                else { it->fold = FoldTerrainEditsAsync(*body, it->fold->edits, EditCause::Crater); ++it; continue; }
            }
            if (it->stage == Landing::Stage::Crater) {
                std::vector<TerrainEdit> foundation;
                PlaceMeteorite(*body, it->bottom, it->rot, &foundation);
                if (!foundation.empty()) {
                    if (now) ApplyTerrainEdits(*body, foundation.data(), foundation.size(), EditCause::Crater);
                    else { it->fold = FoldTerrainEditsAsync(*body, std::move(foundation), EditCause::Crater); it->stage = Landing::Stage::Foundation; ++it; continue; }
                }
            }
            if (!now) ++landedLater;
            it = landings.erase(it);
        }
    }

    // A meteor comes down `dist` m from `me` (body-local: a player or an interest centre) on a bearing. async: its crater
    // and meteorite land over the next frames (#2732); otherwise now (tests that look at the crater at once).
    bool Impact(Scene& world, Planetoid& body, Vector3 me, float dist, float bearing, bool async = true) {
        const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
        if (!pf) return false;
        const Vector3 up = Vector3Normalize(me);
        const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        const Vector3 t2 = Vector3CrossProduct(t1, up);
        const Vector3 d = Vector3Normalize(Vector3Add(up, Vector3Scale(Vector3Add(Vector3Scale(t1, cosf(bearing)), Vector3Scale(t2, sinf(bearing))), dist / pf->radius)));
        const float e = pf->elevation(d);
        if (e < 1.0f) return false;                                          // into the sea
        if (pf->inlandWaterNear(d, 0.0f)) { const float w = pf->waterElevation(d); if (w != PlanetField::kNoWater && w > e - 0.5f) return false; }
        const Vector3 ground = Vector3Scale(d, pf->radius + e);
        // The crater: a carved bowl, its centre 1.2 m under the ground (4.7 m deep at the middle, ~7 m across).
        TerrainEdit c{};
        c.center = Vector3Subtract(ground, Vector3Scale(d, 1.2f));
        c.radius = 3.5f;
        c.carve = true;
        // The meteorite at the bottom, half sunk (its turn rolled now: the gameplay RNG's order doesn't depend on the fold).
        const Vector3 bottom = Vector3Subtract(ground, Vector3Scale(d, 1.2f + 3.5f - 0.6f));
        const uint8_t rot = (uint8_t)GameRng_Int(0, 23);
        if (async) landings.push_back({ (uint64_t)body.id, bottom, rot, Landing::Stage::Crater, FoldTerrainEditsAsync(body, { c }, EditCause::Crater) });
        else { ApplyTerrainEdit(body, c, EditCause::Crater); PlaceMeteorite(body, bottom, rot, nullptr); }
        if (body.trees) body.trees->addClearing(ground, 6.0f);
        ParticleBurst dust;
        dust.kind = ParticleKind::Dust; dust.color = { 110, 95, 80, 220 }; dust.count = 60;
        dust.size = 1.2f; dust.life = 4.0f; dust.speed = 7.0f; dust.spread = 0.8f;
        Particles_Emit(body, ground, dust);
        ParticleBurst sparks;
        sparks.kind = ParticleKind::Debris; sparks.color = { 255, 170, 80, 255 }; sparks.count = 40;
        sparks.size = 0.12f; sparks.life = 2.0f; sparks.speed = 12.0f; sparks.spread = 0.7f;
        Particles_Emit(body, ground, sparks);
        glows.push_back({ body.name, Vector3Add(bottom, Vector3Scale(d, 0.8f)), GameClock() });
        // Heard and announced by the local player when it fell near them (it may have come down by another player).
        const float near = player.nearest == &body ? Vector3Distance(ground, body.toLocalOf(player.position, world.renderOrigin)) : 1e9f;
        if (near < 2000.0f) {
            PlayerCue_Play(PlayerCue::MeteorImpact, std::clamp(1.4f - near / 250.0f, 0.3f, 1.0f));
            const DVec3 atCrater = body.toWorldD(DVec3(ground));
            Subtitles_Event("A meteor came down", true, &atCrater, Audio_GetListener()); // (#4024)
            if (GameUI_InventoryOpen()) GameUI_Toast(TextFormat("A meteor came down %.0f m away", near)); // no captions over a window
        }
        // A last streak, down onto it.
        const Vector3 g = body.toWorld(ground);
        const Vector3 dirDown = Vector3Normalize(Vector3Subtract(g, Vector3Add(g, Vector3Add(Vector3Scale(body.dirToWorld(d), 500.0f), Vector3Scale(body.dirToWorld(t1), 300.0f)))));
        streaks.push_back({ Vector3Subtract(g, Vector3Scale(dirDown, 520.0f)), dirDown, 0.6f, 160.0f });
        return true;
    }
}

void Events_FinishLandings() { AdvanceLandings(true); }
int Events_PendingLandings() { return (int)landings.size(); }
int Events_LandedLater() { return landedLater; }
void Events_Reset() { landings.clear(); nextShower.clear(); showerFor = kAnyPlayer; showerEnd = showerStart = -1.0; showerId = 0; seenShower = 0; impactsDone = 0; streaks.clear(); glows.clear(); force = false; impactsAtCentres = impactsAtPlayer = 0; }
bool Events_ShowerOn() { return WorldTime() < showerEnd; }
long long Events_LastImpactTick() { return lastImpactTick; }
void Events_ForceShower() { force = true; }
void Events_SetLocalPlayerTimer(bool on) { localTimer = on; if (!on) nextShower.erase(kLocalPlayer); }
int Events_PlayerTimers() { return (int)nextShower.size(); }
int Events_Streaks() { return streaksDrawn; }
uint32_t Events_ShowerCount() { return showerId; }
void Events_ImpactTargets(int& atPlayer, int& atCentres) { atPlayer = impactsAtPlayer; atCentres = impactsAtCentres; }
EventsShower Events_GetShower() { return { showerStart, showerEnd, showerId }; }
void Events_ApplyShower(const EventsShower& s) { // a client: the host's shower, as sent
    if (s.id != showerId) impactsDone = 2;    // the host lands this shower's meteorites and sends the edits
    showerStart = s.start; showerEnd = s.end; showerId = s.id;
}

// The authority's part (#2716, user 2026-11-30; #316): each player's timer brings a shower 1-2 hours of world time after
// their last, rolled on the gameplay RNG; its two meteorites come down near that player. One shower at a time, seen by
// everyone under a dark sky.
static double ShowerGap() { return kMeteorShowerMinGapSeconds + (kMeteorShowerMaxGapSeconds - kMeteorShowerMinGapSeconds) * GameRng_Unit(); }
static void SimulateShowers(Scene& world) {
    const double now = WorldTime();
    // Who is here: the local player (not a --host server's stand-in) and every interest centre (the other players).
    struct Target { uint32_t key; Planetoid* body; Vector3 local; bool centre, ground; };
    std::vector<Target> here;
    auto onGround = [](Planetoid* b, Vector3 local) {
        const auto* pf = b ? dynamic_cast<const PlanetField*>(b->field.get()) : nullptr;
        return pf && AboveGround(*pf, local) < 400.0f;
    };
    if (localTimer) {
        Planetoid* b = player.nearest;
        const Vector3 me = b ? b->toLocalOf(player.position, world.renderOrigin) : Vector3{};
        here.push_back({ kLocalPlayer, b, me, false, b && !player.flyMode && onGround(b, me) });
    }
    for (const InterestCentre& c : gInterestCentres) {
        Planetoid* b = Planetoid::find(c.body);
        here.push_back({ c.who, b, c.local, true, onGround(b, c.local) });
    }
    auto present = [&](uint32_t key) { for (const Target& t : here) if (t.key == key) return true; return false; };
    // The timers, in key order (deterministic): a newcomer's first wait; one who was away when due is dropped (a fresh wait
    // when they come back; session ids restart with the server, so only the local player's timer is saved); a due one
    // starts a shower when none is on (else on a frame after it ends). After a world-time jump each fires at most once.
    for (const Target& t : here) if (!nextShower.count(t.key)) nextShower[t.key] = now + ShowerGap();
    for (auto it = nextShower.begin(); it != nextShower.end();) {
        if (now >= it->second && !present(it->first)) it = nextShower.erase(it); else ++it;
    }
    for (auto& [key, at] : nextShower) {
        if (now < at) continue;
        if (force || now < showerEnd) continue;
        showerStart = now; showerEnd = now + kShowerLength; impactsDone = 0; ++showerId; showerFor = key;
        at = now + ShowerGap();
        printf("events: meteor shower %u for %s (next in %.0f min)\n", showerId, key == kLocalPlayer ? "the local player" : TextFormat("player %u", key), (at - now) / 60.0);
    }
    if (force) { showerStart = now; showerEnd = now + kShowerLength; impactsDone = 0; ++showerId; showerFor = kAnyPlayer; force = false; }
    if (now >= showerEnd) return;
    const double f = (now - showerStart) / kShowerLength;
    if (!((impactsDone == 0 && f > 0.33) || (impactsDone == 1 && f > 0.72))) return;
    ++impactsDone;
    // Where it comes down: by the player it is for (a forced one: any player on the ground, picked by the same RNG).
    std::vector<const Target*> targets;
    for (const Target& t : here) if (t.ground && (showerFor == kAnyPlayer || t.key == showerFor)) targets.push_back(&t);
    if (targets.empty()) { // unseen; (#2735) how far up the nearest candidate was, to tell "nobody here" from "all airborne"
        float lowest = INFINITY;
        for (const Target& t : here)
            if (const auto* pf = t.body ? dynamic_cast<const PlanetField*>(t.body->field.get()) : nullptr) lowest = std::min(lowest, AboveGround(*pf, t.local));
        printf("events: meteor %d burns up: its player isn't on the ground (%zu players here, the lowest %.0f m up)\n", impactsDone, here.size(), lowest);
        return;
    }
    const Target& t = *targets[GameRng_Int(0, (int)targets.size() - 1)];
    const char* who = t.centre ? "an interest centre" : "the local player";
    for (int tries = 0; tries < 6; ++tries) { // where it lands changes the world: the authority rolls it (#316)
        const float dist = 80.0f + 100.0f * GameRng_Unit(), bearing = GameRng_Unit() * 2.0f * PI;
        if (Impact(world, *t.body, t.local, dist, bearing)) {
            ++(t.centre ? impactsAtCentres : impactsAtPlayer);
            lastImpactTick = SimTick();
            printf("events: meteor %d came down %.0f m from %s (tick %lld)\n", impactsDone, dist, who, lastImpactTick);
            return;
        }
    }
    printf("events: meteor %d fell into water near %s\n", impactsDone, who);
}

void Events_Update(Scene& world, float dt) {
    if (!landings.empty()) { PROFILE_SCOPE("events: landings"); AdvanceLandings(false); } // (#2732) craters folded on a worker
    if (Net_IsAuthority()) SimulateShowers(world);
    // The viewer's part (cosmetic, per client): the caption and streaks, where this player's sky is dark.
    Planetoid* body = player.nearest;
    const auto* pf = body ? dynamic_cast<const PlanetField*>(body->field.get()) : nullptr;
    if (!pf || player.flyMode) return;
    const Vector3 me = body->toLocalOf(player.position, world.renderOrigin);
    if (AboveGround(*pf, me) > 400.0f) return;                             // on the ground (or near it) only
    const double now = WorldTime();
    if (now < showerEnd && DarkAt(world, *body, me)) {
        if (seenShower != showerId) {
            seenShower = showerId;
            Subtitles_Event("A meteor shower lights up the sky", true, nullptr, Audio_GetListener()); // (#4024) the whole sky: no direction
            if (GameUI_InventoryOpen()) GameUI_Toast("A meteor shower lights up the sky"); // no captions over a window
            if (const int boom = Audio_Sound("thunder_far"); boom >= 0) // (#4024) the boom carries the shower too
                Audio_PlaySound(boom, AudioBus::Effects, AudioPriority::Normal, 0.7f, 1.0f);
            else Audio_Play(Sfx::Dig, 0.7f, 0.2f); // (#4024) the old engine has no thunder: a deep boom
        }
        if ((nextStreak -= dt) <= 0.0f) { // a streak high over the player, crossing the sky
            nextStreak = 0.12f + 0.35f * Rand();
            const Vector3 up = body->dirToWorld(Vector3Normalize(me));
            const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
            const Vector3 t2 = Vector3CrossProduct(t1, up);
            const float a = Rand() * 2.0f * PI, b = Rand() * 2.0f * PI;
            const Vector3 from = Vector3Add(world.camera.position, Vector3Add(Vector3Scale(up, 500.0f + 300.0f * Rand()), Vector3Add(Vector3Scale(t1, 900.0f * cosf(a)), Vector3Scale(t2, 900.0f * sinf(a)))));
            const Vector3 dir = Vector3Normalize(Vector3Add(Vector3Scale(up, -0.35f), Vector3Add(Vector3Scale(t1, cosf(b)), Vector3Scale(t2, sinf(b)))));
            streaks.push_back({ from, dir, 0.5f + 0.4f * Rand(), 90.0f + 120.0f * Rand() });
        }
    }
    for (Streak& s : streaks) { s.from = Vector3Add(s.from, Vector3Scale(s.dir, 900.0f * dt)); s.life -= dt; }
    streaks.erase(std::remove_if(streaks.begin(), streaks.end(), [](const Streak& s) { return s.life <= 0.0f; }), streaks.end());
    glows.erase(std::remove_if(glows.begin(), glows.end(), [](const Glow& g) { return GameClock() - g.at > 90.0; }), glows.end());
}

void Events_Draw3D(Scene& world) {
    (void)world;
    if (streaks.empty()) return;
    rlDrawRenderBatchActive();
    for (const Streak& s : streaks) {
        const Vector3 tail = Vector3Subtract(s.from, Vector3Scale(s.dir, s.len));
        const unsigned char a = (unsigned char)std::clamp(s.life * 400.0f, 0.0f, 255.0f);
        DrawLine3D(tail, s.from, Color{ 255, 240, 200, a });
        DrawLine3D(Vector3Add(tail, { 0.0f, 0.6f, 0.0f }), Vector3Add(s.from, { 0.0f, 0.6f, 0.0f }), Color{ 255, 200, 140, (unsigned char)(a / 2) });
        ++streaksDrawn;
    }
    rlDrawRenderBatchActive();
}

void Events_AddLights(Scene& world) {
    Planetoid* body = player.nearest;
    if (!body) return;
    for (const Glow& g : glows) {
        if (g.body != body->name) continue;
        const float t = (float)(GameClock() - g.at);
        LocalLight L;
        L.position = body->toWorld(g.local);
        if (t < 1.5f) { L.range = 40.0f; L.color = { 1.0f, 0.85f, 0.6f }; L.intensity = 4.0f * (1.0f - t / 1.5f) + 1.0f; } // the flash
        else { L.range = 9.0f; L.color = { 1.0f, 0.45f, 0.15f }; L.intensity = 1.6f * (1.0f - t / 90.0f); }               // still hot
        world.localLights.push_back(L);
    }
}

// "events_meteor -1 start end id impacts for" (#316: the shower is world state; the first field was the 10-minute bucket
// until #2716, `for` the player it is for) and "events_meteor_next time" (#2716: the local player's next shower; -1 none).
void Events_Save(FILE* f) {
    fprintf(f, "events_meteor -1 %.3f %.3f %u %d %u\n", showerStart, showerEnd, showerId, impactsDone, showerFor);
    const auto me = nextShower.find(kLocalPlayer);
    fprintf(f, "events_meteor_next %.3f\n", me == nextShower.end() ? -1.0 : me->second);
}
bool Events_LoadLine(const char* tok, FILE* f) {
    if (strcmp(tok, "events_meteor_next") == 0) {
        double at = -1.0;
        if (fscanf(f, " %lf", &at) == 1 && at >= 0.0 && localTimer) nextShower[kLocalPlayer] = at;
        return true;
    }
    if (strcmp(tok, "events_meteor") != 0) return false;
    char line[256] = {};
    if (!fgets(line, sizeof line, f)) return true;
    long long b = -1; double s = -1.0, e = -1.0; unsigned id = 0, who = kAnyPlayer; int done = 0;
    const int n = sscanf(line, " %lld %lf %lf %u %d %u", &b, &s, &e, &id, &done, &who);
    if (n >= 5) { showerStart = s; showerEnd = e; showerId = id; seenShower = id; impactsDone = done; showerFor = n == 6 ? who : kAnyPlayer; }
    return true;
}

bool Events_TestImpact(Scene& world, Planetoid& body, float dist, float bearing) {
    return Impact(world, body, body.toLocalOf(player.position, world.renderOrigin), dist, bearing, false); // the crater at once
}

std::vector<std::pair<std::string, int>> Events_MeteoriteLoot() {
    std::vector<std::pair<std::string, int>> out;
    out.push_back({ "nickel_iron_ore", GameRng_Int(6, 10) });
    if (GameRng_Int(0, 99) < 35) out.push_back({ "platinum_ore", 2 });
    if (GameRng_Int(0, 99) < 12) out.push_back({ "iridium_ore", 1 });
    if (GameRng_Int(0, 99) < 15) out.push_back({ "meteoric_iron_ore", GameRng_Int(1, 2) }); // (#4308)
    return out;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(AudioToastCues, ShowerBoomNameResolves) {
    EXPECT_TRUE(Audio_HasProcedural("thunder_far")) << "the shower cue (#4024)";
}

TEST(MeteoriteLoot, IsSeededAndGivesMeteoricIronNowAndThenWithoutLosingNickelIron) {
    auto run = [](uint64_t seed) {
        GameRng_Seed(seed);
        std::vector<std::pair<std::string, int>> all;
        for (int i = 0; i < 400; ++i) { auto l = Events_MeteoriteLoot(); all.insert(all.end(), l.begin(), l.end()); all.push_back({ "|", 0 }); }
        return all;
    };
    const auto a = run(4308), b = run(4308);
    EXPECT_EQ(a, b) << "the same seed rolls the same loot";
    int meteors = 0, withIron = 0, nickelFirst = 0; bool inIron = false;
    for (const auto& [id, n] : a) {
        if (id == "|") { ++meteors; withIron += inIron; inIron = false; continue; }
        if (id == "meteoric_iron_ore") { inIron = true; EXPECT_GE(n, 1); EXPECT_LE(n, 2); }
        if (id == "nickel_iron_ore") { ++nickelFirst; EXPECT_GE(n, 6); EXPECT_LE(n, 10); }
    }
    EXPECT_EQ(nickelFirst, meteors) << "every meteorite still gives nickel-iron";
    EXPECT_GT(withIron, 20) << "about 15% of 400 carry meteoric iron";
    EXPECT_LT(withIron, 120);
    EXPECT_NE(a, run(4309)) << "another seed rolls another run";
}
#endif
