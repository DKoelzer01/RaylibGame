#include "hostserver.h"
#include "contraption.h" // (#3839)
#include "headless.h"
#include "conjurefield.h"
#include "compress_safe.h"
#include "researchgate.h"
#include "undergroundsites.h"
#include "netinterest.h"
#include "rocktug.h"
#include "netguard.h"
#include "textsafe.h"
#include "tome.h"
#include "burdensymptoms.h"
#include "spellhost.h"
#include "trader.h"
#include "caravan.h" // (#3781) the visiting caravan, for BarterRequest
#include "barterui.h"
#include "focusbooks.h"
#include "foci.h"
#include "fluid.h"
#include "envflag.h"
#include "research.h"
#include "gputimer.h"
#include "events.h"
#include "joininfo.h"
#include "net.h"
#include "netproto.h"
#include "projectiles.h"
#include "ranged.h"
#include "scene.h"
#include "simclock.h"
#include "survival.h"
#include "damagenumbers.h" // (#3391) DamageNumbers_Split
#include "armour.h"
#include "world.h"
#include "worldgenparams.h"
#include "player.h"
#include "playersession.h" // (#3421) the host's own player
#include "netclient.h"
#include "terraintool.h"
#include "buildtool.h"
#include "belttool.h" // (#2054) belt runs laid and taken up for clients
#include "microledger.h" // (#3405) microblock charges and refunds in centi
#include "microstamp.h"
#include "alchemy.h" // (#1400) phials and jars used on a vessel
#include "machineact.h" // (#1684) the dungeon action codes
#include "dungeontraps.h"
#include "plots.h"
#include "strata.h" // (#3678) kRockSeqJoinLine
#include "rocket.h" // (#5538) AboardAllowed: what counts as a craft
#include "s0terrain.h" // (#5827) kJoinLine
#include "decor.h" // (#3244) decor material bounds
#include "machinetiers.h"
#include "factory.h"
#include "settlementfood.h" // (#3780) SettlementFood_HandInsert
#include "settlerarrival.h" // (#5576) Arrival_Ask
#include "settlerbody.h"    // (#5576) Settlers
#include "settlers.h"       // (#5576) Settler_BasePlot
#include "treeplants.h" // (#4325)
#include "gamerng.h"
#include "tools.h"
#include "composed.h"
#include "assemblywin.h"
#include "animals.h"
#include "creatures.h"
#include "footsteps.h" // (#1224) players' step noise for creature hearing
#include "suit.h"
#include "combat.h"
#include "menus.h" // settings.mpName
#include "flares.h"
#include "research.h"
#include "teamquests.h"
#include "spelllibrary.h"
#include "teamstore.h"
#include "navigation.h"
#include "recipebook.h"
#include "craftplan.h"
#include "skills.h"
#include "skillplay.h" // (#3377) the swap range: a camp, bed or bench at the player's feet
#include "gearbenchplay.h" // (#3353) the anvil's reach and the bench action on the server's copy
#include "magicsight.h"
#include "magicdiscovery.h"
#include "forbiddenmagic.h"
#include "burden.h"
#include "magic.h"
#include "leygrid.h"
#include "manafield.h"
#include "potions.h"
#include "shrine.h"    // (#5327) a joined player's night cure
#include "transmute.h" // (#5327) and hand-take strain
#include "ritual.h"    // (#5443) a joined player's ritual
#include "glyphritual.h" // (#5443) and glyph
#include "glyphui.h"     // (#5443) kGlyphCircleTier
#include "playerrecord.h"
#include "inventory.h"
#include "farming.h"
#include "claims.h"
#include "multiblock.h"
#include "serveradmin.h"
#include "trees.h"
#include "structures.h" // (#1641 slice 2c) breakable props
#include <cmath>
#include <map>
#include <ctime>
#include <future>
#include <chrono>
#include <filesystem>
#include "playerinput.h"
#include "worldtypes.h"
#include "voxel.h"
#include "erosion.h"
#include <raymath.h>
#include <deque>

#include <raylib.h>
#include <algorithm>
#include <functional>
#include "gamesave.h"
#include "playerrecord.h"
#include "melee.h"
#include <cstdio>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>

extern const char* kGameVersion; // "<branch> <commit>" (cmake/game_version.cmake, #501)
#include "utils/logger.h"
#include <cstdarg>
#include "buildcommit.h"
#include "ruincache.h" // (#2072)

namespace {
    // (#1916) A connection's life (connect, refusal, join, join sync, kick, disconnect): on stdout as "host: ..." as before
    // (the console, Pterodactyl, tools/test_server.sh) and in log.txt under [Host], so a join can be read back afterwards.
#if defined(__GNUC__)
    __attribute__((format(gnu_printf, 1, 2)))
#endif
    void HostLog(const char* fmt, ...) {
        char b[1024];
        va_list a; va_start(a, fmt); vsnprintf(b, sizeof b, fmt, a); va_end(a);
        printf("host: %s\n", b);
        LOG_INFO("Host", "%s", b);
    }
    bool listening = false;
    int joins = 0;
    std::set<uint32_t> localClients;                   // tests: client connections opened in this process
    std::unordered_map<uint32_t, std::vector<NetMessage>> localInbox;
    double autosaveSeconds = 0.0, lastSave = -1.0;
    int autosaves = 0;
    std::string password;
    int maxPlayers = 8;
    bool pvp = false; // (#2820) --pvp: players of other teams may hurt each other with spells; off by default

    // The connection lifecycle (#321). A peer is a connection; a session is a player, kept by name for the server's
    // run, so a reconnect under the same name gets its session (and later its PlayerSession) back.
    struct Peer { uint32_t session = 0; bool joined = false; double lastHeard = 0.0, firstHeard = 0.0; NetGuard guard; // guard, firstHeard: #349
                  bool inGame = false; }; // (#1033) its first input came: the client is past its world load
    std::unordered_map<uint32_t, Peer> peers;          // by connection
    struct Session {
        uint32_t id = 0; std::string name; uint32_t conn = 0; bool online = false;
        std::string uuid;            // (#346) the player's id: their record; a reconnect is by it, not the name
        MsgLoadout loadout;          // what the player holds and wears (#750), kept across a reconnect
    };
    std::vector<Session> sessions;
    // #326 / #345: the dedicated server's hooks (main.cpp sets them in --server mode).
    std::string motd;
    std::function<bool(const std::string& name, const std::string& address, const std::string& uuid, std::string& why)> joinCheck; // (#1868: and the id)
    std::function<void(uint32_t session, const std::string& name, const std::string& text)> chatHandler;
    std::function<void(const char* what, uint32_t session, const std::string& detail)> eventHook;
    uint32_t nextSession = 1;
    constexpr double kTimeoutSeconds = 15.0;           // nothing heard (pings come every second): gone
    // (#1033) A client that joined but hasn't sent an input yet is loading the world: one long frame there (the spawn load
    // took ~37 s on the runner) sends no pings. It gets longer before it counts as gone (a closed connection is still
    // noticed at once by the transport). 120 s: the user's choice (2026-11-20), room for slow machines.
    constexpr double kLoadingTimeoutSeconds = 120.0;

    // Players (#327): the server's own simulation of every session's player, from the inputs its client sends (one a sim
    // step; none waiting: the last keys stay held). Kept across a reconnect: the player is where they left.
    struct Remote {
        Player player;
        // (#844) The player's body-local state after its last step (or its spawn): a player is stepped only by its inputs,
        // and in a gap (a client loading the world, a stall) its world-frame velocity doesn't turn with the planet, so the
        // first step after it landed on ground that had moved on (a 36 m/s "fall" at --time-scale 60). Re-applied before a
        // step after a gap, so the player rides its body through it. restSpawns: a respawn or teleport makes it stale.
        Player::NetState rest{};
        bool restValid = false;
        int restSpawns = 0;
        // (#5538) The ride the host accepted (AboardAllowed): on until a step without `aboard`, or a respawn.
        bool riding = false, rideFlies = false; // rideFlies: the craft can leave its pad, so its poses aren't bounded
        bool rideMoved = false; // it left where it was boarded
        uint64_t rideBody = 0, rideFromBody = 0; DVec3 rideAt{}, rideFrom{};
        std::vector<std::pair<uint64_t, DVec3>> rideEnds; // where flights ended: the host never sees a craft land
        long long restTick = 0;
        std::deque<MsgInput> inputs;
        uint32_t lastApplied = 0;   // the client tick of the last input stepped (the owner replays the ones after)
        uint32_t lastQueued = 0;    // the newest input tick received (redundant copies of older ones are skipped)
        uint64_t lastHeld = 0;      // (#334) the held actions of the last input stepped
        uint64_t carried = 0;       // presses of inputs dropped from a full queue, for the next step
        double budget = 0.0;        // steps it may take (earned at real time, capped: a fast client can't run ahead)
        long long tick = 0;         // the server sim tick the budget has been earned to
        Vector3 forwardLocal{ 0, 0, 1 };
        uint8_t action = 0; float actionPhase = 0.0f; // the hands, from the newest input packet (relayed, #750)
        // Terrain edits (#329): the player's inventory as the server keeps it (yields go in, placing is paid from it; the
        // client mirrors it from InventoryDelta), and a stroke budget (a token per tool cooldown, a short burst allowed).
        Inventory inventory;
        // #337: its survival, simulated here with each input stepped (oxygen, power, food, temperature, falls, hits, death and
        // respawn), and its suit's numbers (the starting suit until suits are replicated, #331).
        SurvivalState survival;
        ArmourWorn armourSent;       // (#5914) the worn set the client last got
        SuitStats suitStats = Suit_StatsOf(SuitState{});
        bool deathHandled = false;   // (#804) this death's drops are done (a grave, losses, or none)
        bool inNight = false; int deathsAtDusk = 0; // (#338) a night survived (dark fell and day came back without a death)
        std::unordered_set<uint64_t> tilesAlone; // (#338 tests) the map tiles this player revealed itself, this session (logged on leaving)
        double editTokens = 2.0, editTokensAt = -1.0;
        double partTokens = 4.0, partTokensAt = -1.0; // building (#330): placing and breaking, a few a second
        PlayerRecordMeta record;    // (#346) their record's id, name, times, and the lines the server keeps as text
        bool creative = false;        // (#823) /gamemode creative (ops): building, digging and placing cost nothing; it may fly
        SkillState skills;           // (#920) XP and perks, counted here from what the server sees (strokes); saved in the record
        bool skillsDirty = true;     // (#920) to send (SkillState): at the join, after XP changes (at most every 2 s; a level-up at once)
        double skillsSentAt = -1e9;
        MagicPlayerState magic;      // (#2400) sight, pool, aspects, studies, strain and burden: this player's, saved in the record
        PotionState potions;         // (#2400) potions running, the cleansing draught's day
        MagicPlayerState magicSeen;  // (#2400, #5300) the state the client last got, drifted since as the client drifts it
        PotionState potionsSeen;
        bool magicSynced = false;    // (#2400) false: none sent yet (send at the join)
        double magicSentAt = -1e9;
        double studiedAt = -1e9;     // (#5327) wall time of the last study counted
        bool badGlyphLogged = false; // (#5443) its first unreadable glyph cast is logged, the rest only refused
        ShrineNight shrineNight;     // (#5327) the night so far for its shrine cure (not saved, as the local one isn't)
        double joinedAt = 0.0;     // (play time, added at the next write)
        int staggersSent = 0;       // (#5840) poise.staggers last reported to its client (StepRemotes / ApplyRemoteHit)
        double lastFellAt = -1e9;   // (#335) its last plant felled (the fell rate)
        double lastSoftLanding = -1e9; // (#3907) sim time of its last soft landing that paid Athletics XP
        double walked = 0.0;        // (#5648) m walked on the ground toward its next walk_10m
        uint64_t farmHash = 0;      // (#335) the farm fields last sent to it
        std::string gravesSeen; // (#3700) last MsgGraves bytes sent to this client
        std::string caravanSeen; // (#3700) last MsgCaravanState bytes sent to this client (seq zeroed)
        std::string settlersSeen; long long settlersAt = 0; // (#5576) the last SettlerState sent (seq zeroed), and when
        std::string walletSeen;  // (#5643) last MsgWallet bytes sent to this client
        uint32_t lastBarterReq = 0; // (#3781) the last caravan barter reqId this session sent
        bool aboard = false; // (#3859) its last stepped input was a rider's seat pose
        uint32_t lastTradeReq = 0; // (#4032) the last trade reqId this session sent; at or below it is a replay
        DepthTracker depthTracker; long long depthNextTick = 0; // (#3770) depth milestone, in memory only
        long long siteNextTick = 0; // (#3770) site-enter scan, once a second per remote, in memory only
    };
    std::unordered_map<uint32_t, Remote> remotes;      // by session
    // (#1868) The item a player really holds: its loadout's, when the inventory the server keeps for it has one; else hands ("").
    // Read where it counts (digging, felling, hitting), so an item that left the inventory after the loadout came stops too.
    // Slots are matched by id (not Inventory::count: tools that carry item data are left out of counts). Creative players may
    // take any item from the Catalog, so their loadout stands as sent.
    bool InventoryHolds(const Inventory& inv, const std::string& id) {
        for (const InvSlot& s : inv.grid()) if (!s.empty() && s.id == id) return true;
        return false;
    }
    std::string HeldItem(uint32_t session) {
        std::string held;
        for (const Session& s : sessions) if (s.id == session) held = s.loadout.held;
        if (held.empty()) return held;
        const auto rit = remotes.find(session);
        if (rit == remotes.end()) return "";
        return rit->second.creative || InventoryHolds(rit->second.inventory, held) ? held : std::string();
    }
    int loadoutsRefused = 0; // (#1868) loadouts naming an item the player doesn't have (tests)
    void RemoteXp(uint32_t session, const char* event, double n = 1.0); // (#920) XP for a remote player's event (below)
    void TeamXp(uint32_t session, const char* event, double n);         // (#920) and teammates' share of it (below)
    // (#920) A remote player's perk multipliers by stat name (Skills_Stat on the skills the server keeps for them).
    std::function<float(const char*)> StatsOf(const Remote& rm) {
        const SkillState* s = &rm.skills;
        return [s](const char* name) { return (float)Skills_Stat(*s, name); };
    }
    long long lastSnapshot = 0;
    constexpr int kSnapshotEvery = 2;                  // sim steps (60 Hz) per snapshot: 30 Hz (ADR #309)
    constexpr size_t kMaxQueuedInputs = 120;           // 2 s of inputs waiting: more and the oldest go (keeping their presses)
    constexpr double kMaxBudget = 30.0;                // steps a player may catch up at once (0.5 s of hitch or burst)
    const int kMaxStepsPerFrame = getenv("RAYLIBGAME_REMOTE_STEPS_PER_FRAME") ? std::max(1, atoi(getenv("RAYLIBGAME_REMOTE_STEPS_PER_FRAME"))) : 2; // (#768) catch-up a frame

    Planetoid* StartBody(Scene& world) {
        for (auto& o : world.objects) if (auto* p = dynamic_cast<Planetoid*>(o.get())) return p;
        return nullptr;
    }
    void SpawnRemote(Scene& world, uint32_t session) {
        Planetoid* body = StartBody(world);
        const auto* pf = body ? dynamic_cast<const PlanetField*>(body->field.get()) : nullptr;
        if (!body || !pf) return;
        // Beside the start, 3 m apart by session (never inside each other).
        const Vector3 start = pf->findSpawnDir(body->seed);
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, start));
        const Vector3 dir = Vector3Normalize(Vector3Add(start, Vector3Scale(east, 3.0f * (float)session / pf->radius)));
        Remote& r = remotes[session];
        r.player.spawnOn(world, *body, body->dirToWorld(dir));
        r.player.flyAllowed = false; // (#781) fly mode is noclip: never for a client's server-side player (admins later, #345)
        r.tick = SimTick();
    }
    // A player is stepped only by its own inputs, one step each, in order (as Source runs a player's usercmds): the server
    // walks exactly the path the client predicted, whatever the arrival times. No input waiting: the player holds still in
    // its body's frame (the ground or air anchor carries it with the planet) until the next arrives. A hitch or a burst is
    // caught up at once, but only as fast as real time allows (a budget earned per server tick, at most kMaxBudget), so
    // a client sending too many inputs can't run faster than anyone else. (Repeating the keys while an input was late,
    // then dropping one to catch up, put the server off the client's path after every long frame: metres, with jumps.)
    constexpr long long kRestGapTicks = 6; // (#844) 0.1 s without a step counts as a gap (steps come 2 a frame at most)
    bool RestGapOff() { static const bool off = getenv("RAYLIBGAME_REST_GAP") && atoi(getenv("RAYLIBGAME_REST_GAP")) == 0; return off; } // A/B
    // (#1922) A creative flyer's step: the pose its client flew to. Player::update's fly path moves world.camera (the
    // player's own view), so on the server it flew the host's camera and the remote stayed put: the client's next state
    // from us was far behind and pulled it back. Only creative players fly; it's their mode, so their pose is trusted.
    bool FlyPoseTo(Scene& world, Player& p, const MsgInput& m) {
        Player::NetState s;
        if (!p.netState(world, s)) return false;
        s.body = m.flyBody; s.local = m.flyLocal; s.vel = { m.fvx, m.fvy, m.fvz }; s.grounded = false;
        if (!p.applyNetState(world, s)) return false; // (that body isn't here)
        p.flyMode = true;
        return true;
    }
    // (#5538) May this player's pose be taken as a rider's? The host simulates no craft: it knows the rocket plots as built,
    // and where this player's own flights ended. So boarding is checked (player and seat pose near such a craft), and a
    // craft that can't fly (no engine or guidance) stays bounded to it; a flying one's poses can't be checked here.
    constexpr double kBoardReach = 10.0;   // m, the player to the craft: the cockpit aim reaches 7, the seat sits above
    constexpr double kSeatReach = 4.0;     // m, the pose to the craft's cells (the seat; the spot stepped off to)
    constexpr double kRideEndReach = 20.0; // m, around where a flight ended (the exit spot is beside the rocket)
    // The velocity is zeroed except in a flight already accepted: a pad or boarding pose must not launch the player.
    // A flight outlives a respawn here (a rider has no cockpit life support on the host, so its copy may die aboard).
    bool AboardAllowed(Player& p, Remote& r, MsgInput& m) {
        if (r.creative) return true; // (it may fly there anyway, #1922)
        Planetoid* b = Planetoid::findNet(m.flyBody);
        if (!b) return false;
        bool ok = r.riding && r.rideFlies, flies = ok;
        if (!ok) m.fvx = m.fvy = m.fvz = 0.0f;
        DVec3 feet;
        if (!ok && p.bodyLocal(feet) == b) {
            for (const auto& [body, at] : r.rideEnds)
                if (body == m.flyBody && (m.flyLocal - at).length() * b->scale <= kRideEndReach && (feet - at).length() * b->scale <= kRideEndReach) ok = flies = true;
            if (!ok && b->plots) for (const auto& pl : b->plots->plots) {
                if (std::none_of(pl->parts.begin(), pl->parts.end(), [](const Part& q) { return q.type == PartType::Cockpit; })) continue;
                double seat = 1e30, stand = 1e30;
                for (const auto& [c, ref] : pl->cells) {
                    const DVec3 cell(pl->toBody({ (c.x + 0.5f) * kCellSize, (c.y + 0.5f) * kCellSize, (c.z + 0.5f) * kCellSize }));
                    seat = std::min(seat, (m.flyLocal - cell).length() * b->scale);
                    stand = std::min(stand, (feet - cell).length() * b->scale);
                }
                if (seat > kSeatReach || stand > kBoardReach) continue;
                const RocketStats st = Rocket_Stats(*pl, b);
                ok = true; flies = flies || (st.engines > 0 && st.guidance > 0);
            }
        }
        if (!ok) return false;
        if (!r.riding) { r.rideMoved = false; r.rideFromBody = m.flyBody; r.rideFrom = m.flyLocal; }
        // Judged on the pose before this one: the last is the exit spot, beside the craft even when it never moved.
        else if (r.rideBody != r.rideFromBody || (r.rideAt - r.rideFrom).length() * b->scale > kSeatReach) r.rideMoved = true;
        r.riding = true; r.rideFlies = flies; r.rideBody = m.flyBody; r.rideAt = m.flyLocal;
        return true;
    }
    // A step without `aboard`: the ride is over. A flown craft is now wherever the last pose put it.
    void EndRide(Remote& r) {
        if (r.riding && r.rideFlies && r.rideMoved) {
            const Planetoid* b = Planetoid::findNet(r.rideBody);
            r.rideEnds.erase(std::remove_if(r.rideEnds.begin(), r.rideEnds.end(), [&](const auto& e) { return b && e.first == r.rideBody && (e.second - r.rideAt).length() * b->scale <= kRideEndReach; }), r.rideEnds.end());
            r.rideEnds.emplace_back(r.rideBody, r.rideAt);
            if (r.rideEnds.size() > 8) r.rideEnds.erase(r.rideEnds.begin());
        }
        r.riding = false;
    }
    // (#3701) A rider's step: a player aboard a craft (ship pilot seat, rocket cockpit) is moved by the craft, so the
    // host's copy takes the seat pose the client sends (the fly pose fields, #1922) instead of stepping from the spot
    // it boarded at: the exit then reconciles at the exit spot, not a snap-back of the ride's length.
    bool RiderPoseTo(Scene& world, Player& p, const MsgInput& m) {
        Player::NetState s;
        if (!p.netState(world, s)) return false;
        s.body = m.flyBody; s.local = m.flyLocal; s.vel = { m.fvx, m.fvy, m.fvz }; s.grounded = false;
        if (!p.applyNetState(world, s)) return false; // (that body isn't here)
        p.flyMode = false; // a rider is not a flyer: StateOf's fly flag stays off
        return true;
    }
    uint8_t Host_DamageStatusByte(const DamageEvent& e) { // (#4021) Status_FromHit as the wire byte; 0 when combat 1 is off
        if (!Combat1_On()) return 0;
        return (uint8_t)Status_FromHit(e.type, e.status, e.heavy, e.fromBehind, e.kind == DamageKind::Bite);
    }
    // (#4021) A remote's status timers and their damage over time, as Combat_Step runs them for the local player; the
    // health reaches its client in Vitals.
    void Host_StepRemoteStatus(Remote& r, float dt) {
        SurvivalState& sv = r.survival;
        if (!Combat1_On()) { r.player.statusSpeed = 1.0f; return; } // as Combat_Step's else branch
        if (sv.dead) return;
        const float dot = Status_Step(sv.status, dt, r.player.inWater, sv.resist);
        if (dot > 0.0f && !sv.invulnerable) {
            sv.health -= dot;
            sv.lastHarm = sv.status.poison > 0.0f ? "poison" : sv.status.burn > 0.0f ? "burn" : "bleed";
        }
        r.player.statusSpeed = Status_SpeedFactor(sv.status); // chilled 0.7, frozen 0, back to 1.0 when the effect ends
    }
    bool RemoteLocal(const Remote& r, uint64_t& body, Vector3& local, double& scale); // (below)
    void Host_RemoteMagicEvents(Scene& world, uint32_t session, Remote& r, float dt); // (below, #5327)
    void Host_StepRemoteMagic(Scene& world, Remote& r, float dt) { // (#5300) as MagicSight_Update does for the local player
        if (!Magic_Enabled()) return;
        const ManaField* f = Magic_Field(world);
        float flow = 0.0f;
        uint64_t body = 0; Vector3 local{}; double scale = 1.0;
        if (const Planetoid* p = StartBody(world); f && p && RemoteLocal(r, body, local, scale) && body == p->netId) flow = MagicSight_Flow(*f, local);
        // The client's copy (magicSeen) drifts by the same steps, so drift alone never differs from it: SendMagic stays quiet.
        for (MagicPlayerState* m : { &r.magic, &r.magicSeen }) {
            if (f) MagicSight_Regen(*m, dt * Burden_RegenFactor(m->burden), flow); // the pool refills, faster on a ley line
            Strain_Drain(*m, dt, false);
            Forbidden_Tick(m->forbidden, dt); // (#3799)
        }
        Potion_Tick(r.potions, dt); Potion_Tick(r.potionsSeen, dt); // (#5327) the client runs its own timers down too
    }
    // The host's survival step and touchdown for a remote player (also run by the tests' hooks below).
    void RemoteLanding(uint32_t session, Remote& r, float impactSpeed) {
        if (Survival_OnLandingFor(r.survival, r.suitStats, impactSpeed, false, &r.skills, &r.lastSoftLanding)) RemoteXp(session, "soft_landing"); // (#3907)
    }
    void RemoteSurvivalStep(Scene& world, Remote& r, const PlayerInput& in, float dt) {
        Survival_StepFor(world, dt, in, r.survival, r.player, r.inventory, Potion_Suit(r.potions, r.suitStats), false, &r.skills); // (#337; #5539: his perks)
    }
    uint32_t ConnOf(uint32_t session); // (below)
    int TeamOfSession(uint32_t session); // (below)
    std::map<std::string, double> AllAmounts(Inventory& inv); // (below)
    void SendChangedItems(uint32_t conn, Inventory& inv, std::map<std::string, double> before); // (below)
    // (#3906) An online joined player's food ages on the server's copy, at the rate of the local player's (main.cpp).
    void SpoilRemote(uint32_t conn, Remote& r, int64_t ticks) {
        bool due = false; // (the amounts are taken only when something can turn to rot)
        for (const InvSlot& s : r.inventory.grid()) due = due || (!s.empty() && s.freshLeft >= 0 && s.freshLeft <= ticks);
        if (!due) { r.inventory.spoil(ticks); return; }
        const auto before = AllAmounts(r.inventory);
        r.inventory.spoil(ticks);
        SendChangedItems(conn, r.inventory, before);
    }
    template <class M> void SendMsg(uint32_t conn, const M& m); // (below)
    void Host_StepRemotePoise(Remote& r, float dt) { // (#5840) as Combat_Step does for the local player: a stagger ends, poise comes back
        if (Combat3_On()) Poise_Step(r.survival.poise, dt);
    }
    // (#5840) A stagger from any source that did not go through ApplyRemoteHit (dungeon traps, the methane blast,
    // Survival_StepFor on a remote): report it once with a zero-damage MsgDamage. hitFx 0 / dealt 0 shows no hit.
    void Host_SendMissedStagger(uint32_t session, Remote& r) {
        if (r.survival.poise.staggers <= r.staggersSent) return;
        r.staggersSent = r.survival.poise.staggers;
        if (const uint32_t conn = ConnOf(session); conn) { MsgDamage m; m.stagger = 1; SendMsg(conn, m); }
    }
    void StepRemotes(Scene& world) {
        for (auto& [session, r] : remotes) {
            Host_StepRemotePoise(r, (float)(SimTick() - r.tick) * SimDt()); // (#5840) by the sim time passed, inputs or none
            Host_SendMissedStagger(session, r); // (#5840) staggers from traps / methane / future sources, once each
            // (#337) a dead player's client sends no inputs: its death clock (respawn after 3 s) runs here on the sim clock
            if (r.survival.dead) Survival_StepFor(world, SimDt(), PlayerInput::None(), r.survival, r.player, r.inventory, Potion_Suit(r.potions, r.suitStats), false);
            Host_StepRemoteMagic(world, r, (float)(SimTick() - r.tick) * SimDt()); // (#5300) by the sim time passed, inputs or none
            Host_RemoteMagicEvents(world, session, r, (float)(SimTick() - r.tick) * SimDt()); // (#5327)
            Host_StepRemoteStatus(r, (float)(SimTick() - r.tick) * SimDt()); // (#4021) by the sim time passed, as magic
            BurdenSymptoms_HostShade(world, session, r.magic.burden, r.player.nearest, r.player.position, (float)(SimTick() - r.tick) * SimDt());
            if (const uint32_t conn = ConnOf(session); conn && SimTick() > r.tick) SpoilRemote(conn, r, SimTick() - r.tick); // (#3906)
            r.budget = std::min(kMaxBudget, r.budget + (double)(SimTick() - r.tick));
            r.tick = SimTick();
            while (r.inputs.size() > kMaxQueuedInputs) { r.carried |= r.inputs.front().pressed; r.inputs.pop_front(); }
            // (#768) at most kMaxStepsPerFrame inputs a frame per player: after a slow frame the backlog is worked off over the
            // next frames, not all at once (all at once made the next frame slower still: the 31-40 ms catch-up bursts at 32 players).
            if (!r.survival.dead && (!r.restValid || r.restSpawns != r.player.spawns)) { // (#844) just spawned or moved: its state now
                RenderOriginScope frame(world, r.player.position);
                r.restValid = r.player.netState(world, r.rest);
                r.restSpawns = r.player.spawns; r.restTick = SimTick();
            }
            int stepsThisFrame = 0;
            while (r.budget >= 1.0 && !r.inputs.empty() && stepsThisFrame++ < kMaxStepsPerFrame) {
                r.budget -= 1.0;
                MsgInput m = r.inputs.front();
                r.inputs.pop_front();
                PlayerInput in;
                in.enabled = true; in.held = m.held; in.pressed = m.pressed | r.carried;
                r.lastHeld = m.held; // (#334: a block held when an animal bites)
                r.carried = 0;
                r.lastApplied = m.tick;
                r.aboard = m.aboard;
                r.forwardLocal = { m.fx, m.fy, m.fz };
                if (Planetoid* b = r.player.nearest ? r.player.nearest : StartBody(world)) r.player.forward = b->dirToWorld(r.forwardLocal);
                RenderOriginScope frame(world, r.player.position);
                if (!r.survival.dead && r.restValid && r.restSpawns == r.player.spawns && SimTick() - r.restTick > kRestGapTicks && !RestGapOff())
                    r.player.applyNetState(world, r.rest); // (#844) back where its body has carried it, moving with it
                // (#1087) the player's own suit, as single player applies it every frame: the starting suit has no jetpack
                // (no thrust, an empty tank); without this a remote player kept the Player defaults, a full, working jetpack
                Suit_ApplyStatsTo(r.player, r.suitStats, (float)Skills_Stat(r.skills, "walk_speed"));
                r.survival.invulnerable = r.creative; // (#1561) creative: no damage, no death (this player's own mode)
                if (!r.survival.dead) { // (#3433) the remote's defence runs here, from its own input
                    Combat_RefreshArmour(r.survival, 0.0f); // (#3433) refresh first: the perks below scale what the armour gives
                    Combat_ApplyArmourPerks(r.survival, r.skills);
                    const std::string offHand = r.inventory.offHand().id;
                    const bool rmbBlocks = Host_BlocksWith(m.held, HeldItem(session)) && Combat_IsShield(offHand);
                    Combat_BlockStepFor(r.survival, r.skills, offHand, rmbBlocks, in.down(Act::Secondary), SimDt(), false); // (#3433) no status bar on the host
                    r.player.statusSpeed = Combat_WalkSpeedFactor(r.survival); // (#5840) chilled, frozen and staggered: as Combat_Step
                    Combat_MoveStepFor(r.survival, r.player, r.skills, offHand, SimDt(), in);
                }
                if (!m.aboard) EndRide(r);
                if (!r.survival.dead && !(m.aboard && AboardAllowed(r.player, r, m) && RiderPoseTo(world, r.player, m)) && !(r.creative && m.fly && FlyPoseTo(world, r.player, m))) { // (#3701: a rider's seat pose, above; #1922: a flyer's pose)
                    // (#1922) Only the client flies: a step it didn't fly isn't flown here either (here fly mode flies
                    // world.camera), and its F or double jump can't start flight here; the client's next step says it flies.
                    const bool flyAllowed = r.player.flyAllowed;
                    r.player.flyMode = false; r.player.flyAllowed = false;
                    r.player.update(world, in, SimDt());
                    r.player.flyAllowed = flyAllowed;
                    if (r.player.landingSpeed > 0.0f) RemoteLanding(session, r, r.player.landingSpeed);
                    // (#5648) Athletics for walking; only a step simulated here counts, not a rider's or flyer's pose
                    for (int n = SkillPlay_WalkEvents(r.walked, r.player, SimDt()); n > 0; --n) RemoteXp(session, "walk_10m");
                } // (dead: it lies still)
                if (!r.survival.dead) { r.restValid = r.player.netState(world, r.rest); r.restSpawns = r.player.spawns; r.restTick = SimTick(); }
                RemoteSurvivalStep(world, r, in, SimDt());
            }
            // (#3770) depth milestone: once a second per joined player, in memory only.
            if (ResearchGate_HasDepthLine()) {
                if (r.survival.dead) r.depthTracker.Reset();
                else if (SimTick() >= r.depthNextTick) {
                    r.depthNextTick = SimTick() + llround(1.0 / SimDt());
                    const std::vector<int> targets = ResearchGate_DepthTargets();
                    if (!targets.empty()) {
                        bool hasDepth = false; float depth = 0.0f;
                        if (Planetoid* body = r.player.nearest) {
                            if (const auto* pf = dynamic_cast<const PlanetField*>(body->field.get())) {
                                const Vector3 p = body->toLocalOf(r.player.position, world.renderOrigin);
                                if (Vector3Length(p) > 0.0f) {
                                    depth = pf->radius + pf->elevation(Vector3Normalize(p)) - Vector3Length(p);
                                    hasDepth = true;
                                }
                            }
                        }
                        const int peak = r.depthTracker.Step(false, r.player.flyMode, r.player.spawns, hasDepth, depth, (float)targets.front());
                        if (peak >= 0) {
                            ResearchGate_SelectTeam(TeamOfSession(session));
                            ResearchGate_MarkDepth(peak);
                            ResearchGate_SelectTeam(0);
                        }
                    }
                }
            }
        }
    }
    MsgPlayerState StateOf(Scene& world, uint32_t session, const Remote& r) {
        MsgPlayerState s;
        Player::NetState ns;
        if (r.player.netState(world, ns)) s = NetClient_ToMsg(ns);
        else if (Planetoid* b = StartBody(world)) { s.body = b->netId; s.local = b->toLocalD(r.player.position); }
        s.session = session; s.tick = (uint32_t)SimTick(); s.ackInput = r.lastApplied;
        s.flags |= (r.player.flyMode ? 2 : 0) | (r.player.inWater ? 8 : 0) | (r.player.jetpackFiring ? 128 : 0);
        s.action = r.action; s.actionPhase = r.actionPhase;
        // The view, body-local, as spherical angles (yaw about the body's y axis from +z, pitch from its xz plane): the
        // others turn it back with the body (avatars, #328).
        s.yaw = atan2f(r.forwardLocal.x, r.forwardLocal.z);
        if (s.yaw < 0.0f) s.yaw += 2.0f * PI;
        s.pitch = asinf(std::clamp(r.forwardLocal.y, -1.0f, 1.0f));
        return s;
    }
    void SendInventoryDeltas(uint32_t conn, const Inventory& inv, const std::map<std::string, double>& before); // (below)
    MsgInvLayout InvLayoutOf(const Inventory& inv); // (below, #6929)
    void FlushInstanceDeltas(); // (below, #1446)
    void SendFocusBooksOf(uint32_t conn, const Inventory& inv); // (below, #2595)
    ToolSpec RemoteToolOf(uint32_t session, const std::string& held); // (below, #1449)
    std::string RemoteHeldData(uint32_t session, const std::string& held, const std::string& item = std::string(), const std::string& data = std::string()); // (below, #3472)
    template <class M> void SendMsg(uint32_t conn, const M& m); // (below)
    template <class M> void SendToJoined(const M& m); // (below)
    // ---- #334 animals ----
    // The animals near each client, 10 a second: on its player's body, within kAnimalRange, nearest first, at most
    // kAnimalsPerClient; and the ones it was sent last time that are gone (died, or out of its range).
    constexpr int kAnimalEvery = 6;          // sim steps (60 Hz): 10 a second
    constexpr float kAnimalRange = 200.0f;   // m (they draw to 160)
    constexpr size_t kAnimalsPerClient = 64;
    long long lastAnimals = 0;
    std::unordered_map<uint32_t, std::unordered_set<uint64_t>> animalsSent; // by connection
    std::map<std::pair<uint32_t, uint64_t>, double> lastAnimalHit;          // by (session, creature netId): one hit per creature per cooldown (#3433)
    int animalHits = 0, animalHitsRefused = 0, animalHitsRewound = 0; // (rewound: #1108, allowed only by the rewind)
    // (#1222) Joined players' throws and shots: made here, by session (the cooldown); from within kFireReach of the eye the
    // server has for them (their view runs a round trip ahead of it).
    std::unordered_map<uint32_t, double> lastFire;
    constexpr float kFireReach = 2.5f; // m (GUESS: a sprint's 0.15 s of lag, and the half metre out along the aim)
    int firesMade = 0, firesRefused = 0;
    std::string fireRefusal; // the last refusal's reason (tests)
    Scene* hostWorld = nullptr; // (#920) the world Host_Update runs, for body-local positions where no world is passed in
    bool RemoteLocal(const Remote& r, uint64_t& body, Vector3& local, double& scale) {
        // (#2643) The anchored state the snapshots send (body-local feet): the world position of a player not stepped since a
        // spawn lags the turning planet (~100 m in seconds, #856).
        Player::NetState s;
        Planetoid* b = hostWorld && r.player.netState(*hostWorld, s) ? Planetoid::findNet(s.body) : nullptr;
        if (b) { body = b->netId; local = s.local.toFloat(); scale = b->scale; return true; }
        b = r.player.nearest;
        if (!b) return false;
        body = b->netId; local = b->toLocalD(r.player.position).toFloat(); scale = b->scale;
        return true;
    }
    // (#4545) The player's feet on body b for a reach check, as its last step left them (body-local); far away when it isn't on
    // b. Not b->toLocalD(position): messages are handled before StepRemotes, and the planet has turned under that world
    // position since (~105 m/s at terra's equator), so a slow frame refused a player standing in reach.
    Vector3 ReachFeet(const Player& p, const Planetoid* b) {
        DVec3 local;
        return b && p.bodyLocal(local) == b ? local.toFloat() : Vector3{ 1e30f, 0, 0 };
    }
    // (#3134) One listener's relay gate, shared by RelayVoice and its byte-count test: joined, not the speaker,
    // on the speaker's body, within kNetVoiceRangeM once the body's scale is applied.
    struct VoiceListener { bool joined; uint32_t session; uint64_t body; Vector3 at; double scale; };
    bool VoiceRelayEligible(const MsgVoiceChat& v, uint64_t fromBody, const Vector3& mouth, const VoiceListener& l) {
        return l.joined && l.session != v.from && l.body == fromBody &&
               Vector3Distance(l.at, mouth) * (float)l.scale <= kNetVoiceRangeM;
    }
#ifdef RAYLIBGAME_UNIT_TESTS
    // (#3134) Bytes one frame costs the host for one speaker: the serialized frame times the eligible listeners.
    size_t VoiceRelayFrameBytes(const MsgVoiceChat& v, uint64_t fromBody, const Vector3& mouth,
                                const std::vector<VoiceListener>& listeners) {
        NetWriter w; NetWrite(w, v);
        size_t n = 0;
        for (const VoiceListener& l : listeners) if (VoiceRelayEligible(v, fromBody, mouth, l)) ++n;
        return n * w.bytes.size();
    }
#endif
    // (#3134) A voice frame to the other joined players on the speaker's body within kNetVoiceRangeM, unreliable.
    void RelayVoice(const MsgVoiceChat& v) {
        auto sit = remotes.find(v.from);
        uint64_t from = 0; Vector3 mouth{}; double scale = 1.0;
        if (sit == remotes.end() || !RemoteLocal(sit->second, from, mouth, scale)) return;
        NetWriter w; NetWrite(w, v);
        for (const auto& [conn, p] : peers) {
            if (!p.joined || p.session == v.from) continue;
            auto rit = remotes.find(p.session);
            uint64_t body = 0; Vector3 at{}; double s = 1.0;
            if (rit == remotes.end() || !RemoteLocal(rit->second, body, at, s) ||
                !VoiceRelayEligible(v, from, mouth, VoiceListener{ p.joined, p.session, body, at, s })) continue;
            Net_Send(conn, w.bytes.data(), (uint32_t)w.bytes.size(), false);
        }
    }
    // (#1343, #1364) Creature shots launched and ended, and creature events, to each player near them (80 m; 128 m for a
    // spell carrier, #3773), each tick there are any: the clients fly the shots and play the creatures' sounds and captions.
    void SendCreatureFx(Scene&) {
        static MsgCreatureFx all;
        Animals_TakeFx(all);
        if (all.shots.empty() && all.ended.empty() && all.events.empty()) return;
        for (const auto& [conn, p] : peers) {
            if (!p.joined) continue;
            auto rit = remotes.find(p.session);
            uint64_t body = 0; Vector3 at{}; double scale = 1.0;
            if (rit == remotes.end() || !RemoteLocal(rit->second, body, at, scale)) continue;
            MsgCreatureFx m;
            for (const MsgCreatureFx::Shot& s : all.shots)
                if (s.body == body && Vector3Distance(s.pos.toFloat(), at) * (float)scale <= NetFxRangeM(s.kind, s.owner)) m.shots.push_back(s);
            m.ended = all.ended; // (ids it never had are ignored there)
            for (const MsgCreatureFx::Event& e : all.events)
                if (e.body == body && Vector3Distance(e.pos.toFloat(), at) * (float)scale <= kNetFxRangeM) m.events.push_back(e);
            if (m.shots.empty() && m.ended.empty() && m.events.empty()) continue;
            NetWriter w; NetWrite(w, m);
            Net_Send(conn, w.bytes.data(), (uint32_t)w.bytes.size(), false);
        }
        all.shots.clear(); all.ended.clear(); all.events.clear();
    }
    void SendAnimals(Scene& world) {
        if (SimTick() - lastAnimals < kAnimalEvery) return;
        lastAnimals = SimTick();
        static std::vector<AnimalNet> all; Animals_CollectNet(world, all);
        for (const auto& [conn, p] : peers) {
            if (!p.joined) continue;
            auto rit = remotes.find(p.session);
            uint64_t body = 0; Vector3 at{}; double scale = 1.0;
            if (rit == remotes.end() || !RemoteLocal(rit->second, body, at, scale)) continue;
            std::vector<std::pair<float, size_t>> near;
            for (size_t i = 0; i < all.size(); ++i) {
                if (all[i].body != body) continue;
                const float d = Vector3Distance(all[i].pos, at) * (float)scale;
                if (d <= kAnimalRange) near.push_back({ d, i });
            }
            std::sort(near.begin(), near.end());
            if (near.size() > kAnimalsPerClient) near.resize(kAnimalsPerClient);
            MsgAnimals m; m.tick = (uint32_t)SimTick();
            std::unordered_set<uint64_t> now;
            for (const auto& [d, i] : near) {
                const AnimalNet& a = all[i];
                m.entries.push_back({ a.netId, a.species, a.body, DVec3(a.pos), a.heading, a.state, a.health, a.age, a.flags });
                now.insert(a.netId);
            }
            std::unordered_set<uint64_t>& was = animalsSent[conn];
            for (uint64_t id : was) if (!now.count(id)) m.removed.push_back(id);
            was.swap(now);
            if (m.entries.empty() && m.removed.empty()) continue;
            NetWriter w; NetWrite(w, m);
            Net_Send(conn, w.bytes.data(), (uint32_t)w.bytes.size(), false);
        }
    }
    // Animals live where players are (#318's interest centres: herds spawn and are simulated around each).
    void SetInterestCentres(Scene&) {
        gInterestCentres.clear();
        for (const Session& s : sessions) {
            if (!s.online) continue;
            auto rit = remotes.find(s.id);
            if (rit == remotes.end() || !rit->second.player.nearest) continue;
            const Planetoid* b = rit->second.player.nearest;
            gInterestCentres.push_back({ (uint64_t)b->id, b->toLocalD(rit->second.player.position).toFloat(), (uint32_t)s.id }); // (#2716) who: their shower timer
            if (ResearchGate_HasSiteLine() && SimTick() >= rit->second.siteNextTick) { // (#3770) site milestone: once a second per remote, and only with a site line
                rit->second.siteNextTick = SimTick() + llround(1.0 / SimDt());
                if (const auto* pf = dynamic_cast<const PlanetField*>(b->field.get())) {
                    const Vector3 local = b->toLocalD(rit->second.player.position).toFloat();
                    std::vector<UndergroundSite> under; UndergroundSites_Near(*pf, local, 32.0f, under); // 32 m covers the box half-diagonal ~18 m
                    if (const std::string kind = SiteEnterKind(under, local); !kind.empty()) {
                        ResearchGate_SelectTeam(TeamOfSession(s.id));
                        ResearchGate_MarkSiteEnter(kind);
                        ResearchGate_SelectTeam(0);
                    }
                }
            }
        }
    }
    // A client's swing at an animal: the animal must be on its player's body and within reach of the server's player (+ the
    // distance it may have moved since the client saw it), and the player's swing cooldown spent. The damage is the held
    // tool's (as in single player); the drops go to that player's inventory.
    constexpr float kAnimalReach = 4.5f; // m: the 3 m aim, the animal's size, and its motion during the round trip
    constexpr double kHitRewind = 0.2;   // (#1108) s: how far back a hit may be checked (the combat design's cap, #1002)
    constexpr double kAnimalHitCooldown = 0.25; // s
    // (#337) each player's survival numbers to that player, 5 a second (its HUD; its own simulation fills in between)
    constexpr int kVitalsEvery = 12; // sim steps
    long long lastVitals = 0;
    int itemsUsed = 0;
    int gravesMade = 0; // (#804)
    int crafts = 0; // (#338) recipes crafted for players
    int dropsMade = 0, creativeGives = 0, creativeRefused = 0, setGems = 0, setGemsRefused = 0; // (#865, #866; #1219)
    // ---- Graves (#804; the user's rules on #337, 2026-11-18) ----
    // A remote player's death leaves what death_drops says (by difficulty, keep, or a grave owned by that player); walking up
    // to a grave takes what that player may (Combat_CanLoot); every client gets the list when it changes; the owners' teams
    // online keep their graves from decaying (14 days away and a grave goes, with what it holds).
    DeathDrops deathDrops = DeathDrops::Difficulty;
    uint32_t gravesSent = 0;
    long long lastGraveResend = 0;
    long long lastGravePickup = 0;
    double lastGraveDecay = -1e9;
    std::map<std::string, double> AllAmounts(Inventory& inv) {
        std::map<std::string, double> m;
        for (const InvSlot& s : inv.grid()) if (!s.empty()) m[s.id] = inv.amount(s.id);
        return m;
    }
    void SendChangedItems(uint32_t conn, Inventory& inv, std::map<std::string, double> before) {
        for (const InvSlot& s : inv.grid()) if (!s.empty() && !before.count(s.id)) before[s.id] = 0.0; // new ones (picked up)
        SendInventoryDeltas(conn, inv, before);
    }
    constexpr double kGraveSendM = 400.0; // m, body-local (#3700)
    bool GraveVisibleTo(const GraveInfo& g, const std::string& me, const std::string& myBody, const DVec3& myAt) {
        if (!g.dropped && Combat_SameTeam(g.owner, me)) return true;
        if (g.body != myBody) return false;
        return (g.local - myAt).length() <= kGraveSendM;
    }
    // (#3700) What SendGravesFor would send this Remote now, against what it last saw: true when the filtered list (its
    // bytes) changed; the new bytes go to outBytes either way (the test reads them).
    bool GravesListChanged(const Remote& r, const Scene& world, uint32_t session, std::string& outBytes) {
        std::string me;
        for (const Session& s : sessions) if (s.id == session) me = s.name;
        std::string myBody; DVec3 at{}; Player::NetState ns;
        if (r.player.netState(world, ns)) { if (const Planetoid* b = Planetoid::findNet(ns.body)) myBody = b->name; at = ns.local; }
        MsgGraves m;
        for (const GraveInfo& g : Combat_GraveList()) if (GraveVisibleTo(g, me, myBody, at)) { MsgGraves::Entry e{ g.id, g.body, g.local, g.owner, g.name, g.style, g.diedAt }; e.dropped = g.dropped; e.items = g.items; m.graves.push_back(std::move(e)); }
        NetWriter w; NetWrite(w, m);
        outBytes.assign((const char*)w.bytes.data(), w.bytes.size());
        return outBytes != r.gravesSeen;
    }
    void SendGravesFor(uint32_t conn, Scene& world, uint32_t session); // (below, with Send)
    // (#3553) A listen host's own team keeps its members' graves too (by the name on the host's record).
    void AddHostName(std::vector<std::string>& online) {
        if (!Headless() && gNetRole != NetRole::Client) online.push_back(Settings_LocalNameOrDefault(settings.mpName));
    }
    void StepGraves(Scene& world) {
        const bool pickupTick = SimTick() - lastGravePickup >= 6; // ten times a second
        if (pickupTick) lastGravePickup = SimTick();
        std::vector<std::string> online;
        for (const auto& [conn, p] : peers) {
            if (!p.joined) continue;
            auto rit = remotes.find(p.session);
            if (rit == remotes.end()) continue;
            Remote& r = rit->second;
            std::string name;
            for (const Session& s : sessions) if (s.id == p.session) name = s.name;
            online.push_back(name);
            if (r.survival.dead && !r.deathHandled) {
                r.deathHandled = true;
                // (#844) what killed them, for the log (a death on a peaceful world had no cause to go on)
                printf("host: %s died (death %d): %s%s; food %.0f, oxygen %.0f, %s\n", name.c_str(), r.survival.deaths, r.survival.lastHarm[0] ? r.survival.lastHarm : "unknown",
                       !strcmp(r.survival.lastHarm, "fall") ? TextFormat(" at %.1f m/s", r.survival.lastFallSpeed) : "", r.survival.food, r.survival.oxygen,
                       r.player.flyMode ? "flying" : r.player.grounded ? "on the ground" : "in the air");
                const auto before = AllAmounts(r.inventory);
                if (Combat_OnDeathFor(r.inventory, nullptr, r.player, name, deathDrops, false)) ++gravesMade;
                Skills_OnDeath(r.skills); r.skillsDirty = true; r.skillsSentAt = -1e9; // (#3907) as the local player's death
                SendChangedItems(conn, r.inventory, before);
            } else if (!r.survival.dead) {
                r.deathHandled = false;
                if (pickupTick) {
                    const auto before = AllAmounts(r.inventory);
                    Player::NetState feet; // (body-local feet as its last step left them: its world position goes stale as the planet turns, #856)
                    const Planetoid* body = r.player.netState(world, feet) ? Planetoid::findNet(feet.body) : nullptr;
                    if (body && Combat_PickUpGravesFor(body->name, feet.local, r.inventory, name, false, false)) SendChangedItems(conn, r.inventory, before);
                }
            }
        }
        if (GetTime() - lastGraveDecay > 10.0) { lastGraveDecay = GetTime(); AddHostName(online); Combat_UpdateGraveOwners(online, (int64_t)time(nullptr)); }
        if (Combat_GraveVersion() != gravesSent) {
            gravesSent = Combat_GraveVersion();
            for (const auto& [conn, p] : peers) if (p.joined) SendGravesFor(conn, world, p.session);
        }
        if (SimTick() - lastGraveResend >= 30) { // 2 Hz: a client walking into range of an unchanged grave hears of it anyway
            lastGraveResend = SimTick();
            for (const auto& [conn, p] : peers) if (p.joined) SendGravesFor(conn, world, p.session);
        }
    }

    // ---- Team quests (#338, #816; the user's rules on #303: quests and tiers per team, rewards to the completing player) ----
    // The server counts what it decides into the player's team's book (items obtained, machines placed, eating, animals
    // slain and fed), evaluates each team's book once a second while someone of it is online, pays a finished node's
    // reward to the member whose event came last (Host_Give: deltas), tells the team, and sends the book to its members
    // when it changes (and on join).
    std::map<int, uint32_t> questContributor;   // team -> the session whose event was counted last
    std::map<int, std::string> questBookSent;    // team -> the book text its members have
    long long lastQuestTick = 0;
    int questRewards = 0;
    int TeamOfSession(uint32_t session) {
        for (const Session& s : sessions) if (s.id == session) return Teams_Of(s.uuid);
        return 0;
    }
    // (#5124) Which of these recipes the session's team has unlocked (its quests, and #1271 its research): the one
    // unlock check of both craft paths. No team: none (fail closed).
    std::vector<char> CraftUnlockedFor(uint32_t session, const Recipe* recipes, size_t count) {
        std::vector<char> unlocked(count, 0);
        const int team = TeamOfSession(session);
        if (!team) return unlocked;
        QuestBook_Select(&TeamQuests_Book(team)); ResearchGate_SelectTeam(team);
        for (size_t k = 0; k < count; ++k) unlocked[k] = RecipeBook_Unlocked(recipes[k]);
        QuestBook_Select(nullptr); ResearchGate_SelectTeam(0);
        return unlocked;
    }
    void TeamEvent(uint32_t session, const char* kind, const std::string& what, double n = 1.0) {
        const int team = TeamOfSession(session);
        if (!team) return;
        if (!strcmp(kind, "count")) TeamQuests_Count(team, what, n);
        else if (!strcmp(kind, "placed")) TeamQuests_NotePlaced(team, what);
        else if (!strcmp(kind, "obtained")) TeamQuests_Obtained(team, what, n);
        questContributor[team] = session;
    }
    // (#1886) The team's progression store (research, explored map, blueprint library) to one member: on join and team
    // changes (with the book), and to every online member when it changes (TeamStoreTick). A text over the message cap
    // goes without its map section (the client keeps the map it has; a known gap: the map needs deltas).
    std::map<int, std::string> teamStoreSent;  // team -> the store text its online members have
    std::map<int, long long> teamStoreSentAt;  // team -> SimTick of that send
    std::set<int> teamStoreNow;                // teams to send at the next tick (SendUrgentTeamStores)
    // A changed store at most every 5 s: exploring grows the map's tiles often and each send is the whole text (research
    // done right now waits up to 5 s; a map pin goes at the next tick)
    constexpr long long kTeamStoreEvery = 5 * 60; // ticks
    int teamStoreMsgs = 0;
    int mapPins = 0, mapPinsRefused = 0;       // (#1886) MsgMapPin taken, and refused (no team, a bad name or direction, 256 pins)
    int researchQueueActs = 0, researchQueueRefused = 0; // (#1886) MsgResearchQueue applied, and refused (Research_QueueAction)
    // The text a member gets: false when even without the map it is over the cap (logged; nothing sent).
    bool TeamStoreTextForNet(int team, std::string& text) {
        text = TeamStore_Text(team);
        if (text.size() <= MsgTeamStore::kMaxText) return true;
        const size_t full = text.size();
        const size_t a = text.find("section map\n"), b = a == std::string::npos ? a : text.find("section_end\n", a);
        if (b != std::string::npos) text.erase(a, b + strlen("section_end\n") - a);
        const bool fits = text.size() <= MsgTeamStore::kMaxText;
        printf("host: team %d's store is %zu KB: %s\n", team, full / 1024, fits ? "sent without its map" : "too big even without its map, not sent");
        return fits;
    }
    void SendTeamStore(uint32_t conn, int team) {
        MsgTeamStore m; m.team = (uint32_t)team;
        if (!TeamStoreTextForNet(team, m.text)) return;
        SendMsg(conn, m);
        ++teamStoreMsgs;
    }
    int spellLibraryEdits = 0, spellLibraryRefused = 0; // (#2920)
    void SendSpellLibrary(uint32_t conn, const std::string& uuid) {
        SendMsg(conn, MsgSpellLibrary{ SpellLibrary_Text(SpellLibrary_Personal(uuid)) });
    }
    void SendTomePages(uint32_t conn, int team); // (#2592)
    void SendQuestBook(uint32_t conn, int team) {
        MsgQuestBook m; m.team = (uint32_t)team; m.text = TeamQuests_Text(team);
        SendMsg(conn, m);
        SendTeamStore(conn, team); // (#1886) a book goes out on join and team changes: the progression store with it
        SendTomePages(conn, team); // (#2592) and the team's tome pages (after the store: the client learns its team from it)
    }
    // (#2592) The team's tome is the server's: every member gets the whole set (and its version) at the join, on a team
    // change, and whenever it changed (SendChangedTomePages: a TomeUnlock, First Sight, a cache's page).
    struct TomeSent { int team = 0; uint32_t version = 0; };
    std::map<uint32_t, TomeSent> tomeSent;           // conn -> the team and version it was last sent
    int tomePagesSent = 0, tomeUnlocks = 0, tomeUnlocksRefused = 0;
    void SendTomePages(uint32_t conn, int team) {
        if (Tome_Pages().empty()) Tome_Load();
        const TomeState& t = Tome_Team(team);
        MsgTomePages m; m.version = t.version; m.pages.assign(t.pages.begin(), t.pages.end());
        SendMsg(conn, m);
        tomeSent[conn] = { team, t.version };
        ++tomePagesSent;
    }
    void SendChangedTomePages() {
        for (const auto& [conn, p] : peers) {
            if (!p.joined) continue;
            const int team = TeamOfSession(p.session);
            if (!team) continue;
            const auto it = tomeSent.find(conn);
            if (it != tomeSent.end() && it->second.team == team && it->second.version == Tome_Team(team).version) continue;
            SendTomePages(conn, team);
        }
    }
    // (#4325) Planted trees: the whole set to a joining client (pieces of kNetTreePlantsMax, the first clears), then each
    // change the store reports, to every joined client once a tick (a joiner hears a change twice at worst: Add and Remove are idempotent).
    std::vector<NetTreePlant> treePlantChanges;
    std::vector<MsgTreePlants> TreePlantPieces(const std::vector<NetTreePlant>& all, bool clear) { // (#4325) pieces: at most kNetTreePlantsMax plants each
        std::vector<MsgTreePlants> out;
        for (size_t at = 0; at < all.size() || (clear && at == 0); at += kNetTreePlantsMax) {
            MsgTreePlants m; m.clear = clear && at == 0;
            m.plants.assign(all.begin() + at, all.begin() + std::min(all.size(), at + kNetTreePlantsMax));
            out.push_back(std::move(m));
            if (all.empty()) break;
        }
        return out;
    }
    void SendTreePlantPieces(const std::vector<NetTreePlant>& all, bool clear, const std::vector<uint32_t>& conns) {
        for (MsgTreePlants& m : TreePlantPieces(all, clear))
            for (uint32_t c : conns) SendMsg(c, m);
    }
    void SendTreePlantsAll(uint32_t conn) {
        std::vector<NetTreePlant> all;
        for (const auto& [body, p] : gTreePlants.All()) all.push_back({ body, p.id, p.variant, p.plantedAt, true });
        SendTreePlantPieces(all, true, { conn });
    }
    void SendTreePlantChanges() {
        if (treePlantChanges.empty()) return;
        std::vector<uint32_t> conns;
        for (const auto& [conn, p] : peers) if (p.joined) conns.push_back(conn);
        SendTreePlantPieces(treePlantChanges, false, conns);
        treePlantChanges.clear();
    }
    // (#3859) Rift gates. riftSent: the built ends as the joined clients last heard them; a change sends that end, a loss
    // (a load or reset) the whole set.
    std::vector<NetRiftEnd> riftSent;
    double nextRiftCheck = 0.0; // the tick looks once a second; a request and a join look at once
    std::vector<NetRiftEnd> RiftEndsNow(Scene& world) {
        std::vector<RiftEndState> ends;
        Structures_RiftStates(world, ends);
        std::vector<NetRiftEnd> out;
        for (const RiftEndState& e : ends) out.push_back({ e.body, (uint8_t)e.end, e.plot, e.repaired });
        return out;
    }
    void SendRiftEnds(const std::vector<NetRiftEnd>& ends, bool clear, uint32_t conn) { // conn 0: every joined client
        for (size_t at = 0; at < ends.size() || (clear && at == 0); at += kNetRiftEndsMax) {
            MsgRiftState m; m.clear = clear && at == 0;
            m.ends.assign(ends.begin() + at, ends.begin() + std::min(ends.size(), at + kNetRiftEndsMax));
            if (conn) SendMsg(conn, m); else SendToJoined(m);
        }
    }
    void SendRiftChanges(Scene& world) {
        if (std::none_of(peers.begin(), peers.end(), [](const auto& p) { return p.second.joined; })) return; // (a join sends the whole set)
        nextRiftCheck = GetTime() + 1.0;
        const std::vector<NetRiftEnd> now = RiftEndsNow(world);
        auto at = [](const std::vector<NetRiftEnd>& v, const NetRiftEnd& e) { return std::find_if(v.begin(), v.end(), [&](const NetRiftEnd& o) { return o.body == e.body && o.end == e.end; }); };
        std::vector<NetRiftEnd> changed;
        for (const NetRiftEnd& e : now) { const auto it = at(riftSent, e); if (it == riftSent.end() || it->plot != e.plot || it->repaired != e.repaired) changed.push_back(e); }
        const bool lost = std::any_of(riftSent.begin(), riftSent.end(), [&](const NetRiftEnd& e) { return at(now, e) == now.end(); });
        if (lost) SendRiftEnds(now, true, 0);
        else if (!changed.empty()) SendRiftEnds(changed, false, 0);
        riftSent = now;
    }
    // (#3859) The joined players within 150 m of the one who acted see and hear it too.
    void TellRiftNear(Scene& world, uint32_t conn, const MsgRiftResult& res, const DVec3& at) { // conn: told already (0: nobody)
        for (const auto& [c, p] : peers) {
            if (c == conn || !p.joined) continue;
            const auto other = remotes.find(p.session);
            if (other == remotes.end()) continue;
            const MsgPlayerState o = StateOf(world, p.session, other->second);
            if (o.body == res.body && (o.local - at).length() < 150.0) SendMsg(c, res);
        }
    }
    // (#3859) A joined player's E at a rift end: judged from the host's copy of its place and inventory, one at a time
    // (so an end is repaired, and paid for, once).
    void OnRift(Scene& world, uint32_t conn, uint32_t session, const MsgRiftRequest& q) {
        auto rit = remotes.find(session);
        if (rit == remotes.end()) return;
        Remote& rm = rit->second;
        MsgRiftResult res; res.session = session; res.reqId = q.reqId; res.body = q.body; res.end = q.end;
        Planetoid* body = Planetoid::findNet(q.body);
        const auto* pf = body ? dynamic_cast<const PlanetField*>(body->field.get()) : nullptr;
        const MsgPlayerState ps = StateOf(world, session, rm);
        const Vector3 me = ps.local.toFloat();
        constexpr float kRiftReach = 30.0f; // as the local player's press (MachineInteract)
        const Vector3 start = pf ? pf->findSpawnDir(body->seed) : Vector3{ 0, 1, 0 };
        if (pf && ps.body == q.body && !rm.survival.dead && !rm.aboard && Structures_RiftEndAt(*body, start, me, kRiftReach) == q.end) {
            std::map<std::string, double> before;
            for (const InvSlot& s : rm.inventory.grid()) if (!s.empty()) before[s.id] = rm.inventory.amount(s.id);
            if (q.op == NetRiftOp::Complete) {
                switch (Structures_RepairRift(*body, *pf, start, q.end, rm.inventory)) {
                case RiftRepairResult::Repaired: res.code = NetRiftCode::Repaired; break;
                case RiftRepairResult::MissingPieces: res.code = NetRiftCode::NeedPieces; break;
                case RiftRepairResult::AlreadyRepaired: res.code = NetRiftCode::AlreadyRepaired; break;
                case RiftRepairResult::Unfilled: res.code = NetRiftCode::Unfilled; break;
                default: break;
                }
            } else {
                RiftTravel travel;
                switch (Structures_TravelRift(*body, start, me, kRiftReach, rm.inventory, travel)) {
                case RiftTravelResult::Travelled: { // 1 m over the other end, at rest, as the local player's jump
                    const float r = pf->radius + pf->elevation(travel.destDir) + 1.0f;
                    Host_TeleportPlayer(world, session, q.body, DVec3(travel.destDir) * (double)r, false);
                    rm.restValid = false; // (#844) or a gap in its inputs would put it back where it stood
                    res.code = NetRiftCode::Travelled;
                    break;
                }
                case RiftTravelResult::NotRepaired: res.code = NetRiftCode::NotRepaired; break;
                case RiftTravelResult::NoCharge: res.code = NetRiftCode::NoCharge; break;
                default: break;
                }
            }
            SendInventoryDeltas(conn, rm.inventory, before);
        }
        SendRiftChanges(world); // the state first: the client reads it with the answer
        SendMsg(conn, res);
        if (res.code == NetRiftCode::Repaired) TellRiftNear(world, conn, res, ps.local);
    }
    bool treePlantsResync = false; // (#4325) a load or reset cleared the store: resend next tick
    void SendTreePlantResync() {
        if (!treePlantsResync) return;
        treePlantsResync = false;
        treePlantChanges.clear();
        std::vector<uint32_t> conns;
        for (const auto& [conn, p] : peers) if (p.joined) conns.push_back(conn);
        std::vector<NetTreePlant> all;
        for (const auto& [body, p] : gTreePlants.All()) all.push_back({ body, p.id, p.variant, p.plantedAt, true });
        SendTreePlantPieces(all, true, conns);
    }
    // (#3781, #3700) The visiting caravan: the visit and its stand to every joined client, the stock only to those within
    // kCaravanStockM of it. Each gets a message when what it should hold differs from what it was last sent: looked at when
    // Caravan_StateRev() moves (a visit starts, a deal changes the stock) and at 2 Hz (a player walking up or away).
    constexpr double kCaravanStockM = 150.0; // m, body-local
    uint32_t caravanSentRev = 0, caravanSeq = 0; // the rev last looked at; the seq of the last message (a client drops an older one)
    long long lastCaravanSend = 0;
    void SendCaravanTo(uint32_t conn, Remote& r, const Scene& world, MsgCaravanState m) {
        Player::NetState feet; const Planetoid* b = r.player.netState(world, feet) ? Planetoid::findNet(feet.body) : nullptr;
        if (!b || b->id != m.body || (feet.local - m.stand).length() > kCaravanStockM) m.goods.clear();
        m.seq = 0;
        NetWriter w; NetWrite(w, m);
        std::string bytes((const char*)w.bytes.data(), w.bytes.size());
        if (bytes == r.caravanSeen) return;
        r.caravanSeen = std::move(bytes);
        m.seq = ++caravanSeq;
        SendMsg(conn, m);
    }
    void SendCaravanChanges(const Scene& world) {
        if (Caravan_StateRev() == caravanSentRev && SimTick() - lastCaravanSend < 30) return;
        caravanSentRev = Caravan_StateRev(); lastCaravanSend = SimTick();
        const MsgCaravanState m = Caravan_StateMsg();
        for (const auto& [conn, p] : peers) if (p.joined) if (auto it = remotes.find(p.session); it != remotes.end()) SendCaravanTo(conn, it->second, world, m);
    }
    // (#5576) The settlers to each joined client: those on its body within kSettlerViewM, as one whole list. Sent at 10 Hz
    // when it changed, and again every 2 s (unreliable: the client drops a settler it hasn't heard of for 6 s).
    constexpr float kSettlerViewM = 500.0f; // m (GUESS)
    constexpr float kRecruitSlackM = 1.5f;  // m past kAskReach: the client measures from its eye, and a moment earlier
    long long lastSettlerSend = 0;
    uint32_t settlerSeq = 0;
    int recruits = 0, recruitsRefused = 0;
    void SendSettlers(const Scene& world) {
        if (SimTick() - lastSettlerSend < 6) return;
        lastSettlerSend = SimTick();
        std::vector<NetSettler> all;
        for (const Settler& s : Settlers())
            for (const auto& o : world.objects)
                if (const auto* p = dynamic_cast<const Planetoid*>(o.get()); p && p->netId && p->name == s.body) {
                    all.push_back({ s.netId, p->netId, s.pos, s.heading, s.moveSpeed, s.waiting });
                    break;
                }
        for (const auto& [conn, p] : peers) {
            if (!p.joined) continue;
            auto rit = remotes.find(p.session);
            uint64_t body = 0; Vector3 at{}; double scale = 1.0;
            if (rit == remotes.end() || !RemoteLocal(rit->second, body, at, scale)) continue;
            Remote& r = rit->second;
            MsgSettlerState m;
            for (const NetSettler& s : all)
                if (s.body == body && (float)((s.pos - DVec3(at)).length() * scale) <= kSettlerViewM) m.settlers.push_back(s);
            NetWriter w; NetWrite(w, m);
            std::string bytes((const char*)w.bytes.data(), w.bytes.size());
            const bool same = bytes == r.settlersSeen;
            if (r.settlersSeen.empty() && m.settlers.empty()) continue; // nothing to tell, nothing told
            if (same && (SimTick() - r.settlersAt < 120 || m.settlers.empty())) continue;
            r.settlersSeen = std::move(bytes);
            r.settlersAt = SimTick();
            m.seq = ++settlerSeq;
            NetWriter out; NetWrite(out, m);
            Net_Send(conn, out.bytes.data(), (uint32_t)out.bytes.size(), false);
        }
    }
    // (#5576) A joined player's E at a survivor: only one still waiting, on the player's body and within reach.
    void OnRecruit(Scene& world, uint32_t conn, uint32_t session, const MsgRecruit& q) {
        auto rit = remotes.find(session);
        uint64_t body = 0; Vector3 at{}; double scale = 1.0;
        if (rit == remotes.end() || rit->second.survival.dead || !RemoteLocal(rit->second, body, at, scale)) { ++recruitsRefused; return; }
        const Planetoid* b = Planetoid::findNet(body);
        bool near = false;
        for (const Settler& s : Settlers())
            if (s.netId == q.netId) near = s.waiting && b && s.body == b->name && (s.pos - DVec3(at)).length() * scale <= kAskReach + kRecruitSlackM;
        const Planetoid* home = nullptr;
        DVec3 askedAt{};
        const uint8_t code = near ? Arrival_Ask(world, q.netId, home, askedAt) : 0;
        if (!code) { ++recruitsRefused; return; }
        ++recruits;
        SendMsg(conn, MsgRecruitResult{ code, body, askedAt });
    }

    // (#5643) Each player's copper, the traders' purses and their best prices, when they differ from what was last sent
    // (the join, a deal by anyone, a new trade day).
    void SendWallet(uint32_t conn, Remote& r) {
        const long long day = TradeRel_Day(WorldTime());
        MsgWallet m;
        m.copper = r.survival.copper;
        m.caravanPurse = TradePurse_Get(kCaravanPurseId, day).left;
        if (const TraderRecord* t = Trader_Stock()) {
            m.traderPurse = TradePurse_Get(t->name, day).left;
            const TradeRel rel = TradeRel_Read(r.record.uuid, t->name);
            m.payPct = (uint16_t)rel.payBestPct; m.receivePct = (uint16_t)rel.receiveBestPct;
        }
        NetWriter w; NetWrite(w, m);
        std::string bytes((const char*)w.bytes.data(), w.bytes.size());
        if (bytes == r.walletSeen) return;
        r.walletSeen = std::move(bytes);
        SendMsg(conn, m);
    }
    void SendWallets() {
        for (const auto& [conn, p] : peers) if (p.joined) if (auto it = remotes.find(p.session); it != remotes.end()) SendWallet(conn, it->second);
    }
    // (#1279) The rocks the tugs hold: the whole set when it changes and once a second (which also covers a ring rock a
    // client had not built yet); a joining client gets it at once.
    std::vector<std::pair<uint64_t, bool>> rockTugSent;
    long long rockTugSentAt = 0;
    bool rockTugForce = false; // a player joined: send even if unchanged
    void SendRockTugs(Scene& world) {
        const MsgRockTugState m = RockTug::State(world.objects);
        std::vector<std::pair<uint64_t, bool>> now;
        for (const NetTugRock& k : m.rocks) now.push_back({ k.id, k.tethered });
        if (!rockTugForce && now == rockTugSent && (now.empty() || SimTick() - rockTugSentAt < 60)) return;
        rockTugSent = now; rockTugSentAt = SimTick(); rockTugForce = false;
        for (const auto& [conn, p] : peers) if (p.joined) SendMsg(conn, m);
    }
    // ---- Machines (#332): the factory runs here only; players act on machines by request and see views ----
    // Each player's open machine (watch) gets its full view 5 times a second; the machines working on the plots within
    // kMachineRange of each player go out (as part lists) twice a second when they change. Results of a player's action
    // (extract, take a slot, leftovers) reach its inventory through gFactoryDeliver, then its client by deltas.
    constexpr float kMachineRange = 150.0f;      // m: plots whose working machines a player hears of
    constexpr float kMachineReach = 8.0f;        // m: how far a player reaches to act on a machine
    long long lastMachineViews = 0, lastMachineStates = 0;
    int machineActions = 0, machineActionsRefused = 0;
    struct MachineWatch { Factory::MachineKey key{ 0, 0, -1 }; bool on = false; };
    std::map<uint32_t, double> crankRefuseAfter; // (#1311) session -> when a refused crank may say so again
    std::map<uint32_t, MachineWatch> machineWatch;                                    // session -> its open machine
    std::map<std::pair<uint32_t, std::pair<uint64_t, uint32_t>>, std::vector<int>> machineStatesSent; // (session, (body, plot)) -> parts
    std::map<std::pair<uint32_t, std::pair<uint64_t, uint32_t>>, std::vector<std::pair<int, std::string>>> machineAnvilsSent; // (#3913) (session, (body, plot)) -> the anvil list last sent
    std::map<std::pair<uint32_t, std::pair<uint64_t, uint32_t>>, std::vector<int>> machineStalledSent, machineUnpoweredSent; // (#3914) (session, (body, plot)) -> the stalled / unpowered lists last sent
    std::map<std::pair<uint32_t, std::pair<uint64_t, uint32_t>>, std::vector<uint8_t>> machineRatesSent; // (#4211) (session, (body, plot)) -> rates last sent
    // (#3913) Whether a plot's MachineStates go out again: its working parts or its anvil workpieces changed since the last
    // message to that player. When it says yes, `sent` and `last` become what the message carries.
    bool StatesOut(std::vector<int>& sent, const std::vector<int>& parts, std::vector<std::pair<int, std::string>>& last, const std::vector<std::pair<int, std::string>>& now) {
        if (parts == sent && now == last) return false;
        sent = parts; last = now;
        return true;
    }
    // (#1613 slice 4) Why a joined player's forge request is refused (nullptr: it stands). The part must be an anvil, within reach and
    // on ground the player may work (claimWhy: the claim's refusal, "" none); a job on the anvil needs the held hammer of the job's
    // metal tier or better (creative: any). The hammer is the server's own copy of what the player holds, never the client's word.
    const char* ForgeRefusal(bool isAnvil, float distance, const std::string& claimWhy, bool creative, const std::string& job, const std::string& held, const std::string& heldData, std::string* claimOut) {
        if (!isAnvil) return "That anvil isn't there any more";
        if (!claimWhy.empty()) { if (claimOut) *claimOut = claimWhy; return "claimed"; }
        if (distance > kMachineReach) return "That anvil is out of reach";
        if (creative || job.empty()) return nullptr;
        const AnvilStrike r = Composed_AnvilStrike(held, heldData, Forge_JobTier(job));
        if (r == AnvilStrike::NoHammer) return "Hammering needs a smith's hammer in hand";
        if (r == AnvilStrike::TooWeak) return "This metal needs a better hammer";
        return nullptr;
    }
    bool ListOut(std::vector<int>& sent, const std::vector<int>& parts) { if (parts == sent) return false; sent = parts; return true; } // (#3914) whether one of the plot's lists (stalled or unpowered) changed since the last message
    bool RatesOut(std::vector<uint8_t>& sent, const std::vector<uint8_t>& rates) { if (rates == sent) return false; sent = rates; return true; } // (#4211) whether the rates list changed since the last message
    std::map<std::pair<uint32_t, std::pair<uint64_t, uint32_t>>, std::vector<std::pair<int32_t, int32_t>>> machineSpeedsSent; // (#1311) (session, (body, plot)) -> turning parts last sent
    // (#1311) What MachineStates carries of a plot's rotation: the turning parts only, in tenths of RPM (so a speed that
    // barely moves sends nothing).
    std::vector<std::pair<int32_t, int32_t>> TurningParts(const std::vector<std::pair<int, float>>& speeds) {
        std::vector<std::pair<int32_t, int32_t>> out;
        for (const auto& [part, rpm] : speeds) if (const long v = std::lround(rpm * 10.0f); v != 0) out.push_back({ part, (int32_t)v });
        return out;
    }
    template <class Map> void ForgetSession(Map& sent, uint32_t session) {
        for (auto it = sent.begin(); it != sent.end();)
            if (it->first.first == session) it = sent.erase(it); else ++it;
    }
    void ForgetMachinesSent(uint32_t session) { // what MachineStates remembers of having told a session
        ForgetSession(machineStatesSent, session); ForgetSession(machineAnvilsSent, session); ForgetSession(machineStalledSent, session);
        ForgetSession(machineUnpoweredSent, session); ForgetSession(machineRatesSent, session); ForgetSession(machineSpeedsSent, session);
    }
    // (#854) the chests near each player: their views go to it (what crafting may draw on), once a second when they change
    constexpr float kChestRange = 10.0f;
    long long lastChestViews = 0;
    std::map<std::pair<uint32_t, Factory::MachineKey>, uint64_t> chestViewSent; // (session, chest) -> hash of what it was sent
    std::unordered_map<uint32_t, uint32_t> claimInside; // by session: the claim it stood in at the last step (enter/leave lines)
    bool ClaimBlocks(uint32_t session, const Planetoid* b, Vector3 local, bool count = true); // (#343, below)
    struct ForgeSent { std::vector<uint8_t> bytes; };   // (#1613) the forge state last sent to a session (the first send always goes)
    std::map<uint32_t, ForgeSent> forgeSent;
    void SendForgeState(uint32_t conn, uint32_t session, Planetoid& b, uint32_t plotId, int part); // (below)
    std::string ClaimRefusal(const Planetoid* b, Vector3 local);
    void OnDriveAction(uint32_t conn, uint32_t session, Remote& rm, Planetoid& b, Plot& plot, int part); // (#3839, below)
    std::vector<std::pair<Planetoid*, std::pair<Plot*, int>>> ChestsNear(uint32_t session, const Remote& r) { // (#343: not another team's claimed chests)
        std::vector<std::pair<Planetoid*, std::pair<Plot*, int>>> out;
        Planetoid* b = r.player.nearest;
        if (!b || !b->plots) return out;
        const Vector3 me = ReachFeet(r.player, b);
        for (auto& pl : b->plots->plots)
            for (int k = 0; k < (int)pl->parts.size(); ++k) {
                if (pl->parts[k].type != PartType::Chest) continue;
                const Int3 c = pl->parts[k].origin;
                if (Vector3Distance(pl->toBody({ (c.x + 1.0f) * kCellSize, (c.y + 1.0f) * kCellSize, (c.z + 1.0f) * kCellSize }), me) <= kChestRange && !ClaimBlocks(session, b, pl->toBody({ (c.x + 1.0f) * kCellSize, (c.y + 1.0f) * kCellSize, (c.z + 1.0f) * kCellSize }), false)) out.push_back({ b, { pl.get(), k } });
            }
        return out;
    }
    uint32_t ConnOf(uint32_t session); // (below)
    // (#854) crafts waiting for what they pulled from chests to arrive (Factory::Take delivers next tick)
    struct PendingCraft { uint32_t session = 0; int recipe = 0, count = 0; double until = 0.0; };
    std::vector<PendingCraft> pendingCrafts;
    void StepBeltSync(); // (#1735, below)
    void StepMachines(Scene& world) {
        // The factory ticks the plots near every player at full rate and publishes what they see.
        std::vector<Vector3> near;
        for (auto& [sid, r] : remotes) near.push_back((r.player.position - world.renderOrigin).toFloat());
        Factory::SetNearPoints(near);
        Factory::SetCameraNear(!Headless()); // (#1302) a dedicated server's camera is nobody: only its players make plots near
        std::vector<Factory::MachineKey> keys;
        for (const auto& [sid, w] : machineWatch) if (w.on) keys.push_back(w.key);
        for (const auto& [sid, r] : remotes) for (const auto& [b, pc] : ChestsNear(sid, r)) keys.push_back({ b->id, pc.first->id, pc.second }); // (#854)
        Factory::WatchMany(keys);
        if (SimTick() - lastChestViews >= 60) { // (#854) 1 Hz
            lastChestViews = SimTick();
            for (const auto& [conn, p] : peers) {
                if (!p.joined) continue;
                auto rit = remotes.find(p.session);
                if (rit == remotes.end()) continue;
                for (const auto& [b, pc] : ChestsNear(p.session, rit->second)) {
                    const Factory::MachineKey key{ b->id, pc.first->id, pc.second };
                    MsgMachineView v; v.body = b->netId; v.plot = pc.first->id; v.part = pc.second; v.view = Factory::Watched(key);
                    if (!v.view.valid) continue;
                    uint64_t h = 1469598103934665603ull;
                    for (const auto& s : v.view.inSlots) { for (char ch : s.first) { h ^= (uint8_t)ch; h *= 1099511628211ull; } h ^= (uint64_t)s.second; h *= 1099511628211ull; }
                    uint64_t& sent = chestViewSent[{ p.session, key }];
                    if (sent == h) continue;
                    sent = h;
                    SendMsg(conn, v);
                }
            }
        }
        // (#854) crafts that pulled from chests: done once the items are here, refused after 3 s
        for (size_t i = 0; i < pendingCrafts.size();) {
            PendingCraft& pc = pendingCrafts[i];
            auto rit = remotes.find(pc.session);
            const uint32_t conn = ConnOf(pc.session);
            const Recipe& rc = itemDB.recipes()[pc.recipe];
            if (rit == remotes.end()) { pendingCrafts.erase(pendingCrafts.begin() + i); continue; }
            Inventory& inv = rit->second.inventory;
            if (inv.canCraft(rc)) {
                const auto before = AllAmounts(inv);
                int made = 0;
                while (made < pc.count && inv.canCraft(rc) && inv.craft(rc)) ++made;
                if (conn) SendChangedItems(conn, inv, before);
                crafts += made;
                if (made >= pc.count || GetTime() > pc.until) { pendingCrafts.erase(pendingCrafts.begin() + i); continue; }
                pc.count -= made;
            } else if (GetTime() > pc.until) {
                if (conn) SendMsg(conn, MsgChat{ 0, std::string("Missing items for ") + rc.output + " (the chests near you didn't have enough)" });
                pendingCrafts.erase(pendingCrafts.begin() + i);
                continue;
            }
            ++i;
        }
        if (SimTick() - lastMachineViews >= 12) { // 5 Hz
            lastMachineViews = SimTick();
            for (const auto& [conn, p] : peers) {
                if (!p.joined) continue;
                auto it = machineWatch.find(p.session);
                if (it == machineWatch.end() || !it->second.on) continue;
                const auto& [bid, plot, part] = it->second.key;
                Planetoid* b = Planetoid::find(bid);
                if (!b) continue;
                MsgMachineView v; v.body = b->netId; v.plot = plot; v.part = part; v.view = Factory::Watched(it->second.key);
                if (!v.view.valid) continue;
                v.view.runLine = Alchemy_PanelLine(bid, plot, part); // (#1401) the host's run line for a vessel ("" for other machines)
                SendMsg(conn, v);
                if (b->plots) if (Plot* wp = b->plots->byId(plot)) if (part >= 0 && part < (int)wp->parts.size() && wp->parts[part].type == PartType::Anvil) SendForgeState(conn, p.session, *b, plot, part); // (#1613 slice 4) the anvil's forge session
            }
        }
        if (SimTick() - lastMachineStates >= 30) { // 2 Hz
            lastMachineStates = SimTick();
            for (const auto& [conn, p] : peers) {
                if (!p.joined) continue;
                auto rit = remotes.find(p.session);
                if (rit == remotes.end() || !rit->second.player.nearest || !rit->second.player.nearest->plots) continue;
                Planetoid* b = rit->second.player.nearest;
                const Vector3 me = b->toLocalD(rit->second.player.position).toFloat();
                for (const auto& pl : b->plots->plots) {
                    const Vector3 o = { (float)pl->origin.x, (float)pl->origin.y, (float)pl->origin.z };
                    if (Vector3Distance(o, me) > kMachineRange) continue;
                    std::vector<int> parts = Factory::WorkingParts(b->id, pl->id);
                    std::sort(parts.begin(), parts.end());
                    std::vector<uint8_t> rates; rates.reserve(parts.size()); // (#4211) each working part's percent, parallel to parts
                    for (int p : parts) rates.push_back((uint8_t)std::lround(Factory::WorkRate(b->id, pl->id, p) * 100.0f));
                    auto& sent = machineStatesSent[{ p.session, { b->id, pl->id } }];
                    std::vector<std::pair<int, std::string>> anvils = Factory::AnvilWorkpieces(b->id, pl->id); // (#3913)
                    auto& lastAnvils = machineAnvilsSent[{ p.session, { b->id, pl->id } }];
                    std::vector<int> stalled = Factory::StalledParts(b->id, pl->id); std::sort(stalled.begin(), stalled.end()); // (#3914)
                    std::vector<int> unpowered = Factory::UnpoweredParts(b->id, pl->id); std::sort(unpowered.begin(), unpowered.end());
                    auto& sentStalled = machineStalledSent[{ p.session, { b->id, pl->id } }]; auto& sentUnpowered = machineUnpoweredSent[{ p.session, { b->id, pl->id } }]; auto& sentRates = machineRatesSent[{ p.session, { b->id, pl->id } }];
                    const bool workOut = StatesOut(sent, parts, lastAnvils, anvils); const bool stalledOut = ListOut(sentStalled, stalled); const bool unpoweredOut = ListOut(sentUnpowered, unpowered); const bool ratesOut = RatesOut(sentRates, rates);
                    std::vector<std::pair<int, float>> rpms; Factory::RotationSpeeds(b->id, pl->id, rpms); // (#1311)
                    std::vector<std::pair<int32_t, int32_t>> speeds = TurningParts(rpms);
                    auto& sentSpeeds = machineSpeedsSent[{ p.session, { b->id, pl->id } }];
                    const bool speedsOut = speeds != sentSpeeds;
                    if (!workOut && !stalledOut && !unpoweredOut && !ratesOut && !speedsOut) continue;
                    MsgMachineStates s; s.body = b->netId; s.plot = pl->id; s.working.assign(parts.begin(), parts.end());
                    s.anvils = anvils; // (#3913) the whole list every time: a client replaces its plot's with it
                    s.stalled.assign(stalled.begin(), stalled.end()); s.unpowered.assign(unpowered.begin(), unpowered.end()); // (#3914) the whole lists every time: a client replaces its plot's with them
                    s.rates = rates; // (#4211) the whole list every time: a client replaces its plot's with it
                    if (speedsOut) { s.hasSpeeds = true; s.speeds = speeds; sentSpeeds = std::move(speeds); } // (#1311) only when changed: a long shaft line is not resent with each machine
                    SendMsg(conn, s);
                }
            }
        }
        StepBeltSync();
    }
    // ---- (#1735 PR 4) Belts replayed on clients: each player's near plots get a snapshot, then every belt step's events ----
    // (beltsync.h; #3814: the item tubes too). 10 times a second (two belt steps a message); a snapshot when the plot is new to the player, its layout
    // changed (a new epoch), the player fell out of the ring, or its client asked (BeltResync: its replica drifted).
    struct BeltSent { uint64_t netId = 0; uint32_t epoch = 0; int64_t step = -1; size_t lines = 0; bool snap = true; };
    std::map<std::pair<uint32_t, std::pair<uint64_t, uint32_t>>, BeltSent> beltSent; // (session, (body, plot))
    std::map<uint32_t, std::set<int>> beltNamesSent;                                  // session -> item ids it was named
    long long lastBeltSync = 0;
    int beltSnapshots = 0, beltResyncs = 0;
    std::vector<std::pair<int32_t, std::string>> BeltNames(uint32_t session, const BeltSyncSnapshot* snap, const std::vector<BeltSyncStep>* steps) {
        std::set<int>& known = beltNamesSent[session];
        std::vector<std::pair<int32_t, std::string>> out;
        auto name = [&](int id) { if (known.insert(id).second) out.push_back({ id, Factory::ItemName(id) }); };
        if (snap) for (const BeltLine& l : snap->lines) for (const BeltItem& it : l.items) name(it.item);
        if (snap) for (const TubeLine& l : snap->tubes) for (const TubePacket& p : l.packets) name(p.item); // (#3814)
        if (steps) for (const BeltSyncStep& s : *steps) for (const auto& ld : s.loads) name(ld.second);
        if (steps) for (const BeltSyncStep& s : *steps) for (const TubeSyncLoad& ld : s.tubeLoads) name(ld.item);
        return out;
    }
    void StepBeltSync() {
        if (SimTick() - lastBeltSync < 6) return;
        lastBeltSync = SimTick();
        std::vector<std::pair<uint64_t, uint32_t>> watch;
        std::map<std::pair<uint32_t, std::pair<uint64_t, uint32_t>>, BeltSent> next;
        for (const auto& [conn, p] : peers) {
            if (!p.joined) continue;
            auto rit = remotes.find(p.session);
            if (rit == remotes.end() || !rit->second.player.nearest || !rit->second.player.nearest->plots) continue;
            Planetoid* b = rit->second.player.nearest;
            const Vector3 me = b->toLocalD(rit->second.player.position).toFloat();
            for (const auto& pl : b->plots->plots) {
                const Vector3 o = { (float)pl->origin.x, (float)pl->origin.y, (float)pl->origin.z };
                if (Vector3Distance(o, me) > kMachineRange) continue;
                const std::pair<uint64_t, uint32_t> key{ b->id, pl->id };
                watch.push_back(key);
                const auto k = std::make_pair(p.session, key);
                auto old = beltSent.find(k);
                BeltSent st = old != beltSent.end() ? old->second : BeltSent{};
                st.netId = b->netId;
                if (!st.snap) {
                    MsgBeltSteps m; m.body = b->netId; m.plot = pl->id; m.epoch = st.epoch;
                    if (Factory::BeltSteps(b->id, pl->id, st.epoch, st.step, 256, m.steps, m.first, m.checksum)) {
                        if (!m.steps.empty()) {
                            st.step = m.first + (int64_t)m.steps.size() - 1;
                            if (st.lines > 0) { m.names = BeltNames(p.session, nullptr, &m.steps); SendMsg(conn, m); } // (no belts or tubes: nothing to replay)
                        }
                    } else st.snap = true; // a new layout, or the player fell out of the ring
                }
                if (st.snap) {
                    MsgBeltSnapshot m; m.body = b->netId; m.plot = pl->id;
                    if (Factory::BeltSnapshot(b->id, pl->id, m.snap)) { // (else asked for: ready next cycle)
                        st.snap = false; st.epoch = m.snap.epoch; st.step = m.snap.step; st.lines = m.snap.lines.size() + m.snap.tubes.size();
                        m.names = BeltNames(p.session, &m.snap, nullptr);
                        SendMsg(conn, m);
                        ++beltSnapshots;
                    }
                }
                next[k] = st;
            }
        }
        beltSent.swap(next); // (players who left or walked away: forgotten; they get a snapshot when they come back)
        for (auto it = beltNamesSent.begin(); it != beltNamesSent.end();) it = remotes.count(it->first) ? std::next(it) : beltNamesSent.erase(it);
        std::sort(watch.begin(), watch.end());
        watch.erase(std::unique(watch.begin(), watch.end()), watch.end());
        Factory::WatchBelts(watch);
    }
    void OnBeltResync(uint32_t session, const MsgBeltResync& q) {
        ++beltResyncs;
        for (auto& [k, st] : beltSent) if (k.first == session && st.netId == q.body && k.second.second == q.plot) st.snap = true;
    }
    // (#1684) The part changes of a dungeon edit, as the clients apply them (in order: the removes and places keep every plot's indices equal).
    void SendPartEdits(uint64_t bodyNet, uint32_t plotId, const std::vector<PartEdit>& edits) {
        for (const PartEdit& e : edits) {
            MsgPlotEdit out; out.session = 0; out.seq = 0; out.body = bodyNet; out.plot = plotId;
            if (e.remove) { out.op = NetPartOp::Remove; out.partIndex = (uint32_t)e.index; }
            else { out.op = NetPartOp::Place; out.part = NetPart{ (uint8_t)e.part.type, e.part.origin.x, e.part.origin.y, e.part.origin.z, e.part.orient, e.part.material }; }
            SendToJoined(out);
        }
    }
    // A vault door (a dungeon_key from the requester's inventory) or a lever (#1684), asked for as a machine action.
    void OnDungeonAction(uint32_t conn, Remote& rm, Planetoid& b, Plot& plot, const MsgMachineAction& a) {
        auto refuse = [&](const char* why) { ++machineActionsRefused; SendMsg(conn, MsgChat{ 0, why }); };
        const Part& pt = plot.parts[a.part];
        const bool vault = a.action == kMachineActUnlockVault, hatch = a.action == kMachineActToggleHatch;
        if (hatch ? !IsHatchType(pt.type) : vault ? !GateLocked(pt) : (pt.type != PartType::Lever || pt.material != 0)) { if (!vault) refuse("The lever is already down"); return; } // (a locked door that is open by now: nothing to say)
        const Int3 c = pt.origin;
        const Vector3 at = plot.toBody({ (c.x + 0.5f) * kCellSize, (c.y + 0.5f) * kCellSize, (c.z + 0.5f) * kCellSize });
        if (Vector3Distance(at, ReachFeet(rm.player, &b)) > kMachineReach) { refuse("That is out of reach"); return; }
        std::vector<PartEdit> edits;
        const auto before = AllAmounts(rm.inventory);
        if (hatch) {
            if (Station_ToggleHatch(plot, a.part, &edits) == -2) { refuse("Interlocked: the other door of the lock is open"); return; }
        } else if (vault) {
            if (!rm.inventory.remove("dungeon_key", 1)) { refuse("Locked: it needs a dungeon key"); return; }
            Dungeon_UnlockVault(plot, a.part, &edits);
            SendMsg(conn, MsgChat{ 0, "The vault door unlocks" });
        } else {
            const int gates = Dungeon_PullLever(plot, a.part, &edits);
            SendMsg(conn, MsgChat{ 0, gates <= 0 ? "The lever clicks, and nothing happens" : "Somewhere, a gate grinds open" });
        }
        SendPartEdits(b.netId, plot.id, edits);
        SendChangedItems(conn, rm.inventory, before);
        ++machineActions;
    }
    // (#2072) A ruin cache the requester held E on: opened here (once per world), the rewards from their team's roll; the
    // part edit tells everyone it is open, the requester gets the result lines.
    void OnCacheAction(uint32_t conn, uint32_t session, Remote& rm, Planetoid& b, Plot& plot, int part) {
        auto refuse = [&](const std::string& why) { ++machineActionsRefused; if (!why.empty()) SendMsg(conn, MsgChat{ 0, why }); };
        const Part pt = plot.parts[part]; // a copy: opening re-places the part (plot.parts changes under a reference)
        const Vector3 at = plot.toBody({ (pt.origin.x + 0.5f) * kCellSize, (pt.origin.y + 0.5f) * kCellSize, (pt.origin.z + 0.5f) * kCellSize });
        if (Vector3Distance(at, ReachFeet(rm.player, &b)) > kCacheReach) { refuse("That is out of reach"); return; }
        const auto before = AllAmounts(rm.inventory);
        std::vector<CacheRoll> rolls;
        std::vector<std::pair<std::string, int>> overflow;
        std::vector<PartEdit> edits;
        std::string why;
        CacheGear gear; // (#3352) the gear drop: this session's player, rolled with their combat level
        gear.player = session;
        gear.combatLevel = Skills_CombatLevel(rm.skills);
        std::vector<CacheGear> others = Host_CacheNearby(b, at, session); // (#3421)
        if (!Cache_Open(b, plot, part, rm.inventory, TeamOfSession(session), rolls, overflow, &edits, &why, &gear, &others)) { refuse(why); return; }
        SendPartEdits(b.netId, plot.id, edits);
        SendChangedItems(conn, rm.inventory, before);
        std::string name;
        for (const Session& s : sessions) if (s.id == session) name = s.name;
        for (const auto& [item, n] : overflow) Combat_DropFor(b.name, DVec3(at), InvSlot{ item, (int64_t)n * 100 }, name); // what didn't fit: at the cache
        for (const InvSlot& s : gear.found) if (rm.inventory.addInstance(s.id, s.data) < 0) Combat_DropFor(b.name, DVec3(at), s, name); // (#3352) after the deltas: a full bag drops it at the cache
        Host_CacheDeliver(others); // (#3421)
        SendMsg(conn, MsgChat{ 0, std::string("Opened the ") + CacheKindName(CacheKindOf(pt)) + ":" }); // (the client's result panel: RuinCache_TakeHostLine)
        for (const CacheRoll& r : rolls) SendMsg(conn, MsgChat{ 0, "  " + r.text });
        ++machineActions;
    }
    // (#5327) A joined player's hand-take of a circle's output, as gameui's chargeCircleStrain does for the local player.
    // `n` of `item` is what the factory took (gFactoryCircleTaken). conn 0: no chat line.
    void Host_CircleStrain(uint32_t conn, uint32_t session, Remote& r, const std::string& item, int n) {
        if (!Magic_Enabled() || n <= 0) return;
        TeamEvent(session, "count", "arcane_transmute", n);
        const float strain = Transmute_HandStrain(item, n);
        if (strain <= 0.0f || !Strain_Add(r.magic, strain)) return;
        r.survival.health = Burden_BacklashHealth(r.survival.health, 100.0f);
        r.magic.pool = 0.0f;
        if (conn) SendMsg(conn, MsgChat{ 0, "The circle's strain breaks over you" });
    }
    // (#5327) The first find of magic and the shrine's night cure for a joined player, as MagicDiscovery_Update and
    // Shrine_Update do for the local one: the server keeps the flag and the burden, so it is the one that changes them.
    void Host_RemoteMagicEvents(Scene& world, uint32_t session, Remote& r, float dt) {
        if (!Magic_Enabled() || r.survival.dead) return;
        const uint32_t conn = ConnOf(session);
        if (!r.magic.found) {
            const bool page = r.inventory.count(kFirstSightPage) > 0;
            bool hit = page || r.inventory.count(kResonantCrystal) > 0;
            MagicRoute route = page ? MagicRoute::Loot : MagicRoute::Crystal;
            if (!hit) {
                Planetoid* start = StartBody(world);
                const auto* pf = start ? dynamic_cast<const PlanetField*>(start->field.get()) : nullptr;
                const ManaField* f = Magic_Field(world);
                uint64_t body = 0; Vector3 local{}; double scale = 1.0;
                hit = pf && f && RemoteLocal(r, body, local, scale) && body == start->netId && MagicDiscovery_OnNode(*f, *pf, local);
                route = MagicRoute::Node;
            }
            if (hit) {
                const std::map<std::string, double> before{ { kFirstSightPage, r.inventory.amount(kFirstSightPage) } };
                if (MagicDiscovery_OnFind(r.magic, page).givePage && itemDB.find(kFirstSightPage)) r.inventory.add(kFirstSightPage, 1);
                if (conn) {
                    SendInventoryDeltas(conn, r.inventory, before);
                    SendMsg(conn, MsgChat{ 0, MagicDiscovery_FindLine(route) });
                }
                TeamEvent(session, "count", "arcane_find");
                r.magicSentAt = -1e9;
            }
        }
        bool inWard = false, dark = false;
        Shrine_Look(world, r.player, inWard, dark);
        if (const float cure = ShrineNight_Step(r.shrineNight, dt, dark, inWard); cure > 0.0f) {
            TeamEvent(session, "count", "arcane_shrine");
            if (r.magic.burden > 0.0f) {
                Burden_Cure(r.magic, cure);
                if (conn) SendMsg(conn, MsgChat{ 0, "A night in the shrine's ward eases your burden" });
            }
        }
    }
    void OnMachineAction(uint32_t conn, uint32_t session, const MsgMachineAction& a) {
        auto rit = remotes.find(session);
        Planetoid* b = Planetoid::findNet(a.body);
        Plot* plot = b && b->plots ? b->plots->byId(a.plot) : nullptr;
        auto refuse = [&](const char* why) { ++machineActionsRefused; SendMsg(conn, MsgChat{ 0, why }); };
        if (rit == remotes.end() || rit->second.survival.dead) return;
        if (a.action == kMachineActUnlockVault || a.action == kMachineActPullLever || a.action == kMachineActToggleHatch) { // (#1684) a dungeon's door or lever, (#1275) a station hatch: not a machine
            if (!plot || a.part < 0 || a.part >= (int)plot->parts.size()) { refuse("That isn't there any more"); return; }
            const Vector3 at = plot->toBody({ (plot->parts[a.part].origin.x + 0.5f) * kCellSize, (plot->parts[a.part].origin.y + 0.5f) * kCellSize, (plot->parts[a.part].origin.z + 0.5f) * kCellSize });
            if (ClaimBlocks(session, b, at)) { const std::string why = ClaimRefusal(b, at); refuse(why.c_str()); return; } // (#343)
            OnDungeonAction(conn, rit->second, *b, *plot, a);
            return;
        }
        if (a.action == kMachineActOpenCache) { // (#2072) a ruin cache: not a machine; ruins are never claimed ground
            if (!plot || a.part < 0 || a.part >= (int)plot->parts.size() || plot->parts[a.part].type != PartType::RuinCache) { refuse("That isn't there any more"); return; }
            OnCacheAction(conn, session, rit->second, *b, *plot, a.part);
            return;
        }
        if (a.action == kMachineActDrive) { // (#3839) a contraption drive: not a machine
            if (!plot || a.part < 0 || a.part >= (int)plot->parts.size() || !IsContraptionDrive(plot->parts[a.part].type)) { refuse("That drive isn't there any more"); return; }
            OnDriveAction(conn, session, rit->second, *b, *plot, a.part);
            return;
        }
        if (b && b->contraption) { refuse("It is moving: wait until it has landed"); return; } // (#3839)
        if (a.action == kMachineActCrank) { // (#1311) a hand crank is no machine; repeated while held
            if (!plot || a.part < 0 || a.part >= (int)plot->parts.size() || plot->parts[a.part].type != PartType::HandCrank) return;
            const Int3 o = plot->parts[a.part].origin;
            const Vector3 at = plot->toBody({ (o.x + 0.5f) * kCellSize, (o.y + 0.5f) * kCellSize, (o.z + 0.5f) * kCellSize });
            std::string why;
            if (ClaimBlocks(session, b, at)) why = ClaimRefusal(b, at);
            else if (Vector3Distance(at, ReachFeet(rit->second.player, b)) > kMachineReach) why = "That crank is out of reach";
            if (why.empty()) Factory::Crank(b->id, plot->id, a.part);
            else if (GetTime() >= crankRefuseAfter[session]) { refuse(why.c_str()); crankRefuseAfter[session] = GetTime() + 3.0; } // (not ten lines a second)
            return;
        }
        // (#1311) a client aiming at a shaft, cog, crank or gauge watches it (6, 7) for its speed and load
        const bool shaftWatch = plot && a.part >= 0 && a.part < (int)plot->parts.size() && IsRotationPart(plot->parts[a.part].type) && !IsMachine(plot->parts[a.part].type) && (a.action == 6 || a.action == 7);
        // (#2181) a client aiming at a sealed cache watches it (6, 7) for its lock's charge: the factory simulates its lock
        const bool cacheWatch = plot && a.part >= 0 && a.part < (int)plot->parts.size() && plot->parts[a.part].type == PartType::RuinCache && (a.action == 6 || a.action == 7);
        // (#5558) a formed multiblock's controller: watched (6, 7) and given an alternate recipe, nothing else
        const bool formedCtl = plot && a.part >= 0 && a.part < (int)plot->parts.size() && plot->parts[a.part].type == PartType::MbController
            && std::binary_search(plot->formed.begin(), plot->formed.end(), a.part) && (a.action == 6 || a.action == 7 || a.action == kMachineActChooseAlt);
        if (!plot || a.part < 0 || a.part >= (int)plot->parts.size() || !(IsMachine(plot->parts[a.part].type) || cacheWatch || shaftWatch || formedCtl)) { refuse("That machine isn't there any more"); return; }
        const Factory::MachineKey key{ b->id, plot->id, a.part };
        if (a.action == 7) { machineWatch[session].on = false; return; }
        // Reach: the machine's origin cell from the player (body-local)
        const Int3 c = plot->parts[a.part].origin;
        const Vector3 at = plot->toBody({ (c.x + 1.0f) * kCellSize, (c.y + 1.0f) * kCellSize, (c.z + 1.0f) * kCellSize });
        if (ClaimBlocks(session, b, at)) { if (!shaftWatch) { const std::string why = ClaimRefusal(b, at); refuse(why.c_str()); } return; } // (#343) no opening another team's chests and machines
        if (Vector3Distance(at, ReachFeet(rit->second.player, b)) > kMachineReach) { if (a.action != 6) refuse("That machine is out of reach"); return; }
        if (a.action == 6) { // (#1613) a watch moved to another machine: its forge state goes out again at once
            const MachineWatch& old = machineWatch[session];
            if (!old.on || old.key != key) forgeSent.erase(session);
            machineWatch[session] = { key, true };
            return;
        }
        Inventory& inv = rit->second.inventory;
        const PartType type = plot->parts[a.part].type;
        const auto before = AllAmounts(inv);
        ++machineActions;
        const auto handFed = [&] { SettlementFood_HandInsert(b->id, plot->id, a.part); }; // (#3780) once an insert is queued
        if (type == PartType::Campfire) Factory::SetCookSpeed(session, (int)std::lround(StatsOf(rit->second)("cook_speed") * 100.0f)); // (#3361)
        switch (a.action) {
            case 1: case 3: case 8: { // one item into the machine (or its fuel slot; 8: one storage slot of a chest, #862)
                if (!a.data.empty()) { // (#1446 2b) exactly that item with its record: a chest slot, or a machine (the factory refuses all
                                       // but an assembler set to disassemble, and sends it back to this player through gFactoryDeliver)
                    if (a.action == 3) { refuse("It doesn't take that"); return; }
                    const int cell = inv.findInstance(a.item, a.data);
                    if (cell < 0) { refuse("You don't have that"); return; }
                    const InvSlot one = inv.takeInstance(cell); // (journalled: the client sees it go)
                    if (a.action == 8) Factory::InsertSlot(b->id, plot->id, a.part, one.id, 1, a.slot, session, 0, one.data);
                    else Factory::Insert(b->id, plot->id, a.part, one.id, 1, session, 0, one.data);
                    handFed();
                    break;
                }
                const int n = std::min<int>(a.count, inv.count(a.item));
                const std::vector<std::string> fuels = a.action == 3 ? Factory::FuelsOf(type) : std::vector<std::string>{};
                // (#1427 L7c) an assembler may be set to disassemble: the factory checks its mode and gives back what it refuses
                const bool takes = a.action == 3 ? std::find(fuels.begin(), fuels.end(), a.item) != fuels.end() : Factory::Accepts(type, a.item) || Factory::Accepts(type, a.item, 1);
                // (#1324) a fraction more, into a chest only, and only if the player has it
                const int centi = a.action != 3 && type == PartType::Chest && llround(inv.amount(a.item) * 100.0) >= n * 100LL + a.centi ? a.centi : 0;
                if ((n <= 0 && centi <= 0) || !takes) { refuse("It doesn't take that"); return; }
                const int64_t fresh = inv.freshOfAmount(a.item, n + centi / 100.0); // (#3906, #6748) the cells removeAmount takes
                inv.removeAmount(a.item, n + centi / 100.0);
                if (a.action == 3) Factory::InsertFuel(b->id, plot->id, a.part, a.item, n, session);
                else if (a.action == 8) Factory::InsertSlot(b->id, plot->id, a.part, a.item, n, a.slot, session, centi, {}, fresh);
                else Factory::Insert(b->id, plot->id, a.part, a.item, n, session, centi, {}, fresh);
                if (a.action != 3) handFed();
                break;
            }
            case 2: { // everything it takes (I): not tools; a chest not what is on the hotbar (as the local I)
                const auto all = inv.all();
                for (const auto& [item, n] : all) {
                    if (n <= 0 || !Factory::Accepts(type, item) || KindOf(item) == ItemKind::Tool) continue;
                    const int64_t fresh = inv.freshOf(item); // (#3906)
                    if (inv.remove(item, n)) { Factory::Insert(b->id, plot->id, a.part, item, n, session, 0, {}, fresh); handFed(); }
                }
                break;
            }
            case 4: Factory::Extract(b->id, plot->id, a.part, session); break;                       // O: the outputs (delivered next tick)
            case 9: // (#862) some of an item out of a chest into the inventory (the scroll wheel)
                if (type != PartType::Chest || a.count <= 0 || a.item.empty()) { refuse("Only a chest gives that way"); return; }
                Factory::Take(b->id, plot->id, a.part, a.item, a.count, session);
                break;
            case 5: // one slot of its screen; with a count (#854), that much of it (its client puts it on its cursor)
                if (a.count > 0) Factory::TakeSlotToCursor(b->id, plot->id, a.part, a.slot, a.which, a.count, session);
                else Factory::TakeSlot(b->id, plot->id, a.part, a.slot, a.which, session);
                break;
            case 10: // (#1103) light (count 1) or put out a campfire
                if (type != PartType::Campfire) { refuse("Only a campfire lights that way"); return; }
                Factory::SetFire(b->id, plot->id, a.part, a.count != 0, session);
                break;
            case kMachineActChooseAlt: // (#2072) an alternate recipe the requester's team has from a ruin cache ("" none)
                if (!a.item.empty() && !Caches_TeamHasAlt(TeamOfSession(session), a.item)) { refuse("Your team hasn't found that recipe"); return; }
                if (!Factory::SetAlt(b->id, plot->id, a.part, a.item)) { refuse("That machine has no such recipe"); return; }
                break;
            case kMachineActAssemblerMode: // (#1271 L6c, #5678) a mode-switch part's mode: assembler 0/1, anvil repair / re-forge
                if (!PartHasModeSwitch(type)) { refuse("Only a mode-switch part switches that way"); return; }
                Factory::SetMode(b->id, plot->id, a.part, a.count != 0 ? 1 : 0);
                break;
            case kMachineActPickRecipe: { // (#1271 L6c) a machine's recipe pick ("" any): only an output one of its recipes makes
                bool known = a.item.empty();
                for (const Factory::RecipeInfo& r : Factory::RecipeList()) known = known || (r.machine == type && !r.out.empty() && r.out[0].first == a.item);
                if (!known) { refuse("That machine makes no such thing"); return; }
                Factory::SetPick(b->id, plot->id, a.part, a.item);
                break;
            }
            case kMachineActPhial: { // (#1400) a phial or full jar on an alchemy vessel: the host pours; the deltas go back below
                std::string say;
                if (!Alchemy_UsePhialsFor(inv, b->id, plot->id, a.part, type, a.item, say)) { refuse("That isn't a phial use"); return; }
                if (!say.empty()) SendMsg(conn, MsgChat{ 0, say });
                break;
            }
            case kMachineActHandIn: { // (#3907) milestone hand-in at a lab, run on the requester's inventory and team
                if (type != PartType::SteamLab && !(type >= PartType::LvLab && type <= PartType::HvLab)) { refuse("That isn't a lab"); return; }
                std::vector<std::string> lines;
                int done = 0;
                if (const int team = TeamOfSession(session)) { // (#3907) as the craft check at :3130
                    QuestBookState& book = TeamQuests_Book(team);
                    QuestBook_Select(&book); ResearchGate_SelectTeam(team);
                    done = ResearchGate_HandIn(inv, &lines);
                    QuestBook_Select(nullptr); ResearchGate_SelectTeam(0);
                }
                if (done <= 0) { // (the ruling) no milestone met: everything the lab takes, as case 2 (:953-959) does
                    const auto all = inv.all();
                    for (const auto& [item, n] : all) {
                        if (n <= 0 || !Factory::Accepts(type, item) || KindOf(item) == ItemKind::Tool) continue;
                        if (inv.remove(item, n)) Factory::Insert(b->id, plot->id, a.part, item, n, session);
                    }
                    break;
                }
                for (const std::string& line : lines) SendMsg(conn, MsgChat{ 0, line }); // (#3907) completed lines back to the requester
                break;
            }
            default: return;
        }
        SendChangedItems(conn, inv, before);
    }

    // (#1613 slice 4) A joined smith's forge request: checked as a machine action is (reach, claims) plus the held hammer, then
    // played through the same Factory calls the local player's HUD makes, at the requester's own Smithing cap.
    int forgeActions = 0, forgeRefused = 0, forgeStates = 0;
    void OnForgeAction(uint32_t conn, uint32_t session, const MsgForgeAction& a) {
        auto rit = remotes.find(session);
        if (rit == remotes.end() || rit->second.survival.dead) return;
        Planetoid* b = Planetoid::findNet(a.body);
        Plot* plot = b && b->plots ? b->plots->byId(a.plot) : nullptr;
        const bool isAnvil = plot && a.part >= 0 && a.part < (int)plot->parts.size() && plot->parts[a.part].type == PartType::Anvil;
        std::string claimWhy, job, held, heldData; float dist = 0.0f; bool nearBody = false;
        if (isAnvil) {
            const Int3 c = plot->parts[a.part].origin;
            const Vector3 at = plot->toBody({ (c.x + 1.0f) * kCellSize, (c.y + 1.0f) * kCellSize, (c.z + 1.0f) * kCellSize });
            if (ClaimBlocks(session, b, at)) claimWhy = ClaimRefusal(b, at);
            const Vector3 feet = ReachFeet(rit->second.player, b);
            nearBody = feet.x < 1e30f;
            dist = nearBody ? Vector3Distance(at, feet) : 1e9f;
            job = Factory::AnvilJobItem(b->id, plot->id, a.part); // the job the anvil works on, as the player's own gate reads it (buildtool.cpp)
            held = HeldItem(session);
            heldData = RemoteHeldData(session, held); // the held copy's record, as the shots and spells read it
        }
        std::string claimOut;
        const char* why = ForgeRefusal(isAnvil, dist, claimWhy, rit->second.creative, job, held, heldData, &claimOut);
        if (why) { ++forgeRefused; SendMsg(conn, MsgChat{ 0, claimOut.empty() ? std::string(why) : claimOut }); return; }
        const Factory::Smith cap{ Skills_SmithingCapOf(rit->second.skills), Skills_ForgePercent(rit->second.skills, "forge_repair"),
                                  Skills_ForgePercent(rit->second.skills, "forge_save") }; // the player's own, as the server counts them
        ++forgeActions;
        switch (a.op) {
            case 1: { // one stroke: the queue, the session's stroke count and a finished session refuse it (silently: a held key)
                ForgeMove mv{}; mv.type = (ForgeStroke)a.stroke; mv.x = a.x; mv.y = a.y; mv.dx = a.dx; mv.dy = a.dy;
                if (Factory::ForgeStroke(b->id, plot->id, a.part, mv, cap)) RemoteXp(session, "forge_stroke"); else ++forgeRefused;
                break;
            }
            case 2: if (!Factory::ForgeFinish(b->id, plot->id, a.part, cap)) ++forgeRefused; break;
            case 3: case 4: if (!Factory::SetQuickForge(b->id, plot->id, a.part, a.op == 3)) { ++forgeRefused; SendMsg(conn, MsgChat{ 0, "The forge is under way: finish this piece first" }); } break;
            case 5: Factory::Strike(b->id, plot->id, a.part, cap); break; // a Quick forge's strike (or the solver's)
            default: break;
        }
    }
    // The forge session of the anvil a player watches, sent when it changes (and at once when the watch moves to an anvil).
    void SendForgeState(uint32_t conn, uint32_t session, Planetoid& b, uint32_t plotId, int part) {
        MsgForgeState m; m.body = b.netId; m.plot = plotId; m.part = part;
        Factory::ForgeSessionView v;
        if (Factory::ForgeSession(b.id, plotId, part, v, true) && v.pattern) {
            m.active = true; m.quick = v.quick; m.finished = v.finished; m.pattern = v.pattern->id;
            m.h.assign(v.state.h.begin(), v.state.h.end());
            m.heat = (uint16_t)std::clamp(v.state.heat, 0, 1000); m.tick = v.state.tick; m.strokes = (uint32_t)std::max(0, v.state.strokes);
            m.waste = (uint32_t)std::max(0, v.state.waste); m.reheats = (uint32_t)std::max(0, v.state.reheats); m.inputUnits = (uint32_t)std::max(0, v.state.inputUnits);
            m.anvilCap = (uint8_t)std::clamp(v.anvilCap, 75, 130); m.metalTier = (uint8_t)std::clamp(v.metalTier, 0, 8);
        }
        NetWriter w; NetWrite(w, m);
        ForgeSent& sent = forgeSent[session];
        if (sent.bytes == w.bytes) return; // nothing new (the first send, empty before, always goes: a session or the word that there is none)
        sent.bytes = w.bytes; ++forgeStates;
        SendMsg(conn, m);
    }

    // ---- Plants and farming (#335) ----
    // Plants are generated from the seed (stable ids); the server's removals (id -> world time) are the world's: a fell is a
    // request checked here (standing in a loaded tile, within reach, not faster than the tool can fell it), the drops go to
    // the feller's inventory, and every removal goes to every client (MsgPlants), which regrows it on the shared clock.
    // Removals made any other way here (a host's own player) are found by diffing each body's copy-on-write removals.
    // Farm fields live here too: sowing and harvesting are requests; each client gets the fields near it when they change.
    constexpr float kPlantReach = 14.0f;  // m (the tool's 12 m reach, plus movement while the request travels)
    inline bool PlantInReach(float localDist, double scale) { return (double)localDist * scale <= (double)kPlantReach; }  // body-local distance times the body's scale is metres, #1857 M21
    inline std::string AnimalUseFailure(bool done, int action, const std::string& why) { return done ? "" : (action == 1 ? "It won't eat: " : "Nothing to take: ") + why; }
    constexpr float kFarmRange = 300.0f;  // m: fields sent to a client around its player (crops draw to 120 m)
    std::unordered_map<uint64_t, std::shared_ptr<const PlantRemovals>> plantsSeen; // by body id: the removals last sent
    long long lastFarmTick = 0;
    int plantsFelled = 0, plantsRefused = 0, farmActions = 0, farmListsSent = 0;
    void SendPlants(uint32_t conn, uint64_t bodyNet, uint32_t session, const std::vector<std::pair<uint64_t, double>>& list) {
        for (size_t i = 0; i < list.size(); i += 4096) {
            MsgPlants m; m.body = bodyNet; m.session = session;
            m.removed.assign(list.begin() + i, list.begin() + std::min(list.size(), i + 4096));
            if (conn) SendMsg(conn, m); else SendToJoined(m);
        }
    }
    void SendAllPlants(Scene& world, uint32_t conn) { // at a join: every body's removals so far
        for (auto& o : world.objects)
            if (auto* p = dynamic_cast<Planetoid*>(o.get()); p && p->trees) {
                std::vector<std::pair<uint64_t, double>> list(p->trees->removals().begin(), p->trees->removals().end());
                if (!list.empty()) SendPlants(conn, p->netId, 0, list);
            }
    }
    void StepPlants(Scene& world) {
        for (auto& o : world.objects) {
            auto* p = dynamic_cast<Planetoid*>(o.get());
            if (!p || !p->trees) continue;
            const auto now = p->trees->removalsShared();
            auto& seen = plantsSeen[p->id];
            if (seen == now) continue;
            std::vector<std::pair<uint64_t, double>> fresh;
            for (const auto& [id, t] : *now) { if (!seen) { fresh.push_back({ id, t }); continue; } auto it = seen->find(id); if (it == seen->end() || it->second != t) fresh.push_back({ id, t }); }
            seen = now;
            if (!fresh.empty()) SendPlants(0, p->netId, 0, fresh);
        }
        // Farm fields near each player, 4 times a second when they changed (growth to 1/200: a crop of an hour every ~18 s)
        if (SimTick() - lastFarmTick < 15) return;
        lastFarmTick = SimTick();
        for (const auto& [conn, peer] : peers) {
            if (!peer.joined) continue;
            auto rit = remotes.find(peer.session);
            if (rit == remotes.end() || !rit->second.player.nearest) continue;
            Planetoid& b = *rit->second.player.nearest;
            MsgFarmFields m; m.body = b.netId;
            Farm_FieldsNear(b, b.toLocalD(rit->second.player.position).toFloat(), kFarmRange, m.fields);
            uint64_t h = 1469598103934665603ull ^ b.id;
            auto mix = [&h](uint64_t v) { h = (h ^ v) * 1099511628211ull; };
            for (const NetFarmField& f : m.fields) { mix((uint64_t)llroundf(f.x * 20.0f)); mix((uint64_t)llroundf(f.y * 20.0f)); mix((uint64_t)llroundf(f.z * 20.0f)); mix(std::hash<std::string>{}(f.crop)); mix((uint64_t)lroundf(f.growth * 200.0f)); }
            if (h == rit->second.farmHash) continue;
            rit->second.farmHash = h;
            SendMsg(conn, m);
            ++farmListsSent;
        }
    }
    void OnPlantAction(uint32_t conn, uint32_t session, const MsgPlantAction& a) {
        auto rit = remotes.find(session);
        Planetoid* b = Planetoid::findNet(a.body);
        if (rit == remotes.end() || rit->second.survival.dead || !b) return;
        Remote& rm = rit->second;
        auto refuse = [&](const char* why) { ++plantsRefused; if (why) SendMsg(conn, MsgChat{ 0, why }); };
        const Vector3 me = ReachFeet(rm.player, b);
        const auto before = AllAmounts(rm.inventory);
        if (a.action == 1) { // fell a plant
            Plant pl;
            // (#1107) every refusal is logged with its reason: plants near a fresh spawn couldn't be felled, silently
            auto refuseLog = [&](const char* reason, const char* tell) {
                printf("host: plant %016llx refused for session %u: %s\n", (unsigned long long)a.plant, session, reason);
                refuse(tell);
            };
            if (!b->trees) { refuseLog("the body has no trees here", nullptr); return; }
            if (!b->trees->findPlant(a.plant, pl)) {
                if (b->trees->removals().count(a.plant)) { refuseLog("already felled (its removal is on its way)", nullptr); return; } // (another player's)
                // Not in the server's tile: the tile isn't loaded here, or a clearing (a structure, a spring) took it on the
                // server only. Tell the client it's gone there, so the two worlds agree instead of the player swinging at nothing.
                refuseLog("not in the server's tile (not loaded, or cleared on the server only)", "That plant isn't there on the server");
                SendPlants(conn, b->netId, 0, { { a.plant, WorldTime() } });
                return;
            }
            if (const float d = Vector3Distance(pl.base, me); !PlantInReach(d, b->scale)) { refuseLog(TextFormat("out of reach (%.1f m)", d * (float)b->scale), "That's out of reach"); return; }
            if (ClaimBlocks(session, b, pl.base)) { const std::string why = ClaimRefusal(b, pl.base); refuseLog(why.c_str(), why.c_str()); return; } // (#343)
            const std::string held = HeldItem(session); // (#1868) only if the player has it
            const int hits = TerrainTool_HitsToFell(pl, RemoteToolOf(session, held));
            const double minGap = 0.5 * 0.3 * (hits - 1); // half the swings it takes (latency, a held-on beat)
            if (SimTime() - rm.lastFellAt < minGap) { refuseLog(TextFormat("too soon (%.2f s of %.2f s, %d swings with '%s')", SimTime() - rm.lastFellAt, minGap, hits, held.c_str()), nullptr); return; }
            rm.lastFellAt = SimTime();
            PlantDrops drops = TerrainTool_PlantDrops(*b, pl);
            TerrainTool_ScalePlantDrops(drops, pl, StatsOf(rm)); // (#920) the player's Woodcutting and Foraging perks
            for (const auto& [item, n] : drops.items) rm.inventory.pickUp(item, n); // (#5637)
            const double when = WorldTime();
            b->trees->remove(a.plant, when);
            plantsSeen[b->id] = b->trees->removalsShared(); // (sent here, with who felled it)
            SendPlants(0, b->netId, session, { { a.plant, when } }); // (#5337) not read back: a planted id never enters removals
            ++plantsFelled;
            if (pl.tree()) { RemoteXp(session, "chop", (double)hits); RemoteXp(session, "tree_felled"); } // (#920) Woodcutting; Foraging
            else RemoteXp(session, pl.stone() ? "loose_stone" : "bush");
        } else if (a.action == 4) { // (#5305) plant a sapling at a point of soil
            const Vector3 ground{ a.x, a.y, a.z };
            auto refuseLog = [&](const std::string& why) { printf("host: planting refused for session %u: %s\n", session, why.c_str()); refuse(why.c_str()); };
            if (!PlantInReach(Vector3Distance(ground, me), b->scale)) { refuseLog("That's out of reach"); return; }
            if (ClaimBlocks(session, b, ground)) { refuseLog(ClaimRefusal(b, ground)); return; } // (#343)
            uint64_t id = 0; Vector3 at{}; // (#5305) the record snaps to its cell's ground: that point must not be claimed either
            const auto* pf = dynamic_cast<const PlanetField*>(b->field.get());
            if (pf && b->edits && PlantedLocate(*pf, *b->edits, ground, id, at) && ClaimBlocks(session, b, at)) { refuseLog(ClaimRefusal(b, at)); return; }
            std::string why;
            if (!TerrainTool_PlantSaplingFor(rm.inventory, *b, ground, &why)) { refuseLog(why); return; }
        } else { // sow / harvest at a point of farmland ground (#1085)
            const Vector3 ground{ a.x, a.y, a.z };
            if (Vector3Distance(ground, me) > kMachineReach) { refuse("That farmland is out of reach"); return; }
            if (ClaimBlocks(session, b, ground)) { const std::string why = ClaimRefusal(b, ground); refuse(why.c_str()); return; } // (#343)
            std::string why;
            if (a.action == 2) {
                if (!Farm_SowFor(rm.inventory, *b, ground, a.seed, &why)) { refuse(why.empty() ? nullptr : why.c_str()); return; }
                TeamEvent(session, "count", "plant");
                RemoteXp(session, "plant"); // (#920) Farming
            } else {
                if (Farm_HarvestFor(rm.inventory, *b, ground, &why, StatsOf(rm)) <= 0) { refuse(why.empty() ? nullptr : why.c_str()); return; } // (#920) their Farming perks
                TeamEvent(session, "count", "harvest");
                RemoteXp(session, "harvest"); // (#920) Farming
            }
            for (auto& [s, r] : remotes) r.farmHash = 0; // (everyone near sees it at once)
            lastFarmTick = 0;
            ++farmActions;
        }
        SendChangedItems(conn, rm.inventory, before);
    }

    // (#1886) The store to a team's online members if it changed since their last one.
    void SendChangedTeamStore(int team, const std::vector<std::pair<uint32_t, uint32_t>>& members) {
        std::string store;
        if (!TeamStoreTextForNet(team, store) || store == teamStoreSent[team]) return;
        teamStoreSent[team] = store; teamStoreSentAt[team] = SimTick();
        for (const auto& [s, c] : members) { MsgTeamStore m; m.team = (uint32_t)team; m.text = store; SendMsg(c, m); ++teamStoreMsgs; }
    }
    void StepTeamQuests(Scene& world) {
        if (SimTick() - lastQuestTick < 60) return; // once a second
        lastQuestTick = SimTick();
        // Nights survived, as single player counts them (survival.cpp): per player, for their team
        const Vector3 sunDir = Vector3Normalize(world.sunDirection);
        for (auto& [sid, r] : remotes) {
            if (!r.player.nearest) continue;
            bool dark = Vector3DotProduct(sunDir, r.player.up) < -0.1f;
            // tests: RAYLIBGAME_HOST_NIGHT="a,b": night for everyone from a to b seconds after the first join (a real night
            // here is half an hour of game time; a sped-up world makes streaming chase the spin)
            if (const char* nt = getenv("RAYLIBGAME_HOST_NIGHT")) {
                static double firstJoin = -1.0;
                if (firstJoin < 0.0) firstJoin = GetTime();
                double a = 0.0, b = 0.0;
                if (sscanf(nt, "%lf,%lf", &a, &b) == 2) { const double t = GetTime() - firstJoin; dark = t >= a && t < b; }
            }
            if (dark && !r.inNight) { r.inNight = true; r.deathsAtDusk = r.survival.deaths; }
            else if (!dark && r.inNight) { r.inNight = false; if (r.survival.deaths == r.deathsAtDusk) { TeamEvent(sid, "count", "nights"); RemoteXp(sid, "night"); } }
            // (#338 slice 3) exploring and visiting, from the server's own view of the player: the map tiles around it (the
            // local map's tiles and radius) for its team, and a moon or the ring within two radii
            if (const int team = TeamOfSession(sid)) {
                Planetoid* b = r.player.nearest;
                if (auto pf = std::dynamic_pointer_cast<const PlanetField>(b->field); pf && !b->flat) {
                    const DVec3 l = b->toLocalD(r.player.position);
                    if (l.length() > 1.0) {
                        TeamQuests_Explore(team, b->name, Vector3Normalize(l.toFloat()), pf->radius, r.record.uuid); // (#1886) the player's own tiles too
                        Nav_RevealTiles(Vector3Normalize(l.toFloat()), pf->radius, r.tilesAlone); // (tests: what it revealed alone)
                    }
                }
                if ((b->kind == BodyKind::Moon || b->kind == BodyKind::Asteroid) && b->toLocalD(r.player.position).length() < 2.0 * b->radius * b->scale)
                    TeamQuests_Visit(team, b->kind == BodyKind::Moon);
            }
        }
        std::map<int, std::vector<std::pair<uint32_t, uint32_t>>> online; // team -> (session, conn)
        for (const auto& [conn, p] : peers) if (p.joined) if (const int t = TeamOfSession(p.session)) online[t].push_back({ p.session, conn });
        for (auto& [team, members] : online) {
            const uint32_t payee = questContributor.count(team) ? questContributor[team] : members.front().first;
            TeamQuests_Update(team,
                [&](const std::string& item, int n) { if (Host_Give(payee, item, n)) ++questRewards; }, // (#816) deltas to that player
                [&](const std::string& text) { for (const auto& [s, c] : members) SendMsg(c, MsgChat{ 0, "Quest: " + text }); });
            const std::string text = TeamQuests_Text(team);
            if (text != questBookSent[team]) {
                questBookSent[team] = text;
                for (const auto& [s, c] : members) { MsgQuestBook m; m.team = (uint32_t)team; m.text = text; SendMsg(c, m); }
            }
            // (#1886) the progression store when it changed, at most every 5 s: exploring grows the map's tiles often and
            // each send is the whole text (research done right now waits up to 5 s)
            if (SimTick() - teamStoreSentAt[team] >= kTeamStoreEvery) SendChangedTeamStore(team, members);
        }
    }
    // (#1886) Teams whose store a member changed (a map pin, a research queue change): sent at the next tick, every tick,
    // not with StepTeamQuests' once a second (a pin waited up to 1 s; a member joining then could have it first).
    void SendUrgentTeamStores() {
        if (teamStoreNow.empty()) return;
        for (const int team : teamStoreNow) {
            std::vector<std::pair<uint32_t, uint32_t>> members;
            for (const auto& [conn, p] : peers) if (p.joined && TeamOfSession(p.session) == team) members.push_back({ p.session, conn });
            if (!members.empty()) SendChangedTeamStore(team, members);
        }
        teamStoreNow.clear();
    }

    void SendVitals() {
        if (SimTick() - lastVitals < kVitalsEvery) return;
        lastVitals = SimTick();
        for (const auto& [conn, p] : peers) {
            if (!p.joined) continue;
            auto rit = remotes.find(p.session);
            if (rit == remotes.end()) continue;
            const SurvivalState& sv = rit->second.survival;
            MsgVitals v;
            v.health = sv.health; v.food = sv.food; v.oxygen = sv.oxygen; v.power = sv.power; v.temperature = sv.temperature;
            v.flags = (uint8_t)((sv.dead ? 1 : 0) | (sv.breathable ? 2 : 0) | (sv.inVacuum ? 4 : 0) | (sv.underwater ? 8 : 0) | (sv.inLifeSupport ? 16 : 0) |
                                (SimTime() < sv.sickUntil ? 32 : 0) | (sv.headlamp ? 64 : 0) | (rit->second.creative ? 128 : 0)); // 128: creative (#823)
            v.deaths = (uint16_t)std::min(sv.deaths, 65535);
            NetWriter w; NetWrite(w, v);
            Net_Send(conn, w.bytes.data(), (uint32_t)w.bytes.size(), false);
        }
    }
    uint32_t ConnOf(uint32_t session); // (below)
    // (#3685) How long a remote defender's parryable hit is held: from its connection's measured ping (ms, round trip,
    // GameNetworkingSockets). 0 when there is no connection or the ping is unknown (a unit test, or a stub build).
    int testPingMs = -1; // (#3685 tests) Host_TestSetPing
    float Host_ParryHoldFor(uint32_t session) {
        if (testPingMs >= 0) return Combat_ParryHoldSec(testPingMs);
        const uint32_t c = ConnOf(session);
        NetQueueStatus q;
        if (!c || !Net_QueueStatus(c, q)) return 0.0f;
        return Combat_ParryHoldSec(q.pingMs);
    }
    template <class M> void SendMsg(uint32_t conn, const M& m); // (below)
    int skillStatesSent = 0, skillSpends = 0, skillSpendsRefused = 0; // (#920 tests)
    int skillSlots = 0, skillSlotsRefused = 0; // (#3377 tests)
    int gearBenchActs = 0, gearBenchRefused = 0; // (#3353 tests)
    int armourActs = 0, armourRefused = 0; // (#3345 tests)
    // (#920) Each player's skills, to that player, when they changed: at most every 2 s (a level-up or the join at once).
    void SendSkills() {
        for (const auto& [conn, p] : peers) {
            if (!p.joined) continue;
            auto rit = remotes.find(p.session);
            if (rit == remotes.end() || !rit->second.skillsDirty || GetTime() - rit->second.skillsSentAt < 2.0) continue;
            SendMsg(conn, MsgSkillState{ Skills_SaveText(rit->second.skills) });
            rit->second.skillsDirty = false; rit->second.skillsSentAt = GetTime();
            ++skillStatesSent;
        }
    }
    // (#2400) The record's text for a player's magic state: what is saved, and what the owner is sent ("" with magic off).
    static std::string MagicText(const MagicPlayerState& magic, const PotionState& potions) {
        std::string t;
        if (Magic_Enabled() || magic.sight) t += MagicSight_SaveText(magic);
        if (Magic_Enabled()) t += Potion_SaveText(potions);
        return t;
    }
    // (#5300) The text to send, or "" when the client's copy (what it got, drifted as it drifts it itself) still holds.
    static std::string MagicDue(const Remote& rm) {
        std::string text = MagicText(rm.magic, rm.potions);
        if (rm.magicSynced && text == MagicText(rm.magicSeen, rm.potionsSeen)) text.clear();
        return text;
    }
    static void MagicMarkSent(Remote& rm) { rm.magicSeen = rm.magic; rm.potionsSeen = rm.potions; rm.magicSynced = true; }
    int magicStatesSent = 0; // (#2400 tests)
    // (#3808) The body-local centres of a plot's placed AnchorStone parts; other part types never anchor the grid.
    static std::vector<Vector3> LeyGrid_StoneLocals(const Plot& plot) {
        std::vector<Vector3> locals;
        for (const Part& part : plot.parts) {
            if (part.type != PartType::AnchorStone) continue;
            const Int3 o = part.origin;
            locals.push_back(plot.toBody({ (o.x + 0.5f) * kCellSize, (o.y + 0.5f) * kCellSize, (o.z + 0.5f) * kCellSize }));
        }
        return locals;
    }
    // (#3808) The host alone rebuilds the ley grid from placed AnchorStones, every tick, so place, mining, explosion and a
    // loaded world all reach it; clients only receive MsgLeyGrid. The state is rebuilt (stored) even with no joined peers.
    std::map<uint64_t, std::vector<Vector3>> leyGridSeen; // body id -> stone locals at the last scan
    std::map<uint64_t, uint32_t> leyAnchorsSent; // body id -> anchor count last reported to the factory (#3794)
    // (#3794) Report a body's anchor count to the factory, only when it changed since the last report.
    void ReportLeyAnchorCount(uint64_t body, uint32_t count, std::map<uint64_t, uint32_t>& sent) {
        if (count == sent[body]) return;
        sent[body] = count;
        Factory::SetLeyAnchors(body, count);
    }
    void SendLeyGridChanges(Scene& world) {
        (void)world; // the scan walks Planetoid::All(); the world argument keeps the call sites uniform
        { // (#3794) a reset/solo world drops bodies: forget their seen/sent state so a re-scan re-sends anchor counts
            std::vector<uint64_t> live;
            for (Planetoid* b : Planetoid::All()) live.push_back(b->id);
            for (auto it = leyGridSeen.begin(); it != leyGridSeen.end();) { if (std::find(live.begin(), live.end(), it->first) == live.end()) it = leyGridSeen.erase(it); else ++it; }
            for (auto it = leyAnchorsSent.begin(); it != leyAnchorsSent.end();) { if (std::find(live.begin(), live.end(), it->first) == live.end()) it = leyAnchorsSent.erase(it); else ++it; }
        }
        for (Planetoid* b : Planetoid::All()) {
            std::vector<Vector3> locals; // no plots: an empty stone list, so a reset body rebuilds to zero
            if (b->plots) for (const auto& plot : b->plots->plots) { const std::vector<Vector3> plotLocals = LeyGrid_StoneLocals(*plot); locals.insert(locals.end(), plotLocals.begin(), plotLocals.end()); }
            const ManaField* f = Magic_FieldFor(*b);
            if (!f) continue; // no field: no rebuild, no send
            const bool changed = leyGridSeen[b->id] != locals;
            if (changed) {
                leyGridSeen[b->id] = locals;
                const LeyGridState s = LeyGrid_Rebuild(b->id, *f, locals);
                ReportLeyAnchorCount(b->id, s.anchorCount, leyAnchorsSent); // (#3794) queued, no simMutex per frame; only when the count changes
                bool anyJoined = false;
                for (const auto& [conn, p] : peers) if (p.joined) { anyJoined = true; break; }
                if (anyJoined) SendToJoined(MsgLeyGrid{ b->id, s.permille, s.anchorCount });
            }
        }
    }
    // (#6727) A joiner's snapshot: one MsgLeyGrid per scanned body, from the stored state, whether or not it changed
    // since the last tick scan. The SyncDone site sends these to that connection only.
    std::vector<MsgLeyGrid> LeyGrid_SnapshotMessages() {
        std::vector<MsgLeyGrid> out;
        for (const auto& [body, locals] : leyGridSeen) {
            (void)locals;
            const LeyGridState s = LeyGrid_Get(body);
            out.push_back(MsgLeyGrid{ body, s.permille, s.anchorCount });
        }
        return out;
    }

    // (#2400) Each player's magic state, to that player, when it changed other than by drift: at most every second (the join at once).
    void SendMagic() {
        for (const auto& [conn, p] : peers) {
            if (!p.joined) continue;
            auto rit = remotes.find(p.session);
            if (rit == remotes.end() || GetTime() - rit->second.magicSentAt < 1.0) continue;
            const std::string text = MagicDue(rit->second);
            if (text.empty()) continue;
            SendMsg(conn, MsgMagicState{ text });
            MagicMarkSent(rit->second); rit->second.magicSentAt = GetTime();
            ++magicStatesSent;
        }
    }
    // (#5327) A joined player's study: nothing the client says is taken but where to look. The server finds the target in its
    // own world, within sight range of where it has the player, and derives the type. "" refused.
    std::string Host_StudyTarget(Scene& world, const Remote& r, const MsgStudy& m) {
        uint64_t body = 0; Vector3 local{}; double scale = 1.0;
        if (!RemoteLocal(r, body, local, scale)) return "";
        const float reach = MagicSight_Range(r.magic) + 10.0f; // (the client measures from its eye)
        Planetoid* start = StartBody(world);
        const Vector3 at{ m.at[0], m.at[1], m.at[2] };
        if (m.kind == 0) {
            const int a = Animals_FindNet(m.id);
            const Planetoid* b = Planetoid::findNet(body);
            if (a < 0 || !b || Animals_Body(a) != b->name || Vector3Distance(Animals_Position(a), local) > reach) return "";
            const std::string id = Animals_SpeciesOf(a).first;
            return id.empty() ? "" : "creature:" + id;
        }
        const auto* pf = start && start->netId == body ? dynamic_cast<const PlanetField*>(start->field.get()) : nullptr;
        if (!pf) return "";
        if (m.kind == 2) return Vector3Distance(at, local) <= reach ? MagicSight_RockType(*pf, at) : std::string();
        const ManaField* f = Magic_Field(world);
        if (!f || Vector3Length(at) < 0.5f) return "";
        std::vector<ManaNode> nodes;
        f->nodesNear(at, 5.0f, nodes);
        for (const ManaNode& n : nodes) {
            if (n.id != m.id || n.kind < 0) continue;
            const Vector3 glow = Vector3Scale(n.dir, pf->radius + std::max(pf->elevation(n.dir, 2.0f), 0.0f) + 1.5f);
            if (Vector3Distance(glow, local) <= reach) return "node:" + Mana_Kind(n.kind).id;
        }
        return "";
    }
    // (#5327) Count it as MagicSight_Update does for the local player. False: no sight, too soon, or no such target in reach.
    bool Host_Study(Scene& world, uint32_t session, Remote& r, const MsgStudy& m) {
        if (!Magic_Enabled() || r.survival.dead) return false;
        if (Tome_Pages().empty()) Tome_Load();
        const int team = TeamOfSession(session);
        if (team) Tome_ApplyEffects(Tome_Team(team), r.magic); // (the team's First Sight and range pages)
        if (!r.magic.sight || GetTime() - r.studiedAt < kStudySeconds - 0.5) return false; // wall-clock: a real player's hold
        const std::string type = Host_StudyTarget(world, r, m);
        if (type.empty()) return false;
        const float v = MagicSight_Study(r.magic, type);
        Tome_GrantStudy(r.magic, type, v);
        if (team) Research_AddInsight(Research_Team(team), v * kInsightPerStudy); // (#3666)
        r.studiedAt = GetTime(); r.magicSentAt = -1e9;
        TeamEvent(session, "count", "arcane_study");
        if (team) TeamQuests_AtLeast(team, "arcane_kinds", MagicDiscovery_NodeKindsStudied(r.magic));
        return true;
    }
    // (#5443) A joined player's ritual, judged and run as the host's own: the client names it, and the site, the reagents,
    // the gates and the day are read from the server's copy of the player. Weather is this process's (the caller's client
    // applies it from the answer). why: the refusal.
    // The circle or shrine a joined player stands at ("" none), its body and their spot on it.
    std::string RemoteSite(const Remote& r, const Planetoid*& b, Vector3& local) {
        uint64_t body = 0; double scale = 1.0;
        b = RemoteLocal(r, body, local, scale) ? Planetoid::findNet(body) : nullptr;
        return b && b->plots ? Ritual_NearSite(*b->plots, DVec3(local)) : std::string();
    }
    // asSite (#5443): a glyph starts its rite as that rite's first site, as the host's own glyph does.
    bool Host_Ritual(uint32_t session, Remote& r, const std::string& id, std::string& why, float precision = kRitualPrecision, const std::string& asSite = "") {
        if (r.survival.dead) { why = "you are dead"; return false; }
        if (Magic_Enabled() && Tome_Pages().empty()) Tome_Load(); // (no pages would read as every ritual being free)
        const Planetoid* b = nullptr; Vector3 local{};
        const std::string site = RemoteSite(r, b, local);
        if (site.empty()) { why = "stand at a transmutation circle or a shrine"; return false; }
        const RitualCaster by{ r.magic, r.survival.health, r.inventory, TeamOfSession(session), Potion_DayOn(b) };
        const bool done = Ritual_Perform(by, id, asSite.empty() ? site : asSite, precision, why);
        if (done || why == "backlash") r.magicSentAt = -1e9;
        if (done) TeamEvent(session, "count", "arcane_ritual");
        if (done) { ResearchGate_SelectTeam(TeamOfSession(session)); ResearchGate_MarkRite(id); ResearchGate_SelectTeam(0); }
        return done;
    }
    // (#5327) A joined player's research-table spend, validated here: the server's copy of the team page, the item's
    // aspects and the count, and a research table within 6.0f m of the player. False, nothing changed, on any refusal.
    static bool Host_SpendItem(Scene& world, uint32_t session, Remote& r, const std::string& item) {
        (void)world;
        if (r.survival.dead) return false;
        if (Tome_Pages().empty()) Tome_Load();
        const int team = TeamOfSession(session);
        if (!team) return false;
        if (!Tome_Team(team).Has("research_table")) return false;
        if (!Aspects_Of("item:" + item)) return false;
        if (r.inventory.count(item) <= 0) return false;
        uint64_t body = 0; Vector3 local{}; double scale = 1.0;
        if (!RemoteLocal(r, body, local, scale)) return false;
        const Planetoid* b = Planetoid::findNet(body);
        if (!b || !b->plots) return false;
        bool nearTable = false;
        for (const auto& plot : b->plots->plots) {
            for (const Part& part : plot->parts) {
                if (part.type != PartType::ResearchTable) continue;
                const Int3 c = part.origin;
                const Vector3 at = plot->toBody({ (c.x + 1) * kCellSize, (c.y + 1) * kCellSize, (c.z + 1) * kCellSize });
                if (Vector3Distance(at, local) <= 6.0f) nearTable = true;
            }
        }
        if (!nearTable) return false;
        const std::map<std::string, double> before{ { item, r.inventory.amount(item) } };
        if (!Tome_SpendItem(Tome_Team(team), r.magic, r.inventory, item)) return false;
        if (const uint32_t conn = ConnOf(session)) SendInventoryDeltas(conn, r.inventory, before);
        r.magicSentAt = -1e9;
        return true;
    }
    // (#5443) A joined player's glyph, judged here: the reading (and so the precision) is the server's own, then the
    // host's rules on the server's copy of the player. def: the rite it named, if any (before: its reagents as they
    // were). text: the line to show the caster.
    bool Host_Glyph(Scene& world, uint32_t session, Remote& r, const MsgGlyphCast& m, const RitualDef*& def,
                    std::map<std::string, double>& before, std::string& text) {
        const Planetoid* b = nullptr; Vector3 local{};
        std::string why;
        bool done = false;
        GlyphReading g;
        if (r.survival.dead) why = "you are dead";
        else if (!Magic_Enabled()) why = "magic is off";
        else if (RemoteSite(r, b, local).empty()) why = "stand at a transmutation circle or a shrine";
        else {
            g = Glyph_ReadCast(m, r.magic, kGlyphCircleTier);
            const GlyphStart start = [&](const RitualDef& d, float precision, std::string& inner) {
                def = &d;
                for (const auto& kv : d.reagents) before[kv.first] = r.inventory.amount(kv.first);
                return Host_Ritual(session, r, d.id, inner, precision, d.sites.front());
            };
            done = Glyph_Perform(r.magic, r.survival.health, g, kGlyphCircleTier, start, why);
        }
        if (done || why == "backlash") r.magicSentAt = -1e9;
        text = done ? def->name + " complete" : why == "backlash" ? std::string("The ritual's strain breaks over you")
                                                                 : (def ? def->name : std::string("Glyph")) + ": " + why;
        // Forbidden magic is this caster's (#3799), never the host's.
        if (done && Glyph_ReportIfDrawnOnLiving(world, r.magic, r.survival.health, *b, DVec3(local), NetId_Make(NetKind::Player, session), Potion_DayOn(b),
                                                (g.verb.empty() ? 0 : 1) + (int)g.modifiers.size(), false)) {
            TeamEvent(session, "count", "forbidden_cast");
            text += ". The glyph bites into living flesh";
        }
        return done;
    }
    // (#920) XP for a remote player's event (skills.txt's xp lines), at the world's rate; creative earns none. Sent with the
    // next SkillState (a level-up at once).
    void RemoteXp(uint32_t session, const char* event, double n) {
        auto it = remotes.find(session);
        if (it == remotes.end() || it->second.creative) return;
        const int ups = Skills_Event(it->second.skills, event, n, worldXpRate);
        it->second.skillsDirty = true;
        if (ups > 0) it->second.skillsSentAt = -1e9;
        TeamXp(session, event, n);
    }
    // (#3361) A remote machine place pays engineering XP unless a removal of the same type armed a credit in the
    // SkillState (saved with the record); a creative placement neither pays nor spends a credit.
    void RemoteMachinePlace(uint32_t session, int partType) {
        auto it = remotes.find(session);
        if (it == remotes.end() || it->second.creative) return;
        if (Skills_MachinePlacePays(it->second.skills, partType)) RemoteXp(session, "machine_place");
        else it->second.skillsDirty = true;
    }
    // (#3361) A remote machine removal notes the removal in the SkillState (arming the next place's anti-farm credit); creative earns none.
    void RemoteNoteMachineRemoved(uint32_t session, int partType) {
        auto it = remotes.find(session);
        if (it == remotes.end() || it->second.creative) return;
        Skills_NoteMachineRemoved(it->second.skills, partType);
        it->second.skillsDirty = true;
    }
    // (#920, the user's answer on #167) Teammates near the earner get a share of the XP (Skills_TeamShare: 10%, within
    // teamXpRange). n: the earner's event count after the anti-farming share.
    int teamXpGiven = 0; // tests: shares handed out
    void TeamXp(uint32_t session, const char* event, double n) {
        const auto me = remotes.find(session);
        const int team = TeamOfSession(session);
        if (me == remotes.end() || team == 0 || !hostWorld) return;
        // Distances body-local, on the same body: a player not stepped for a while (no inputs) keeps a world position the
        // planet has long turned away from (#844), but its body-local anchor is right (Player::netState).
        Player::NetState mine;
        if (!me->second.player.netState(*hostWorld, mine)) return;
        const Planetoid* body = Planetoid::findNet(mine.body);
        if (!body) return;
        for (auto& [id, r] : remotes) {
            if (id == session || r.creative || TeamOfSession(id) != team) continue;
            Player::NetState theirs;
            if (!r.player.netState(*hostWorld, theirs) || theirs.body != mine.body) continue;
            const double share = Skills_TeamShare(n, (theirs.local - mine.local).length() * body->scale);
            if (share <= 0.0) continue;
            if (Skills_Event(r.skills, event, share, worldXpRate) > 0) r.skillsSentAt = -1e9;
            r.skillsDirty = true;
            ++teamXpGiven;
        }
    }
    // (#920) A stroke's or fill's cell for the anti-farming share: the body-local point on a 1 m grid (as skillplay's).
    uint64_t SkillCell(Vector3 local) {
        const auto q = [](float v) { return (uint64_t)(uint32_t)(int32_t)std::floor(v) & 0x1FFFFFull; };
        return q(local.x) | (q(local.y) << 21) | (q(local.z) << 42);
    }
    int animalBites = 0;
    // (#334 slice 2) the remote players for the animals to mind, each frame; a bite on one:
    // the server's copy takes it (Combat_DamageFor: health, the shove, a held block facing it cuts both - #337); its client gets the hit's feel.
    bool CreditKill(uint32_t session, uint64_t netId, const std::vector<std::pair<std::string, int>>& drops, const std::vector<InvSlot>& gear);
    bool GiveGear(uint32_t session, const InvSlot& s); // (#3421)
    // (#3907) The full MsgDamage for a bite on a remote player: what the server rolled, plus the shove the hit added.
    MsgDamage Host_DamageMsgFeedback(const DamageEvent& e, const DamageResult& dr, const Planetoid& body, const Vector3& pushDelta) {
        MsgDamage m; m.amount = e.amount; m.kind = (uint8_t)e.kind; m.hasSource = e.hasSource; m.knockback = e.knockback; m.sourceId = e.sourceId;
        m.dealt = dr.dealt; m.type = (uint8_t)e.type; m.extraType = (uint8_t)e.extraType; m.extraAmount = e.extraAmount;
        m.outcome = (dr.parried ? 1 : 0) | (dr.dodged ? 2 : 0) | (dr.blocked ? 4 : 0); // 1 parried, 2 dodged, 4 blocked
        m.hitFx = (dr.parried || dr.dodged) ? 3 : (dr.blocked ? 2 : 1);
        m.shot = e.shot; // (#3907) which shot, for the victim's caption
        m.stagger = dr.staggered ? 1 : 0; // (#5840) this hit broke the victim's poise: the client staggers too
        const float len = Vector3Length(pushDelta);
        if (len > 0.0f) { const Vector3 d = body.dirToLocal(pushDelta); m.knockX = d.x * len; m.knockY = d.y * len; m.knockZ = d.z * len; } // dirToLocal normalises: rescale to keep the shove's length
        return m;
    }
    // (#337) The server's copy of a remote player takes a hit (seenAt: Combat_DamageFor's); its client gets the hit's feel.
    RemoteHit ApplyRemoteHit(uint32_t session, const DamageEvent& e, double seenAt, const StrikeDefence* atStrike = nullptr) {
        auto rit = remotes.find(session);
        if (rit == remotes.end()) return RemoteHit{};
        Player& pl = rit->second.player;
        const Vector3 pushBefore = pl.pendingPush;
        const DamageResult dr = Combat_DamageFor(rit->second.survival, pl, e, &rit->second.skills, seenAt, atStrike); // (#337; #3433: the remote's perks)
        const Vector3 pushDelta = Vector3Subtract(pl.pendingPush, pushBefore); // (#3907) the shove this hit added
        RemoteHit rh; rh.known = true; rh.parried = dr.parried; rh.dodged = dr.dodged; rh.blocked = dr.blocked; rh.dealt = dr.dealt;
        if (rh.parried) Animals_StaggerNet(e.sourceId, PoiseTune::kParryStaggerTime); // (#3433) a parry staggers the creature, as the local path does
        for (const SkillXpEvent& ev : Combat_DefendEvents(rit->second.survival, e, dr)) RemoteXp(session, ev.event.c_str(), ev.n); // (#3433) the hit pays the remote's defence XP
        const uint32_t conn = ConnOf(session);
        if (!conn || !pl.nearest) return rh;
        MsgDamage m = Host_DamageMsgFeedback(e, dr, *pl.nearest, pushDelta);
        m.body = pl.nearest->netId; m.local = pl.nearest->toLocalD(e.source);
        m.status = rh.dealt > 0.0f ? Host_DamageStatusByte(e) : 0; // (#4021) a hit that dealt nothing brings no status
        rit->second.staggersSent = rit->second.survival.poise.staggers; // (#5840) StepRemotes must not resend this stagger
        SendMsg(conn, m); // still ONE SendMsg of the full MsgDamage; never a second raw packet
        ++animalBites;
        return rh;
    }
    // (#3685) A remote's parryable hits wait here until their defender saw them (strike + Host_ParryHoldFor), so a press
    // on time on its screen counts. The source is kept body-local: the planet turns meanwhile.
    struct HeldHit { uint32_t session; DamageEvent e; uint64_t body; DVec3 local; double due; StrikeDefence atStrike; };
    std::vector<HeldHit> heldHits;
    // (#2643) A player not stepped this frame lags the turning planet: judge the facing from the anchored feet.
    void AnchorFeet(Remote& r, const Planetoid* b) {
        uint64_t body = 0; Vector3 feet{}; double scale = 1.0;
        if (b && RemoteLocal(r, body, feet, scale) && body == b->netId) r.player.position = b->toWorldD(DVec3(feet));
    }
    void HoldRemoteHit(uint32_t session, const DamageEvent& e, const Planetoid* b, double due) {
        StrikeDefence atStrike;
        if (auto rit = remotes.find(session); rit != remotes.end()) {
            const DVec3 keep = rit->second.player.position;
            AnchorFeet(rit->second, b);
            atStrike = Combat_DefenceNow(rit->second.survival, rit->second.player, e);
            rit->second.player.position = keep;
        }
        heldHits.push_back({ session, e, b ? b->netId : 0, b ? b->toLocalD(e.source) : DVec3{}, due, atStrike });
    }
    // Those due by `now`; dropping != 0: all of that session's at once (it is leaving: no dodging a blow by disconnecting).
    // A dead defender's are dropped. A creature that died or despawned since still landed its blow; only its own side is skipped.
    void ResolveHeldHits(double now, uint32_t dropping = 0) {
        for (size_t i = 0; i < heldHits.size();) {
            if (dropping ? heldHits[i].session != dropping : heldHits[i].due > now + 1e-9) { ++i; continue; }
            HeldHit h = heldHits[i];
            heldHits.erase(heldHits.begin() + i);
            auto rit = remotes.find(h.session);
            if (rit == remotes.end() || rit->second.survival.dead) continue;
            Player& pl = rit->second.player;
            const DVec3 keep = pl.position;
            if (h.body) {
                const Planetoid* b = Planetoid::findNet(h.body);
                if (!b) continue; // that body is gone
                h.e.source = b->toWorldD(h.local);
                AnchorFeet(rit->second, b);
            }
            const RemoteHit rh = ApplyRemoteHit(h.session, h.e, h.due, &h.atStrike);
            pl.position = keep;
            if (h.e.creatureStrike) Animals_NoteRemoteStrike(h.e.sourceId, rh, h.e.amount);
        }
    }
    // A creature's strike at a joined player: judged now, or held for its parry (the outcome then not known yet).
    RemoteHit RemoteStrike(uint32_t session, const DamageEvent& e) {
        auto rit = remotes.find(session);
        if (rit == remotes.end()) return RemoteHit{};
        const float hold = Combat4_On() && e.parryable && e.hasSource && e.kind != DamageKind::Other ? Host_ParryHoldFor(session) : 0.0f;
        if (hold <= 0.0f) return ApplyRemoteHit(session, e, -1.0);
        HoldRemoteHit(session, e, rit->second.player.nearest, SimTime() + hold);
        return RemoteHit{}; // (#3685) not known yet
    }
    void SetAnimalTargets(Scene& world) {
        gAnimalTargets.clear();
        for (const Session& s : sessions) {
            if (!s.online) continue;
            auto rit = remotes.find(s.id);
            if (rit == remotes.end() || !rit->second.player.nearest) continue;
            // (#2820, as #2643) At the anchored feet the snapshots send: the world position of a player not stepped lately lags
            // the turning planet, and a creature or a bolt aimed there misses the player everyone sees.
            uint64_t body = 0; Vector3 at{}; double scale = 1.0;
            if (!RemoteLocal(rit->second, body, at, scale)) continue;
            gAnimalTargets.push_back({ body, at, s.id,!rit->second.player.flyMode && !rit->second.survival.dead, HeldItem(s.id) }); // (#337: the dead aren't prey; #1868 held: only if had)
        }
        // (#1223/#1224, Plan 12 testing) RAYLIBGAME_JOIN_CREATURE=1 (tools/test_join.sh): once two players have been playing for
        // 3 s, a thornback (a creature on the brain) by the first; it hunts and bites them; from 6 s on the server hits it for 10
        // every second until it falls. Both clients report the health they saw and the death (the replication of one creature).
        // (#1421) "Playing": each has walked 3 m from where it first stood - the test's players walk once their loading screens
        // are gone. Online was not enough (on the runner the join sync took 35-67 s), nor were inputs (they flow during the ~20 s
        // spawn-area loading screen after the sync): the creature lived and fell before the clients were in the world.
        static const bool joinCreature = getenv("RAYLIBGAME_JOIN_CREATURE") && getenv("RAYLIBGAME_JOIN_CREATURE")[0] == '1';
        if (joinCreature) {
            static double bothAt = -1.0, spawnedAt = -1.0, lastHit = 0.0; static uint64_t net = 0; static bool fell = false;
            static std::unordered_map<uint32_t, Vector3> firstAt; static std::unordered_set<uint32_t> walked;
            const double now = GetTime();
            for (const auto& kv : remotes) {
                uint64_t body = 0; Vector3 at{}; double scale = 1.0;
                if (kv.second.lastQueued == 0 || !RemoteLocal(kv.second, body, at, scale)) continue;
                auto it = firstAt.find(kv.first);
                if (it == firstAt.end()) firstAt[kv.first] = at;
                else if (Vector3Distance(it->second, at) * (float)scale > 3.0f) walked.insert(kv.first);
            }
            const int playing = (int)walked.size();
            if (playing >= 2 && gAnimalTargets.size() >= 2 && bothAt < 0.0) {
                bothAt = now; Animals_SetThreats(true); Animals_SetNaturalSpawns(false);
                printf("host: creature: both players in the world\n");
            }
            if (bothAt >= 0.0 && spawnedAt < 0.0 && now - bothAt > 3.0 && !gAnimalTargets.empty()) {
                const AnimalTarget& t = gAnimalTargets[0];
                Planetoid* b = Planetoid::findNet(t.body);
                const Vector3 up = Vector3Normalize(t.local);
                const Vector3 side = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
                const int before = Animals_Count();
                if (b) Animals_Spawn(world, *b, "thornback", Vector3Add(t.local, Vector3Scale(side, 5.0f)), 1, false, 0.01f);
                if (Animals_Count() > before) { net = Animals_NetId(Animals_Count() - 1); printf("host: creature: a thornback (%llu) by session %u\n", (unsigned long long)net, t.session); }
                spawnedAt = now; lastHit = now;
            }
            // (#1421) The test is the creature's replication, not the players' survival: while it lives, neither test player
            // goes below half health. On the runner a ram threw bob into the air and the hit killed him; he spent the
            // creature's whole life on the respawn screen and never saw it.
            if (net && !fell) for (auto& kv : remotes) kv.second.survival.health = std::max(kv.second.survival.health, 50.0f);
            if (net && !fell && spawnedAt >= 0.0 && now - spawnedAt > 6.0 && now - lastHit >= 1.0) {
                lastHit = now;
                const int i = Animals_FindNet(net);
                if (i < 0) { fell = true; printf("host: creature: fell (bites on players %d)\n", animalBites); }
                else { DamageEvent e; e.amount = 10.0f; Animals_HitEvent(i, e); if (Animals_FindNet(net) < 0) { fell = true; printf("host: creature: fell (bites on players %d)\n", animalBites); } else printf("host: creature: health %.0f\n", Animals_HealthOf(i)); }
            }
        }
        if (!gAnimalDamageRemote) gAnimalDamageRemote = RemoteStrike;
        if (!gAnimalMissRemote) gAnimalMissRemote = [](uint32_t session, uint64_t creature, const DVec3& source) { // (#3907) hitFx 4: a caption only
            auto rit = remotes.find(session);
            const uint32_t conn = ConnOf(session);
            if (rit == remotes.end() || !conn || !rit->second.player.nearest) return;
            const Planetoid& body = *rit->second.player.nearest;
            MsgDamage m; m.hitFx = 4; m.kind = (uint8_t)DamageKind::Melee; m.sourceId = creature; m.hasSource = true; m.body = body.netId; m.local = body.toLocalD(source);
            SendMsg(conn, m);
        };
        if (!gAnimalKillCredit) gAnimalKillCredit = [](uint32_t session, uint64_t netId, const std::vector<std::pair<std::string, int>>& drops, const std::vector<InvSlot>& gear) { return CreditKill(session, netId, drops, gear); }; // (#3474)
        if (!gAnimalKillInsight) gAnimalKillInsight = [](uint32_t session, int tier) { // (#3666)
            if (const int team = TeamOfSession(session)) Research_AddInsight(Research_Team(team), tier * kInsightPerKillTier);
        };
        if (!gAnimalKillMilestone) gAnimalKillMilestone = [](uint32_t session, const std::string& species, bool hostile) { // (#3770)
            const int team = TeamOfSession(session);
            if (!team) return;
            std::vector<std::string> done;
            ResearchGate_SelectTeam(team);
            ResearchGate_MarkKill(species, hostile, &done);
            ResearchGate_SelectTeam(0);
            if (const uint32_t conn = ConnOf(session)) for (const std::string& line : done) SendMsg(conn, MsgChat{ 0, line }); // as kMachineActHandIn (:1597)
        };
        if (!gAnimalGearCredit) gAnimalGearCredit = [](uint32_t session, const InvSlot& s) { return GiveGear(session, s); }; // (#3421)
        if (!gAnimalSessionLevel) gAnimalSessionLevel = [](uint32_t session) { auto r = remotes.find(session); return r == remotes.end() ? 0 : Skills_CombatLevel(r->second.skills); };
        if (!gAnimalSessionName) gAnimalSessionName = [](uint32_t session) { for (const Session& s : sessions) if (s.id == session) return s.name; return std::string(); };
    }
    uint32_t ConnOf(uint32_t session) { for (const Session& s : sessions) if (s.id == session && s.online) return s.conn; return 0; }
    bool DropOverflowGear(const std::string& body, const DVec3& at, const std::string& who, const InvSlot& s) { return Combat_DropFor(body, at, s, who); } // (#3474) a pile owned by the player
    // One gear copy into a joined player's bag (the instance journal tells their client); full: a pile of theirs at their
    // feet. False: no such player.
    bool GiveGear(uint32_t session, const InvSlot& s) {
        auto rit = remotes.find(session);
        if (rit == remotes.end()) return false;
        Remote& rm = rit->second;
        if (rm.inventory.addInstance(s.id, s.data) < 0) {
            std::string who; for (const Session& x : sessions) if (x.id == session) who = x.name;
            Player::NetState at; // (#3474) the anchored feet, as OnFire and DropItems use (a remote's world position lags the turning planet, #856)
            const Planetoid* b = hostWorld && rm.player.netState(*hostWorld, at) ? Planetoid::findNet(at.body) : nullptr;
            if (!b || !DropOverflowGear(b->name, at.local, who, s))
                if (const uint32_t conn = ConnOf(session)) SendMsg(conn, MsgChat{ 0, "Your bag is full and the " + s.id + " could not be set down" });
        }
        return true;
    }
    // (#2590) A creature a joined player felled, by any means (a swing, a shot, a spell): the kill counts for their team
    // (#338), and the drops go into their inventory as the server keeps it, with the change to their client in one go.
    bool CreditKill(uint32_t session, uint64_t netId, const std::vector<std::pair<std::string, int>>& drops, const std::vector<InvSlot>& gear) {
        TeamEvent(session, "count", "slain");
        auto rit = remotes.find(session);
        if (rit == remotes.end()) return false; // (#3515) the hitter left: nothing was credited, the loot falls where it died
        Remote& rm = rit->second;
        std::map<std::string, double> before;
        for (const auto& [item, n] : drops) before[item] = rm.inventory.amount(item);
        for (const InvSlot& s : gear) if (!s.hasData()) before.emplace(s.id, rm.inventory.amount(s.id));
        std::string got;
        std::vector<InvSlot> spill; // (#5294) what did not fit, a thief's returned goods among it
        for (const auto& [item, n] : drops) {
            const double take = rm.inventory.wanted(item, n); // (#5637) loot the player's rules leave is not created
            if (take <= 0.0) continue;
            if (const double left = rm.inventory.addAmount(item, take); left > 0.0) spill.push_back(InvSlot{ item, (int64_t)llround(left * 100.0) });
            got += TextFormat(" +%g %s", take, item.c_str());
        }
        for (const InvSlot& s : gear) { // (#5637) a thief's returned plain goods: the player's own, so no pickup rule applies
            if (s.hasData()) continue;
            const double n = s.centi / 100.0;
            const double left = rm.inventory.addAmount(s.id, n, s.heat, true, s.freshLeft);
            if (left > 0.0) { InvSlot rest = s; rest.centi = (int64_t)llround(left * 100.0); spill.push_back(rest); }
            got += TextFormat(" +%g %s", n, s.id.c_str());
        }
        for (const Session& s : sessions) if (s.id == session && s.online && s.conn) SendInventoryDeltas(s.conn, rm.inventory, before);
        // (#3352) Gear goes in after the deltas: the instance journal tells the client; adding earlier would double-count.
        const auto setDown = [&](const InvSlot& s) {
            std::string who; for (const Session& x : sessions) if (x.id == session) who = x.name;
            Player::NetState at; // (#3474) the anchored feet, as OnFire and DropItems use (a remote's world position lags the turning planet, #856)
            const Planetoid* b = hostWorld && rm.player.netState(*hostWorld, at) ? Planetoid::findNet(at.body) : nullptr;
            if (!b || !DropOverflowGear(b->name, at.local, who, s))
                if (const uint32_t conn = ConnOf(session)) SendMsg(conn, MsgChat{ 0, "Your bag is full and the " + s.id + " could not be set down" });
        };
        for (const InvSlot& s : gear) if (s.hasData()) GiveGear(session, s);
        for (const InvSlot& s : spill) setDown(s);
        printf("host: session %u felled animal %llx:%s\n", session, (unsigned long long)netId, got.c_str());
        return true;
    }
    // (#3391) What a joined player's hit is about to do, read before it lands (a kill removes the creature).
    MsgHitResult HitResultOf(uint32_t session, int i, const DamageEvent& e, uint8_t source) {
        MsgHitResult m;
        auto rit = remotes.find(session);
        const Planetoid* b = rit == remotes.end() ? nullptr : rit->second.player.nearest;
        m.netId = Animals_NetId(i);
        if (b && Animals_Body(i) == b->name) m.body = b->netId; // (another body: no number to place, the amount still goes)
        m.pos = DVec3(Animals_CentreOf(i));
        m.type = (uint8_t)e.type;
        m.extraType = (uint8_t)e.extraType;
        m.source = source;
        m.flags = (uint8_t)((e.crit ? kNetHitCrit : 0) | (Animals_Resists(i, e) ? kNetHitResisted : 0));
        return m;
    }
    // (#3391) ... and what it dealt, to the attacking client only. A dealt 0 is sent as 0.
    void SendHitResult(uint32_t session, MsgHitResult m, const DamageEvent& e, float dealt) {
        DamageNumbers_Split(dealt, e.amount, e.extraAmount, m.dealt, m.extraDealt); // the split a solo hit's number shows
        if (const uint32_t conn = ConnOf(session)) SendMsg(conn, m);
    }
    void OnAnimalHit(Scene& world, uint32_t session, uint64_t netId, int action = 0, int flags = 0, const std::string& item = std::string(), const std::string& data = std::string()) { // flags (#1509): 1 heavy, 2 from behind
        auto rit = remotes.find(session);
        uint64_t body = 0; Vector3 at{}; double scale = 1.0;
        const int i = Animals_FindNet(netId);
        if (rit == remotes.end() || i < 0 || !RemoteLocal(rit->second, body, at, scale)) { ++animalHitsRefused; return; }
        const Planetoid* b = rit->second.player.nearest;
        if (!b || Animals_Body(i) != b->name) { ++animalHitsRefused; return; }
        // (#1108) lag compensation: within reach of where the animal was in the last kHitRewind (the player swung at what
        // they saw: a round trip and their interpolation behind); a fleeing animal's hits were refused at the edge of reach
        const float nowD = Vector3Distance(Animals_Position(i), at) * (float)scale, rewD = Animals_HitDistance(i, at, kHitRewind) * (float)scale;
        if (rewD > kAnimalReach) { ++animalHitsRefused; return; }
        if (nowD > kAnimalReach) ++animalHitsRewound; // (allowed only by the rewind)
        if (ClaimBlocks(session, b, Animals_Position(i))) { ++animalHitsRefused; if (const uint32_t conn = ConnOf(session)) SendMsg(conn, MsgChat{ 0, ClaimRefusal(b, Animals_Position(i)) + ": its animals are theirs" }); return; } // (#343)
        double& last = lastAnimalHit[{ session, netId }]; // (#3433) per creature: an area swing hits every creature in range
        if (GetTime() - last < kAnimalHitCooldown) { ++animalHitsRefused; return; }
        last = GetTime();
        if (action != 0) { // (#334 slice 2) feed it, or take its product: from and into that player's inventory as the server keeps it
            std::string why; std::map<std::string, double> before;
            const char* xpEvent = nullptr; // (#3361) Husbandry
            const bool done = Animals_UseNet(netId, action, rit->second.inventory, why, before, StatsOf(rit->second), &xpEvent);
            if (xpEvent) RemoteXp(session, xpEvent);
            if (const uint32_t conn = ConnOf(session)) {
                if (done) SendInventoryDeltas(conn, rit->second.inventory, before);
                if (done && action == 1) TeamEvent(session, "count", "feed"); // (#338)
                else if (const std::string msg = AnimalUseFailure(done, action, why); !msg.empty()) SendMsg(conn, MsgChat{ 0, msg });
            }
            return;
        }
        const std::string held = HeldItem(session); // (#1868) only if the player has it
        const std::string heldData = RemoteHeldData(session, held, item, data);
        // (#1509) The hit as the client's game makes it (animals.cpp MeleeFrame): its weapon's damage, type, poise and set
        // gems, through the typed path (resistances, poise, status). A light hit: heavy and from-behind don't come with the
        // request yet (a protocol change).
        DamageEvent ev = Weapon_HitEvent(held, heldData, (flags & 1) != 0, (flags & 2) != 0, SkillPlay_CritStatsOf(rit->second.skills, held, false, CritStats{})); // (#1509) heavy, from behind (the client's word: its own swing and aim)
        SkillPlay_ApplyMeleePerks(rit->second.skills, held, ev); // (#3433) the held weapon's perks: damage, poise, back-hit
        SkillPlay_ApplyRiposte(rit->second.skills, rit->second.survival, held, ev); // (#3362) their first blade hit after a parry
        // (#3355) the species id and elite flag read before the hit: after a kill the creature is gone.
        const std::string speciesId = Animals_SpeciesOf(i).first;
        const bool elite = Animals_EliteOf(i) != 0;
        const float hpBefore = Animals_HealthOf(i); double paid = Animals_XpPaidOf(i); // (#3477) XP by the share of its health the hit takes
        float maxHp = 0.0f, w = 0.0f, r = 0.0f;
        Animals_SpeciesStats(speciesId, maxHp, w, r); // (#3359) the XP tier's health
        SkillPlay_ApplyKeystoneHit(rit->second.skills, held, ev, maxHp > 0.0f ? hpBefore / maxHp : 1.0f, Creature_Spec(speciesId) ? Creature_Spec(speciesId)->resist.armour : 0.0f, rit->second.survival.health / 100.0f, rit->second.player.airborneOrDodged(rit->second.survival.dodgeInvuln > 0.0f), Animals_FrontHit(i, at)); // (#3433) the slotted keystones' conditions on the joined player's landed hit
        std::vector<std::pair<std::string, int>> drops;
        std::vector<InvSlot> gear;
        ++animalHits;
        float dealt = 0.0f;
        const MsgHitResult hr = HitResultOf(session, i, ev, kNetHitMelee); // (#3391)
        const bool fell = Animals_HitNetEvent(netId, ev, drops, false, &dealt, session, Skills_CombatLevel(rit->second.skills), &gear);
        if (b) Noise_Emit(b->id, at, NoiseTune::kHit, Animals_Clock(), kPlayerSource | session); // (#3690) a joined player's hit raises menace, as the local player's does in animals.cpp MeleeFrame (b is player.nearest; `body` above is its NetId)
        SendHitResult(session, hr, ev, dealt);
        if (fell) CreditKill(session, netId, drops, gear);
        // (#3433) the hit pays the held weapon's skill into this player's SkillState (#3477: the kill too - it pays the rest of the fight)
        for (const SkillXpEvent& xp : SkillPlay_HitEvents(false, held, Weapon_BaseDamage(held, heldData), maxHp, fell, speciesId, elite, dealt, hpBefore, &paid))
            RemoteXp(session, xp.event.c_str(), xp.n);
        if (!fell) Animals_SetXpPaid(i, paid);
        (void)world;
    }
    // (#1222) A joined player's throw or shot: the server's copy of them must be on that body, alive, rested, past the
    // cooldown and holding a ranged weapon with its ammo; the shot leaves from where their client said, if that is near the
    // eye the server has. Paid from the inventory kept here (the change goes to them), flown here (hits judged here, kills
    // credited to them: listener 3) and to every client near it with the creature fx.
    void OnFire(Scene& world, uint32_t session, const MsgFire& f) {
        auto refuse = [&](const std::string& why) { ++firesRefused; fireRefusal = why; };
        auto rit = remotes.find(session);
        if (rit == remotes.end()) { refuse("no such player"); return; }
        Remote& rm = rit->second;
        // Where the server has them: the state it sends (its body-local feet; the world position of a player not stepped
        // since a spawn lags the turning planet, #856).
        Player::NetState ps;
        Planetoid* b = rm.player.netState(world, ps) ? Planetoid::findNet(ps.body) : nullptr;
        if (!b || b->netId != f.body) { refuse("not on that body"); return; }
        if (rm.survival.dead) { refuse("dead"); return; }
        const DVec3 feet = ps.local;
        const DVec3 eye = feet + Vector3Scale(Vector3Normalize(feet.toFloat()), 1.6f);
        if ((f.pos - eye).length() * b->scale > kFireReach) { refuse(TextFormat("%.1f m from the eye", (f.pos - eye).length() * b->scale)); return; }
        const std::string held = HeldItem(session); // (#1868) only if the player has it
        double& last = lastFire[session];
        if (GetTime() - last < Ranged_Cooldown(held) * 0.8) { refuse("cooldown"); return; } // (some slack: packets bunch up)
        if (rm.survival.stamina < Ranged_StaminaCost(held)) { refuse(TextFormat("stamina %.0f", rm.survival.stamina)); return; }
        if (held == "flare") { // (#2079) a throw: pay one, spawn host-side, broadcast to peers on that body
            if (rm.inventory.amount("flare") < 1.0) { refuse("no flare left"); return; }
            const uint32_t conn = ConnOf(session);
            const double was = rm.inventory.amount("flare");
            rm.inventory.remove("flare", 1);
            if (conn) SendInventoryDeltas(conn, rm.inventory, { { "flare", was } }); // before = amount prior to the change
            last = GetTime();
            const Vector3 vel = Vector3Scale(f.dir, kFlareThrowSpeed);
            Flares_Throw(*b, f.pos, vel, -1.0f);
            ++firesMade;
            for (const auto& [pc, p] : peers) { // like SendCreatureFx (394-408)
                if (!p.joined) continue;
                auto ri = remotes.find(p.session); // rit (1520) is taken
                uint64_t pb = 0; Vector3 at{}; double scale = 1.0;
                if (ri == remotes.end() || !RemoteLocal(ri->second, pb, at, scale)) continue;
                if (pb != f.body || Vector3Distance(f.pos.toFloat(), at) * (float)scale > kNetFxRangeM) continue;
                MsgFlareThrow t; t.id = session; t.body = f.body; t.from = f.pos; t.vel = vel;
                NetWriter w; NetWrite(w, t);
                Net_Send(pc, w.bytes.data(), (uint32_t)w.bytes.size(), false);
            }
            return; // before Ranged_MakeShot; no stamina cost; no pop-ups
        }
        ProjSpawn s; std::string why;
        if (!Ranged_MakeShot(held, rm.inventory, f.item == held ? f.data : std::string(), b->netId, f.pos, f.dir, f.draw, session, s, why, &rm.skills)) { // (#3472) f.data: the client's copy of two same-id launchers
            refuse(why + " (holds '" + held + "')");
            if (const uint32_t conn = ConnOf(session); conn && why != "not a ranged weapon") SendMsg(conn, MsgChat{ 0, why });
            return;
        }
        last = GetTime();
        if (s.itemData.empty()) // (a composed spear's record leaves through the instance journal instead)
            if (const uint32_t conn = ConnOf(session)) SendInventoryDeltas(conn, rm.inventory, { { s.item, rm.inventory.amount(s.item) + 1.0 } });
        rm.survival.stamina = std::max(0.0f, rm.survival.stamina - Ranged_StaminaCost(held));
        rm.survival.staminaUsedAt = SimTime();
        Ranged_Spawn(s);
        ++firesMade;
    }

    // #769 delta snapshots, per client: what each snapshot carried (to turn acks into bases), and per player the newest
    // state the client acknowledged (seq, state).
    constexpr uint32_t kDeltaRing = 64, kDeltaMaxAge = 48, kDeltaResync = 45; // snapshots (30 a second)
    struct SnapSent { uint32_t seq = 0; std::vector<PlayerStateQ> states; };
    struct DeltaState {
        uint32_t nextSeq = 1, lastAck = 0;
        SnapSent ring[kDeltaRing];
        std::unordered_map<uint32_t, std::pair<uint32_t, PlayerStateQ>> base;
    };
    std::unordered_map<uint32_t, DeltaState> deltas; // by connection

    void SendSnapshots(Scene& world) {
        if (SimTick() - lastSnapshot < kSnapshotEvery) return;
        lastSnapshot = SimTick();
        // Every online player's state, written once (#348: it was written again for each client); then each client gets
        // what interest management picks for it (#340: relevancy by distance and body, a byte budget; nothing starves).
        // RAYLIBGAME_NET_INTEREST=0: every state to every client, as before (A/B).
        static const bool interest = !(getenv("RAYLIBGAME_NET_INTEREST") && atoi(getenv("RAYLIBGAME_NET_INTEREST")) == 0);
        struct Out { uint32_t session; MsgPlayerState s; NetWriter w; };
        std::vector<Out> outs;
        for (const auto& [session, r] : remotes) {
            bool online = false;
            for (const Session& s : sessions) online = online || (s.id == session && s.online);
            if (!online) continue;
            Out o{ session, StateOf(world, session, r), {} };
            NetWrite(o.w, o.s);
            outs.push_back(std::move(o));
        }
        // #769: the chosen states go to each client in ONE snapshot message, each delta-coded against the newest state of that
        // player the client acknowledged (MsgInputs carries the acks) - else full. RAYLIBGAME_NET_DELTA=0: a message per state.
        static const bool delta = !(getenv("RAYLIBGAME_NET_DELTA") && atoi(getenv("RAYLIBGAME_NET_DELTA")) == 0);
        std::vector<PlayerStateQ> quant;
        if (delta) for (const Out& o : outs) quant.push_back(NetQuantize(o.s));
        std::vector<InterestItem> items;
        std::vector<uint32_t> chosen;
        for (const auto& [conn, p] : peers) {
            if (!p.joined) continue;
            const Out* self = nullptr;
            for (const Out& o : outs) if (o.session == p.session) self = &o;
            DeltaState& ds = deltas[conn];
            if (delta && ds.nextSeq - ds.lastAck > kDeltaResync) ds.base.clear(); // (no acks for a while: start over from full states)
            chosen.clear();
            if (!interest || !self) for (const Out& o : outs) chosen.push_back(o.session); // (no own state yet: everything)
            else {
                items.clear();
                for (const Out& o : outs) {
                    const uint32_t bytes = !delta ? (uint32_t)o.w.bytes.size() + 28 : ds.base.count(o.session) ? 12u : 34u; // (+ UDP/GNS overhead per message without deltas)
                    items.push_back({ o.session, o.s.body, o.s.local, bytes, o.session == p.session });
                }
                const Planetoid* vb = Planetoid::findNet(self->s.body);
                chosen = Interest_Select(conn, self->s.body, self->s.local, vb ? vb->scale : 1.0, items);
            }
            if (!delta) {
                for (uint32_t id : chosen)
                    for (const Out& o : outs) if (o.session == id) { Net_Send(conn, o.w.bytes.data(), (uint32_t)o.w.bytes.size(), false); break; } // unreliable: the next one replaces it
                continue;
            }
            MsgPlayerSnapshot snap; snap.seq = ds.nextSeq++; snap.tick = (uint32_t)SimTick();
            SnapSent& sent = ds.ring[snap.seq % kDeltaRing];
            sent.seq = snap.seq; sent.states.clear();
            for (uint32_t id : chosen)
                for (size_t k = 0; k < outs.size(); ++k) if (outs[k].session == id) {
                    MsgPlayerSnapshot::Entry e; e.s = quant[k];
                    auto b = ds.base.find(id);
                    if (b != ds.base.end() && snap.seq - b->second.first < kDeltaMaxAge) { e.baseSeq = b->second.first; e.base = b->second.second; }
                    snap.entries.push_back(e);
                    sent.states.push_back(quant[k]);
                    break;
                }
            NetWriter w; NetWrite(w, snap);
            Net_Send(conn, w.bytes.data(), (uint32_t)w.bytes.size(), false); // unreliable: acked back, and the next one replaces it
        }
    }
    // #769: what a client acknowledged moves its bases on (the newest state of each player it has).
    void OnSnapshotAck(uint32_t conn, uint32_t ackSnap, uint32_t ackMask) {
        auto it = deltas.find(conn);
        if (it == deltas.end() || ackSnap == 0) return;
        DeltaState& ds = it->second;
        ds.lastAck = std::max(ds.lastAck, ackSnap);
        for (int i = -1; i < 32; ++i) {
            if (i >= 0 && !((ackMask >> i) & 1u)) continue;
            const uint32_t seq = i < 0 ? ackSnap : ackSnap - 1 - (uint32_t)i;
            if (seq == 0 || seq > ackSnap) continue;
            const SnapSent& s = ds.ring[seq % kDeltaRing];
            if (s.seq != seq) continue;
            for (const PlayerStateQ& q : s.states) {
                auto& b = ds.base[q.session];
                if (seq > b.first) b = { seq, q };
            }
        }
    }

    void Send(uint32_t conn, const NetWriter& w) { // (#4758) the message id picks the lane
        Net_Send(conn, w.bytes.data(), (uint32_t)w.bytes.size(), true, Net_LaneForMsg(NetPeek(w.bytes)));
    }
    void SendGravesFor(uint32_t conn, Scene& world, uint32_t session) {
        auto rit = remotes.find(session);
        if (rit == remotes.end()) return;
        Remote& r = rit->second;
        NetWriter w;
        std::string bytes;
        if (!GravesListChanged(r, world, session, bytes)) return; // unchanged: nothing to resend
        r.gravesSeen = bytes;
        // GravesListChanged left the bytes only for the comparison; rebuild the message to send it (same list, same order).
        std::string me;
        for (const Session& s : sessions) if (s.id == session) me = s.name;
        std::string myBody; DVec3 at{}; Player::NetState ns;
        if (r.player.netState(world, ns)) { if (const Planetoid* b = Planetoid::findNet(ns.body)) myBody = b->name; at = ns.local; }
        MsgGraves m;
        for (const GraveInfo& g : Combat_GraveList()) if (GraveVisibleTo(g, me, myBody, at)) { MsgGraves::Entry e{ g.id, g.body, g.local, g.owner, g.name, g.style, g.diedAt }; e.dropped = g.dropped; e.items = g.items; m.graves.push_back(std::move(e)); }
        NetWrite(w, m);
        Send(conn, w);
    }
    template <class M> void SendMsg(uint32_t conn, const M& m) { NetWriter w; NetWrite(w, m); Send(conn, w); }
    static MsgPickupRules PickupRulesMsg(const PickupFilter& f) { // (#5637)
        MsgPickupRules m;
        for (const auto& [item, n] : f.keepUpTo) m.rules.emplace_back(item, (uint32_t)std::min(n, 1000000));
        return m;
    }
    static void SetPickupRules(PickupFilter& f, const MsgPickupRules& m) { // (#5637) a client's whole set; unknown items are dropped
        f.clear();
        for (const auto& [item, n] : m.rules) if (itemDB.find(item)) f.keep(item, (int)n);
    }
    void SendArmourWorn(uint32_t conn, Remote& r) { // (#3345)
        MsgArmourWorn m;
        for (int i = 0; i < kNetArmourSlots; ++i) { m.item[i] = r.survival.worn.id[i]; m.data[i] = r.survival.worn.data[i]; }
        SendMsg(conn, m);
        r.armourSent = r.survival.worn;
    }
    // (#5914) Hits wear the server's copy of the worn armour: each player whose set changed gets it again.
    void SendArmourWear() {
        for (const auto& [conn, p] : peers) {
            if (!p.joined) continue;
            auto rit = remotes.find(p.session);
            if (rit == remotes.end()) continue;
            const ArmourWorn& now = rit->second.survival.worn;
            const ArmourWorn& sent = rit->second.armourSent;
            if (!std::equal(std::begin(now.data), std::end(now.data), std::begin(sent.data)) || !std::equal(std::begin(now.id), std::end(now.id), std::begin(sent.id))) SendArmourWorn(conn, rit->second);
        }
    }
    std::string BuildCommit() { return Build_CommitOf(kGameVersion); } // (#1906)

    template <class M> void SendToJoined(const M& m) { NetWriter w; NetWrite(w, m); for (const auto& [c, p] : peers) if (p.joined) Send(c, w); }
    // The roster (#750): everyone online, to everyone joined, on each join and leave (reliable; the whole list each time:
    // a handful of names, and a client never has to merge).
    void SendRoster() {
        MsgRoster r;
        for (const Session& s : sessions) if (s.online) r.players.push_back(RosterEntryFor(s.id, s.name, s.uuid));
        SendToJoined(r);
    }

    void ForgetSync(uint32_t conn); // (below, with the join sync)
    bool BakeOffer(const Scene& world, uint64_t& hash, uint64_t& bytes); // (#998, below, with the join sync)
    bool SaveRecord(uint32_t session); // (#346, below)
    void StartSync(Scene& world, uint32_t conn, uint32_t session, bool terrainOnly = false);
    void Drop(uint32_t conn, NetBye why) {
        auto it = peers.find(conn);
        if (it == peers.end()) return;
        for (Session& s : sessions) if (s.id == it->second.session && s.conn == conn) { s.online = false; s.conn = 0; }
        if (why != NetBye::Quit) SendMsg(conn, MsgBye{ why });
        HostLog("connection %u (session %u) %s", conn, it->second.session, NetByeText(why));
        if (eventHook && it->second.joined) { // (#345 audit)
            std::string name; for (const Session& s : sessions) if (s.id == it->second.session) name = s.name;
            eventHook("leave", it->second.session, name + " (" + NetByeText(why) + ")");
        }
        const bool wasJoined = it->second.joined;
        const uint32_t session = it->second.session;
        Interest_Forget(conn); // (#340) its accumulators
        ForgetSync(conn);      // (#776) its join sync, if it was still running
        deltas.erase(conn);    // (#769) its snapshot bases
        animalsSent.erase(conn); // (#334) the animals it was sent
        forgeSent.erase(session); machineWatch.erase(session); // (#1613) a rejoin watches afresh and is sent the anvil's session again
        ForgetMachinesSent(session); // (#1311) a rejoin (same session id) has lost its machine states: told them again
        ForgetSession(chestViewSent, session); claimInside.erase(session); // (#854, #343) and its chest views and the claim it stands in
        peers.erase(it);
        Net_Close(conn);
        // (#346) their record written, and the player gone from the world until they come back (unless the session is
        // already back on another connection)
        bool offline = true;
        for (const Session& s : sessions) if (s.id == session && s.online) offline = false;
        if (wasJoined && offline) {
            if (auto rit = remotes.find(session); rit != remotes.end() && !rit->second.tilesAlone.empty())
                printf("host: session %u revealed %zu map tiles itself; its team explored %.0f\n", session, rit->second.tilesAlone.size(), TeamQuests_Explored(TeamOfSession(session)));
            ResolveHeldHits(SimTime(), session); // (#3685)
            BurdenSymptoms_HostShadeDrop(session);
            SaveRecord(session); remotes.erase(session);
            for (auto it = lastAnimalHit.begin(); it != lastAnimalHit.end();) // (#3433) its cooldowns go too
                if (it->first.first == session) it = lastAnimalHit.erase(it); else ++it;
            SpellHost_Drop(session); // (#2597) its deck and wind-up; its live casts run out, a refund to it is dropped
            if (why != NetBye::ServerClosed) for (const Session& s : sessions) if (s.id == session) SendToJoined(MsgChat{ 0, s.name + " left the game" }); // (#2359)
        }
        if (wasJoined) SendRoster(); // the others see them go
    }
    void Refuse(uint32_t conn, NetReject why, const std::string& detail) {
        SendMsg(conn, MsgReject{ why, detail });
        HostLog("refused connection %u: %s%s%s", conn, NetRejectText(why), detail.empty() ? "" : ": ", detail.c_str());
        peers.erase(conn);
        Net_Close(conn); // (lingers: the reject goes out first)
    }

    // (#349) names and chat text from clients
    bool NameAcceptable(const std::string& n) {
        if (n.empty() || n.size() > 24 || n.front() == ' ' || n.back() == ' ') return false;
        for (unsigned char ch : n) if (ch < 0x20 || ch == 0x7F) return false; // (UTF-8 bytes >= 0x80 are fine: names in any script)
        if (TextSafe_Sanitize(n, TextKind::Name) != n) return false; // (#3105) invisible, bidi or foldable characters, doubled spaces
        if (TextSafe_HasProfanity(n)) return false; // (#3105) the host's filter (on by default)
        return true;
    }
    bool SameName(const std::string& a, const std::string& b) {
        if (a.size() != b.size()) return false;
        for (size_t i = 0; i < a.size(); ++i) if (tolower((unsigned char)a[i]) != tolower((unsigned char)b[i])) return false;
        return true;
    }
    // Player records (#346): a name is claimed by whoever has played under it here (their record, or a session this run).
    bool NameClaimedByOther(const std::string& name, const std::string& uuid) {
        for (const Session& x : sessions) if (x.uuid != uuid && SameName(x.name, name)) return true;
        for (const PlayerRecordMeta& m : PlayerRecord_List()) if (m.uuid != uuid && SameName(m.name, name)) return true;
        return false;
    }
    // A joining player's record, if they have one: their place, inventory and survival come back (the client is sent the
    // inventory); a first-timer starts at the world's start (SpawnRemote) with nothing.
    bool LoadRecord(Scene& world, uint32_t conn, const Session& s) { // true: their record was loaded
        Remote& rm = remotes[s.id];
        rm.record = PlayerRecordMeta{};
        rm.skills = SkillState{}; rm.skillsDirty = true; rm.skillsSentAt = -1e9; // (#920) (sent with the next update)
        rm.magic = MagicPlayerState{}; rm.potions = PotionState{}; rm.magicSynced = false; rm.magicSentAt = -1e9; // (#2400)
        SpellHost_Drop(s.id); // (#2597) a join starts with a fresh deck
        const std::string path = PlayerRecord_Path(s.uuid);
        bool loaded = false;
        if (FileExists(path.c_str()) && PlayerRecord_Read(path, rm.player, rm.inventory, rm.survival, rm.record, &rm.skills, &rm.magic, &rm.potions)) {
            loaded = true;
            rm.player.flyAllowed = false; // (#781) never for a client's server-side player
            // (#856) anchored where the record put them: until their first step (their client still loading) the server reports
            // the anchor, and SpawnRemote's was the world's start
            if (Planetoid* b = rm.player.nearest ? rm.player.nearest : StartBody(world)) rm.player.anchorTo(*b);
            std::map<std::string, double> before;
            for (const InvSlot& c : rm.inventory.grid()) if (!c.empty()) before[c.id] = 0.0; // the client starts from nothing
            SendInventoryDeltas(conn, rm.inventory, before);
            for (const InvSlot& c : rm.inventory.grid()) // (#1446) and each item with its own record, one by one
                if (!c.empty() && c.hasData()) SendMsg(conn, MsgInventoryDelta{ c.id, 1.0, c.data, {} });
            SendMsg(conn, InvLayoutOf(rm.inventory)); // (#6929) and the whole layout, cell by cell
        }
        rm.record.uuid = s.uuid; rm.record.name = s.name;
        if (rm.record.firstSeen <= 0.0) rm.record.firstSeen = (double)time(nullptr);
        rm.joinedAt = GetTime();
        Teams_Join(s.uuid, s.name, 0); // a team of one to start with (#604 forms bigger ones)
        HostLog("%s (%s): %s", s.name.c_str(), PlayerPublicId(s.uuid).c_str(), // (#3134) never the uuid: the host player reads this
                loaded ? "their record loaded" : "a new player");
        return loaded;
    }
    bool SaveRecord(uint32_t session) {
        auto it = remotes.find(session);
        if (it == remotes.end() || !PlayerId_Valid(it->second.record.uuid)) return false;
        Remote& rm = it->second;
        const double now = GetTime();
        const bool ok = PlayerRecord_Write(PlayerRecord_Path(rm.record.uuid), rm.player, rm.inventory, rm.survival, rm.record, now - rm.joinedAt, &rm.skills, &rm.magic, &rm.potions);
        if (ok) { rm.record.playTime += now - rm.joinedAt; rm.joinedAt = now; }
        else HostLog("could not write the record of %s", rm.record.name.c_str());
        return ok;
    }
    int SaveAllRecords() { int n = 0; for (const auto& [id, rm] : remotes) n += SaveRecord(id); return n; }

    // ---- Teams (#604): /team commands and team chat, from any player; the server decides, members hear TeamState ----
    // Defaults posted on #604: at most 8 a team; invites to players online, for 2 minutes; joining takes the team's quest
    // progress (a team of one left behind goes); leaving or being kicked starts a team of one with a copy of it; the owner
    // leaving passes ownership to the earliest member.
    struct TeamInvite { int team = 0; std::string to; double until = 0.0; };
    std::vector<TeamInvite> teamInvites;
    double nextTeamStates = 0.0;
    constexpr int kMaxTeam = 8;
    constexpr double kInviteSeconds = 120.0;
    const Session* SessionOfUuid(const std::string& uuid) { for (const Session& s : sessions) if (s.uuid == uuid && s.online) return &s; return nullptr; }
    // (#2358) a member's health when online: a joined session's remote, or a listen host's own player (no session,
    // its health is the local survival). A dedicated (headless) host has no local player.
    bool OnlineMemberHealth(const std::string& uuid, float& health) {
        if (const Session* o = SessionOfUuid(uuid)) { auto it = remotes.find(o->id); health = it != remotes.end() ? it->second.survival.health : 0.0f; return true; }
        if (!Headless() && uuid == PlayerId_Local()) { health = LocalSession().survival.health; return true; }
        return false;
    }
    const Session* OnlineNamed(const std::string& name) { for (const Session& s : sessions) if (s.online && SameName(s.name, name)) return &s; return nullptr; }
    std::string NameOfUuid(const std::string& uuid) {
        for (const Session& s : sessions) if (s.uuid == uuid) return s.name;
        for (const PlayerRecordMeta& m : PlayerRecord_List()) if (m.uuid == uuid) return m.name;
        return "a player";
    }
    void Tell(const Session& s, const std::string& text) { SendMsg(s.conn, MsgChat{ 0, text }); }
    void TellTeam(int team, const std::string& text) {
        if (const TeamRecord* t = Teams_Find(team)) for (const std::string& u : t->members) if (const Session* s = SessionOfUuid(u)) Tell(*s, text);
    }
    // (#828) An offline player's "last seen": seconds since their record file was last written (on leaving, and by autosaves
    // while they played); 0 when there is none.
    uint32_t SecondsSinceRecord(const std::string& uuid) {
        std::error_code ec;
        const auto when = std::filesystem::last_write_time(PlayerRecord_Path(uuid), ec);
        if (ec) return 0;
        const long long s = std::chrono::duration_cast<std::chrono::seconds>(std::filesystem::file_time_type::clock::now() - when).count();
        return s > 0 ? (uint32_t)std::min<long long>(s, 0xFFFFFFFFll) : 1;
    }
    void SendTeamState(const Session& s) {
        MsgTeamState m;
        m.team = Teams_Of(s.uuid);
        if (const TeamRecord* t = Teams_Find(m.team)) {
            m.name = t->name;
            const std::string owner = Teams_OwnerOf(m.team);
            for (const std::string& u : t->members) {
                MsgTeamState::Member x;
                x.name = NameOfUuid(u); x.owner = u == owner; x.you = u == s.uuid;
                if (OnlineMemberHealth(u, x.health)) { x.online = true; if (const Session* o = SessionOfUuid(u)) x.session = o->id; }
                else x.lastSeen = SecondsSinceRecord(u); // (#828) their record is written when they leave
                m.members.push_back(x);
            }
            m.claimBudget = Claims_Budget(TeamQuests_BodiesReached(m.team)); // (#828)
            for (const int a : Claims_AlliesOf(m.team)) if (const TeamRecord* at = Teams_Find(a)) m.allies.push_back(at->name);
        }
        for (const TeamInvite& i : teamInvites) if (i.to == s.uuid && GetTime() < i.until) if (const TeamRecord* t = Teams_Find(i.team)) m.invite = t->name;
        SendMsg(s.conn, m);
    }
    void SendTeamStates() {
        if (GetTime() < nextTeamStates) return;
        nextTeamStates = GetTime() + 1.0; // (health changes: once a second)
        teamInvites.erase(std::remove_if(teamInvites.begin(), teamInvites.end(), [](const TeamInvite& i) { return GetTime() >= i.until || !Teams_Find(i.team); }), teamInvites.end());
        for (const Session& s : sessions) if (s.online) SendTeamState(s);
    }
    // Into another team. A joiner who was alone keeps their progress: their book is merged into the team's (#861, the user
    // on #604), their research into the team's research and the emptied team's stores are cleared (nothing of its id stays,
    // #3467), then it goes with the emptied team. One who moves straight from a team that still has members brings nothing
    // across: that team keeps its book (leaving or a kick is SplitOff: a team of one with a copy, unchanged), except the
    // map they explored themselves, which comes with them (the user, on #1886).
    void JoinTeam(const Session& s, int team) {
        const int from = Teams_Of(s.uuid);
        if (from) TeamQuests_Book(from); // (loaded from its record now: Teams_Move removes an emptied team's record)
        const int emptied = Teams_Move(s.uuid, team);
        if (emptied) {
            if (emptied == from) { TeamQuests_Merge(from, team); Research_Merge(Research_Team(from), Research_Team(team)); SpellLibrary_MergeTeam(from, team); teamStoreNow.insert(team); } // (#3467) a joiner who was alone brings their research
            TeamQuests_Forget(emptied); TeamStore_Forget(emptied); // (#3467) the id is reused: nothing of it stays
            questContributor.erase(emptied); questBookSent.erase(emptied); teamStoreSent.erase(emptied); teamStoreSentAt.erase(emptied);
            Claims_MoveTeam(emptied, team);
        } // (#343) its claims go with them
        if (Teams_Of(s.uuid) == team) TeamQuests_CarryPlayer(s.uuid, team); // (#1886)
        SendQuestBook(s.conn, team);
    }
    // Out of their team into a team of one with a copy of its progress (leave, kick). Online or not.
    void SplitOff(const std::string& uuid, const std::string& name) {
        const int from = Teams_Of(uuid);
        const int solo = Teams_CreateSolo(uuid, name);
        if (from) TeamQuests_Copy(from, solo);
        if (const Session* s = SessionOfUuid(uuid)) SendQuestBook(s->conn, solo);
    }
    // A chat line that is a team command or team chat: handled (true), with a reply to the sender.
    bool TeamCommand(uint32_t session, const std::string& text) {
        const Session* me = nullptr;
        for (const Session& s : sessions) if (s.id == session && s.online) me = &s;
        if (!me) return false;
        const bool teamChat = text.rfind("/t ", 0) == 0;
        if (!teamChat && text != "/team" && text.rfind("/team ", 0) != 0) return false;
        const int mine = Teams_Of(me->uuid);
        TeamRecord* team = Teams_Find(mine);
        const bool owner = team && Teams_OwnerOf(mine) == me->uuid;
        if (teamChat) {
            const std::string said = TextSafe_FilterProfanity(text.substr(3)); // (#3105) CleanChat leaves "/" lines unfiltered
            if (!said.empty()) TellTeam(mine, "[team] " + me->name + ": " + said);
            return true;
        }
        std::istringstream in(text.substr(5));
        std::string cmd, arg;
        in >> cmd; std::getline(in, arg);
        while (!arg.empty() && arg[0] == ' ') arg.erase(0, 1);
        nextTeamStates = 0.0; // (whatever changes, members hear it at once)
        if (cmd.empty()) {
            std::string list;
            if (team) for (const std::string& u : team->members) list += (list.empty() ? "" : ", ") + NameOfUuid(u) + (u == Teams_OwnerOf(mine) ? " (owner)" : "");
            Tell(*me, TextFormat("Your team: %s: %s. /team invite NAME, accept, decline, leave, kick NAME, name TEXT; /t TEXT says to your team", team ? team->name.c_str() : "none", list.c_str()));
        } else if (cmd == "invite") {
            const Session* to = OnlineNamed(arg);
            if (!to) Tell(*me, arg + " isn't online");
            else if (!team) Tell(*me, "You have no team");
            else if (Teams_Of(to->uuid) == mine) Tell(*me, to->name + " is in your team already");
            else if ((int)team->members.size() >= kMaxTeam) Tell(*me, TextFormat("A team holds %d at most", kMaxTeam));
            else {
                teamInvites.erase(std::remove_if(teamInvites.begin(), teamInvites.end(), [&](const TeamInvite& i) { return i.to == to->uuid && i.team == mine; }), teamInvites.end());
                teamInvites.push_back({ mine, to->uuid, GetTime() + kInviteSeconds });
                { const TeamRecord* theirs = Teams_Find(Teams_Of(to->uuid)); // (#861) alone: their progress joins the team's; in a team: that team keeps it
                  Tell(*to, me->name + " invites you to " + team->name + (theirs && theirs->members.size() > 1 ? ": /team accept (you share that team's quest progress; yours stays with your current team), or /team decline" : ": /team accept (your quest progress is added to the team's), or /team decline")); }
                Tell(*me, "Invited " + to->name);
            }
        } else if (cmd == "accept") {
            const TeamInvite* inv = nullptr;
            for (const TeamInvite& i : teamInvites) if (i.to == me->uuid && GetTime() < i.until && Teams_Find(i.team)) inv = &i;
            if (!inv) Tell(*me, "No invite waiting");
            else if ((int)Teams_Find(inv->team)->members.size() >= kMaxTeam) Tell(*me, "That team is full");
            else {
                const int to = inv->team;
                teamInvites.erase(std::remove_if(teamInvites.begin(), teamInvites.end(), [&](const TeamInvite& i) { return i.to == me->uuid; }), teamInvites.end());
                JoinTeam(*me, to);
                TellTeam(to, me->name + " joined the team");
            }
        } else if (cmd == "decline") {
            teamInvites.erase(std::remove_if(teamInvites.begin(), teamInvites.end(), [&](const TeamInvite& i) { return i.to == me->uuid; }), teamInvites.end());
            Tell(*me, "Invite declined");
        } else if (cmd == "leave") {
            if (!team || team->members.size() <= 1) Tell(*me, "You're a team of one already");
            else { const std::string name = team->name; SplitOff(me->uuid, me->name); TellTeam(mine, me->name + " left the team"); Tell(*me, "You left " + name + ": a team of one now, with its progress so far"); }
        } else if (cmd == "kick") {
            std::string target;
            if (team) for (const std::string& u : team->members) if (SameName(NameOfUuid(u), arg)) target = u;
            if (!owner) Tell(*me, "Only the team's owner can kick");
            else if (target.empty() || target == me->uuid) Tell(*me, arg + " isn't in your team");
            else {
                SplitOff(target, NameOfUuid(target));
                TellTeam(mine, NameOfUuid(target) + " was removed from the team");
                if (const Session* s = SessionOfUuid(target)) Tell(*s, "You were removed from the team: a team of one now, with its progress so far");
            }
        } else if (cmd == "name") {
            if (!owner) Tell(*me, "Only the team's owner can rename it");
            else if (arg.empty() || !NameAcceptable(arg)) Tell(*me, "/team name TEXT (1-24 characters)");
            else { Teams_SetName(mine, arg); TellTeam(mine, "The team is now " + arg); }
        } else Tell(*me, "Unknown: /team " + cmd + " (/team lists the commands)");
        return true;
    }

    // ---- Land claims (#343): a team's claims protect what's inside from other teams (ops may); /claim, /unclaim ----
    int claimsRefused = 0, claimsMade = 0;
    double nextClaimStep = 0.0;
    int TeamOfName(const std::string& name) { // (#343) a player online or on record
        for (const Session& s : sessions) if (SameName(s.name, name)) return Teams_Of(s.uuid);
        for (const PlayerRecordMeta& m : PlayerRecord_List()) if (SameName(m.name, name)) return Teams_Of(m.uuid);
        return 0;
    }
    std::string TeamName(int team) { const TeamRecord* t = Teams_Find(team); return t ? t->name : "another team"; }
    bool IsOpSession(uint32_t session) { for (const Session& s : sessions) if (s.id == session) return Admin_RoleOf(s.name, s.uuid) != AdminRole::Player; return false; } // (#1086: by id too)
    bool ClaimBlocks(uint32_t session, const Planetoid* b, Vector3 local, bool count) {
        if (!b) return false;
        const Claim* c = Claims_At(b->name, local);
        if (!c || Claims_Allows(c->team, TeamOfSession(session)) || IsOpSession(session)) return false; // its team and allies may
        if (count) ++claimsRefused;
        return true;
    }
    std::string ClaimRefusal(const Planetoid* b, Vector3 local) {
        const Claim* c = b ? Claims_At(b->name, local) : nullptr;
        return c ? TeamName(c->team) + " has claimed this land" : "This land is claimed";
    }
    int TeamNamed(const std::string& name) { for (const TeamRecord& t : Teams_All()) if (SameName(t.name, name)) return t.id; return 0; }
    // Players claim with banners (#343, the user 2026-11-18); /claim and /unclaim stay for ops. Everyone: /claims (the team's
    // claims, budget and allies), /claim info, and the owner: /claim ally TEAM, /claim unally TEAM.
    bool ClaimCommand(uint32_t session, const std::string& text) {
        if (text != "/claim" && text != "/unclaim" && text != "/claims" && text.rfind("/claim ", 0) != 0) return false;
        const Session* me = nullptr;
        for (const Session& s : sessions) if (s.id == session && s.online) me = &s;
        auto rit = remotes.find(session);
        if (!me || rit == remotes.end()) return true;
        const int team = Teams_Of(me->uuid);
        const bool op = IsOpSession(session);
        Planetoid* b = rit->second.player.nearest;
        const Vector3 here = b ? b->toLocalD(rit->second.player.position).toFloat() : Vector3{};
        const int budget = Claims_Budget(TeamQuests_BodiesReached(team));
        if (text == "/claims" || text == "/claim list") {
            const std::vector<Claim> mine = Claims_OfTeam(team);
            std::string list, al;
            for (const Claim& c : mine) {
                list += TextFormat("%s#%u (%.0f m) on %s", list.empty() ? "" : ", ", c.id, c.radius * 2.0f, c.body.c_str());
                if (b && c.body == b->name) list += TextFormat(" %.0f m away", Vector3Distance(c.centre, here));
            }
            for (int a : Claims_AlliesOf(team)) al += (al.empty() ? "" : ", ") + TeamName(a);
            Tell(*me, TextFormat("Your team's claims: %d of %d%s%s; allies: %s. Place a claim banner to claim land; break it to unclaim", (int)mine.size(), budget,
                                 list.empty() ? "" : ": ", list.c_str(), al.empty() ? "none (/claim ally TEAM)" : al.c_str()));
            return true;
        }
        if (text.rfind("/claim ally ", 0) == 0 || text.rfind("/claim unally ", 0) == 0) {
            const bool on = text.rfind("/claim ally ", 0) == 0;
            const std::string name = text.substr(on ? 12 : 14);
            const int other = TeamNamed(name);
            if (Teams_OwnerOf(team) != me->uuid && !op) Tell(*me, "Only your team's owner can change its allies");
            else if (!other || other == team) Tell(*me, "No other team named " + name + " (/team lists yours; team names are what /team name set)");
            else {
                Claims_SetAlly(team, other, on);
                TellTeam(team, (on ? TeamName(other) + " may now build and open things on our claims" : TeamName(other) + " is no longer allowed on our claims"));
                TellTeam(other, (on ? TeamName(team) + " lets your team build and open things on their claims" : TeamName(team) + " no longer lets your team onto their claims"));
            }
            return true;
        }
        if (!b) { Tell(*me, "Stand on a body"); return true; }
        if (text == "/claim info") {
            const Claim* c = Claims_At(b->name, here);
            Tell(*me, c ? TextFormat("Claim #%u of %s (%.0f m across)%s", c->id, TeamName(c->team).c_str(), c->radius * 2.0f, Claims_Allows(c->team, team) ? ": you may build here" : "") : std::string("Unclaimed land"));
            return true;
        }
        if (!op) { Tell(*me, "Claim land with a claim banner (craft it, place it; break it to unclaim). /claims, /claim info, /claim ally TEAM, /claim unally TEAM"); return true; }
        if (text == "/unclaim") { // (ops) the claim they stand in, any team's
            const Claim* c = Claims_At(b->name, here);
            if (!c) Tell(*me, "No claim here");
            else { const int owner = c->team; const uint32_t id = c->id; Claims_Remove(id); TellTeam(owner, "An op removed claim #" + std::to_string(id)); Tell(*me, TextFormat("Removed claim #%u", id)); }
            return true;
        }
        if (text != "/claim") { Tell(*me, "/claim (ops: here, 100 m), /unclaim (ops), /claims, /claim info, /claim ally TEAM, /claim unally TEAM"); return true; }
        std::string why;
        const uint32_t id = Claims_Make(team, std::max(budget, 99), b->name, here, kClaimRadius, (int64_t)time(nullptr), why); // (an op's: over the budget)
        if (!id) { Tell(*me, why); return true; }
        ++claimsMade;
        TellTeam(team, TextFormat("%s claimed the land around them: claim #%u, %.0f m across", me->name.c_str(), id, kClaimRadius * 2.0f));
        claimInside.erase(session);
        return true;
    }
    // The claims list (NetMsg 41) to a client: every claim, with whether it is the client's team's and whether it may build
    // there; sent again when the claims change or the client's team does.
    std::unordered_map<uint32_t, std::pair<uint32_t, int>> claimsSent; // by connection: the version and team last sent
    int claimListsSent = 0;
    void SendClaims(const Session& s) {
        const int team = Teams_Of(s.uuid);
        auto& sent = claimsSent[s.conn];
        if (sent.first == Claims_Version() && sent.second == team) return;
        sent = { Claims_Version(), team };
        MsgClaims m;
        for (const Claim& c : Claims_All()) {
            Planetoid* b = nullptr;
            for (Planetoid* p : Planetoid::All()) if (p->name == c.body) { b = p; break; }
            if (!b) continue;
            NetClaim n; n.id = c.id; n.team = c.team; n.teamName = TeamName(c.team);
            const TeamRecord* t = Teams_Find(c.team);
            n.colour = Claims_TeamColour(c.team, t ? t->colour : 0);
            n.body = b->netId; n.centre[0] = c.centre.x; n.centre[1] = c.centre.y; n.centre[2] = c.centre.z; n.radius = c.radius;
            n.flags = (uint8_t)((c.team == team ? 1 : 0) | (Claims_Allows(c.team, team) ? 2 : 0));
            m.claims.push_back(std::move(n));
        }
        SendMsg(s.conn, m);
        ++claimListsSent;
    }
    // (#3553) Teams online for claim decay: each online session's team, plus a listen host's own team.
    std::vector<int> DecayOnlineTeams(const std::vector<Session>& sessions) {
        std::vector<int> online;
        for (const Session& s : sessions) if (s.online) online.push_back(Teams_Of(s.uuid));
        if (!Headless() && gNetRole != NetRole::Client) // as LocalPlayer() (gamesave.cpp:97)
            if (const int me = Teams_Of(PlayerId_Local())) online.push_back(me);
        return online;
    }
    // Once a second: decay (teams with a member online stay fresh), and a line to a player entering or leaving a claim.
    void StepClaims() {
        if (GetTime() < nextClaimStep) return;
        nextClaimStep = GetTime() + 1.0;
        std::vector<int> online = DecayOnlineTeams(sessions);
        if (const int gone = Claims_Update(online, (int64_t)time(nullptr))) printf("host: %d claim(s) decayed (their teams away %d days)\n", gone, (int)(kClaimDecaySeconds / 86400));
        for (const Session& s : sessions) {
            if (!s.online) continue;
            SendClaims(s); // (when they or its team changed)
            auto rit = remotes.find(s.id);
            Planetoid* b = rit != remotes.end() ? rit->second.player.nearest : nullptr;
            const Claim* c = b ? Claims_At(b->name, b->toLocalD(rit->second.player.position).toFloat()) : nullptr;
            const uint32_t now = c ? c->id : 0;
            auto& was = claimInside[s.id];
            if (now == was) continue;
            if (now) Tell(s, c->team == Teams_Of(s.uuid) ? std::string("Entering your team's claim") : Claims_Allows(c->team, Teams_Of(s.uuid)) ? "Entering " + TeamName(c->team) + "'s claim (allies: you may build here)" : "Entering " + TeamName(c->team) + "'s claim: you can't build, dig or open anything here");
            else if (was) Tell(s, "Leaving the claim");
            was = now;
        }
    }
    std::string CleanChat(std::string t) {
        const bool command = !t.empty() && t[0] == '/';
        t = TextSafe_Sanitize(t, TextKind::Chat); // (#3105) control and invisible characters out, folded, capped
        return command ? t : TextSafe_FilterProfanity(t); // a /command line keeps its words (its handler checks them)
    }
    // (#349) connections: at most kMaxPerAddress from one address at once (loopback exempt: the host's own machine and the
    // tests), and a connection must say Hello within kHelloSeconds.
    const int kMaxPerAddress = getenv("RAYLIBGAME_MAX_PER_ADDRESS") ? std::max(1, atoi(getenv("RAYLIBGAME_MAX_PER_ADDRESS"))) : 8;
    // (#1868) and at most kMaxPending connections that haven't joined yet (from any non-loopback address), counted from the
    // moment they connect (a silent one used to count only after its first message); the tests shorten the Hello wait
    const int kMaxPending = getenv("RAYLIBGAME_MAX_PENDING") ? std::max(1, atoi(getenv("RAYLIBGAME_MAX_PENDING"))) : 16;
    const double kHelloSeconds = getenv("RAYLIBGAME_HELLO_SECONDS") ? std::max(0.5, atof(getenv("RAYLIBGAME_HELLO_SECONDS"))) : 10.0;
    int pendingRefused = 0, silentDropped = 0; // (#1868) tests
    std::string AddressHost(const std::string& a) { const size_t c = a.rfind(':'); return c == std::string::npos ? a : a.substr(0, c); }
    // (loopback is counted too when RAYLIBGAME_MAX_PER_ADDRESS is set: the tests check the limit on one machine)
    bool Loopback(const std::string& host) { if (getenv("RAYLIBGAME_MAX_PER_ADDRESS")) return false; return host.empty() || host == "127.0.0.1" || host == "::1" || host == "[::1]" || host.rfind("[::ffff:127.", 0) == 0; }
    void OnHello(Scene& world, uint32_t conn, const MsgHello& h) {
        if (h.protocol != kNetProtocol) { Refuse(conn, NetReject::Protocol, NetProtocolRefusalText(kNetProtocol, h.protocol)); return; }
        if (!h.build.empty() && !Build_SameCommit(Build_CommitOf(h.build), BuildCommit())) { // (#1906) e5f5f13 == e5f5f132
            Refuse(conn, NetReject::Build, "server " + BuildCommit() + ", client " + h.build); return;
        }
        if (!password.empty() && h.password != password) { Refuse(conn, NetReject::Password, ""); return; }
        if (!WorldFingerprint_Ready()) { // (#2824) the Welcome would hold the main thread for them
            static int early = 0; // tests: the second early Hello gets no answer, the client must still retry
            if (getenv("RAYLIBGAME_TEST_STARTING_SILENT") && ++early == 2) { printf("server: test: a Hello left unanswered\n"); return; }
            Refuse(conn, NetReject::Starting, ""); return;
        }
        // (#349) a name is 1-24 bytes, no control characters, no leading or trailing space (it goes into logs, the audit log,
        // nameplates and chat: a newline in it would forge lines). Names are one identity whatever their case (the admin lists
        // compare without case: "ALICE" got alice's op role in a session of its own). It runs before the ban check, whose
        // refusal writes the name to the audit log (#3468).
        if (!NameAcceptable(h.name)) { Refuse(conn, NetReject::Malformed, "names are 1-24 characters: no control or invisible characters, no edge spaces, no filtered words"); return; }
        if (joinCheck) { // (#345) bans and the whitelist
            std::string why;
            if (!joinCheck(h.name, Net_RemoteAddress(conn), h.uuid, why)) {
                Refuse(conn, NetReject::Banned, why);
                if (eventHook) eventHook("refused", 0, h.name + " (" + why + ")");
                return;
            }
        }
        Session* s = nullptr;
        // (#346) a player is their id; a name is theirs on this server once they've played under it: another id asking for
        // it is refused (not renamed), while the same id may come back under a new name.
        if (!PlayerId_Valid(h.uuid)) { Refuse(conn, NetReject::Malformed, "no player id"); return; }
        if (NameClaimedByOther(h.name, h.uuid)) { Refuse(conn, NetReject::NameTaken, h.name + " belongs to another player on this server"); return; }
        for (Session& x : sessions) if (x.uuid == h.uuid) s = &x;
        if (s && s->online && s->conn != conn && peers.count(s->conn) && !Net_IsConnected(s->conn)) Drop(s->conn, NetBye::Quit); // (#5822) its old connection is dead but the gone/silent sweep has not run yet: drop the stale session first, then join normally
        if (s && s->online) { Refuse(conn, NetReject::NameTaken, h.name + " is already playing"); return; }
        const int online = (int)std::count_if(sessions.begin(), sessions.end(), [](const Session& x) { return x.online; });
        if (online >= maxPlayers) { Refuse(conn, NetReject::Full, TextFormat("%d players", maxPlayers)); return; }
        const bool reconnected = s != nullptr;
        if (!s) { sessions.push_back({ nextSession++, h.name, 0, false }); s = &sessions.back(); s->uuid = h.uuid; }
        s->name = h.name; // (a new name of theirs)
        s->conn = conn; s->online = true;
        Peer& p = peers[conn];
        p.session = s->id; p.joined = true; p.lastHeard = GetTime();
        const JoinInfo info = JoinInfo_FromWorld(world);
        MsgWelcome w;
        w.session = s->id; w.reconnected = reconnected; w.seed = info.seed; w.bodies = info.bodies; w.fingerprint = info.fingerprint;
        w.serverTick = (uint32_t)SimTick(); w.worldTime = WorldTime(); // #339: the client takes our clock
        w.worldgen = WorldGenParams_ToText(WorldGenParams_ForSave(WorldSavePath())); w.sandbox = gSandboxWorld; // #757: generate it as we did
        if (s0terrain::Enabled()) w.worldgen += s0terrain::kJoinLine; // (#5827)
        if (gStrataSeq) w.worldgen += kRockSeqJoinLine; // (#3678)
        if (gCliffField) w.worldgen += kCliffFieldJoinLine; // (#3678)
        w.settings.difficulty = (uint8_t)std::clamp(worldDifficulty, 0, kDifficultyMax); w.settings.maxPlayers = (uint8_t)maxPlayers; w.settings.pvp = pvp;
        w.motd = motd; // (#326)
        BakeOffer(world, w.bakeHash, w.bakeBytes); // (#998) a client without it may ask for it instead of baking
        SendMsg(conn, w);
        const EventsShower sh = Events_GetShower();
        SendMsg(conn, MsgShower{ sh.start, sh.end, sh.id });
        bool hadRecord = true; // (a reconnect within the run keeps its player: not a new one)
        if (!remotes.count(s->id)) { // (#346) at the world's start, or where their record left them, with what they carried
            SpawnRemote(world, s->id);
            hadRecord = LoadRecord(world, conn, *s);
        } else { // (#780) a reconnect keeps the player but its client counts ticks from 1 again: a fresh input stream
            Remote& rm = remotes[s->id];
            rm.inputs.clear(); rm.lastQueued = 0; rm.lastApplied = 0; rm.carried = 0; rm.budget = 0.0; rm.tick = SimTick();
            rm.farmHash = 0; // (#335) its fields again
            rm.gravesSeen.clear(); rm.caravanSeen.clear(); rm.walletSeen.clear(); rm.settlersSeen.clear(); // (#3700) the new client has none of them
            rm.lastBarterReq = rm.lastTradeReq = 0; // (#5643) and counts its requests from 1
        }
        SendArmourWorn(conn, remotes[s->id]); // (#3345) the record's worn armour replicates at join
        SendMsg(conn, PickupRulesMsg(remotes[s->id].inventory.pickup)); // (#5637) and its pickup rules, so the client shows and edits them
        // Who is here (everyone, the newcomer included), and what the others hold.
        SendRoster();
        for (const auto& [c, other] : peers) if (other.joined && c != conn) SendMsg(c, MsgChat{ 0, s->name + " joined the game" }); // (#2359)
        for (const Session& x : sessions) if (x.online && x.id != s->id && x.loadout.session) { MsgLoadout l = x.loadout; l.held = HeldItem(x.id); SendMsg(conn, l); } // (#1868) as had
        StartSync(world, conn, s->id); // the world's edits so far (#776); later ones follow as live edits
        SendGravesFor(conn, world, s->id); // (#804, #3700) the graves it may see so far
        SendAllPlants(world, conn); // (#335) the plants felled so far
        claimsSent.erase(conn); // (#343) the claims list goes with the next claims step
        ++joins;
        HostLog("%s joined as session %u%s (connection %u, %d joins so far)", h.name.c_str(), s->id, reconnected ? " (reconnected)" : "", conn, joins);
        if (eventHook) eventHook("join", s->id, h.name + " from " + Net_RemoteAddress(conn)); // (#345 audit)
        if (!hadRecord) { // (#804) a new player's starting kit, as single player's (the client's own inventory follows this one); (#346) never again for one with a record
            Host_Give(s->id, "telescope", 1);
            if (worldDifficulty != 2) Host_Give(s->id, "map", 1); // hard: find your own way
            if (worldDifficulty == 0) Host_Give(s->id, "berries", 6);
        }
        if (const char* d = getenv("RAYLIBGAME_HOST_DIFFICULTY")) worldDifficulty = std::clamp(atoi(d), 0, kDifficultyMax); // tests (#338): e.g. peaceful, no night threats; 3 = easy
        if (const char* hunger = getenv("RAYLIBGAME_HOST_HUNGER")) remotes[s->id].survival.food = (float)atof(hunger); // tests (#337): a hungry joiner
        if (const char* b = getenv("RAYLIBGAME_HOST_BURDEN")) remotes[s->id].magic.burden = std::clamp((float)atof(b), 0.0f, 100.0f); // tests (#6995): a joiner already Overburdened
        if (const char* give = getenv("RAYLIBGAME_HOST_GIVE")) { // tests (#337): "item count[,item count...]" to each player as they join
            for (const char* g = give; g && *g; ) {
                char item[64] = ""; int n = 0;
                if (sscanf(g, " %63[^ ,] %d", item, &n) == 2 && n > 0) printf("host: test give %s %d to session %u: %s\n", item, n, s->id, Host_Give(s->id, item, n) ? "given" : "unknown item");
                g = strchr(g, ','); if (g) ++g;
            }
        }
        // (#338) tests: RAYLIBGAME_HOST_TEAM="alice,bob": those players share one team (the first one's; uuids from the names)
        if (const char* team = getenv("RAYLIBGAME_HOST_TEAM")) {
            std::vector<std::string> names; std::string cur;
            for (const char* c = team; ; ++c) { if (*c == ',' || !*c) { if (!cur.empty()) names.push_back(cur); cur.clear(); if (!*c) break; } else cur += *c; }
            if (!names.empty() && std::find(names.begin(), names.end(), s->name) != names.end()) {
                const std::string lead = PlayerId_FromName(names[0]);
                const int t = Teams_Join(lead, names[0], 0);
                if (s->uuid != lead) Teams_Move(s->uuid, t);
                printf("host: test team: %s in team %d\n", s->name.c_str(), Teams_Of(s->uuid));
            }
        }
        // (#338) what this player obtains from now on counts for their team's book (the kit and a loaded record don't)
        {
            const uint32_t sid = s->id;
            remotes[sid].inventory.onAdded = [sid](const std::string& id, double n) { TeamEvent(sid, "obtained", id, n); };
            remotes[sid].inventory.journal = true; // (#1446) its items with data reach the player through FlushInstanceDeltas
            // (#5638) Joined players keep inventory.packs unset: packs do not work for them yet (slice 3).
            SendMsg(conn, MsgChat{ 0, "Pouches and backpacks don't work for joined players yet." });
            SendFocusBooksOf(conn, remotes[sid].inventory); // (#2595) and the programs of the foci it already holds
            SendSpellLibrary(conn, remotes[sid].record.uuid); // (#2920) their kept spells
        }
        if (const int t = Teams_Of(s->uuid)) SendQuestBook(conn, t); // (#338) their team's book
        SendTreePlantsAll(conn); // (#4325) and the planted trees
        SendRiftChanges(world); // (#3859) the others are up to date first,
        SendRiftEnds(riftSent, true, conn); // then the whole set to the newcomer
        SendCaravanTo(conn, remotes[s->id], world, Caravan_StateMsg()); // (#3781, #3700) and the visiting caravan, if any
        rockTugForce = true; // (#1279) the next tick sends the held rocks to everyone, the new player too
    }

    // ---- Terrain edits (#329) ----
    constexpr double kReachSlack = 1.5;                // m past the tool's reach (the player moved on while the request flew)
    constexpr double kEditBurst = 3.0;                 // strokes that may arrive together (a hitch, packet bunching)
    int editsApplied = 0;

    // (#1446) Each remote player's journal of items with their own data (added, taken, record changed) as InventoryDeltas,
    // in order, once a tick; an offline player's journal is dropped (their client gets their record on the next join).
    // (#1449) A remote player's tool by its loadout id: a composed class takes its parts from that player's own copy (the
    // held copy, named by id), never from gToolDataOf (the server's local player).
    // (#3472) The record of that player's held composed copy: the client names the one it swung (item, data). The fallback to
    // the first held copy with a record is safe: the id is still checked against the player's own inventory, so the worst case
    // is the copy chosen before #3472, never an item the player does not own.
    std::string RemoteHeldData(uint32_t session, const std::string& held, const std::string& item, const std::string& data) { // (#1219) the record of that player's held composed copy
        if (!Composed_Is(held)) return {};
        auto rit = remotes.find(session);
        if (rit == remotes.end()) return {};
        const Inventory& inv = rit->second.inventory;
        // (#3472) The client's copy by its record, "" for a copy with none: findInstance looks it up among the player's own cells.
        if (item == held) { if (inv.findInstance(held, data) >= 0) return data; }
        for (const InvSlot& c : inv.grid()) if (c.id == held && c.hasData()) return c.data;
        return {};
    }
    ToolSpec RemoteToolOf(uint32_t session, const std::string& held) {
        if (!Composed_Is(held)) return ToolOf(held);
        return ToolOf(held, RemoteHeldData(session, held));
    }
    // (#2595) A focus book's filled slots to its owner: the client mirrors the program text (the item carries only "b=<id>").
    int focusSlotsSent = 0, focusEdits = 0, focusEditsRefused = 0;
    void SendFocusBook(uint32_t conn, uint32_t book) {
        for (int s = 0; s < kFocusBookSlots; ++s) {
            const std::string& program = FocusBooks_Get(book, s);
            if (program.empty()) continue;
            SendMsg(conn, MsgFocusSlot{ book, (uint8_t)s, program });
            ++focusSlotsSent;
        }
    }
    void SendFocusBooksOf(uint32_t conn, const Inventory& inv) { // at the join: every inscribed focus the player holds
        SpellHost_EnsureTables(); // (Foci_Find below needs the foci)
        std::set<uint32_t> sent;
        for (const InvSlot& c : inv.grid())
            if (!c.empty() && c.hasData() && Foci_Find(c.id) >= 0)
                if (const uint32_t book = Focus_BookId(c.data); book && sent.insert(book).second) SendFocusBook(conn, book);
    }
    // (#2597, spec 5.1) A joined player's cast. A CastRequest starts a wind-up on the spell host (SpellHost_RequestBook) and is
    // answered at once (WindupStarted, or Refused with the reason); what the wind-up leads to (the cast, a fizzle, no mana, an
    // interrupt, the focus gone, later refunds) comes from the spell host's events, read here once a frame and sent to the caster
    // with the seq of the request that began it.
    int castRequests = 0, castsRefused = 0, castResultsSent = 0, spellFxSent = 0;
    std::unordered_map<uint32_t, uint32_t> castSeq;              // session -> the seq of its last accepted request
    std::map<uint32_t, std::pair<uint32_t, uint32_t>> castOwner; // castId -> (session, seq), for refunds; the last 256
    uint32_t castEventSeq = 0;                                    // the last SpellHost event handled
    uint16_t CastMs(int ms) { return (uint16_t)std::min(65535, std::max(0, ms)); }
    void OnCastRequest(uint32_t session, uint32_t conn, const MsgCastRequest& q) {
        ++castRequests;
        const long long tick = SimTick();
        const SpellCastAnswer a = SpellHost_RequestBook(hostWorld, tick, session, q.book, q.slot, q.hint);
        MsgCastResult m;
        m.seq = q.seq;
        if (const FocusDeck* d = SpellHost_Deck(session)) m.pos = (uint8_t)std::min(255, std::max(0, d->pos));
        if (a.reason == DeckReason::None) {
            castSeq[session] = q.seq;
            m.outcome = (uint8_t)NetCastOutcome::WindupStarted;
            m.waitMs = CastMs(a.windupMs);
        } else {
            ++castsRefused;
            m.outcome = (uint8_t)NetCastOutcome::Refused;
            m.reason = (uint8_t)a.reason;
            m.waitMs = CastMs(SpellHost_WaitMs(session, tick));
        }
        SendMsg(conn, m);
        ++castResultsSent;
    }
    void SendCastResults() {
        const std::vector<SpellHostEvent>& evs = SpellHost_Events();
        if (evs.empty() || evs.back().seq < castEventSeq) castEventSeq = 0; // (SpellHost_Reset: the seq starts again)
        for (const SpellHostEvent& e : evs) {
            if (e.seq <= castEventSeq) continue;
            castEventSeq = e.seq;
            if (e.caster >= kSpellLocalCaster) continue; // (the host's own player: its HUD reads the events)
            const uint32_t session = (uint32_t)e.caster;
            MsgCastResult m;
            if (e.refund) {
                const auto own = castOwner.find(e.castId);
                if (own == castOwner.end() || own->second.first != session) continue;
                m.seq = own->second.second;
                m.outcome = (uint8_t)NetCastOutcome::Refunded;
                m.reason = e.reason == kRefundMiss ? kNetRefundMiss : e.reason == kRefundEnded ? kNetRefundEnded : kNetRefundBranch;
                m.refundTenths = (uint16_t)std::min(65535L, std::max(0L, lroundf(e.refunded * 10.0f)));
            } else {
                const auto sq = castSeq.find(session);
                m.seq = sq == castSeq.end() ? 0 : sq->second;
                switch (e.outcome) {
                    case SpellCastOutcome::Cast: m.outcome = (uint8_t)NetCastOutcome::Cast; break;
                    case SpellCastOutcome::Fizzled: m.outcome = (uint8_t)NetCastOutcome::Fizzled; break;
                    case SpellCastOutcome::NoMana: m.outcome = (uint8_t)NetCastOutcome::NoMana; break;
                    case SpellCastOutcome::Interrupted: m.outcome = (uint8_t)NetCastOutcome::Interrupted; break;
                    case SpellCastOutcome::NoFocus: m.outcome = (uint8_t)NetCastOutcome::Refused; m.reason = (uint8_t)DeckReason::NoFocus; break;
                }
                m.spentTenths = (uint16_t)std::min(65535L, std::max(0L, lroundf(e.spent * 10.0f)));
                m.pos = (uint8_t)std::min(255, std::max(0, e.step));
                m.steps = (uint8_t)std::min(255, std::max(0, e.steps));
                m.waitMs = CastMs(e.waitMs);
                m.flags = (uint8_t)((e.backlash ? kNetCastBacklash : 0) | (e.burdenOnly ? kNetCastBurden : 0));
                if (e.outcome == SpellCastOutcome::Cast && e.castId) {
                    if (castOwner.size() >= 256) castOwner.erase(castOwner.begin());
                    castOwner[e.castId] = { session, m.seq };
                }
            }
            auto rit = remotes.find(session);
            const uint32_t conn = ConnOf(session);
            if (rit == remotes.end() || !conn) continue; // (gone: a refund to a player who left is dropped)
            SendMsg(conn, m);
            ++castResultsSent;
            // The pool, the strain and the burden changed: the player's MagicState goes out now, not on its one-second timer.
            if (e.refund || e.backlash || e.outcome == SpellCastOutcome::Cast || e.outcome == SpellCastOutcome::Fizzled) rit->second.magicSentAt = -1e9;
        }
    }
    void FlushInstanceDeltas() {
        SpellHost_EnsureTables(); // (a focus entering an inventory sends its book)
        for (auto& [session, r] : remotes) {
            if (r.inventory.instanceLog.empty()) continue;
            if (const uint32_t conn = ConnOf(session))
                for (const Inventory::InstanceChange& ch : r.inventory.instanceLog) {
                    SendMsg(conn, MsgInventoryDelta{ ch.id, (double)ch.sign, ch.data, ch.newData });
                    // (#2595) an inscribed focus entering the inventory (a pickup, a chest, a converted copy): its book follows the delta
                    if (ch.sign > 0 && Foci_Find(ch.id) >= 0)
                        if (const uint32_t book = Focus_BookId(ch.data)) SendFocusBook(conn, book);
                }
            r.inventory.instanceLog.clear();
        }
    }
    MsgInventoryDelta ItemDelta(const Inventory& inv, const std::string& item, double d) { // (#3906) with what stays held's freshness
        return MsgInventoryDelta{ item, std::round(d * 100.0) / 100.0, {}, {}, inv.freshOf(item) };
    }
    void SendInventoryDeltas(uint32_t conn, const Inventory& inv, const std::map<std::string, double>& before) {
        for (const auto& [item, was] : before) {
            const double d = inv.amount(item) - was;
            if (std::fabs(d) >= 0.005) SendMsg(conn, ItemDelta(inv, item, d));
        }
    }
    MsgInvLayout InvLayoutOf(const Inventory& inv) { // (#6929) one cell per grid cell, in order
        MsgInvLayout m;
        for (const InvSlot& c : inv.grid()) m.cells.push_back({ c.id, c.centi, c.data });
        return m;
    }
    bool ApplyInvLayout(Inventory& inv, const MsgInvLayout& m) { // (#6929) only a re-arrangement of what the host already holds
        if (m.cells.size() != (size_t)kNetInvCells) return false;
        for (const auto& c : m.cells) if (!c.data.empty() && c.centi != 100) return false; // a data cell holds exactly one unit (100 centi)
        using Key = std::pair<std::string, std::string>;
        std::map<Key, int64_t> want, have, largest;
        for (const auto& c : m.cells) if (!c.id.empty() && c.centi > 0) want[{ c.id, c.data }] += c.centi;
        for (const InvSlot& c : inv.grid()) if (!c.empty()) {
            have[{ c.id, c.data }] += c.centi;
            int64_t& big = largest[{ c.id, c.data }]; // largest non-empty old cell of this key, in centi
            if (c.centi > big) big = c.centi;
        }
        for (const auto& c : m.cells) { // a plain cell may not exceed the stack limit, nor outgrow the largest cell already held
            if (!c.id.empty() && c.data.empty() && c.centi > 0) {
                const auto it = largest.find({ c.id, c.data });
                const int64_t held = it == largest.end() ? 0 : it->second;
                if (c.centi > std::max((int64_t)StackLimit(c.id) * 100, held)) return false;
            }
        }
        if (want != have) return false; // nothing is created or destroyed: the totals must already match
        struct Agg { int64_t centi = 0; double heatSum = 0.0; int64_t freshLeft = -1; }; // per (id,data), over the old grid in order
        std::map<Key, Agg> agg;
        for (const InvSlot& s : inv.grid()) if (!s.empty()) {
            Agg& a = agg[{ s.id, s.data }];
            if (a.centi == 0) a.freshLeft = s.freshLeft; // first old cell of the key seeds the freshness fold
            else a.freshLeft = MixFresh(a.centi, a.freshLeft, s.centi, s.freshLeft);
            a.centi += s.centi;
            a.heatSum += (double)s.heat * (double)s.centi;
        }
        for (size_t i = 0; i < m.cells.size(); ++i) {
            InvSlot& dst = inv.grid()[i];
            dst.id = m.cells[i].id; dst.centi = m.cells[i].centi; dst.data = m.cells[i].data;
            dst.heat = 0.0f; dst.freshLeft = -1; // (no old match keeps these defaults)
            const auto it = agg.find({ dst.id, dst.data });
            if (it != agg.end() && it->second.centi > 0) {
                dst.heat = (float)(it->second.heatSum / (double)it->second.centi); // amount-weighted mean heat
                dst.freshLeft = it->second.freshLeft;
            }
        }
        return true;
    }
    void RefuseEdit(uint32_t conn, uint32_t seq, NetEditRefusal why) {
        SendMsg(conn, MsgEditRefused{ seq, why });
        printf("host: edit %u refused: %s\n", seq, NetEditRefusalText(why));
    }
    // Validate a stroke as the tool would make it, from the server's own view of the player (where it stands, what it
    // holds), then apply it, pay or credit that player, and send it to everyone in this order.
    void OnEditRequest(Scene& world, uint32_t conn, uint32_t session, const MsgEditRequest& q) {
        Remote& rm = remotes[session];
        Planetoid* p = Planetoid::findNet(q.body);
        if (!p) { RefuseEdit(conn, q.seq, NetEditRefusal::Body); return; }
        const Vector3 hit = q.hit.toFloat(), centre = q.center.toFloat();
        // Reach: from the eye of the server's player (body-local), as far as the tool's raycast goes.
        Player::NetState ns;
        if (!rm.player.netState(world, ns) || ns.body != q.body) { RefuseEdit(conn, q.seq, NetEditRefusal::Reach); return; }
        const DVec3 up = ns.local * (1.0 / std::max(1e-9, ns.local.length()));
        const DVec3 eye = ns.local + up * (double)rm.player.eyeHeight;
        if ((q.hit - eye).length() * p->scale > TerrainToolSettings{}.reach + kReachSlack) { RefuseEdit(conn, q.seq, NetEditRefusal::Reach); return; }
        if (!p->field->editable(hit)) { RefuseEdit(conn, q.seq, NetEditRefusal::Mantle); return; }
        if (ClaimBlocks(session, p, hit)) { RefuseEdit(conn, q.seq, NetEditRefusal::Claim); return; } // (#343)
        // The tool in the player's hands (its loadout, when its inventory here has one: #1868) and what it does to the ground.
        const std::string held = HeldItem(session);
        const ToolSpec tool = RemoteToolOf(session, held);
        const Vector3 surfN = p->field->normal(hit, p->edits.get());
        const VoxelMaterial mat = p->materialAt(hit, surfN);
        const DigRule rule = DigRuleFor(tool, mat, TerrainTool_ItemAt(*p, hit, (int)mat));
        // (#1043) The player's own perks scale the stroke as their client does (Mining on rock and ore, Digging on soil).
        const auto stat = StatsOf(rm);
        const DigPerkScale perks = TerrainTool_DigPerkScale(tool.type == ToolType::Pickaxe, (int)mat, stat);
        const float baseRadius = (rule.radius > 0.0f ? rule.radius : DigRuleFor(tool, VoxelMaterial::Regolith, nullptr).radius) * perks.radius / p->scale;
        const bool dig = q.kind == NetEditKind::Dig, till = q.kind == NetEditKind::Till;
        if (dig && !rule.can) { RefuseEdit(conn, q.seq, NetEditRefusal::Tool); return; }
        // (#1085) a till: a shovel or hoe in hand, soil under the aim, the tool's brush at most, centred on the aim
        if (till && (TillRadius(tool) <= 0.0f || !IsTillable(mat))) { RefuseEdit(conn, q.seq, NetEditRefusal::Tool); return; }
        // The stroke's shape: the tool's sphere (place: 1.3x, the soft blob), its centre where the tool puts it.
        const float maxRadius = till ? TillRadius(tool) / p->scale * 1.01f + 1e-4f : baseRadius * (dig ? 1.0f : 1.3f) * 1.01f + 1e-4f;
        const float offset = Vector3Distance(hit, centre);
        if (q.radius > maxRadius || offset > (till ? 0.0f : q.radius * (dig ? 0.5f : 0.3f)) + 0.05f) { RefuseEdit(conn, q.seq, NetEditRefusal::Shape); return; }
        // Rate: a token per cooldown (the tool's strokes a second, at least 2, with the perks), up to a small burst.
        const double rate = std::max(rule.strokesPerSecond, 2.0f) * perks.rate * Potion_StrokeScale(rm.potions); // (#5327) mining haste
        if (rm.editTokensAt < 0.0) rm.editTokensAt = SimTime();
        rm.editTokens = std::min(kEditBurst, rm.editTokens + (SimTime() - rm.editTokensAt) * rate);
        rm.editTokensAt = SimTime();
        if (rm.editTokens < 0.999) { // (#1059) the numbers behind a rate refusal, for the log
            printf("host: edit %u rate: %.2f tokens at sim %.2f s, wall %.2f s (%.2f strokes/s, tool '%s')\n", q.seq, rm.editTokens, SimTime(), GetTime(), rate, held.c_str());
            RefuseEdit(conn, q.seq, NetEditRefusal::Rate); return;
        }
        MsgTerrainEdit out;
        out.body = q.body; out.center = q.center; out.radius = q.radius; out.session = session; out.seq = q.seq;
        TerrainEdit e{};
        e.center = centre; e.radius = q.radius;
        std::map<std::string, double> before;
        if (dig) {
            const bool softOnly = tool.type != ToolType::Pickaxe;
            DigYield got = TerrainTool_DigYield(*p, centre, q.radius, hit, softOnly); // (#920) the player's perks: the yields below
            TerrainTool_ScaleYield(got, stat("ore_yield"), stat("stone_yield"));
            for (const auto& [item, amt] : got.items) { before.emplace(item, rm.inventory.amount(item)); }
            if (got.gem) before.emplace(got.gem, rm.inventory.amount(got.gem));
            if (got.seed) before.emplace(got.seed, rm.inventory.amount(got.seed));
            for (const auto& [item, amt] : got.items) rm.inventory.pickUpFractional(item, amt); // (#5637) by the player's rules
            if (got.gem) rm.inventory.pickUp(got.gem, 1);
            if (got.seed) rm.inventory.pickUp(got.seed, 1);
            e.carve = true; e.softOnly = softOnly;
            out.flags = 1 | (softOnly ? 8 : 0);
            if (!rm.creative) { // (#920) Mining or Digging XP for the stroke, as a game run here counts it (#883); ground the
                // player filled and dug out again soon pays little (the anti-farming share)
                bool rock = false;
                for (const auto& [item, amt] : got.items) rock = rock || ItemMatches("any_stone", item);
                const char* ev = got.ore ? "ore_stroke" : (!softOnly && rock) ? "rock_stroke" : "soil_stroke";
                const double share = Skills_DigShare(rm.skills, SkillCell(hit), SimTime());
                int ups = Skills_Event(rm.skills, ev, share, worldXpRate);
                if (got.gem) ups += Skills_Event(rm.skills, "gem", 1.0, worldXpRate);
                rm.skillsDirty = true;
                if (ups > 0) rm.skillsSentAt = -1e9; // (a level-up goes out at once)
                TeamXp(session, ev, share);
                if (got.gem) TeamXp(session, "gem", 1.0);
            }
        } else if (till) { // (#1085) the soil there becomes farmland: no cost, no yield
            e.till = true;
            out.flags = 16;
            TeamEvent(session, "count", "till"); RemoteXp(session, "till"); // (#335) the quest's count, Farming XP
            printf("host: session %u tilled (edit %u, radius %.2f m)\n", session, q.seq, q.radius); // (#1107) an accepted till, to trace it
        } else {
            const int paint = TerrainTool_FillerMaterial(q.item);
            if (paint < 0) { RefuseEdit(conn, q.seq, NetEditRefusal::Shape); return; }
            before.emplace(q.item, rm.inventory.amount(q.item));
            e.strength = 0.6f; e.paint = paint;
            const float cost = TerrainTool_PlaceCost(*p, e); // (#1097) by the ground it adds, as the client reckons it
            if (cost < 0.05f) { RefuseEdit(conn, q.seq, NetEditRefusal::Shape); return; }
            if (!rm.creative && !rm.inventory.removeAmount(q.item, cost)) { RefuseEdit(conn, q.seq, NetEditRefusal::Cost); return; } // (#823) free in creative
            for (int dz = -1; dz <= 1; ++dz) for (int dy = -1; dy <= 1; ++dy) for (int dx = -1; dx <= 1; ++dx) // (#920) our ground now
                Skills_NoteFill(rm.skills, SkillCell(Vector3Add(hit, Vector3{ (float)dx, (float)dy, (float)dz })), SimTime());
            out.strength = e.strength; out.paint = (int8_t)paint;
        }
        rm.editTokens -= 1.0;
        ApplyTerrainEdit(*p, e, EditCause::Player); // a joined player's brush, resolved on the host
        if (dig || till) Noise_Emit(p->id, centre, NoiseTune::kDig, Animals_Clock(), kPlayerSource | session); // (#3690) digging/tilling raises menace, as the local player's does in animals.cpp
        SendToJoined(out); // everyone, the asker too, in the server's order
        SendInventoryDeltas(conn, rm.inventory, before);
        ++editsApplied;
    }

    // ---- Building (#330) ----
    constexpr double kPartRate = 4.0, kPartBurst = 4.0; // parts a second (a break takes a 0.45 s hold; placing is a click)
    int partsApplied = 0;

    void RefusePart(uint32_t conn, uint32_t seq, NetPartRefusal why) {
        SendMsg(conn, MsgPartRefused{ seq, why });
        printf("host: part request %u refused: %s\n", seq, NetPartRefusalText(why));
    }
    Part ToPart(const NetPart& n) { Part p{}; p.type = (PartType)n.type; p.origin = { n.x, n.y, n.z }; p.orient = n.orient; p.material = n.material; return p; }
    NetPart ToNet(const Part& p) { return NetPart{ (uint8_t)p.type, p.origin.x, p.origin.y, p.origin.z, p.orient, p.material }; }
    // Is a body-local point within the player's build reach (from the eye of the server's player)?
    bool InBuildReach(Scene& world, Remote& rm, uint64_t body, Vector3 local, double scale) {
        Player::NetState ns;
        if (!rm.player.netState(world, ns) || ns.body != body) return false;
        const DVec3 up = ns.local * (1.0 / std::max(1e-9, ns.local.length()));
        const DVec3 eye = ns.local + up * (double)rm.player.eyeHeight;
        return (DVec3(local) - eye).length() * scale <= BuildToolState{}.reach + kReachSlack + 1.0; // (+1 m: a part's far cells)
    }
    // (#1429 PR 3) After a place or break: the plot's formed structures that no longer validate are unformed, and everyone hears it.
    void SendUnformed(uint64_t bodyNet, Plot& plot) {
        for (int idx : Multiblock_Recheck(plot)) {
            MsgPlotEdit f; f.session = 0; f.seq = 0; f.op = NetPartOp::Form; f.body = bodyNet; f.plot = plot.id; f.partIndex = (uint32_t)idx; f.formed = 0;
            SendToJoined(f);
        }
    }
    // (#1695) Net belt research gate: a tube gates on its own item's recipe (research.txt "unlocks recipe:<item>"),
    // a belt on the Conveyor part as before.
    bool NetBeltGateAllowed(ConduitKind kind, const std::string& item, const ResearchState& team) {
        if (kind == ConduitKind::Tube) return ResearchGate_RecipeAllowed(team, item);
        return ResearchGate_PartAllowed(team, PartType::Conveyor);
    }
    // (#3466) A new plot's part (plot id 0) sits on its anchor, where reach and claims are checked: its origin
    // must be the plot's first cell. In an existing plot the checks use the part's own cell.
    bool PartOriginAllowed(uint32_t plotId, const Part& p) {
        return plotId != 0 || (p.origin.x == 0 && p.origin.y == 0 && p.origin.z == 0);
    }
    // (#3244) A client's part material must exist: build materials for shapes and the #3244 E1 pieces, the decor
    // catalog for decor. Other parts use the byte for something else (machine step, multiblock), checked elsewhere.
    bool PartMaterialInRange(const Part& p) {
        if (IsShape(p.type) || p.type == PartType::Arch || p.type == PartType::Column || p.type == PartType::WindowFrame) return p.material < BuildMaterialCount();
        if (p.type == PartType::Decor || p.type == PartType::DecorTall) return p.material < Decor_Count();
        return true;
    }
    // (#2054) A client's belt tool: lay a run (checked as the local tool checks it: open floor, ports, length; the team's
    // research; the conveyors charged) or take one up (refunded; the items riding it go back through the factory's refunds,
    // to this player). Everyone gets the edit, so every client's Plot::belts matches; the items on them resync by themselves
    // (the layout changes the plot's belt epoch: a fresh BeltSnapshot, #2059).
    void OnBeltRequest(Scene& world, uint32_t conn, uint32_t session, Remote& rm, Planetoid& p, const MsgPartRequest& q) {
        Plot* plot = p.plots ? p.plots->byId(q.plot) : nullptr;
        if (!plot) { RefusePart(conn, q.seq, NetPartRefusal::NoPlot); return; }
        auto slotAt = [&](int x, int y, int z) { return plot->toBody({ (x + 0.5f) * kCellSize / 8.0f, (y + 0.5f) * kCellSize / 8.0f, (z + 0.5f) * kCellSize / 8.0f }); };
        std::map<std::string, double> before;
        MsgPlotEdit out; out.session = session; out.seq = q.seq; out.op = q.op; out.body = q.body; out.plot = plot->id;
        if (q.op == NetPartOp::BeltRemove) {
            const auto it = std::find_if(plot->belts.begin(), plot->belts.end(), [&](const ConduitRun& b) { return b.id == (int)q.belt.id; });
            if (q.belt.id == 0 || it == plot->belts.end()) { RefusePart(conn, q.seq, NetPartRefusal::NoPart); return; }
            const CInt3 a = it->points.front();
            const Vector3 at = slotAt(a.x, a.y, a.z);
            if (!InBuildReach(world, rm, q.body, at, p.scale)) { RefusePart(conn, q.seq, NetPartRefusal::Reach); return; }
            if (ClaimBlocks(session, &p, at)) { RefusePart(conn, q.seq, NetPartRefusal::Claim); return; }
            const int cost = BeltTool_Cost(*it);
            const std::string item = BeltTool_Item(*it);
            plot->refundTo = session; // (the items riding it: the factory's next layout refunds them to this player)
            if (!plot->removeBelt((int)q.belt.id)) { RefusePart(conn, q.seq, NetPartRefusal::NoPart); return; }
            if (!rm.creative) { before.emplace(item, rm.inventory.amount(item)); rm.inventory.add(item, cost); }
            out.belt.id = q.belt.id;
        } else {
            ConduitRun run;
            run.material = q.belt.material.empty() ? std::string(kBeltMaterial) : q.belt.material;
            for (size_t i = 0; i + 2 < q.belt.points.size(); i += 3) run.points.push_back({ q.belt.points[i], q.belt.points[i + 1], q.belt.points[i + 2] });
            // (#1695) Kind and size follow the material: the wire carries neither, so a tube material makes a tube run here.
            const ConduitMaterial* mat = Conduit_Materials().find(run.material);
            if (!mat || (mat->kind != ConduitKind::Belt && mat->kind != ConduitKind::Tube)) { RefusePart(conn, q.seq, NetPartRefusal::Kind); return; }
            run.kind = mat->kind;
            run.size = mat->kind == ConduitKind::Tube ? kTubeWidth : kBeltWidth;
            const CInt3 a = run.points.front(), b = run.points.back();
            const Vector3 atA = slotAt(a.x, a.y, a.z), atB = slotAt(b.x, b.y, b.z);
            if (!InBuildReach(world, rm, q.body, atA, p.scale) && !InBuildReach(world, rm, q.body, atB, p.scale)) { RefusePart(conn, q.seq, NetPartRefusal::Reach); return; }
            if (ClaimBlocks(session, &p, atA) || ClaimBlocks(session, &p, atB)) { RefusePart(conn, q.seq, NetPartRefusal::Claim); return; }
            const ConduitPlaceResult res = BeltTool_Check(*plot, run, BeltTool_Ground(p, *plot));
            if (!res.ok) { SendMsg(conn, MsgChat{ 0, "Can't lay the belt: " + res.why }); RefusePart(conn, q.seq, NetPartRefusal::Blocked); return; }
            if (!rm.creative && ResearchGate_On()) if (const int team = TeamOfSession(session); team && !NetBeltGateAllowed(run.kind, mat->item, Research_Team(team))) {
                SendMsg(conn, MsgChat{ 0, std::string(run.kind == ConduitKind::Tube ? "Your team hasn't researched tubes yet" : "Your team hasn't researched conveyors yet") + " (Research tab)" });
                RefusePart(conn, q.seq, NetPartRefusal::Kind); return;
            }
            const int cost = BeltTool_Cost(run);
            const std::string item = BeltTool_Item(run);
            if (!rm.creative && rm.inventory.count(item.c_str()) < cost) { RefusePart(conn, q.seq, NetPartRefusal::Cost); return; }
            const int id = run.kind == ConduitKind::Tube ? plot->addRun(run) : plot->addBelt(run);
            if (id == 0) { RefusePart(conn, q.seq, NetPartRefusal::Blocked); return; } // (the check passed Conduit_ValidRun: not reached)
            if (!rm.creative) { before.emplace(item, rm.inventory.amount(item)); rm.inventory.remove(item.c_str(), cost); }
            out.belt.id = (uint32_t)id; out.belt.material = run.material; out.belt.points = q.belt.points;
        }
        SendToJoined(out);
        rm.partTokens -= 1.0;
        SendInventoryDeltas(conn, rm.inventory, before);
        ++partsApplied;
    }
    // (#1695) A client's tube filter: checked (TubeFilter_Check, as single player), applied, and everyone hears it.
    void OnTubeFilterRequest(Scene& world, uint32_t conn, uint32_t session, Remote& rm, Planetoid& p, const MsgPartRequest& q) {
        Plot* plot = p.plots ? p.plots->byId(q.plot) : nullptr;
        if (!plot) { RefusePart(conn, q.seq, NetPartRefusal::NoPlot); return; }
        NetPartRefusal why = NetPartRefusal::NoPart;
        if (!TubeFilter_Check(*plot, (int)q.belt.id, q.belt.filter, [&](Vector3 at) { return InBuildReach(world, rm, q.body, at, p.scale); },
                              [&](Vector3 at) { return ClaimBlocks(session, &p, at); }, &why)) { RefusePart(conn, q.seq, why); return; }
        plot->setRunFilter((int)q.belt.id, q.belt.filter);
        MsgPlotEdit out; out.session = session; out.seq = q.seq; out.op = q.op; out.body = q.body; out.plot = plot->id; out.belt = q.belt;
        SendToJoined(out);
        rm.partTokens -= 1.0;
        ++partsApplied;
    }
    // (#3405) A client's micro tool: boxes of bits in or out of the plot (mode 0 Add, 1 Remove), charged or refunded
    // through the player's micro credit ledger. Everyone gets the edit, so every client's Plot::micro matches.
    void OnMicroRequest(Scene& world, uint32_t conn, uint32_t session, Remote& rm, Planetoid& p, const MsgPartRequest& q) {
        Plot* plot = p.plots ? p.plots->byId(q.plot) : nullptr;
        if (!plot) { RefusePart(conn, q.seq, NetPartRefusal::NoPlot); return; }
        static const bool stampsLoaded = MicroStamps_Load(); (void)stampsLoaded;
        NetMicro expanded;
        if (q.micro.mode == 2) {
            if (!MicroStamp_ToBoxes(q.micro, expanded)) { RefusePart(conn, q.seq, NetPartRefusal::Kind); return; }
        } else expanded = q.micro;
        const NetMicro& m = expanded;
        if (m.mode > 1 || m.boxes.empty() || m.boxes.size() > kNetMicroBoxesMax || (m.mode == 0 && m.material >= BuildMaterialCount())) { RefusePart(conn, q.seq, NetPartRefusal::Kind); return; }
        for (const NetMicroBox& b : m.boxes) {
            Vector3 probes[9];
            plot->microBoxProbes(m, b, probes);
            if (!InBuildReach(world, rm, q.body, probes[0], p.scale)) { RefusePart(conn, q.seq, NetPartRefusal::Reach); return; }
            for (const Vector3& at : probes) if (ClaimBlocks(session, &p, at)) { RefusePart(conn, q.seq, NetPartRefusal::Claim); return; } // the centre and the corners: no box reaches into a claim
        }
        const std::string item = GetBuildMaterial(m.material).item;
        if (m.mode == 0 && !rm.creative) {
            int64_t vol = 0; // bits the boxes ask for
            for (const NetMicroBox& b : m.boxes) vol += (int64_t)b.sx * b.sy * b.sz;
            MicroLedger tmp = rm.inventory.microCredit;
            const int need = MicroLedger_Charge(tmp, m.material, vol);
            if (std::llround(rm.inventory.amount(item) * 100.0) < need) { RefusePart(conn, q.seq, NetPartRefusal::Cost); return; }
        }
        const MicroResult res = plot->microApplyNet(m);
        if (!res.ok && res.added == 0 && !res.changed) { RefusePart(conn, q.seq, NetPartRefusal::Kind); return; }
        if (m.mode == 0 && res.added == 0) { RefusePart(conn, q.seq, NetPartRefusal::Blocked); return; }
        if (m.mode == 1 && !res.changed) { RefusePart(conn, q.seq, NetPartRefusal::NoPart); return; }
        std::map<std::string, double> before;
        if (m.mode == 0 && !rm.creative) {
            before.emplace(item, rm.inventory.amount(item));
            const int centi = MicroLedger_Charge(rm.inventory.microCredit, m.material, res.added);
            rm.inventory.removeAmount(item, centi / 100.0);
        } else if (m.mode == 1 && !rm.creative) {
            for (const auto& [mat, bits] : res.removed) {
                const std::string it2 = GetBuildMaterial(mat).item;
                before.emplace(it2, rm.inventory.amount(it2));
                const int centi = MicroLedger_Refund(rm.inventory.microCredit, mat, bits);
                if (centi > 0) {
                    const double had = rm.inventory.amount(it2);
                    rm.inventory.addAmount(it2, centi / 100.0);
                    const int got = (int)std::llround((rm.inventory.amount(it2) - had) * 100.0);
                    if (got < centi) MicroLedger_PutBack(rm.inventory.microCredit, mat, centi - got); // a full inventory, or an item held in whole units: the rest waits as credit, nothing is lost
                }
            }
        }
        MsgPlotEdit out; out.session = session; out.seq = q.seq; out.op = NetPartOp::Micro; out.body = q.body; out.plot = plot->id; out.micro = m;
        SendToJoined(out);
        rm.partTokens -= 1.0;
        SendInventoryDeltas(conn, rm.inventory, before);
        ++partsApplied;
    }
    // (#3859) The keystone falls (`part`: it, as asked for or as it stood).
    void SendKeystoneDropped(uint32_t conn, uint32_t session, const MsgPartRequest& q, const Part& part) {
        MsgRiftResult res; res.code = NetRiftCode::KeystoneDropped; res.session = session; res.reqId = q.seq; res.body = q.body; res.part = ToNet(part);
        SendMsg(conn, res);
    }
    // (#6951) A removed part's own refund on the server: what does not fit drops at the part, not lost.
    static void GiveRemovedPartServer(Inventory& inv, std::map<std::string, double>& before, const std::string& body, const DVec3& at, const std::string& who, const std::string& item, int n) {
        before.emplace(item, inv.amount(item));
        const double left = inv.addAmount(item, n);
        if (left > 0.0) { InvSlot s; s.id = item; s.centi = (int64_t)(left * 100.0 + 0.5); if (Combat_DropFor(body, at, s, who)) inv.overflowed = false; } // (#6951) dropped, not lost
    }
    void OnPartRequest(Scene& world, uint32_t conn, uint32_t session, const MsgPartRequest& q) {
        Remote& rm = remotes[session];
        Planetoid* p = Planetoid::findNet(q.body);
        if (!p || p->contraption) { RefusePart(conn, q.seq, NetPartRefusal::Body); return; } // (#3839) nothing is built on or broken off a moving load
        if (rm.partTokensAt < 0.0) rm.partTokensAt = SimTime();
        rm.partTokens = std::min(kPartBurst, rm.partTokens + (SimTime() - rm.partTokensAt) * kPartRate);
        rm.partTokensAt = SimTime();
        if (rm.partTokens < 0.999) { RefusePart(conn, q.seq, NetPartRefusal::Rate); return; }
        std::map<std::string, double> before;
        if (q.op == NetPartOp::BeltAdd || q.op == NetPartOp::BeltRemove) { OnBeltRequest(world, conn, session, rm, *p, q); return; }
        if (q.op == NetPartOp::TubeFilter) { OnTubeFilterRequest(world, conn, session, rm, *p, q); return; }
        if (q.op == NetPartOp::Micro) { OnMicroRequest(world, conn, session, rm, *p, q); return; }
        if (q.op == NetPartOp::Form) { // (#1429 PR 3) the wrench on a multiblock controller: the server validates and tells everyone
            Plot* plot = p->plots ? p->plots->byId(q.plot) : nullptr;
            if (!plot) { RefusePart(conn, q.seq, NetPartRefusal::NoPlot); return; }
            if (q.partIndex >= plot->parts.size() || plot->parts[q.partIndex].type != PartType::MbController) { RefusePart(conn, q.seq, NetPartRefusal::NoPart); return; }
            const Part& ctl = plot->parts[q.partIndex];
            const Vector3 at = plot->toBody({ (ctl.origin.x + 0.5f) * kCellSize, (ctl.origin.y + 0.5f) * kCellSize, (ctl.origin.z + 0.5f) * kCellSize });
            if (!InBuildReach(world, rm, q.body, at, p->scale)) { RefusePart(conn, q.seq, NetPartRefusal::Reach); return; }
            if (ClaimBlocks(session, p, at)) { RefusePart(conn, q.seq, NetPartRefusal::Claim); return; } // (#343) as a break
            rm.partTokens -= 1.0;
            bool formed = false;
            if (q.formed) {
                const MbResult res = Multiblock_CheckController(*plot, (int)q.partIndex);
                if (!res.formed) { SendMsg(conn, MsgChat{ 0, "Can't form: " + res.problem }); return; }
                Multiblock_SetFormed(*plot, (int)q.partIndex, true);
                formed = true;
            } else Multiblock_SetFormed(*plot, (int)q.partIndex, false);
            MsgPlotEdit out; out.session = session; out.seq = q.seq; out.op = NetPartOp::Form; out.body = q.body; out.plot = plot->id; out.partIndex = q.partIndex; out.formed = formed ? 1 : 0;
            SendToJoined(out);
            return;
        }
        if (q.op == NetPartOp::Remove) {
            Plot* plot = p->plots ? p->plots->byId(q.plot) : nullptr;
            if (!plot) { RefusePart(conn, q.seq, NetPartRefusal::NoPlot); return; }
            if (q.partIndex >= plot->parts.size() || plot->parts[q.partIndex].type == PartType::Count) { RefusePart(conn, q.seq, NetPartRefusal::NoPart); return; }
            if (PartUnbreakable(plot->parts[q.partIndex])) { RefusePart(conn, q.seq, NetPartRefusal::Blocked); return; } // (#1641) a vault door, a portcullis or a lever is opened or pulled, never broken
            if (Structures_RiftStump(*p, *plot, (int)q.partIndex)) { RefusePart(conn, q.seq, NetPartRefusal::Blocked); return; } // (#3859)
            const Part removed = plot->parts[q.partIndex];
            const Vector3 at = plot->toBody({ (removed.origin.x + 0.5f) * kCellSize, (removed.origin.y + 0.5f) * kCellSize, (removed.origin.z + 0.5f) * kCellSize });
            if (!InBuildReach(world, rm, q.body, at, p->scale)) { RefusePart(conn, q.seq, NetPartRefusal::Reach); return; }
            if (ClaimBlocks(session, p, at)) { RefusePart(conn, q.seq, NetPartRefusal::Claim); return; } // (#343)
            if (const Contraption* drive = Contraption_Find(q.body, q.plot, (int)q.partIndex); drive && drive->state != kContraptionIdle) { RefusePart(conn, q.seq, NetPartRefusal::Blocked); return; } // (#3839) a drive holding a moving load, as BuildTool refuses it
            // (#343) a claim banner: only its team (or an op) may break it, and breaking it unclaims
            const uint32_t bannerClaim = ClaimBannerTier(removed.type) >= 0 ? Claims_OfBanner(p->name, plot->id, (int)q.partIndex) : 0;
            int bannerTeam = 0;
            for (const Claim& c : Claims_All()) if (c.id == bannerClaim) bannerTeam = c.team;
            if (bannerClaim && bannerTeam != TeamOfSession(session) && !IsOpSession(session)) { RefusePart(conn, q.seq, NetPartRefusal::Claim); return; }
            if (IsMachine(plot->parts[q.partIndex].type)) plot->refundTo = session; // (#854) its contents go to this player (the factory's next layout)
            if (!plot->remove((int)q.partIndex)) { RefusePart(conn, q.seq, NetPartRefusal::NoPart); return; }
            if (IsMachine(removed.type)) RemoteNoteMachineRemoved(session, (int)removed.type);
            // The refund (a meteorite breaks into ore, rolled here: the authority rolls, #316).
            std::vector<std::pair<std::string, int>> give;
            if (removed.type == PartType::Meteorite) {
                give = Events_MeteoriteLoot(); // (#4308)
            } else {
                std::string who; for (const Session& s : sessions) if (s.id == session) who = s.name;
                GiveRemovedPartServer(rm.inventory, before, p->name, DVec3(at), who, PartItem(removed), PartCostCount(removed.type)); // (#6951) own part: overflow drops at the part
                Structures_BreakLoot(*p, q.plot, (int)q.partIndex, removed, give); // (#1641 slice 2c) a dungeon urn or crate: its loot too
            }
            for (const auto& [item, n] : give) { before.emplace(item, rm.inventory.amount(item)); rm.inventory.add(item, n); }
            MsgPlotEdit out; out.session = session; out.seq = q.seq; out.op = NetPartOp::Remove; out.body = q.body; out.plot = q.plot; out.partIndex = q.partIndex;
            SendToJoined(out);
            // (#3859) a filled, unlit rift arch that lost a piece drops its keystone, back to the breaker
            if (const int key = Structures_RiftKeystoneLoose(*p, *plot); key >= 0) {
                const Part stone = plot->parts[key];
                if (plot->remove(key)) {
                    const Vector3 stoneAt = plot->toBody({ (stone.origin.x + 0.5f) * kCellSize, (stone.origin.y + 0.5f) * kCellSize, (stone.origin.z + 0.5f) * kCellSize });
                    std::string who; for (const Session& s : sessions) if (s.id == session) who = s.name;
                    GiveRemovedPartServer(rm.inventory, before, p->name, DVec3(stoneAt), who, PartItem(stone), PartCostCount(stone.type)); // (#6951) keystone overflow drops too
                    SendPartEdits(q.body, q.plot, { PartEdit{ true, key, {} } });
                    SendKeystoneDropped(conn, session, q, stone);
                }
            }
            SendUnformed(q.body, *plot); // (#1429 PR 3) a structure that lost a part
            if (bannerClaim) { Claims_Remove(bannerClaim); TellTeam(bannerTeam, TextFormat("Claim #%u is gone: its banner was broken", bannerClaim)); }
        } else {
            Part part = ToPart(q.part);
            if (IsMachine(part.type)) part.material = (uint8_t)std::clamp((int)part.material, 0, MachineTiers_MaxStep(part.type)); // (#1427 L7a) a machine's variant step
            if (part.type == PartType::DockingPort) part.material = 1; // (#1275) as BuildTool_Place: placed as an open socket
            if (IsMetalRotationType(part.type)) part.material = IsMetalPart(part) ? part.material : 0; // (#5636)
            if (q.part.type >= (uint8_t)PartType::Count || part.type == PartType::Meteorite || part.type == PartType::PressurePlate || part.type == PartType::GasVent || part.type == PartType::Lever || part.type == PartType::RuinCache || !PartMaterialInRange(part)
                || (IsMultiblockPart(part.type) && !*Multiblock_PartItem(part.type, part.material))) { // (#1429) no such casing/hatch/controller
                RefusePart(conn, q.seq, NetPartRefusal::Kind); return;
            }
            if (!PartOriginAllowed(q.plot, part)) { RefusePart(conn, q.seq, NetPartRefusal::Blocked); return; }
            Plot* plot = nullptr;
            Vector3 anchor{ q.anchor[0], q.anchor[1], q.anchor[2] };
            if (q.plot) {
                plot = p->plots ? p->plots->byId(q.plot) : nullptr;
                if (!plot) { RefusePart(conn, q.seq, NetPartRefusal::NoPlot); return; }
                if (!plot->canPlace(part)) { RefusePart(conn, q.seq, NetPartRefusal::Blocked); return; }
            }
            // Reach: the part's origin cell (in the plot, or from the new plot's anchor).
            const Vector3 cellCentre{ (part.origin.x + 0.5f) * kCellSize, (part.origin.y + 0.5f) * kCellSize, (part.origin.z + 0.5f) * kCellSize };
            const Vector3 at = plot ? plot->toBody(cellCentre) : anchor; // (a new plot: the part sits on its anchor)
            if (!InBuildReach(world, rm, q.body, at, p->scale)) { RefusePart(conn, q.seq, NetPartRefusal::Reach); return; }
            if (ClaimBlocks(session, p, at)) { RefusePart(conn, q.seq, NetPartRefusal::Claim); return; } // (#343)
            if (const std::string mix = plot ? Alchemy_PlaceRefusal(p->id, *plot, part) : std::string(); !mix.empty()) { SendMsg(conn, MsgChat{ 0, mix }); RefusePart(conn, q.seq, NetPartRefusal::Blocked); return; } // (#3682)
            const char* item = PartItem(part);
            if (part.type == PartType::Farmland) { RefusePart(conn, q.seq, NetPartRefusal::Blocked); return; } // (#1085) farmland is tilled ground now (a till edit), not a part
            const int cost = PartCostCount(part.type);
            if (!rm.creative && rm.inventory.count(item) < cost) { RefusePart(conn, q.seq, NetPartRefusal::Cost); return; } // (#823) free in creative
            if (!rm.creative && ResearchGate_On()) if (const int team = TeamOfSession(session); team && !ResearchGate_PartAllowed(Research_Team(team), part.type)) { // (#1271 L6b) the team's research
                if (const uint32_t c = ConnOf(session)) SendMsg(c, MsgChat{ 0, "Your team hasn't researched that machine yet (Research tab)" });
                RefusePart(conn, q.seq, NetPartRefusal::Kind); return;
            }
            if (!rm.creative && Magic_Enabled()) if (const int team = TeamOfSession(session); team && !Tome_MachineAllowed(Tome_Team(team), item)) { // (#1348) the team's tome
                if (const uint32_t c = ConnOf(session)) SendMsg(c, MsgChat{ 0, "Your team hasn't written that machine's page in the Tome yet" });
                RefusePart(conn, q.seq, NetPartRefusal::Kind); return;
            }
            if (plot && Structures_RiftKeystoneEarly(*p, *plot, part)) { // (#3859) not placed, not charged
                rm.partTokens -= 1.0;
                SendKeystoneDropped(conn, session, q, part);
                return;
            }
            uint32_t bannerClaim = 0; // (#343) a claim banner claims the land around it for the placer's team (or is refused: budget, overlap)
            if (const int tier = ClaimBannerTier(part.type); tier >= 0) {
                const int team = TeamOfSession(session);
                std::string why;
                bannerClaim = Claims_Make(team, Claims_Budget(TeamQuests_BodiesReached(team)), p->name, at, kClaimBannerAcross[tier] * 0.5f, (int64_t)time(nullptr), why);
                if (!bannerClaim) { if (const uint32_t c = ConnOf(session)) SendMsg(c, MsgChat{ 0, why }); RefusePart(conn, q.seq, NetPartRefusal::Claim); return; }
            }
            if (!plot) { // a new plot, made here first (the clients make the same one from the same id and anchor)
                if (!p->plots) p->plots = std::make_unique<PlotSet>();
                plot = p->plots->found(anchor, Vector3{ q.facing[0], q.facing[1], q.facing[2] }); // (#5128) range-checked by NetRead
                MsgPlotEdit made; made.session = session; made.seq = q.seq; made.op = NetPartOp::NewPlot; made.body = q.body; made.plot = plot->id;
                made.anchor[0] = anchor.x; made.anchor[1] = anchor.y; made.anchor[2] = anchor.z;
                std::copy(std::begin(q.facing), std::end(q.facing), made.facing);
                SendToJoined(made);
            }
            before.emplace(item, rm.inventory.amount(item));
            if (!rm.creative) rm.inventory.remove(item, cost);
            { std::string placer; for (const Session& s : sessions) if (s.id == session) placer = s.uuid; // (#3361) empty if not found: never another player's
              BuildTool_ApplyPart(*p, *plot, part, placer); }
            if (IsMachine(part.type)) RemoteMachinePlace(session, (int)part.type);
            if (bannerClaim) {
                Claims_SetBanner(bannerClaim, plot->id, plot->partAt(part.origin));
                PlotSet::MarkFounded(*plot); // (#5422) as BuildTool_Place
                const int team = TeamOfSession(session);
                for (const Session& s : sessions) if (s.id == session) TellTeam(team, TextFormat("%s raised a claim banner: claim #%u, %.0f m across", s.name.c_str(), bannerClaim, kClaimBannerAcross[ClaimBannerTier(part.type)]));
            }
            if (IsMachine(part.type) || IsRocketPart(part.type) || IsRotationPart(part.type)) TeamEvent(session, "placed", PartCostItem(part.type)); // (#338) "place" tasks
            if ((IsMachine(part.type) && part.material > 0) || IsMetalPart(part)) TeamEvent(session, "placed", item); // (#5163) a variant counts as its base and as itself, as BuildTool_Place
            MsgPlotEdit out; out.session = session; out.seq = q.seq; out.op = NetPartOp::Place; out.body = q.body; out.plot = plot->id; out.part = q.part; out.part.material = part.material;
            SendToJoined(out);
            SendUnformed(q.body, *plot); // (#1429 PR 3) a part in a structure's air cell, or one in the way
            // (#3859) the last piece of a rift arch repairs it: the placer's relics, once
            for (const InvSlot& s : rm.inventory.grid()) if (!s.empty()) before.emplace(s.id, rm.inventory.amount(s.id));
            int end = -1;
            if (Structures_RiftAfterPlace(*p, *plot, rm.inventory, &end) == RiftRepairResult::Repaired) {
                MsgRiftResult res; res.code = NetRiftCode::Repaired; res.session = session; res.reqId = q.seq; res.body = q.body;
                const MsgPlayerState ps = StateOf(world, session, rm);
                res.end = (uint8_t)end;
                SendRiftChanges(world); // the state first
                SendMsg(conn, res);
                TellRiftNear(world, conn, res, ps.local);
            }
        }
        rm.partTokens -= 1.0;
        SendInventoryDeltas(conn, rm.inventory, before);
        ++partsApplied;
    }

    // ---- Join-in-progress sync (#776) ----
    // At a join: every body's edited regions (encoded now from the immutable delta snapshot: later edits reach the
    // client as live messages after this) and its plots, hashed, in an index the client answers with what it lacks.
    // Those then stream nearest the player first, a byte budget a frame (RAYLIBGAME_SYNC_KBPS, default 1024 kB/s).
    struct SyncItem { NetSyncEntry e; std::vector<uint8_t> bytes; bool packed = false; double dist = 0.0; }; // bytes: plain, then DEFLATEd when its turn comes
    struct SyncJob {
        uint32_t snapshot = 0, session = 0;
        std::vector<SyncItem> items;
        bool wantIn = false;
        std::vector<uint32_t> order; size_t cur = 0; uint32_t offset = 0; // what to send, the one being sent, how far
        uint64_t sent = 0; double started = 0.0, budget = 0.0, lastAt = 0.0;
        int wanted = 0;
        double statusAt = 0.0; // (#1836) when its transport queue was last printed
        std::future<std::vector<SyncItem>> regions; // the worker encoding and hashing the regions
        bool indexed = false;
        uint64_t fingerprint = 0; // of the snapshot sent (SendIndex), not of the live world
    };
    std::unordered_map<uint32_t, SyncJob> syncs;   // by connection
    constexpr uint32_t kSyncMaxPending = 1u << 20; // bytes in flight on a connection before the sync waits
    // ---- The erosion bake for a joining client (#998) ----
    // A client without this world's bake makes it itself: ~80 s on a desktop, 336 s on a laptop. The server's cache file
    // (ErosionCachePath, ~40 MB, deflated already) goes instead when the client asks (its cache holds another hash), in
    // pieces at RAYLIBGAME_BAKE_KBPS (default 8 MB/s; the link's queue limits it too), beside the join sync.
    struct BakeFile { uint64_t hash = 0; std::vector<uint8_t> bytes; };
    std::shared_ptr<const BakeFile> bakeFile; // read at the first ask, kept for the next joins
    struct BakeJob { std::shared_ptr<const BakeFile> file; uint64_t offset = 0; double budget = 0.0, lastAt = 0.0, started = 0.0; };
    std::unordered_map<uint32_t, BakeJob> bakes; // by connection
    int bakesSent = 0;
    double BakeRate() { // bytes a second
        static double rate = [] { const char* s = getenv("RAYLIBGAME_BAKE_KBPS"); const double k = s ? atof(s) : 8192.0; return std::max(16.0, k) * 1024.0; }();
        return rate;
    }
    // The bake this world was generated with, when its cache file holds it (the file header's hash = the one in memory).
    bool BakeOffer(const Scene& world, uint64_t& hash, uint64_t& bytes) {
        hash = 0; bytes = 0;
        uint64_t mem = 0, file = 0;
        for (const auto& obj : world.objects) { // (one body has a bake: the cache path is the world's)
            const auto* p = dynamic_cast<const Planetoid*>(obj.get());
            const auto* pf = p ? dynamic_cast<const PlanetField*>(p->field.get()) : nullptr;
            if (pf && pf->erosionHash() != 0) { mem = pf->erosionHash(); break; }
        }
        const std::string path = ErosionCachePath();
        if (mem == 0 || !PlanetErosion::PeekHash(path, file) || file != mem) return false;
        std::error_code ec;
        const uintmax_t n = std::filesystem::file_size(path, ec);
        if (ec || n < 44 || n > kBakeMaxBytes) return false;
        hash = mem; bytes = n;
        return true;
    }
    void OnBakeWant(const Scene& world, uint32_t conn, uint64_t want) {
        if (!bakeFile || bakeFile->hash != want) {
            bakeFile.reset();
            uint64_t hash = 0, bytes = 0;
            if (BakeOffer(world, hash, bytes) && hash == want) {
                auto f = std::make_shared<BakeFile>();
                f->hash = hash;
                f->bytes.resize((size_t)bytes);
                FILE* in = fopen(ErosionCachePath().c_str(), "rb");
                const bool read = in && fread(f->bytes.data(), 1, f->bytes.size(), in) == f->bytes.size();
                if (in) fclose(in);
                uint64_t inFile = 0;
                if (read) memcpy(&inFile, f->bytes.data() + 36, sizeof(inFile)); // (the header's hash: the file may have changed since the peek)
                if (read && inFile == want) bakeFile = f;
            }
        }
        if (!bakeFile) {
            HostLog("connection %u asked for erosion bake %016llx: not this server's (or its cache file is gone)", conn, (unsigned long long)want);
            SendMsg(conn, MsgBakeData{ want, 0, 0, {} }); // (the client bakes it itself)
            return;
        }
        BakeJob& job = bakes[conn];
        job = BakeJob{};
        job.file = bakeFile; job.lastAt = job.started = GetTime();
        HostLog("connection %u: sending the erosion bake, %.1f MB", conn, bakeFile->bytes.size() / 1048576.0);
    }
    void StepBakes() {
        for (auto it = bakes.begin(); it != bakes.end();) {
            BakeJob& job = it->second;
            const double now = GetTime();
            if (Net_PendingBytes(it->first) > kSyncMaxPending) { job.lastAt = now; ++it; continue; } // the link is behind: wait
            job.budget = std::min(job.budget + (now - job.lastAt) * BakeRate(), BakeRate() * 0.25);
            job.lastAt = now;
            const std::vector<uint8_t>& b = job.file->bytes;
            while (job.offset < b.size() && job.budget > 0.0) {
                const size_t n = std::min<size_t>(kBakePiece, b.size() - job.offset);
                MsgBakeData d; d.hash = job.file->hash; d.offset = job.offset; d.total = b.size();
                d.bytes.assign(b.begin() + job.offset, b.begin() + job.offset + n);
                SendMsg(it->first, d);
                job.offset += n; job.budget -= (double)n;
            }
            if (job.offset >= b.size()) {
                HostLog("connection %u: erosion bake sent, %.1f MB in %.1f s", it->first, b.size() / 1048576.0, now - job.started);
                ++bakesSent;
                it = bakes.erase(it);
            } else ++it;
        }
    }

    // ---- Contraptions (#3839): the host moves them; joined clients are sent each lift, progress and landing. ----
    constexpr long long kContraptionEvery = 3, kContraptionRefresh = 15; // sim ticks: at most 20 Hz a body, 4 Hz at a steady rate
    struct ContraptionSent { int progress = -1, rate = 0; long long at = 0; };
    std::map<uint64_t, ContraptionSent> contraptionSent; // by the moving body's netId
    MsgContraption ContraptionMsg(const Contraption& c, bool landed, bool full) {
        MsgContraption m;
        m.landed = landed ? 1 : 0; m.body = c.netId; m.plot = c.plotId; m.anchor = (uint32_t)c.anchor;
        m.axis = (uint8_t)c.axis; m.forward = c.dir > 0 ? 1 : 0; m.state = (uint8_t)c.state;
        m.progress = (uint32_t)c.progress; m.from = (uint32_t)c.from; m.rate = c.rate; m.vehicle = c.vehicleNetId;
        if (full)
            if (const Planetoid* v = Planetoid::findNet(c.vehicleNetId); v && v->plots) {
                m.parts.assign(c.parts.begin(), c.parts.end());
                m.blob = Plots_Blob(*v->plots, v->netId);
            }
        return m;
    }
    void SendContraptions() {
        for (const Contraption& c : Contraption_All()) {
            if (c.state == kContraptionIdle) continue;
            ContraptionSent& s = contraptionSent[c.vehicleNetId];
            const long long since = SimTick() - s.at;
            if (since < kContraptionEvery || (s.rate == c.rate && (since < kContraptionRefresh || s.progress == c.progress))) continue;
            s = { c.progress, c.rate, SimTick() };
            SendToJoined(ContraptionMsg(c, false, false));
        }
    }
    // (#3839) Why a drive will not lift, to the joined players on its body within 150 m of it (the host toasts its own).
    void SendContraptionRefusal(const Contraption& c, const char* why) {
        constexpr float kRange = 150.0f;
        const Planetoid* b = Planetoid::findNet(c.netId);
        const Plot* plot = b && b->plots ? b->plots->byId(c.plotId) : nullptr;
        if (!plot || c.anchor < 0 || c.anchor >= (int)plot->parts.size()) return;
        const Int3 o = plot->parts[c.anchor].origin;
        const Vector3 drive = plot->toBody({ (o.x + 0.5f) * kCellSize, (o.y + 0.5f) * kCellSize, (o.z + 0.5f) * kCellSize });
        for (const auto& [conn, p] : peers) {
            if (!p.joined) continue;
            auto rit = remotes.find(p.session);
            uint64_t on = 0; Vector3 feet{}; double scale = 1.0;
            if (rit == remotes.end() || !RemoteLocal(rit->second, on, feet, scale) || on != c.netId || Vector3Distance(feet, drive) * (float)scale > kRange) continue;
            SendMsg(conn, MsgChat{ 0, why });
        }
    }
    // (#3839) A joined player's E on a drive: engage or release it, under the reach and claim rules of a machine.
    void OnDriveAction(uint32_t conn, uint32_t session, Remote& rm, Planetoid& b, Plot& plot, int part) {
        auto say = [&](const std::string& text) { SendMsg(conn, MsgChat{ 0, text }); };
        auto at = [&](const Int3& q) { return plot.toBody({ (q.x + 0.5f) * kCellSize, (q.y + 0.5f) * kCellSize, (q.z + 0.5f) * kCellSize }); };
        const Vector3 drive = at(plot.parts[part].origin);
        if (ClaimBlocks(session, &b, drive)) { say(ClaimRefusal(&b, drive)); return; }
        if (Vector3Distance(drive, ReachFeet(rm.player, &b)) > kMachineReach) { say("That is out of reach"); return; }
        if (const Contraption* reg = Contraption_Find(b.netId, plot.id, part)) {
            Contraption c = *reg;
            say(Contraption_Disassemble(plot, c) ? "Released" : "The drive is holding a moving load or is extended");
            return;
        }
        if (b.vehicle || b.ringRock >= 0) { say("The ground here is too loose for a drive"); return; }
        std::vector<int> load;
        const char* why = nullptr;
        if (Contraption_BodyParts(plot, b.netId, part, 0, load, &why))
            for (int i : load)
                if (ClaimBlocks(session, &b, at(plot.parts[i].origin), false)) { say("Part of it stands on another team's claim"); return; }
        Contraption c;
        say(Contraption_Assemble(plot, b.netId, part, c, &why, TeamOfSession(session)) ? "Drive engaged: power moves the load" : (why ? why : "Nothing to move"));
    }

    void ForgetSync(uint32_t conn) { syncs.erase(conn); bakes.erase(conn); }
    uint32_t nextSnapshot = 1;
    int syncsDone = 0;
    uint64_t syncBytesSent = 0;

    double SyncRate() { // bytes a second
        static double rate = [] { const char* s = getenv("RAYLIBGAME_SYNC_KBPS"); const double k = s ? atof(s) : 1024.0; return std::max(16.0, k) * 1024.0; }();
        return rate;
    }
    // The hash and size are of an entry as stored (a client compares its own). The bytes go DEFLATE-compressed (RGN5's
    // run-length chunks shrink ~4x more), each when its turn comes: compressing them all at the join held the server's
    // frame ~0.9 s (3000 strokes). Encoding and hashing the regions for the index runs on a worker (it held the frame
    // ~130 ms): the delta snapshots are immutable, so the thread reads them safely while play goes on.
    SyncItem MakeItem(NetSyncKind kind, uint64_t body, uint64_t key, std::vector<uint8_t>&& plain) {
        SyncItem it; it.e.kind = kind; it.e.body = body; it.e.key = key;
        it.e.hash = Region_Hash(plain); it.e.size = (uint32_t)plain.size();
        it.bytes = std::move(plain);
        return it;
    }
    void StartSync(Scene& world, uint32_t conn, uint32_t session, bool terrainOnly) {
        SyncJob job;
        job.snapshot = nextSnapshot++; job.session = session; job.started = job.lastAt = GetTime();
        std::vector<std::pair<uint64_t, std::shared_ptr<const TerrainDeltas>>> snaps;
        for (auto& o : world.objects) {
            Planetoid* p = dynamic_cast<Planetoid*>(o.get());
            if (!p || !p->netId) continue;
            if (!terrainOnly && p->plots && !p->plots->plots.empty() && !p->contraption) job.items.push_back(MakeItem(NetSyncKind::Plots, p->netId, 0, Plots_Blob(*p->plots, p->netId))); // (small: here)
            if (p->edits && !p->edits->empty()) snaps.push_back({ p->netId, p->edits }); // immutable: later edits make a new one
        }
        job.regions = std::async(std::launch::async, [snaps]() {
            std::vector<SyncItem> out;
            for (const auto& [body, snap] : snaps)
                for (TerrainDeltas::Key k : Regions_List(*snap)) out.push_back(MakeItem(NetSyncKind::Region, body, k, Region_Encode(*snap, k)));
            return out;
        });
        syncs[conn] = std::move(job);
        // (#3839) lifted bodies go behind the snapshot (their parts are not on the plots in it); the client holds them until it is in
        if (!terrainOnly)
            for (const Contraption& c : Contraption_All())
                if (c.state != kContraptionIdle) SendMsg(conn, ContraptionMsg(c, false, true));
    }
    // The worker's regions are in: the index goes out, in pages.
    void SendIndex(uint32_t conn, SyncJob& job) {
        std::vector<SyncItem> regions = job.regions.get();
        for (SyncItem& r : regions) job.items.push_back(std::move(r));
        std::vector<NetSyncEntry> entries;
        entries.reserve(job.items.size());
        for (const SyncItem& s : job.items) entries.push_back(s.e);
        job.fingerprint = NetSync_TerrainFingerprintOf(entries);
        job.indexed = true;
        const size_t n = job.items.size();
        size_t raw = 0;
        for (const SyncItem& s : job.items) raw += s.bytes.size();
        const uint16_t pages = (uint16_t)std::max<size_t>(1, (n + kSyncIndexPage - 1) / kSyncIndexPage);
        for (uint16_t pg = 0; pg < pages; ++pg) {
            MsgSyncIndex x; x.snapshot = job.snapshot; x.page = pg; x.pages = pages; x.total = (uint32_t)n;
            for (size_t i = (size_t)pg * kSyncIndexPage; i < n && i < (size_t)(pg + 1) * kSyncIndexPage; ++i) x.entries.push_back(job.items[i].e);
            SendMsg(conn, x);
        }
        static std::vector<NetSyncEntry> prevEntries;
        static bool havePrev = false;
        if (havePrev) {
            size_t changedRegions = 0, plots = 0;
            for (const NetSyncEntry& e : entries) {
                if (e.kind == NetSyncKind::Plots) { ++plots; continue; }
                bool same = false;
                for (const NetSyncEntry& p : prevEntries)
                    if (p.kind == NetSyncKind::Region && p.body == e.body && p.key == e.key && p.hash == e.hash) { same = true; break; }
                if (!same) ++changedRegions;
            }
            HostLog("join sync %u: changed since previous snapshot: %zu regions, %zu plots entries", job.snapshot, changedRegions, plots);
        } else {
            HostLog("join sync %u: no previous snapshot", job.snapshot);
        }
        prevEntries = entries;
        havePrev = true;
        HostLog("join sync %u for session %u: %zu entries, %.1f MB as stored, indexed in %.0f ms (on a worker)", job.snapshot, job.session, n, raw / 1048576.0, (GetTime() - job.started) * 1000.0);
    }
    void OnSyncWant(Scene& world, uint32_t conn, const MsgSyncWant& w) {
        auto it = syncs.find(conn);
        if (it == syncs.end() || it->second.wantIn || w.snapshot != it->second.snapshot || w.total != it->second.items.size()) return;
        SyncJob& job = it->second;
        job.wantIn = true;
        // Nearest the player first (plots before regions: small, and what players care about most).
        Remote& rm = remotes[job.session];
        Player::NetState ns;
        const bool have = rm.player.netState(world, ns);
        const double side = kRegionChunks * kDeltaChunk * kVoxelSize;
        for (uint32_t i = 0; i < job.items.size(); ++i) {
            if (!(w.bits[i / 8] & (1u << (i % 8)))) continue;
            SyncItem& s = job.items[i];
            if (s.e.kind == NetSyncKind::Plots) s.dist = -1.0;
            else {
                int rx, ry, rz;
                TerrainDeltas::Unpack(s.e.key, rx, ry, rz);
                const DVec3 c{ (rx + 0.5) * side, (ry + 0.5) * side, (rz + 0.5) * side };
                s.dist = have && ns.body == s.e.body ? (c - ns.local).length() : 1e12;
            }
            job.order.push_back(i);
        }
        std::stable_sort(job.order.begin(), job.order.end(), [&](uint32_t a, uint32_t b) { return job.items[a].dist < job.items[b].dist; });
        job.wanted = (int)job.order.size();
        job.lastAt = GetTime();
        // Entries not wanted: free them now.
        std::vector<bool> keep(job.items.size(), false);
        for (uint32_t i : job.order) keep[i] = true;
        for (size_t i = 0; i < job.items.size(); ++i) if (!keep[i]) { job.items[i].bytes.clear(); job.items[i].bytes.shrink_to_fit(); }
    }
    void StepSyncs(Scene& world) {
        for (auto it = syncs.begin(); it != syncs.end();) {
            SyncJob& job = it->second;
            if (!job.indexed) { // the worker still encoding? (else: the index goes out now)
                if (job.regions.wait_for(std::chrono::seconds(0)) == std::future_status::ready) SendIndex(it->first, job);
                ++it; continue;
            }
            if (!job.wantIn) { ++it; continue; }
            if (GetTime() - job.statusAt >= 1.0) { // (#1836, #1421) the joining link's transport queue, once a second, to see a join stall
                job.statusAt = GetTime();
                NetQueueStatus q;
                if (Net_QueueStatus(it->first, q))
                    HostLog("join sync %u: %zu of %zu entries, %.2f MB sent; queue %d B reliable, %d B unreliable, %d B unacked, ping %d ms; %d refused sends",
                           job.snapshot, job.cur, job.order.size(), job.sent / 1048576.0, q.pendingReliable, q.pendingUnreliable, q.sentUnacked, q.pingMs, Net_SendFailures());
            }
            if (Net_PendingBytes(it->first) > kSyncMaxPending) { job.lastAt = GetTime(); ++it; continue; } // the link is behind: wait
            const double now = GetTime();
            job.budget = std::min(job.budget + (now - job.lastAt) * SyncRate(), SyncRate() * 0.25); // (a quarter second's worth at most)
            job.lastAt = now;
            while (job.cur < job.order.size() && job.budget > 0.0) {
                SyncItem& s = job.items[job.order[job.cur]];
                if (!s.packed) { // its turn: compress it now (a few ms for a busy region)
                    int z = 0;
                    unsigned char* c = s.bytes.empty() ? nullptr : CompressSafe(s.bytes.data(), (int)s.bytes.size(), &z);
                    if (c) { s.bytes.assign(c, c + z); MemFree(c); }
                    s.packed = true;
                }
                const uint32_t n = (uint32_t)std::min<size_t>(kSyncPiece, s.bytes.size() - job.offset);
                MsgSyncData d; d.snapshot = job.snapshot; d.entry = job.order[job.cur]; d.offset = job.offset; d.size = (uint32_t)s.bytes.size();
                d.bytes.assign(s.bytes.begin() + job.offset, s.bytes.begin() + job.offset + n);
                SendMsg(it->first, d);
                job.offset += n; job.sent += n; job.budget -= n; syncBytesSent += n;
                if (job.offset >= s.bytes.size()) { s.bytes.clear(); s.bytes.shrink_to_fit(); ++job.cur; job.offset = 0; }
            }
            if (job.cur >= job.order.size()) {
                SendMsg(it->first, MsgSyncDone{ job.snapshot, (uint32_t)job.wanted, job.sent });
                for (const MsgLeyGrid& m : LeyGrid_SnapshotMessages()) SendMsg(it->first, m); // (#6727) after sync: the joiner gets the current grid, changed or not
                HostLog("join sync %u done: %d of %zu entries wanted, %.2f MB in %.2f s, terrain fingerprint %016llx", job.snapshot, job.wanted, job.items.size(), job.sent / 1048576.0, GetTime() - job.started, (unsigned long long)job.fingerprint);
                ++syncsDone;
                it = syncs.erase(it);
            } else ++it;
        }
    }

    // (#349) the guard's verdicts: a kick (with why, in the log and the audit hook), and violations found after reading.
    int guardDropped = 0, guardKicks = 0;
    void GuardKick(uint32_t conn, const std::string& why) {
        auto it = peers.find(conn);
        std::string name; if (it != peers.end()) for (const Session& s : sessions) if (s.id == it->second.session) name = s.name;
        HostLog("kicked connection %u (%s) for flooding: %s", conn, name.empty() ? "not joined" : name.c_str(), why.c_str());
        if (eventHook) eventHook("kicked", it != peers.end() ? it->second.session : 0, (name.empty() ? std::string("connection") : name) + " (flooding: " + why + ")");
        if (it != peers.end() && it->second.joined) SendMsg(conn, MsgChat{ 0, "You were kicked: too many invalid messages" });
        ++guardKicks;
        Drop(conn, NetBye::Kicked);
    }
    void GuardViolation(uint32_t conn, const char* why, double arrived) {
        auto it = peers.find(conn);
        if (it == peers.end()) return;
        ++guardDropped;
        if (NetGuard_Violation(it->second.guard, arrived) == GuardVerdict::Kick) GuardKick(conn, why);
    }
    // (#349, #1868) A new connection's admission: 0 admit, 1 too many from its address, 2 too many not joined yet. Loopback
    // (the host's machine, the tests) is exempt.
    int AdmitVerdict(bool loopback, int sameAddress, int pending) {
        if (loopback) return 0;
        if (sameAddress >= kMaxPerAddress) return 1;
        return pending >= kMaxPending ? 2 : 0;
    }
    // Admit a new connection as a peer (its Hello clock starts now), or refuse it. Called when it connects (#1868) and, for a
    // connection the transport didn't report, at its first message.
    bool AdmitPeer(uint32_t conn) {
        const std::string host = AddressHost(Net_RemoteAddress(conn));
        const bool loop = Loopback(host);
        int same = 0, pending = 0;
        if (!loop)
            for (const auto& [c, p] : peers) {
                const std::string h = AddressHost(Net_RemoteAddress(c));
                if (h == host) ++same;
                if (!p.joined && !Loopback(h)) ++pending;
            }
        if (const int v = AdmitVerdict(loop, same, pending)) {
            const char* why = v == 1 ? "too many connections from your address" : "too many players connecting at once: try again shortly";
            HostLog("refused connection %u from %s: %s (%d from that address, %d not joined)", conn, host.c_str(), why, same, pending);
            if (eventHook) eventHook("refused", 0, "connection from " + host + (v == 1 ? " (too many from one address)" : " (too many connecting)"));
            Refuse(conn, NetReject::Full, why);
            ++pendingRefused;
            return false;
        }
        Peer& p = peers[conn];
        p.firstHeard = p.lastHeard = GetTime();
        HostLog("connection %u from %s", conn, host.empty() ? "?" : host.c_str());
        return true;
    }
    // `receivedAt`: GetTime() when Net_Receive took the batch (#5403: less m.age, when the message arrived).
    void OnMessage(Scene& world, const NetMessage& m, double receivedAt) {
        const double arrived = receivedAt - m.age;
        if (!peers.count(m.conn) && !Net_IsConnected(m.conn)) return; // (#349: the rest of a batch from a connection just kicked)
        auto it = peers.find(m.conn);
        if (it == peers.end()) { // first word on a connection not admitted yet
            if (!AdmitPeer(m.conn)) return;
            it = peers.find(m.conn);
        }
        it->second.lastHeard = GetTime();
        if (NetPeek(m.data) == NetMsg::Input) it->second.inGame = true; // (#1033)
        { // (#349) size, kind, form and rate first: a bad message is dropped; a client that keeps sending them is kicked
            std::string why;
            // (#5443) A glyph cast past its own bounds is answered below, not counted towards a kick.
            const bool wellFormed = NetPeek(m.data) == NetMsg::GlyphCast || NetWellFormed(m.data);
            const GuardVerdict v = NetGuard_Admit(it->second.guard, NetPeek(m.data), m.data.size(), wellFormed, arrived, why);
            if (v != GuardVerdict::Accept) {
                // (#1107) the first drops are logged: a player's request lost here was silent ("can't interact")
                if (guardDropped < 20) printf("host: dropped a %s from session %u (%zu bytes): %s\n", NetMsgName(NetPeek(m.data)), it->second.session, m.data.size(), why.c_str());
                ++guardDropped;
                if (v == GuardVerdict::Kick) GuardKick(m.conn, why);
                return;
            }
        }
        NetReader r(m.data.data() + (m.data.empty() ? 0 : 1), m.data.empty() ? 0 : m.data.size() - 1);
        switch (NetPeek(m.data)) {
            case NetMsg::Hello: {
                MsgHello h;
                if (it->second.joined) return; // already in
                if (!NetRead(r, h)) { Refuse(m.conn, NetReject::Malformed, ""); return; }
                OnHello(world, m.conn, h);
                return;
            }
            case NetMsg::BakeWant: { // (#998)
                MsgBakeWant b;
                if (!it->second.joined || !NetRead(r, b)) return;
                OnBakeWant(world, m.conn, b.hash);
                return;
            }
            case NetMsg::Ping: {
                MsgPing p;
                if (!it->second.joined || !NetRead(r, p)) return;
                SendMsg(m.conn, MsgPong{ p.seq, p.clientTime, (uint32_t)SimTick(), WorldTime() }); // #339: and follows it
                return;
            }
            case NetMsg::Input: {
                MsgInputs in;
                if (!it->second.joined || !NetRead(r, in)) return;
                OnSnapshotAck(m.conn, in.ackSnap, in.ackMask); // (#769)
                Remote& rm = remotes[it->second.session];
                if (in.steps[0].tick > rm.lastQueued) { rm.action = in.action; rm.actionPhase = in.actionPhase; } // (not an old packet)
                // (#349) only real actions, a unit view direction (else the last one): nothing a client sends turns into NaNs
                // or a key the game doesn't have; a jump of the tick counter far ahead (to freeze its own later inputs, or a
                // bug) is refused.
                constexpr uint64_t kActMask = ((int)Act::Count < 64 ? (1ull << (int)Act::Count) - 1 : ~0ull);
                if (in.steps[0].tick > rm.lastQueued + 3600) { GuardViolation(m.conn, "input tick jumped ahead", arrived); return; }
                for (auto s = in.steps.rbegin(); s != in.steps.rend(); ++s) // oldest first; the ones already here are repeats
                    if (s->tick > rm.lastQueued) {
                        MsgInput q = *s;
                        q.held &= kActMask; q.pressed &= kActMask;
                        const float len = sqrtf(q.fx * q.fx + q.fy * q.fy + q.fz * q.fz);
                        if (!(len > 0.5f && len < 1.5f)) { q.fx = rm.forwardLocal.x; q.fy = rm.forwardLocal.y; q.fz = rm.forwardLocal.z; }
                        else { q.fx /= len; q.fy /= len; q.fz /= len; }
                        rm.inputs.push_back(q); rm.lastQueued = q.tick;
                    }
                return;
            }
            case NetMsg::UseItem: { // (#337) eat or use an item: from the player's inventory as the server keeps it, into its vitals
                MsgUseItem u;
                if (!it->second.joined || !NetRead(r, u)) return;
                auto rit = remotes.find(it->second.session);
                if (rit == remotes.end() || rit->second.survival.dead) return;
                std::map<std::string, double> before{ { u.item, rit->second.inventory.amount(u.item) } };
                if (Potion_IsPotion(u.item)) { // (#5327) its timers, vitals and burden are the server's
                    Remote& rm = rit->second;
                    before["phial"] = rm.inventory.amount("phial");
                    std::string why;
                    if (Potion_DrinkFrom(u.item, rm.inventory, rm.potions, rm.magic, rm.survival, Potion_DayOn(rm.player.nearest), why)) {
                        SendInventoryDeltas(m.conn, rm.inventory, before);
                        rm.magicSentAt = -1e9; ++itemsUsed;
                    }
                    SendMsg(m.conn, MsgChat{ 0, why });
                    return;
                }
                if (MagicDiscovery_IsPage(u.item)) { // (#5327) reading First Sight: sight, the found flag and the page are the server's
                    if (MagicDiscovery_ReadPageFrom(rit->second.inventory, rit->second.magic)) {
                        SendInventoryDeltas(m.conn, rit->second.inventory, before);
                        if (const int team = TeamOfSession(it->second.session)) {
                            if (Tome_Pages().empty()) Tome_Load();
                            Tome_Team(team).Grant("first_sight");
                            SendChangedTomePages();
                        }
                        TeamEvent(it->second.session, "count", "arcane_read");
                        rit->second.magicSentAt = -1e9; ++itemsUsed;
                        SendMsg(m.conn, MsgChat{ 0, "First Sight. The world is threaded with faint currents: tap Y to see them, hold Y on something to study it." });
                    }
                    else SendMsg(m.conn, MsgChat{ 0, rit->second.magic.sight ? "You know this page by heart: your sight is open to you (tap Y)." : "Can't use " + u.item + " now" });
                    return;
                }
                if (const std::string node = ResearchNote_NodeFor(u.item); !node.empty()) { // (#1614) their team's research
                    const int team = TeamOfSession(it->second.session);
                    const bool held = rit->second.inventory.count(u.item) > 0;
                    const int take = team ? Survival_ReadNoteFor(u.item, rit->second.inventory, Research_Team(team)) : 0;
                    if (take > 0) {
                        SendInventoryDeltas(m.conn, rit->second.inventory, before);
                        teamStoreNow.insert(team);
                        SendMsg(m.conn, MsgChat{ 0, "Your notes on " + Research_Find(node)->name + ": " + std::to_string(take) + " research unit" + (take == 1 ? "" : "s") });
                    }
                    else SendMsg(m.conn, MsgChat{ 0, team && held ? "This note teaches no more: your team has all it can from it" : "Can't use " + u.item + " now" });
                }
                else if (Survival_UseItemFor(u.item, rit->second.survival, rit->second.inventory, rit->second.suitStats, false, StatsOf(rit->second)("food_value"))) {
                    SendInventoryDeltas(m.conn, rit->second.inventory, before);
                    if (Survival_FoodValue(u.item) > 0.0f) { TeamEvent(it->second.session, "count", "eat"); RemoteXp(it->second.session, "eat"); } // (#338) "do eat" tasks
                }
                else SendMsg(m.conn, MsgChat{ 0, "Can't use " + u.item + " now" });
                ++itemsUsed;
                return;
            }
            case NetMsg::RiftRequest: { // (#3859)
                MsgRiftRequest q;
                if (!it->second.joined || !NetRead(r, q) || !hostWorld) return;
                OnRift(*hostWorld, m.conn, it->second.session, q);
                return;
            }
            case NetMsg::RitualRequest: { // (#5443) start a ritual at the circle or shrine the player stands at
                MsgRitualRequest q;
                if (!it->second.joined || !NetRead(r, q) || !hostWorld) return;
                auto rit = remotes.find(it->second.session);
                if (rit == remotes.end()) return;
                const RitualDef* def = Ritual_Find(q.id);
                std::map<std::string, double> before;
                if (def) for (const auto& kv : def->reagents) before[kv.first] = rit->second.inventory.amount(kv.first);
                std::string why;
                const bool done = Host_Ritual(it->second.session, rit->second, q.id, why);
                if (done) SendInventoryDeltas(m.conn, rit->second.inventory, before);
                const std::string name = def ? def->name : q.id;
                SendMsg(m.conn, MsgRitualResult{ done, q.id, done ? name + " complete" : why == "backlash" ? std::string("The ritual's strain breaks over you") : name + ": " + why });
                return;
            }
            case NetMsg::GlyphCast: { // (#5443) a drawn or picked glyph; handled at once, so one at a time
                if (!it->second.joined || !hostWorld) return;
                auto rit = remotes.find(it->second.session);
                if (rit == remotes.end()) return;
                MsgGlyphCast q;
                if (!NetRead(r, q)) {
                    if (!rit->second.badGlyphLogged) printf("host: refused a bad glyph cast from session %u (%zu bytes)\n", it->second.session, m.data.size());
                    rit->second.badGlyphLogged = true;
                    SendMsg(m.conn, MsgRitualResult{ false, "", "Glyph: that drawing cannot be read", true });
                    return;
                }
                const RitualDef* def = nullptr;
                std::map<std::string, double> before;
                std::string text;
                const bool done = Host_Glyph(*hostWorld, it->second.session, rit->second, q, def, before, text);
                if (done) SendInventoryDeltas(m.conn, rit->second.inventory, before);
                SendMsg(m.conn, MsgRitualResult{ done, def ? def->id : std::string(), text, true });
                return;
            }
            case NetMsg::Recruit: { // (#5576) E at a waiting survivor
                MsgRecruit q;
                if (!it->second.joined || !NetRead(r, q) || !hostWorld) return;
                OnRecruit(*hostWorld, m.conn, it->second.session, q);
                return;
            }
            case NetMsg::Study: { // (#5327) a finished study with the magic sight
                MsgStudy q;
                if (!it->second.joined || !NetRead(r, q) || !hostWorld) return;
                auto rit = remotes.find(it->second.session);
                if (rit == remotes.end()) return;
                if (!Host_Study(*hostWorld, it->second.session, rit->second, q)) SendMsg(m.conn, MsgChat{ 0, "Nothing there to study" });
                return;
            }
            case NetMsg::ResearchSpend: { // (#5327) spend a carried item at the research table
                MsgResearchSpend q;
                if (!it->second.joined || !NetRead(r, q) || !hostWorld) return;
                auto rit = remotes.find(it->second.session);
                if (rit == remotes.end()) return;
                Host_SpendItem(*hostWorld, it->second.session, rit->second, q.item);
                return;
            }
            case NetMsg::MachineAction: { // (#332) insert, extract, take a slot, fuel; watch / unwatch its screen
                MsgMachineAction a;
                if (!it->second.joined || !NetRead(r, a)) return;
                OnMachineAction(m.conn, it->second.session, a);
                return;
            }
            case NetMsg::ForgeAction: { // (#1613 slice 4) a stroke, the finish or the Quick forge at an anvil
                MsgForgeAction a;
                if (!it->second.joined || !NetRead(r, a)) return;
                OnForgeAction(m.conn, it->second.session, a);
                return;
            }
            case NetMsg::BeltResync: { // (#1735) the client's replica of a plot's belts drifted: a snapshot next cycle
                MsgBeltResync q;
                if (!it->second.joined || !NetRead(r, q)) return;
                OnBeltResync(it->second.session, q);
                return;
            }
            case NetMsg::PlantAction: { // (#335) fell a plant, sow or harvest farmland
                MsgPlantAction a;
                if (!it->second.joined || !NetRead(r, a)) return;
                OnPlantAction(m.conn, it->second.session, a);
                return;
            }
            case NetMsg::DropItems: { // (#865) some of an item from the inventory this server keeps, as a pile at the player's feet
                MsgDropItems q;
                if (!it->second.joined || !NetRead(r, q)) return;
                auto rit = remotes.find(it->second.session);
                if (rit == remotes.end() || rit->second.survival.dead) return;
                Inventory& inv = rit->second.inventory;
                if (!q.data.empty()) { // (#1446) that one item, record and all (the journal tells the client it went)
                    const int cell = inv.findInstance(q.item, q.data);
                    if (cell < 0) return;
                    InvSlot one = inv.takeInstance(cell);
                    std::string who;
                    for (const Session& s : sessions) if (s.id == it->second.session) who = s.name;
                    Player::NetState at;
                    const Planetoid* b = rit->second.player.netState(world, at) ? Planetoid::findNet(at.body) : nullptr;
                    if (b && Combat_DropFor(b->name, at.local, one, who)) ++dropsMade;
                    else inv.addInstance(one.id, one.data, one.heat); // (not on a body: it stays)
                    return;
                }
                const int64_t have = (int64_t)llround(inv.amount(q.item) * 100.0);
                const int64_t centi = std::min(q.centi, have);
                if (centi <= 0) return; // (it has none: the client's view was stale; nothing to send)
                const auto before = AllAmounts(inv);
                InvSlot drop{ q.item, centi };
                drop.freshLeft = inv.freshOfAmount(q.item, centi / 100.0); // (#3906, #6748) the cells removeAmount takes
                if (!inv.removeAmount(q.item, centi / 100.0)) return;
                std::string name;
                for (const Session& s : sessions) if (s.id == it->second.session) name = s.name;
                Player::NetState feet; // (its body and body-local feet as the last step left them: right even before a first step, #856)
                const Planetoid* body = rit->second.player.netState(world, feet) ? Planetoid::findNet(feet.body) : nullptr;
                if (body && Combat_DropFor(body->name, feet.local, drop, name)) ++dropsMade;
                else inv.addAmount(q.item, centi / 100.0, 0.0f, true, drop.freshLeft); // (not on a body: it stays)
                SendChangedItems(m.conn, inv, before);
                return;
            }
            case NetMsg::SkillSpend: { // (#920) a point on a perk: the server's copy of the skills decides (points, tier, ranks, needs)
                MsgSkillSpend q;
                if (!it->second.joined || !NetRead(r, q)) return;
                auto rit = remotes.find(it->second.session);
                if (rit == remotes.end()) return;
                if (q.perk.rfind(kSkillRetrainPrefix, 0) == 0) { // (#5648) retrain a tree: the server's skills and manual, as in single player
                    Inventory& inv = rit->second.inventory;
                    const auto before = AllAmounts(inv);
                    rit->second.skillsDirty = true; rit->second.skillsSentAt = -1e9;
                    if (!Skills_Retrain(rit->second.skills, inv, q.perk.substr(strlen(kSkillRetrainPrefix)))) {
                        SendMsg(m.conn, MsgChat{ 0, "Can't retrain: no points spent there or no retraining manual" });
                        return;
                    }
                    SendChangedItems(m.conn, inv, before);
                    return;
                }
                if (!Skills_Buy(rit->second.skills, q.perk)) {
                    ++skillSpendsRefused;
                    const PerkDef* p = Skills_FindPerk(q.perk);
                    SendMsg(m.conn, MsgChat{ 0, std::string("Can't learn ") + (p ? p->name : q.perk) + " now" });
                    return;
                }
                ++skillSpends;
                rit->second.skillsDirty = true; rit->second.skillsSentAt = -1e9; // (the new state at once)
                return;
            }
            case NetMsg::SkillSlot: { // (#3377) slot or unslot a keystone: the server's copy decides (learnt, slots, one per family) and the swap range at the player's feet
                MsgSkillSlot q;
                if (!it->second.joined || !NetRead(r, q)) return;
                auto rit = remotes.find(it->second.session);
                if (rit == remotes.end()) return;
                Player::NetState feet; // (its body and body-local feet as the last step left them, as DropItems reads it: #856)
                const Planetoid* body = rit->second.player.netState(world, feet) ? Planetoid::findNet(feet.body) : nullptr;
                const double d = body ? SkillPlay_StationDistanceAt(*body, feet.local.toFloat()) : -1.0; // (m; -1: no body, so no station)
                std::string why;
                rit->second.skillsDirty = true; rit->second.skillsSentAt = -1e9; // (answer at once: a refusal re-sends the truth)
                if (!Skills_ApplySlot(rit->second.skills, q.perk, q.slot, d, &why)) {
                    ++skillSlotsRefused;
                    SendMsg(m.conn, MsgChat{ 0, "Can't change that keystone: " + why });
                    return;
                }
                ++skillSlots;
                return;
            }
            case NetMsg::GearBench: { // (#3353) salvage a gear copy or add a chosen affix to a plain one at an anvil: the server's inventory and shards decide
                MsgGearBench q;
                if (!it->second.joined || !NetRead(r, q)) return;
                auto rit = remotes.find(it->second.session);
                if (rit == remotes.end()) return;
                Player::NetState feet; const Planetoid* body = rit->second.player.netState(world, feet) ? Planetoid::findNet(feet.body) : nullptr;
                const double d = body ? GearBenchPlay_AnvilDistanceAt(*body, feet.local.toFloat()) : -1.0;
                Inventory& inv = rit->second.inventory;
                const auto before = AllAmounts(inv);
                const uint64_t seed = ((uint64_t)(uint32_t)GetRandomValue(0, 0x7FFFFFFF) << 32) | (uint32_t)GetRandomValue(0, 0x7FFFFFFF);
                const GearBenchResult res = GearBenchPlay_Apply(inv, q.op, q.item, q.data, q.affix, d, seed, q.item2, q.data2);
                if (!res.ok) { ++gearBenchRefused; SendMsg(m.conn, MsgChat{ 0, "Gear bench: " + res.error }); return; }
                ++gearBenchActs;
                SendChangedItems(m.conn, inv, before); // (the copy's change or removal reaches the client through the instance journal)
                return;
            }
            case NetMsg::BarterRequest: { // (#3781) a caravan barter click: same checks as the local panel, on this session's inventory and ledger
                MsgBarterRequest q;
                if (!it->second.joined || !NetRead(r, q)) return;
                auto rit = remotes.find(it->second.session);
                if (rit == remotes.end()) return;
                Remote& rm = rit->second;
                int64_t filled = 0;
                auto answer = [&](bool ok, const std::string& why) {
                    SendWallet(m.conn, rm);
                    SendMsg(m.conn, MsgBarterResult{ q.reqId, ok, why, rm.survival.copper, filled, TradePurse_Get(kCaravanPurseId, TradeRel_Day(WorldTime())).left });
                };
                if (q.reqId <= rm.lastBarterReq) { answer(false, "replay"); return; }
                rm.lastBarterReq = q.reqId;
                Player::NetState feet; const Planetoid* body = rm.player.netState(world, feet) ? Planetoid::findNet(feet.body) : nullptr;
                if (!body || !Caravan_NearStand(body->id, feet.local)) { answer(false, "no caravan here"); return; }
                auto before = AllAmounts(rm.inventory);
                std::string why;
                if (!BarterUI_Apply(rm.inventory, rm.survival.copper, q.item, (int)q.qty, q.side == 0, &why, &filled)) { answer(false, why); return; }
                SendChangedItems(m.conn, rm.inventory, before);
                answer(true, "");
                return;
            }
            case NetMsg::TradeRequest: { // (#4032, #5643) a trade with the stand-in trader: validated and settled here
                MsgTradeRequest q;
                if (!it->second.joined || !NetRead(r, q)) return;
                auto rit = remotes.find(it->second.session);
                if (rit == remotes.end()) return;
                Remote& rm = rit->second;
                TraderRecord* stock = Trader_Stock();
                auto answer = [&](bool ok, const std::string& why, int64_t filled) {
                    SendWallet(m.conn, rm);
                    SendMsg(m.conn, MsgTradeResult{ q.reqId, ok, why, filled, stock ? TradePurse_Get(stock->name, TradeRel_Day(WorldTime())).left : 0 });
                };
                if (q.reqId <= rm.lastTradeReq) { answer(false, "replay", 0); return; }
                rm.lastTradeReq = q.reqId;
                // The stand-in has no body to stand near: only while the host has the trader switched on.
                if (!stock || !Trader_LlmEnabled()) { answer(false, "no trader here", 0); return; }
                const TradeDeal deal{ q.side == 0 ? "sell" : "buy", q.item, q.qty, q.price };
                auto before = AllAmounts(rm.inventory);
                const TraderTradeResult res = Trader_Settle(*stock, rm.inventory, rm.survival.copper, deal, rm.record.uuid);
                if (!res.ok) { answer(false, res.reason, 0); return; }
                SendChangedItems(m.conn, rm.inventory, before);
                answer(true, "", res.qty);
                return;
            }
            case NetMsg::PickupRules: { // (#5637) the player's pickup rules: applied to what they dig, fell and kill, saved in their record
                MsgPickupRules q;
                if (!it->second.joined || !NetRead(r, q)) return;
                auto rit = remotes.find(it->second.session);
                if (rit != remotes.end()) SetPickupRules(rit->second.inventory.pickup, q);
                return;
            }
            case NetMsg::InvLayout: { // (#6929) InvLayout: the client's re-arranged layout; only what the host already holds
                MsgInvLayout q;
                if (!it->second.joined || !NetRead(r, q)) return;
                auto rit = remotes.find(it->second.session);
                if (rit != remotes.end()) ApplyInvLayout(rit->second.inventory, q); // (a failed layout is dropped silently)
                return;
            }
            case NetMsg::ArmourOp: { // (#3345) a click on an armour slot: wear (op 1) or take off (op 2)
                MsgArmourOp q;
                if (!it->second.joined || !NetRead(r, q)) return;
                auto rit = remotes.find(it->second.session);
                if (rit == remotes.end()) return;
                ArmourWorn& worn = rit->second.survival.worn;
                Inventory& inv = rit->second.inventory;
                const bool ok = q.op == 1 ? Armour_Wear(worn, inv, q.item, q.data) : Armour_TakeOff(worn, inv, (ArmourSlot)q.slot);
                if (!ok) {
                    ++armourRefused;
                    SendMsg(m.conn, MsgChat{ 0, q.op == 1 ? "Armour: that piece cannot be worn" : "Armour: nothing worn in that slot" });
                    return;
                }
                ++armourActs;
                SendArmourWorn(m.conn, rit->second);
                return;
            }
            case NetMsg::SetGem: { // (#1219) a gem from the inventory the server keeps, set in that composed copy's free socket
                MsgSetGem q;
                if (!it->second.joined || !NetRead(r, q)) return;
                auto rit = remotes.find(it->second.session);
                if (rit == remotes.end()) return;
                Inventory& inv = rit->second.inventory;
                const int cell = inv.findInstance(q.item, q.data);
                const std::string set = cell >= 0 ? Composed_SetGem(q.item, q.data, q.gem) : std::string();
                if (set.empty() || inv.count(q.gem) < 1) { ++setGemsRefused; SendMsg(m.conn, MsgChat{ 0, "That gem can't be set there" }); return; }
                const auto before = AllAmounts(inv);
                inv.remove(q.gem, 1);
                inv.setInstanceData(cell, set); // (journalled: the client's copy changes through its delta)
                ++setGems;
                SendChangedItems(m.conn, inv, before);
                return;
            }
            case NetMsg::CreativeGive: { // (#866) a creative player's Catalog: free items (or "" clears its inventory); refused otherwise
                MsgCreativeGive q;
                if (!it->second.joined || !NetRead(r, q)) return;
                auto rit = remotes.find(it->second.session);
                if (rit == remotes.end()) return;
                if (!rit->second.creative) { ++creativeRefused; SendMsg(m.conn, MsgChat{ 0, "Only creative players take from the Catalog" }); return; }
                Inventory& inv = rit->second.inventory;
                const auto before = AllAmounts(inv);
                if (q.item.empty()) inv.clear();
                else {
                    const ItemDef* d = itemDB.find(q.item);
                    if (!d || IsWildcardItem(q.item)) return;
                    inv.addAmount(q.item, (double)std::min<uint32_t>(q.count, (uint32_t)StackLimit(q.item)));
                }
                ++creativeGives;
                SendChangedItems(m.conn, inv, before);
                return;
            }
            case NetMsg::CraftRequest: { // (#338) crafting on the server: the recipe unlocked for the player's team, the inputs in its inventory
                MsgCraftRequest q;
                if (!it->second.joined || !NetRead(r, q)) return;
                auto rit = remotes.find(it->second.session);
                if (rit == remotes.end() || rit->second.survival.dead) return;
                const auto& recipes = itemDB.recipes();
                if (q.recipe >= recipes.size() || recipes[q.recipe].output != q.output) { SendMsg(m.conn, MsgChat{ 0, "Can't craft that here (unknown recipe)" }); return; }
                const Recipe& rc = recipes[q.recipe];
                bool unlocked = CraftUnlockedFor(it->second.session, &rc, 1)[0];
                if (rit->second.creative) unlocked = true; // (#823) creative: every recipe, free
                if (!unlocked) { SendMsg(m.conn, MsgChat{ 0, "Your team hasn't unlocked " + rc.output + " yet" }); return; }
                Inventory& inv = rit->second.inventory;
                const auto before = AllAmounts(inv);
                if (q.recursive && !rit->second.creative) {
                    // (#946) Recursive crafting (#928) planned here, whole: the player's known recipes as the server sees them
                    // (unlocked for its team, every ingredient held once by this inventory), its carried items; then the
                    // steps in order, intermediates first. A step that fails stops the rest (what was made stays).
                    std::vector<char> knownK = CraftUnlockedFor(it->second.session, recipes.data(), recipes.size());
                    for (size_t k = 0; k < recipes.size(); ++k) {
                        bool ok = knownK[k];
                        for (const auto& [in, n] : recipes[k].inputs) {
                            bool held = inv.obtainedTotal(in) > 0.0 || inv.count(in) > 0;
                            if (!held) for (const ItemDef& d : itemDB.items()) if (ItemMatches(in, d.id) && (inv.obtainedTotal(d.id) > 0.0 || inv.count(d.id) > 0)) { held = true; break; }
                            ok = ok && held;
                        }
                        knownK[k] = ok;
                    }
                    knownK[q.recipe] = 1; // (the target itself: unlocked, checked above)
                    std::set<std::string> machineMade;
                    for (const auto& ri : Factory::RecipeList()) for (const auto& o : ri.out) machineMade.insert(o.first);
                    std::map<std::string, int> carried;
                    for (const auto& kv : inv.all()) carried[kv.first] = kv.second;
                    const CraftPlan plan = CraftPlan_Make(recipes, [&](int k) { return k >= 0 && k < (int)knownK.size() && knownK[k]; }, carried, (int)q.recipe, q.count, machineMade);
                    if (!plan.ok) { SendMsg(m.conn, MsgChat{ 0, std::string("Missing items for ") + rc.output }); return; }
                    int made = 0;
                    bool stopped = false;
                    for (const CraftStep& s : plan.steps) {
                        for (int k = 0; k < s.times && !stopped; ++k) {
                            if (!inv.craft(recipes[s.recipe])) stopped = true;
                            else if (s.recipe == (int)q.recipe) ++made;
                        }
                        if (stopped) break;
                    }
                    SendChangedItems(m.conn, inv, before);
                    if (made < q.count) SendMsg(m.conn, MsgChat{ 0, TextFormat("Crafted %d of %d %s: a step ran short", made, (int)q.count, rc.output.c_str()) });
                    crafts += made;
                    return;
                }
                int made = 0;
                if (rit->second.creative) { for (; made < q.count; ++made) inv.addAmount(rc.output, rc.outputCount); } // (#823) creative: free
                else while (made < q.count && inv.canCraft(rc) && inv.craft(rc)) ++made; // the output counts for the team (inventory.onAdded)
                if (made > 0) SendChangedItems(m.conn, inv, before);
                if (made < q.count && q.useChests) { // (#854) what the inventory lacks, from the chests near the player; the craft waits for it
                    const int rest = q.count - made;
                    std::vector<std::pair<std::string, int>> missing;
                    for (const auto& [want, n] : rc.inputs) { const int lack = n * rest - inv.count(want); if (lack > 0) missing.push_back({ want, lack }); }
                    std::vector<std::tuple<Planetoid*, Plot*, int, std::string, int>> takes;
                    for (const auto& [b, pc] : ChestsNear(it->second.session, rit->second))
                        for (const auto& [id, have] : Factory::ChestContents(b->id, pc.first->id, pc.second))
                            for (auto& [want, lack] : missing)
                                if (lack > 0 && ItemMatches(want, id)) { const int k = std::min(lack, have); takes.push_back({ b, pc.first, pc.second, id, k }); lack -= k; break; }
                    bool enough = true;
                    for (const auto& [want, lack] : missing) enough = enough && lack <= 0;
                    if (enough) {
                        for (const auto& [b, pl, part, id, k] : takes) Factory::Take(b->id, pl->id, part, id, k, it->second.session); // into its inventory next tick
                        pendingCrafts.push_back({ it->second.session, (int)q.recipe, rest, GetTime() + 3.0 });
                        crafts += made;
                        return;
                    }
                }
                if (made < q.count) SendMsg(m.conn, MsgChat{ 0, made ? TextFormat("Crafted %d of %d: not enough for more", made, (int)q.count) : std::string("Missing items for ") + rc.output });
                crafts += made;
                return;
            }
            case NetMsg::AssembleRequest: { // (#5589) the assembly window's Assemble, on the inventory the server keeps
                MsgAssembleRequest q;
                if (!it->second.joined || !NetRead(r, q)) return;
                auto rit = remotes.find(it->second.session);
                if (rit == remotes.end() || rit->second.survival.dead) return;
                // The window opens from an unlocked recipe of the class: a class whose recipes are all locked for the team is
                // refused, as CraftRequest refuses them. A class with no recipe line has nothing to lock.
                std::vector<Recipe> ofClass;
                for (const Recipe& rc : itemDB.recipes()) if (rc.output == q.cls) ofClass.push_back(rc);
                if (!ofClass.empty() && !rit->second.creative) {
                    const std::vector<char> open = CraftUnlockedFor(it->second.session, ofClass.data(), ofClass.size());
                    if (std::find(open.begin(), open.end(), 1) == open.end()) { SendMsg(m.conn, MsgChat{ 0, "Your team hasn't unlocked " + q.cls + " yet" }); return; }
                }
                Inventory& inv = rit->second.inventory;
                const auto before = AllAmounts(inv);
                InvSlot out; AssemblyWhy why = AssemblyWhy::Ok;
                if (!Composed_Assemble(q.cls, AssemblySlots{ q.head, q.handle, q.binding }, inv, out, &why)) {
                    SendMsg(m.conn, MsgChat{ 0, "Can't assemble that: " + AssemblyWin_WhyText(why) });
                    return;
                }
                SendChangedItems(m.conn, inv, before); // (the new copy reaches the client through the instance journal)
                return;
            }
            case NetMsg::BedUse: { // (#800) a right-click on a bed: within reach, a bed there: that player's spawn
                MsgBedUse b;
                if (!it->second.joined || !NetRead(r, b)) return;
                auto rit = remotes.find(it->second.session);
                if (rit == remotes.end() || rit->second.survival.dead) return;
                Planetoid* body = nullptr;
                for (Planetoid* p : Planetoid::All()) if (p->name == b.body) { body = p; break; }
                Plot* plot = body && body->plots ? body->plots->byId(b.plot) : nullptr;
                const int part = plot ? plot->partAt({ b.cell[0], b.cell[1], b.cell[2] }) : -1;
                bool ok = false;
                if (part >= 0) {
                    const Vector3 bl = plot->toBody({ (b.cell[0] + 1.0f) * kCellSize, b.cell[1] * kCellSize, (b.cell[2] + 1.0f) * kCellSize });
                    const DVec3 at = body->toWorldD(DVec3{ bl.x, bl.y, bl.z });
                    if (ClaimBlocks(it->second.session, body, bl)) { SendMsg(m.conn, MsgChat{ 0, ClaimRefusal(body, bl) + ": not your bed" }); return; } // (#343)
                    ok = (at - body->toWorldD(DVec3(ReachFeet(rit->second.player, body)))).length() <= 8.0
                      && Survival_SetBedFor(rit->second.survival, *body, *plot, part, false);
                }
                SendMsg(m.conn, MsgChat{ 0, ok ? "Spawn set: you will wake at this bed" : "That bed is out of reach" });
                return;
            }
            case NetMsg::AnimalHit: { // (#334) a swing at an animal: checked and applied here
                MsgAnimalHit h;
                if (!it->second.joined || !NetRead(r, h)) return;
                OnAnimalHit(world, it->second.session, h.netId, h.action, h.flags, h.item, h.data);
                return;
            }
            case NetMsg::Fire: { // (#1222) a throw or shot: made, paid and flown here
                MsgFire f;
                if (!it->second.joined || !NetRead(r, f)) return;
                OnFire(world, it->second.session, f);
                return;
            }
            case NetMsg::MapPin: { // (#1886) a player's map pin, for their team's shared pins
                MsgMapPin p;
                if (!it->second.joined || !NetRead(r, p)) return;
                const int team = TeamOfSession(it->second.session);
                if (!team) { ++mapPinsRefused; return; }
                if (!TeamQuests_SetPin(team, p.add, p.body, Vector3{ p.dir[0], p.dir[1], p.dir[2] }, p.name)) { ++mapPinsRefused; return; }
                ++mapPins;
                if (p.add) TeamEvent(it->second.session, "count", "waypoint"); // (the team's "place a waypoint" task)
                teamStoreNow.insert(team); // to the team at the next tick, not in up to 5 s
                return;
            }
            case NetMsg::TomeUnlock: { // (#2592) a player writes a tome page for their team: the cost comes from their server-side aspects
                MsgTomeUnlock u;
                if (!it->second.joined || !NetRead(r, u)) return;
                auto rit = remotes.find(it->second.session);
                const int team = TeamOfSession(it->second.session);
                if (Tome_Pages().empty()) Tome_Load();
                if (rit == remotes.end() || !team || !Tome_ServerUnlock(team, rit->second.magic, u.page)) { ++tomeUnlocksRefused; return; }
                ++tomeUnlocks;
                rit->second.magicSentAt = -1e9; // (the spent aspects reach the player at once)
                SendChangedTomePages();          // (to every member now, not at the end of the frame)
                return;
            }
            case NetMsg::FocusEdit: { // (#2595) a player inscribes a spell program into a slot of a focus they hold
                MsgFocusEdit e;
                if (!it->second.joined || !NetRead(r, e)) return;
                auto rit = remotes.find(it->second.session);
                const int team = TeamOfSession(it->second.session);
                const uint32_t conn = ConnOf(it->second.session);
                if (rit == remotes.end() || !conn) return;
                if (Tome_Pages().empty()) Tome_Load();
                float windFill = 0.0f; // (#2597) no inscribing while this player's cast winds up
                const bool winding = SpellHost_Winding(it->second.session, SimTick(), windFill);
                const SpellEditResult res = SpellHost_ApplyEdit(rit->second.inventory, e.item, e.book, e.slot, e.program,
                                                                Tome_Team(team), EnvFlag("RAYLIBGAME_MAGIC_ALL"), winding);
                if (!res.ok) {
                    ++focusEditsRefused;
                    SendMsg(conn, MsgChat{ 0, "Inscribing failed: " + res.error });
                    return;
                }
                ++focusEdits;
                FlushInstanceDeltas(); // (a converted copy: the client learns the new record first; FocusSlot is the acknowledgement)
                SendMsg(conn, MsgFocusSlot{ res.book, e.slot, FocusBooks_Get(res.book, e.slot) });
                ++focusSlotsSent;
                return;
            }
            case NetMsg::SpellLibraryEdit: { // (#2920) a player keeps or removes a spell; the author is the server's name for them
                MsgSpellLibraryEdit e;
                if (!it->second.joined || !NetRead(r, e)) return;
                auto rit = remotes.find(it->second.session);
                const int team = TeamOfSession(it->second.session);
                const uint32_t conn = ConnOf(it->second.session);
                if (rit == remotes.end() || !conn) return;
                std::string name; for (const Session& s : sessions) if (s.id == it->second.session) name = s.name;
                std::string error = "you have no team";
                if (e.scope == 0 || team) {
                    SpellLibrary& lib = e.scope ? SpellLibrary_Team(team) : SpellLibrary_Personal(rit->second.record.uuid);
                    error = e.op ? SpellLibrary_Remove(lib, e.name)
                                 : SpellLibrary_Put(lib, e.scope ? kSpellbookTeamMax : kSpellLibraryMax, e.name, e.program, name);
                }
                if (!error.empty()) { ++spellLibraryRefused; SendMsg(conn, MsgChat{ 0, "Spell library: " + error }); return; }
                ++spellLibraryEdits;
                if (e.scope) teamStoreNow.insert(team); // the members hear it at the next tick
                else SendSpellLibrary(conn, rit->second.record.uuid);
                return;
            }
            case NetMsg::CastRequest: { // (#2597) a press of the cast key (a slot of 6 or more never parses: NetGuard dropped it)
                MsgCastRequest q;
                if (!it->second.joined || !NetRead(r, q)) return;
                const uint32_t conn = ConnOf(it->second.session);
                if (!remotes.count(it->second.session) || !conn || !hostWorld) return;
                OnCastRequest(it->second.session, conn, q);
                return;
            }
            case NetMsg::ResearchQueue: { // (#1886) the research tab's queue changes: the team's research is kept here
                MsgResearchQueue q;
                if (!it->second.joined || !NetRead(r, q)) return;
                const int team = TeamOfSession(it->second.session);
                const bool ok = team && q.op >= 1 && q.op <= 3 &&
                                Research_QueueAction(Research_Team(team), (ResearchQueueOp)q.op, q.node, TeamQuests_Book(team).tier);
                if (!ok) { ++researchQueueRefused; return; } // (the client's mirror is put right by the next store)
                ++researchQueueActs;
                teamStoreNow.insert(team);
                return;
            }
            case NetMsg::Chat: { // (#326) a player's line: the server's handler (commands, logging), else to everyone
                MsgChat c;
                if (!it->second.joined || !NetRead(r, c) || c.text.empty()) return;
                c.from = it->second.session; // (a client speaks only for itself)
                c.text = CleanChat(c.text); // (#349) no control characters into logs and chat
                std::string name; for (const Session& s : sessions) if (s.id == c.from) name = s.name;
                if (TeamCommand(c.from, c.text)) return; // (#604) /team and /t, from anyone
                if (ClaimCommand(c.from, c.text)) return; // (#343) /claim, /unclaim, /claims
                if (chatHandler) chatHandler(c.from, name, c.text);
                else SendToJoined(c);
                return;
            }
            case NetMsg::VoiceChat: { // (#3134) one voice frame: on to the players near the speaker
                MsgVoiceChat v;
                if (!it->second.joined || !NetRead(r, v)) return;
                v.from = it->second.session; // (a client speaks only for itself)
                RelayVoice(v);
                return;
            }
            case NetMsg::Loadout: {
                MsgLoadout l;
                if (!it->second.joined || !NetRead(r, l)) return;
                l.session = it->second.session; // (a client speaks only for itself)
                for (Session& s : sessions) if (s.id == l.session) s.loadout = l; // kept as sent: HeldItem checks it at each use (#1868),
                // so a loadout that came a moment before its item (a craft, a take) works once the item is there
                MsgLoadout shown = l;
                if (!shown.held.empty() && HeldItem(l.session).empty()) { shown.held.clear(); ++loadoutsRefused; } // others see bare hands
                SendToJoined(shown);
                return;
            }
            case NetMsg::EditRequest: {
                MsgEditRequest q;
                if (!it->second.joined) return;
                if (!NetRead(r, q)) { printf("host: an edit request from session %u didn't read (%zu bytes)\n", it->second.session, m.data.size()); return; } // (#1107)
                OnEditRequest(world, m.conn, it->second.session, q);
                return;
            }
            case NetMsg::Resync: { // (#3699) the terrain's region hashes again; the reply marks where its live edits start to wait
                MsgResync q;
                if (!it->second.joined || !NetRead(r, q)) return;
                if (syncs.count(m.conn)) { SendMsg(m.conn, MsgChat{ 0, "resync: the server is still sending the last sync" }); return; }
                StartSync(world, m.conn, it->second.session, true);
                SendMsg(m.conn, MsgResync{});
                return;
            }
            case NetMsg::SyncWant: {
                MsgSyncWant w;
                if (!it->second.joined || !NetRead(r, w)) return;
                OnSyncWant(world, m.conn, w);
                return;
            }
            case NetMsg::PartRequest: {
                MsgPartRequest q;
                if (!it->second.joined || !NetRead(r, q)) return;
                OnPartRequest(world, m.conn, it->second.session, q);
                return;
            }
            case NetMsg::Bye: { MsgBye b; if (NetRead(r, b)) Drop(m.conn, NetBye::Quit); return; }
            default: return; // not joined, or not a message for the server yet: dropped
        }
    }
}

// (#3924) Joined players' feet in Host_ListPlayers order; Host_SpellCaster gives netId, Site::body is Planetoid::id,
// so findNet translates.
static std::vector<Fluid::Focus> HostFluidFoci() {
    std::vector<Fluid::Focus> foci;
    for (const HostPlayer& p : Host_ListPlayers()) {
        if (!p.online) continue;
        HostSpellCaster c;
        if (!Host_SpellCaster(p.session, c) || c.body == 0) continue;
        if (Planetoid* b = Planetoid::findNet(c.body)) foci.push_back(Fluid::Focus{ b->id, DVec3(c.feet.x, c.feet.y, c.feet.z) });
    }
    return foci;
}

void LeyGrid_Scan(Scene& world) { SendLeyGridChanges(world); }
static bool Host_DropDeliverOverflow(const std::string& body, const DVec3& local, const std::string& who, const std::string& item, double left, float heat, int64_t fresh) {
    if (left <= 0.0 || body.empty()) return false;
    InvSlot s; s.id = item; s.centi = (int64_t)(left * 100.0 + 0.5); s.heat = heat; s.freshLeft = fresh;
    return s.centi > 0 && Combat_DropFor(body, local, s, who);
}

bool Host_Start(uint16_t port, std::string& status) {
    gNetRole = NetRole::Host; // the authority either way: the world runs and rolls here
    TextSafe_SetFilter(EnvFlagOr("RAYLIBGAME_CHAT_FILTER", true)); // (#3105) the host decides: on by default, RAYLIBGAME_CHAT_FILTER=0 turns the chat and name filter off
    TextSafe_ReloadNow(); // (#3709) load the word list at host start so a bad list logs at once
    lastSave = GetTime();
    ConjuredField_SetSink(Host_BroadcastTerrainEdit); // (#2789) conjured fields' fill and unfill reach every client
    contraptionSent.clear();
    gContraptionEvent = [](const Contraption& c, bool landed) { SendToJoined(ContraptionMsg(c, landed, !landed)); }; // (#3839)
    gContraptionRefused = [](const Contraption& c, const char* why) { SendContraptionRefusal(c, why); }; // (#3839)
    gContraptionPlayers = [](uint64_t body) { // (#3839) no load is moved into any player; a dedicated server has none of its own
        std::vector<Vector3> feet;
        Planetoid* b = Planetoid::findNet(body);
        if (!b) return feet;
        if (!Headless() && hostWorld) feet.push_back(b->toLocalOf(player.position, hostWorld->renderOrigin));
        for (const auto& [sid, r] : remotes) {
            uint64_t on = 0; Vector3 local{}; double scale = 1.0;
            if (!r.survival.dead && RemoteLocal(r, on, local, scale) && on == body) feet.push_back(local);
        }
        return feet;
    };
    gContraptionMayEnter = [](const Planetoid& body, Vector3 drive, Vector3 at, int team) { // (#3839) claims
        return Claims_LoadMayEnter(body.name, drive, at, team);
    };
    treePlantChanges.clear();
    gTreePlants.changed = [](uint64_t body, const PlantedTree& p, bool added) { treePlantChanges.push_back({ body, p.id, p.variant, p.plantedAt, added }); }; // (#4325)
    gTreePlants.cleared = [] { treePlantsResync = true; }; // (#4325)
    // (#332) what a player takes from a machine reaches its inventory as the server keeps it, then its client by deltas
    gFactoryDeliver = [](uint32_t to, const std::string& item, double count, float heat, const std::string& data, int64_t fresh) { // (#1102: an amount)
        auto rit = remotes.find(to);
        if (rit == remotes.end() || count <= 0) return;
        if (!data.empty()) { // (#1446) one item with its record: the journal tells its client
            if (rit->second.inventory.addInstance(item, data, heat) < 0) { // a full inventory: drop it at their feet, not lose it
                uint64_t bodyId = 0; Vector3 local{}; double scale = 1.0;
                Planetoid* body = RemoteLocal(rit->second, bodyId, local, scale) ? Planetoid::findNet(bodyId) : nullptr;
                if (body) {
                    std::string who;
                    for (const Session& s : sessions) if (s.id == to) who = s.name;
                    if (Combat_DropFor(body->name, DVec3(local), InvSlot{ item, 100, heat, data }, who)) rit->second.inventory.overflowed = false; // (#6951) dropped, not lost
                }
            }
            return;
        }
        const std::map<std::string, double> before{ { item, rit->second.inventory.amount(item) } };
        const double left = rit->second.inventory.addAmount(item, count, heat, true, fresh); // (#3906) as old as it left the chest
        if (left > 0.0) { // (#6951) what did not fit drops at their feet, not lost
            uint64_t bodyId = 0; Vector3 local{}; double scale = 1.0;
            if (Planetoid* body = RemoteLocal(rit->second, bodyId, local, scale) ? Planetoid::findNet(bodyId) : nullptr) {
                std::string who; for (const Session& s : sessions) if (s.id == to) who = s.name;
                if (Host_DropDeliverOverflow(body->name, DVec3(local), who, item, left, heat, fresh)) rit->second.inventory.overflowed = false; // (#6951) dropped, not lost
            }
        }
        if (const uint32_t conn = ConnOf(to)) SendInventoryDeltas(conn, rit->second.inventory, before);
    };
    gFactoryCircleTaken = [](uint32_t to, const std::string& item, int count) { // (#5327) the circle's strain, on the take itself
        auto rit = remotes.find(to);
        if (rit != remotes.end()) Host_CircleStrain(ConnOf(to), to, rit->second, item, count);
    };
    // (#1728) a machine finishing a recipe counts for the team whose claim covers its plot (nobody's: an unclaimed plot; what is
    // taken from it still counts through the taker's inventory). Added to the local-book hook GameUI_InitPickupFeed set.
    {
        // The local hook as GameUI_InitPickupFeed set it, captured once: a second Host_Start in this process must not wrap its
        // own wrapper (each finish would credit the team twice).
        static const auto local = gFactoryMade;
        gFactoryMade = [](uint64_t bodyId, uint32_t plotId, const std::string& item, int count) {
            if (local) local(bodyId, plotId, item, count);
            for (Planetoid* b : Planetoid::All()) {
                if (b->id != bodyId) continue;
                Plot* plot = b->plots ? b->plots->byId(plotId) : nullptr;
                if (!plot) return;
                const Claim* c = Claims_At(b->name, plot->toBody(Vector3{ 0.5f * kCellSize, 0.5f * kCellSize, 0.5f * kCellSize }));
                if (c && c->team) TeamQuests_Made(c->team, item, count);
                return;
            }
        };
    }
    // (#3361) Cooking XP for a joined player's cook (to 0 is the local player's: the hook SkillPlay_Init set)
    {
        static const auto local = gFactoryCooked;
        gFactoryCooked = [](uint32_t to, int count) {
            if (to) RemoteXp(to, "cook", count);
            else if (local) local(to, count);
        };
    }
    // (#343) graves: the owner's team by name (#604's teams), and their team's claims keep a grave closed to others
    gSameTeam = [](const std::string& a, const std::string& b) { const int ta = TeamOfName(a); return ta != 0 && ta == TeamOfName(b); };
    // (#1222) a joined player's shot on a creature: applied, and a kill credited to them (#3433: their perks and XP too)
    gRemoteShotHit = [](uint32_t session, int creature, const DamageEvent& e, const std::string& launcher, float shotDamage) {
        Host_RemoteShotHit(session, creature, e, launcher, shotDamage);
    };
    gInOwnerTeamClaim = [](const std::string& owner, const std::string& body, const DVec3& local) {
        const int team = TeamOfName(owner);
        const Claim* c = team ? Claims_At(body, local.toFloat()) : nullptr;
        return c && c->team == team;
    };
    Fluid::SetFocusSource(HostFluidFoci); // (#3924) the far-skip focus follows every player
    if (!Net_Available()) { status = "built without ENABLE_GNS: the world runs, nobody can connect"; return false; }
    std::string err;
    if (!Net_Init(err)) { status = "network init failed: " + err; return false; }
    if (!Net_Host(port)) { status = "could not listen on port " + std::to_string(port); return false; }
    listening = true;
    status = "listening on port " + std::to_string(port);
    return true;
}

void Host_SetAutosaveMinutes(double minutes) { autosaveSeconds = minutes > 0.0 ? minutes * 60.0 : 0.0; }
void Host_SetPassword(const std::string& p) { password = p; }
void Host_SetMaxPlayers(int n) { maxPlayers = std::clamp(n, 1, 64); }
void Host_SetPvp(bool on) { pvp = on; }
bool Host_Pvp() { return pvp; }
void Host_SetDeathDrops(DeathDrops d) { deathDrops = d; } // (#804)
int Host_GravesMade() { return gravesMade; }
int Host_DropsMade() { return dropsMade; }
int Host_CreativeGives() { return creativeGives; }
int Host_CreativeRefused() { return creativeRefused; }
int Host_LoadoutsRefused() { return loadoutsRefused; }
std::string Host_HeldItem(uint32_t session) { return HeldItem(session); }
std::vector<CacheGear> Host_CacheNearby(const Planetoid& body, Vector3 at, uint32_t opener) {
    std::vector<CacheGear> out;
    if (!hostWorld) return out;
    auto near = [&](const Player& p) {
        Player::NetState ns;
        return p.netState(*hostWorld, ns) && ns.body == body.netId && (ns.local - DVec3(at)).length() * body.scale <= kCacheShareRadius;
    };
    auto add = [&](uint32_t player, const SkillState& skills) {
        CacheGear g; g.player = player; g.combatLevel = Skills_CombatLevel(skills); out.push_back(g);
    };
    if (opener != 0 && !Headless() && !LocalSession().survival.dead && near(LocalSession().player)) add(0, LocalSession().skills);
    for (const Session& s : sessions) {
        const auto rit = remotes.find(s.id); // (online players only)
        if (s.id != opener && s.online && rit != remotes.end() && !rit->second.survival.dead && near(rit->second.player)) add(s.id, rit->second.skills);
    }
    return out;
}
void Host_CacheDeliver(const std::vector<CacheGear>& shares) {
    for (const CacheGear& g : shares)
        for (const InvSlot& s : g.found) {
            if (g.player != 0) GiveGear(g.player, s);
            else if (inventory.addInstance(s.id, s.data) < 0) Combat_Drop(LocalSession(), s);
        }
}
bool Host_HitCreature(uint32_t session, uint64_t netId, const DamageEvent& e, float* dealtOut, uint8_t source) {
    const int i = Animals_FindNet(netId);
    if (i < 0) return false;
    float dealt = 0.0f;
    const MsgHitResult hr = HitResultOf(session, i, e, source); // (#3391)
    std::vector<std::pair<std::string, int>> drops;
    std::vector<InvSlot> gear;
    auto rit = remotes.find(session);
    const int lvl = rit == remotes.end() ? 0 : Skills_CombatLevel(rit->second.skills);
    const bool fell = Animals_HitNetEvent(netId, e, drops, false, &dealt, session, lvl, &gear);
    if (dealtOut) *dealtOut = dealt;
    SendHitResult(session, hr, e, dealt);
    if (!fell) return false;
    CreditKill(session, netId, drops, gear);
    return true;
}
// (#3675) A joined player's spell on a creature: it lands, and its Arcane XP events go to their SkillState.
void Host_SpellHitCreature(uint32_t session, uint64_t netId, const DamageEvent& e) {
    const int creature = Animals_FindNet(netId);
    if (creature < 0) return;
    // (#3355) read before the hit: after a kill the creature is gone.
    const std::string speciesId = Animals_SpeciesOf(creature).first;
    const bool elite = Animals_EliteOf(creature) != 0;
    const float hpBefore = Animals_HealthOf(creature); double paid = Animals_XpPaidOf(creature);
    float maxHp = 0.0f, walk = 0.0f, run = 0.0f;
    Animals_SpeciesStats(speciesId, maxHp, walk, run);
    float dealt = 0.0f;
    const bool killed = Host_HitCreature(session, netId, e, &dealt);
    for (const SkillXpEvent& ev : SkillPlay_SpellHitEvents(e.type, maxHp, killed, speciesId, elite, dealt, hpBefore, &paid)) RemoteXp(session, ev.event.c_str(), ev.n);
    if (!killed) Animals_SetXpPaid(creature, paid);
}
// (#3433) A joined player's shot on a creature (gRemoteShotHit): their shot perks scale the hit, then it lands and its XP events
// go to their SkillState.
void Host_RemoteShotHit(uint32_t session, int creature, const DamageEvent& e, const std::string& launcher, float shotDamage) {
    // (#3355) the species id and elite flag read before the hit: after a kill the creature is gone.
    const std::string speciesId = Animals_SpeciesOf(creature).first;
    const bool elite = Animals_EliteOf(creature) != 0;
    const float hpBefore = Animals_HealthOf(creature); double paid = Animals_XpPaidOf(creature);
    float maxHp = 0.0f, walk = 0.0f, run = 0.0f;
    Animals_SpeciesStats(speciesId, maxHp, walk, run); // (#3359) the XP tier's health
    DamageEvent hit = e;
    auto rit = remotes.find(session);
    if (rit != remotes.end()) SkillPlay_ApplyShotPerks(rit->second.skills, launcher, hit); // (#3433) the launcher's ranged perks
    float dealt = 0.0f;
    const bool killed = Host_HitCreature(session, Animals_NetId(creature), hit, &dealt, kNetHitShot);
    for (const SkillXpEvent& ev : SkillPlay_HitEvents(true, launcher, shotDamage, maxHp, killed, speciesId, elite, dealt, hpBefore, &paid)) RemoteXp(session, ev.event.c_str(), ev.n);
    if (!killed) Animals_SetXpPaid(creature, paid);
}
bool Host_BlocksWith(uint64_t heldBits, const std::string& heldItem) { return ((heldBits >> (int)Act::Secondary) & 1ull) != 0 && Foci_Find(heldItem) < 0; }
bool Host_SpellCaster(uint32_t session, HostSpellCaster& out) {
    auto rit = remotes.find(session);
    if (rit == remotes.end()) return false;
    Remote& r = rit->second;
    out = HostSpellCaster{};
    out.magic = &r.magic;
    out.survival = &r.survival;
    out.inventory = &r.inventory;
    out.player = &r.player;
    out.team = TeamOfSession(session);
    out.conn = ConnOf(session);
    out.held = HeldItem(session);
    if (!out.held.empty()) {
        for (const InvSlot& c : r.inventory.grid()) if (c.id == out.held && c.hasData()) { out.heldData = c.data; break; }
    }
    uint64_t body = 0; Vector3 at{}; double scale = 1.0;
    if (RemoteLocal(r, body, at, scale)) { out.body = body; out.feet = at; out.scale = scale; }
    out.forwardLocal = r.forwardLocal;
    return true;
}
bool Host_SpellTouch(uint32_t session, uint64_t netId, Vector3 fromLocal, float reachM, Vector3& atLocal) {
    auto rit = remotes.find(session);
    uint64_t body = 0; Vector3 at{}; double scale = 1.0;
    const int i = Animals_FindNet(netId);
    if (rit == remotes.end() || i < 0 || !RemoteLocal(rit->second, body, at, scale)) return false;
    const Planetoid* b = rit->second.player.nearest;
    if (!b || Animals_Body(i) != b->name) return false;
    if (Animals_HitDistance(i, fromLocal, kHitRewind) * (float)scale > reachM) return false;
    if (ClaimBlocks(session, b, Animals_Position(i))) return false;
    atLocal = Animals_Position(i);
    return true;
}
bool Host_SpellClaimBlocks(uint32_t session, uint64_t body, Vector3 local) {
    return ClaimBlocks(session, Planetoid::findNet(body), local, false); // (not counted as a refusal: the burst just leaves it out)
}
// (#2597) A spell's effect to the clients that should see it: joined players on that body within 150 m of it, and the caster.
void Host_SpellFx(uint64_t caster, const MsgSpellFx& m) {
    constexpr float kRange = 150.0f;
    const Vector3 at{ (float)m.x, (float)m.y, (float)m.z };
    for (const auto& [conn, p] : peers) {
        if (!p.joined) continue;
        bool send = caster < kSpellLocalCaster && p.session == (uint32_t)caster;
        if (!send) {
            auto rit = remotes.find(p.session);
            uint64_t body = 0; Vector3 feet{}; double scale = 1.0;
            send = rit != remotes.end() && RemoteLocal(rit->second, body, feet, scale) && body == m.body &&
                   Vector3Distance(feet, at) * (float)scale <= kRange;
        }
        if (!send) continue;
        SendMsg(conn, m);
        ++spellFxSent;
    }
}
// A one-shot fx message to the joined players on `body` within 150 m of the body-local `centre`.
template <class Msg> static void SendNear(uint64_t body, const Vector3& centre, const Msg& m) {
    constexpr float kRange = 150.0f;
    for (const auto& [conn, p] : peers) {
        if (!p.joined) continue;
        auto rit = remotes.find(p.session);
        uint64_t b = 0; Vector3 feet{}; double scale = 1.0;
        if (rit == remotes.end() || !RemoteLocal(rit->second, b, feet, scale) || b != body || Vector3Distance(feet, centre) * (float)scale > kRange) continue;
        SendMsg(conn, m);
    }
}
// (#3907) A methane pocket went off: the blast fx to the joined players near it.
void Host_CaveGasBlast(uint64_t body, uint32_t pocketId, const Vector3& centre, float radius) {
    MsgCaveGasBlast k; k.id = pocketId; k.body = body; k.local = DVec3(centre); k.radius = radius;
    SendNear(body, centre, k);
}
// (#4235) An explosive charge's event (an explosion; later a lit fuse) to the joined players near it.
void Host_ChargeFx(uint64_t body, uint8_t kind, const Vector3& centre, float radius, uint16_t fuseTenths) {
    MsgChargeFx m; m.kind = kind; m.body = body; m.local = DVec3(centre); m.radius = radius; m.fuseTenths = fuseTenths;
    SendNear(body, centre, m);
}
int Host_CastRequests() { return castRequests; }
int Host_CastsRefused() { return castsRefused; }
int Host_CastResultsSent() { return castResultsSent; }
int Host_SpellFxSent() { return spellFxSent; }
int Host_FiresMade() { return firesMade; }
int Host_FiresRefused() { return firesRefused; }
std::string Host_FireRefusal() { return fireRefusal; }
int Host_ConnectionsRefused() { return pendingRefused; }
int Host_SilentDropped() { return silentDropped; }

void Host_Update(Scene& world) {
    TextSafe_PollReload(); // (#3709)
    hostWorld = &world;
    // Autosave (user, 2026-11-15: every 30 minutes by default; --autosave-minutes N, 0 = off). Wall-clock time: a
    // server's saves protect against crashes, whatever the game clock does.
    if (autosaveSeconds > 0.0 && lastSave >= 0.0 && GetTime() - lastSave >= autosaveSeconds) {
        lastSave = GetTime();
        const int records = SaveAllRecords(); // (#346) everyone online, with the world
        TeamQuests_StoreAll(); // (#338) the team books into their teams' records first
        const bool ok = SaveWorld(world);
        if (ok) ++autosaves;
        printf("host: autosave %d to %s %s (%d player records)\n", autosaves, WorldSavePath(), ok ? "done" : "FAILED", records);
    }
    if (!listening) return;
    Net_Poll();
    { // (#1868) connections admitted (or refused) as they come up, before any message: a silent one counts and times out too
        static std::vector<uint32_t> fresh;
        fresh.clear();
        Net_TakeNewIncoming(fresh);
        for (uint32_t c : fresh) if (!peers.count(c) && Net_IsConnected(c)) AdmitPeer(c);
    }
    std::vector<NetMessage> in;
    Net_Receive(in, 256);
    const double receivedAt = GetTime(); // (#5403: one time for the batch, however long handling it takes)
    for (NetMessage& m : in) {
        if (localClients.count(m.conn)) { localInbox[m.conn].push_back(std::move(m)); continue; }
        OnMessage(world, m, receivedAt);
    }
    // Gone: closed under us (the transport noticed), or silent past the timeout.
    std::vector<uint32_t> gone, silent;
    for (const auto& [conn, p] : peers) {
        if (!Net_IsConnected(conn)) gone.push_back(conn);
        else if (GetTime() - p.lastHeard > Host_SilenceLimit(p.joined, p.inGame)) silent.push_back(conn);
        else if (!p.joined && GetTime() - p.firstHeard > kHelloSeconds) { silent.push_back(conn); ++silentDropped; } // (#349) never said Hello
    }
    for (uint32_t c : gone) Drop(c, NetBye::Quit);
    for (uint32_t c : silent) Drop(c, NetBye::TimedOut);
    GpuTimer_CpuMark("host: receive, handshakes"); // (#348)
    StepRemotes(world);
    ResolveHeldHits(SimTime()); // (#3685) after the inputs: a press that just arrived counts
    FlushInstanceDeltas(); // (#1446) items with their own data that changed in a remote player's inventory, to that player
    StepSyncs(world);
    StepBakes(); // (#998)
    GpuTimer_CpuMark("host: remote players");
    SendSnapshots(world);
    SendAnimals(world);   // (#334) and the animals near each player
    SendCreatureFx(world); // (#1343, #1364) their shots and calls
    { // (#3945) dungeon traps: feed the joined players' bodies and feet, then broadcast the host's trap effects to peers on that body
        std::vector<DungeonTrapRemote> feed;
        for (auto& [session, r] : remotes) {
            uint64_t bodyNet; Vector3 local; double scale;
            if (!RemoteLocal(r, bodyNet, local, scale)) continue;
            Planetoid* b = Planetoid::findNet(bodyNet);
            if (!b) continue;
            feed.push_back(DungeonTrapRemote{ session, b, local, &r.survival, &r.player });
        }
        DungeonTraps_FeedRemotes(feed);
        std::vector<MsgTrapFx> fx;
        DungeonTraps_TakeFx(fx);
        for (const MsgTrapFx& m : fx) {
            NetWriter w; NetWrite(w, m);
            for (const auto& [conn, p] : peers) {
                if (!p.joined) continue;
                auto rit = remotes.find(p.session);
                if (rit == remotes.end()) continue;
                uint64_t body; Vector3 at{}; double scale;
                if (!RemoteLocal(rit->second, body, at, scale)) continue;
                if (body != m.body) continue;
                Net_Send(conn, w.bytes.data(), (int)w.bytes.size(), false);
            }
        }
    }
    SendVitals();         // (#337) and each player's survival numbers, to that player
    SendSkills();         // (#920) and their skills, when they changed
    SendArmourWear();     // (#5914) and their worn armour, when a hit wore it
    SendCastResults();    // (#2597) what became of their casts (before the magic state: a cast sends it at once)
    SendMagic();          // (#2400) and their magic state, when it changed
    SendLeyGridChanges(world); // (#3808) and the ley grid, rebuilt from placed AnchorStones when they changed
    SendChangedTomePages(); // (#2592) and their team's tome pages, when they changed
    SendTreePlantResync(); // (#4325) whole set, clear=true, to joined clients
    SendTreePlantChanges(); // (#4325) and the trees planted or removed since the last tick
    if (GetTime() >= nextRiftCheck) SendRiftChanges(world); // (#3859) a rift end built, repaired (by anyone) or gone
    SendCaravanChanges(world); // (#3781) and the caravan's visit or stock, if it changed
    SendSettlers(world);       // (#5576) and the settlers near each player
    SendContraptions();        // (#3839) lifted bodies' progress
    SendWallets();        // (#5643) and each player's copper and the traders' purses, when they changed
    SendRockTugs(world);  // (#1279)
    SendTeamStates(); // (#604) each player's team, once a second and when it changes
    StepGraves(world);         // (#804) deaths' drops, pickups, decay and the graves list to everyone
    StepTeamQuests(world); // (#338) team books: evaluate, pay, tell, send
    SendUrgentTeamStores(); // (#1886) a pin or research queue change: the team's store now
    StepMachines(world);  // (#332) machines: near points, watched views, working states
    StepPlants(world);    // (#335) plant removals to everyone, farm fields near each player
    StepClaims();         // (#343) claim decay, enter/leave lines
    SetInterestCentres(world); // (#334) and animals live around every player (#318's centres)
    {   // (#1224) every connected player's footsteps (no sound on the server): what creatures hear (Footsteps_RecentNoises)
        static std::vector<std::pair<uint32_t, const Player*>> walkers;
        walkers.clear();
        for (const Session& s : sessions) {
            if (!s.online) continue;
            auto rit = remotes.find(s.id);
            if (rit != remotes.end() && rit->second.player.nearest) walkers.push_back({ s.id, &rit->second.player });
        }
        Footsteps_UpdateServer(world, walkers, GetFrameTime());
    }
    SetAnimalTargets(world);   // (#334 slice 2) and mind them: flee, follow, hunt, bite
    GpuTimer_CpuMark("host: snapshots");
}

bool Host_SaveOnShutdown(Scene& world) {
    const int records = SaveAllRecords(); // (#346) everyone online, with the world
    TeamQuests_StoreAll(); // (#338)
    const bool ok = SaveWorld(world);
    printf("host: saved on shutdown to %s %s (%d player records)\n", WorldSavePath(), ok ? "done" : "FAILED", records);
    return ok;
}

void Host_Stop() {
    if (listening) {
        // Everyone hears why (#321): the server closed (each close lingers until the bye is out).
        std::vector<uint32_t> conns;
        for (const auto& [conn, p] : peers) conns.push_back(conn);
        for (uint32_t c : conns) Drop(c, NetBye::ServerClosed);
        Net_Shutdown();
    }
    listening = false;
    gContraptionEvent = nullptr; gContraptionPlayers = nullptr; gContraptionMayEnter = nullptr; // (#3839)
    gContraptionRefused = nullptr;
    localClients.clear();
    localInbox.clear();
    peers.clear();
    sessions.clear();
    nextSession = 1;
    remotes.clear();
    BurdenSymptoms_HostShadeClearAll(); // the remote shades go with their remotes
    heldHits.clear(); testPingMs = -1; // (#3685)
    machineStatesSent.clear(); machineAnvilsSent.clear(); machineStalledSent.clear(); // (#1311) session ids start again
    machineUnpoweredSent.clear(); machineRatesSent.clear(); machineSpeedsSent.clear();
    chestViewSent.clear(); claimInside.clear();
    gInterestCentres.clear(); // the remote players' positions go with their sessions
    ConjuredField_SetSink(nullptr);
    gTreePlants.changed = nullptr; // (#4325)
    gTreePlants.cleared = nullptr; treePlantsResync = false; // (#4325)
    treePlantChanges.clear();
    caravanSentRev = 0;
    rockTugSent.clear(); rockTugForce = false;
    leyGridSeen.clear(); leyAnchorsSent.clear(); LeyGrid_Clear(); // (#6727) no ley grid carries over to the next world
    gNetRole = NetRole::Offline;
}

bool Host_Listening() { return listening; }
int Host_Joins() { return joins; }
int Host_Autosaves() { return autosaves; }
int Host_OnlinePlayers() { return (int)std::count_if(sessions.begin(), sessions.end(), [](const Session& s) { return s.online; }); }
int Host_Connections() { return (int)peers.size(); }
void Host_SettlementSay(const Planetoid& body, const std::string& text) {
    if (!Host_Listening()) return;
    const Plot* plot = Settler_BasePlot(body);
    const Claim* claim = plot ? Claims_At(body.name, plot->origin.toFloat()) : nullptr;
    for (const auto& [conn, p] : peers)
        if (p.joined && (!claim || TeamOfSession(p.session) == claim->team)) SendMsg(conn, MsgChat{ 0, text });
}
void Host_SetLocalClient(uint32_t conn) { localClients.insert(conn); }
std::vector<NetMessage> Host_TakeLocalClientMessages(uint32_t conn) {
    std::vector<NetMessage> out;
    auto it = localInbox.find(conn);
    if (it != localInbox.end()) out.swap(it->second);
    return out;
}
bool Host_TestRespawn(Scene& world, uint32_t session) {
    auto it = remotes.find(session);
    if (it == remotes.end()) return false;
    Survival_RespawnFor(world, it->second.survival, it->second.player, false);
    return true;
}
bool Host_PlayerLocal(Scene& world, uint32_t session, uint64_t& body, DVec3& local) {
    auto it = remotes.find(session);
    if (it == remotes.end()) return false;
    const MsgPlayerState s = StateOf(world, session, it->second);
    body = s.body; local = s.local;
    return true;
}
// (#1171) An op's /tp: the remote player to a body-local spot, at rest (hovering when flying). Their game follows: its next
// state from us is far from its prediction, so it goes back to ours (NetClient_Step's reconcile).
bool Host_TeleportPlayer(Scene& world, uint32_t session, uint64_t body, const DVec3& local, bool hover) {
    auto it = remotes.find(session);
    if (it == remotes.end()) return false;
    Player::NetState s;
    if (!it->second.player.netState(world, s)) return false;
    s.body = body; s.local = local; s.vel = {}; s.grounded = false; s.hovering = hover;
    if (hover && it->second.creative) it->second.player.flyMode = true;
    return it->second.player.applyNetState(world, s);
}
int Host_EditsApplied() { return editsApplied; }
double Host_InventoryAmount(uint32_t session, const std::string& item) {
    auto it = remotes.find(session);
    return it == remotes.end() ? 0.0 : it->second.inventory.amount(item);
}
int Host_PartsApplied() { return partsApplied; }
void Host_BroadcastPartEdits(const Planetoid& body, const Plot& plot, const std::vector<PartEdit>& edits) { SendPartEdits(body.netId, plot.id, edits); } // (#1684)
void Host_BroadcastMicroCleared(const Planetoid& body, const Plot& plot, const std::vector<Int3>& cells) {
    for (const Int3& c : cells) {
        MsgPlotEdit out; out.session = 0; out.seq = 0; out.body = body.netId; out.plot = plot.id; out.op = NetPartOp::Micro;
        out.micro.mode = 1; out.micro.x = c.x * kMicroBits; out.micro.y = c.y * kMicroBits; out.micro.z = c.z * kMicroBits;
        out.micro.boxes.push_back(NetMicroBox{ 0, 0, 0, kMicroBits, kMicroBits, kMicroBits });
        SendToJoined(out);
    }
}
static MsgTerrainEdit TerrainMsg(uint64_t body, const TerrainEdit& e) { // the server's own (session 0)
    MsgTerrainEdit out;
    out.body = body; out.center = DVec3(e.center); out.radius = e.radius; out.paint = (int8_t)e.paint; out.strength = e.strength; out.maxTier = e.maxTier;
    out.flags = (e.carve ? 1 : 0) | (e.fill ? 2 : 0) | (e.box ? 4 : 0) | (e.softOnly ? 8 : 0) | (e.till ? 16 : 0) | (e.unfill ? 32 : 0);
    if (e.box) {
        out.hx = e.half.x; out.hy = e.half.y; out.hz = e.half.z;
        out.ax[0] = e.ax.x; out.ax[1] = e.ax.y; out.ax[2] = e.ax.z; out.ay[0] = e.ay.x; out.ay[1] = e.ay.y; out.ay[2] = e.ay.z;
    }
    return out;
}
void Host_BroadcastTerrainEdit(const Planetoid& body, const TerrainEdit& e) { // (#2789) the server's own (session 0), in its order
    if (!listening) return;
    SendToJoined(TerrainMsg(body.netId, e));
}
void Host_WireTerrainEdits(std::vector<TerrainEdit>& edits) { // (#5621)
    if (!listening) return;
    for (TerrainEdit& e : edits) {
        NetWriter w;
        NetWrite(w, TerrainMsg(0, e));
        NetReader r(w.bytes.data() + 1, w.bytes.size() - 1); // (past the message id)
        MsgTerrainEdit m;
        if (NetRead(r, m)) e = NetClient_ToEdit(m);
        else printf("host: a terrain edit of %.1f m reach does not fit the wire: clients will not get it\n", e.radius);
    }
}
void Host_BroadcastTerrainEdits(const Planetoid& body, const std::vector<TerrainEdit>& edits) {
    for (const TerrainEdit& e : edits) Host_BroadcastTerrainEdit(body, e);
}
void Host_BroadcastBuiltPart(const Planetoid& body, const Plot& plot, const Part& part, bool newPlot) {
    if (!listening) return;
    MsgPlotEdit out; out.session = 0; out.body = body.netId; out.plot = plot.id;
    if (newPlot) { // (sent with its first part: a join snapshot has no empty plot)
        const Vector3 anchor = plot.origin.toFloat();
        out.seq = 0; out.op = NetPartOp::NewPlot; out.anchor[0] = anchor.x; out.anchor[1] = anchor.y; out.anchor[2] = anchor.z;
        SendToJoined(out);
    }
    out.seq = kPlotEditGroundSent; out.op = NetPartOp::Place;
    out.part = NetPart{ (uint8_t)part.type, part.origin.x, part.origin.y, part.origin.z, part.orient, part.material };
    SendToJoined(out);
}
void Host_AnnounceRiftRepaired(const Planetoid& body, int end, const DVec3& at) { // (#3859) session 0: the host's own player did it
    if (!listening || !hostWorld) return;
    SendRiftChanges(*hostWorld); // the state first
    MsgRiftResult res; res.code = NetRiftCode::Repaired; res.body = body.netId; res.end = (uint8_t)end;
    TellRiftNear(*hostWorld, 0, res, at);
}
void Host_BroadcastForm(const Planetoid& body, const Plot& plot, int part, bool formed) { // (#1429 PR 3) a host's own wrench or break: the clients hear it
    MsgPlotEdit out; out.session = 0; out.seq = 0; out.op = NetPartOp::Form; out.body = body.netId; out.plot = plot.id; out.partIndex = (uint32_t)part; out.formed = formed ? 1 : 0;
    SendToJoined(out);
}
void Host_BroadcastTubeFilter(const Planetoid& body, const Plot& plot, int runId, const std::vector<std::string>& filter) { // (#1695)
    if (!listening) return;
    MsgPlotEdit out; out.session = 0; out.seq = 0; out.op = NetPartOp::TubeFilter; out.body = body.netId; out.plot = plot.id;
    out.belt.id = (uint32_t)runId; out.belt.filter = filter;
    SendToJoined(out);
}
void Host_BroadcastBelt(const Planetoid& body, const Plot& plot, const ConduitRun& run, bool removed) { // (#5877) as OnBeltRequest tells them
    if (!listening) return;
    MsgPlotEdit out; out.session = 0; out.seq = 0; out.op = removed ? NetPartOp::BeltRemove : NetPartOp::BeltAdd; out.body = body.netId; out.plot = plot.id;
    out.belt.id = (uint32_t)run.id;
    if (!removed) {
        out.belt.material = run.material;
        for (const CInt3& p : run.points) { out.belt.points.push_back(p.x); out.belt.points.push_back(p.y); out.belt.points.push_back(p.z); }
    }
    SendToJoined(out);
}
bool Host_Give(uint32_t session, const std::string& item, int count) {
    auto it = remotes.find(session);
    if (it == remotes.end() || count <= 0 || !itemDB.find(item)) return false;
    std::map<std::string, double> before{ { item, it->second.inventory.amount(item) } };
    it->second.inventory.add(item, count);
    for (const Session& s : sessions) if (s.id == session && s.online) SendInventoryDeltas(s.conn, it->second.inventory, before);
    return true;
}

// ---- The dedicated server's console and admin (#326, #345) ----
std::vector<HostPlayer> Host_ListPlayers() {
    std::vector<HostPlayer> out;
    for (const Session& s : sessions) out.push_back({ s.id, s.name, s.online, s.online ? Net_RemoteAddress(s.conn) : std::string(), s.uuid });
    return out;
}
bool Host_Kick(const std::string& name, const std::string& reason) {
    for (const Session& s : sessions)
        if (s.online && s.conn && s.name == name) {
            if (!reason.empty()) SendMsg(s.conn, MsgChat{ 0, "You were kicked: " + reason });
            Drop(s.conn, NetBye::Kicked);
            return true;
        }
    return false;
}
void Host_Say(const std::string& text, uint32_t fromSession, uint32_t toSession) {
    const MsgChat c{ fromSession, text };
    if (toSession == 0) { SendToJoined(c); return; }
    for (const Session& s : sessions) if (s.id == toSession && s.online && s.conn) SendMsg(s.conn, c);
}
void Host_SetMotd(const std::string& text) { motd = text; }
void Host_SetJoinCheck(std::function<bool(const std::string&, const std::string&, const std::string&, std::string&)> check) { joinCheck = std::move(check); }
void Host_SetChatHandler(std::function<void(uint32_t, const std::string&, const std::string&)> handler) { chatHandler = std::move(handler); }
void Host_SetEventHook(std::function<void(const char*, uint32_t, const std::string&)> hook) { eventHook = std::move(hook); }
int Host_SyncsDone() { return syncsDone; }
uint64_t Host_SyncBytesSent() { return syncBytesSent; }
// Tests (#349): messages the guard dropped, and connections it kicked.
int Host_GuardDropped() { return guardDropped; }
int Host_GuardKicks() { return guardKicks; }

// ---- Tests (#346): records across a restart ----
// (#865 tests) remote player `who` stands where `at` stands (its body-local feet and anchor)
bool Host_TestPutPlayerAt(Scene& world, uint32_t who, uint32_t at) {
    auto iw = remotes.find(who), ia = remotes.find(at);
    if (iw == remotes.end() || ia == remotes.end()) return false;
    Player::NetState s;
    return ia->second.player.netState(world, s) && iw->second.player.applyNetState(world, s);
}
// (#865 tests) how far apart two remote players stand, body-local (their world positions go stale between steps); -1: unknown
double Host_PlayersApart(Scene& world, uint32_t a, uint32_t b) {
    auto ia = remotes.find(a), ib = remotes.find(b);
    Player::NetState sa, sb;
    if (ia == remotes.end() || ib == remotes.end() || !ia->second.player.netState(world, sa) || !ib->second.player.netState(world, sb) || sa.body != sb.body) return -1.0;
    return (sa.local - sb.local).length();
}
std::string Host_SessionUuid(uint32_t session) { for (const Session& s : sessions) if (s.id == session) return s.uuid; return std::string(); }
int Host_ItemCount(uint32_t session, const std::string& item) {
    auto it = remotes.find(session);
    return it == remotes.end() ? -1 : it->second.inventory.count(item);
}
// (#920 tests) XP into a remote player's skill (sent with the next SkillState); their food (so eating is not refused as full);
// the perk spends the server allowed and refused.
double Host_SilenceLimit(bool joined, bool inGame) { return joined && !inGame ? kLoadingTimeoutSeconds : kTimeoutSeconds; }
bool Host_TestSkillXp(uint32_t session, const std::string& skill, double xp) {
    auto it = remotes.find(session);
    if (it == remotes.end()) return false;
    Skills_AddXp(it->second.skills, skill, xp, 1.0);
    it->second.skillsDirty = true; it->second.skillsSentAt = -1e9;
    return true;
}
bool Host_TestMagic(uint32_t session, float pool, int studiedTimes) { // (#2400 tests) sight, a pool and one study, sent at once
    auto it = remotes.find(session);
    if (it == remotes.end()) return false;
    it->second.magic.sight = true; it->second.magic.pool = pool;
    it->second.magic.studied["node:storm"] = studiedTimes;
    it->second.magicSentAt = -1e9;
    return true;
}
std::string Host_TestMagicText(uint32_t session) { auto it = remotes.find(session); return it == remotes.end() ? std::string() : MagicText(it->second.magic, it->second.potions); }
int Host_MagicStatesSent() { return magicStatesSent; }
bool Host_TestAspect(uint32_t session, const std::string& aspect, float amount) { auto it = remotes.find(session); if (it == remotes.end()) return false; it->second.magic.aspects[aspect] = amount; return true; }
float Host_TestRemoteShadeDistance(uint32_t session) { auto it = remotes.find(session); if (it == remotes.end()) return -1.0f; const uint64_t id = BurdenSymptoms_HostShadeId(session); if (id == 0) return -1.0f; return Animals_DistanceTo(id, it->second.player.nearest, it->second.player.position); }
int Host_TomePagesSent() { return tomePagesSent; }
int Host_SpellLibraryEdits() { return spellLibraryEdits; }
int Host_SpellLibraryRefused() { return spellLibraryRefused; }
int Host_TomeUnlocks() { return tomeUnlocks; }
int Host_TomeUnlocksRefused() { return tomeUnlocksRefused; }
int Host_FocusEdits() { return focusEdits; }
int Host_FocusEditsRefused() { return focusEditsRefused; }
int Host_FocusSlotsSent() { return focusSlotsSent; }
bool Host_TestLook(uint32_t session, Vector3 forwardLocal) { // (#2767 tests) as its next input would set it
    auto it = remotes.find(session);
    if (it == remotes.end()) return false;
    it->second.forwardLocal = Vector3Normalize(forwardLocal);
    if (Planetoid* b = it->second.player.nearest) it->second.player.forward = b->dirToWorld(it->second.forwardLocal);
    return true;
}
void Host_TestSetPing(int ms) { testPingMs = ms; }
bool Host_TestParryPress(uint32_t session) { // (#3685 tests) a parry tap now, as Combat_BlockStepFor notes one
    auto it = remotes.find(session);
    if (it == remotes.end()) return false;
    it->second.survival.parryStartedAt = SimTime(); it->second.survival.parryLanded = false;
    return true;
}
bool Host_TestKill(uint32_t session) {
    auto it = remotes.find(session);
    if (it == remotes.end() || it->second.survival.dead) return false;
    SurvivalState& s = it->second.survival;
    s.health = 0.0f; s.dead = true; s.deathTime = SimTime(); s.deaths++;
    return true;
}
bool Host_TestSetFood(uint32_t session, float food) { auto it = remotes.find(session); if (it == remotes.end()) return false; it->second.survival.food = food; return true; }
float Host_TestLanding(uint32_t session, float impactSpeed) {
    auto it = remotes.find(session);
    if (it == remotes.end()) return -1.0f;
    SurvivalState& s = it->second.survival;
    const SurvivalState saved = s;
    s.health = 100.0f; s.dead = false; s.invulnerable = false;
    RemoteLanding(session, it->second, impactSpeed);
    const float lost = 100.0f - s.health;
    s = saved;
    return lost;
}
float Host_TestFoodDrain(Scene& world, uint32_t session, float temperature) {
    auto it = remotes.find(session);
    if (it == remotes.end()) return -1.0f;
    Remote& r = it->second;
    const SurvivalState saved = r.survival;
    RenderOriginScope frame(world, r.player.position);
    r.survival.dead = false; r.survival.food = 50.0f; r.survival.health = 100.0f; r.survival.sickUntil = 0.0;
    float drained = 0.0f;
    for (int k = 0; k < 100; ++k) { // short steps, the felt temperature held: it eases toward the air's each step
        r.survival.temperature = temperature;
        const float before = r.survival.food;
        RemoteSurvivalStep(world, r, PlayerInput::None(), 0.01f);
        drained += before - r.survival.food;
    }
    r.survival = saved;
    return drained;
}
bool Host_TestPerk(uint32_t session, const std::string& perk, int rank) {
    auto it = remotes.find(session);
    if (it == remotes.end()) return false;
    it->second.skills.ranks[perk] = rank;
    it->second.skillsDirty = true; it->second.skillsSentAt = -1e9;
    return true;
}
bool Host_TestTeamUp(uint32_t a, uint32_t b) {
    const Session *sa = nullptr, *sb = nullptr;
    for (const Session& s : sessions) { if (s.id == a) sa = &s; if (s.id == b) sb = &s; }
    if (!sa || !sb) return false;
    const int team = Teams_Join(sa->uuid, sa->name, 0xFFFFFFFFu);
    Teams_Move(sb->uuid, team);
    return team != 0 && Teams_Of(sb->uuid) == team;
}
int Host_TeamXpGiven() { return teamXpGiven; }
int Host_ForgeRefused() { return forgeRefused; } // (#1613 tests) forge requests the host refused or dropped
double Host_TestXpOf(uint32_t session, const std::string& skill) { auto it = remotes.find(session); if (it == remotes.end()) return -1.0; auto x = it->second.skills.xp.find(skill); return x == it->second.skills.xp.end() ? 0.0 : x->second; } // (#1613 tests)
int Host_SkillSpends() { return skillSpends; }
int Host_SkillSpendsRefused() { return skillSpendsRefused; }
// (#3377 tests)
int Host_SkillSlots() { return skillSlots; }
int Host_SkillSlotsRefused() { return skillSlotsRefused; }
int Host_GearBenchActs() { return gearBenchActs; }
int Host_GearBenchRefused() { return gearBenchRefused; }
int Host_ArmourOps() { return armourActs; }
int Host_ArmourOpsRefused() { return armourRefused; }
double Host_TestSkillStat(uint32_t session, const std::string& stat) { // the remote's multiplier for that stat; -1: no such player
    auto it = remotes.find(session);
    return it == remotes.end() ? -1.0 : Skills_Stat(it->second.skills, stat);
}
std::string Host_TestSlotted(uint32_t session) { // the remote's keystone slots as its save lines ("keystone_slot <family> <perk>")
    auto it = remotes.find(session);
    if (it == remotes.end()) return std::string();
    std::string out;
    std::istringstream lines(Skills_SaveText(it->second.skills)); // (only its keystone_slot lines)
    for (std::string line; std::getline(lines, line);) if (line.compare(0, 14, "keystone_slot ") == 0) out += line + "\n";
    return out;
}
// (#3377 tests) a campfire part right at that remote player's feet, so a swap there is inside the range: false when they are
// not on a body or the place fails.
bool Host_TestStationBeside(Scene& world, uint32_t session) {
    auto it = remotes.find(session);
    if (it == remotes.end()) return false;
    Player::NetState feet;
    if (!it->second.player.netState(world, feet)) return false;
    Planetoid* body = Planetoid::findNet(feet.body); // (mutable: the plot and its parts are made here)
    if (!body) return false;
    if (!body->plots) body->plots = std::make_unique<PlotSet>();
    Plot* plot = body->plots->plotFor(feet.local.toFloat(), 0.0f, true);
    if (!plot) return false;
    return plot->place(Part{ PartType::Campfire, { 0, 0, 0 }, 0, 0 }) >= 0;
}
bool Host_TestGive(uint32_t session, const std::string& item, int count) { // (tests) count < 0 takes
    auto it = remotes.find(session);
    if (it == remotes.end()) return false;
    return count >= 0 ? (it->second.inventory.add(item, count), true) : it->second.inventory.remove(item, -count);
}
bool Host_TestGiveInstance(uint32_t session, const std::string& item, const std::string& data) { // (#1219 tests) journalled: the client hears it
    auto it = remotes.find(session);
    return it != remotes.end() && it->second.inventory.addInstance(item, data) >= 0;
}
bool Host_HasInstance(uint32_t session, const std::string& item, const std::string& data) {
    auto it = remotes.find(session);
    return it != remotes.end() && it->second.inventory.findInstance(item, data) >= 0;
}
int Host_InstanceCount(uint32_t session, const std::string& item) {
    auto it = remotes.find(session);
    return it == remotes.end() ? -1 : it->second.inventory.countInstances(item);
}
bool Host_ForgetPlayers() {
    for (const Session& s : sessions) if (s.online) return false;
    sessions.clear(); remotes.clear(); heldHits.clear();
    BurdenSymptoms_HostShadeClearAll(); // the remote shades go with their remotes
    return true;
}

// ---- Game mode (#823): /gamemode by an op ----
bool Host_SetCreative(const std::string& name, bool on) {
    for (const Session& s : sessions) {
        if (!s.online || !SameName(s.name, name)) continue;
        auto it = remotes.find(s.id);
        if (it == remotes.end()) return false;
        it->second.creative = on;
        it->second.player.flyAllowed = on; // (#781: flying only for creative players, whom ops set)
        it->second.player.doubleTapFly = on; // (#1562) as the client predicts it
        if (!on) it->second.player.flyMode = false;
        lastVitals = 0; // (its client hears at once, with the next vitals)
        return true;
    }
    return false;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"
#include "itemdata.h" // (#3472) a copy's record in the tests below
#include "cavegas.h" // (#3668) a test pocket
#include "rotationplot.h" // (#3839)
#include <thread>
// (#6929) A layout moving cells to new positions, with the same (id,data) totals, applies.
TEST(HostServer, InvLayoutAcceptsPermutedCells) {
    Inventory inv;
    inv.grid()[0] = InvSlot{ "stone", 300 };
    inv.grid()[1] = InvSlot{ "sword", 100, 0.0f, "q=1" };
    MsgInvLayout m = InvLayoutOf(inv);
    m.cells[0] = {}; m.cells[1] = {};
    m.cells[5] = { "stone", 300, "" };
    m.cells[6] = { "sword", 100, "q=1" };
    EXPECT_TRUE(ApplyInvLayout(inv, m));
    EXPECT_EQ(inv.grid()[0].id, "");
    EXPECT_EQ(inv.grid()[5].id, "stone");
    EXPECT_EQ(inv.grid()[5].centi, 300);
    EXPECT_EQ(inv.grid()[6].id, "sword");
    EXPECT_EQ(inv.grid()[6].data, "q=1");
}
// (#6929) A layout claiming more than the host holds is rejected and changes nothing.
TEST(HostServer, InvLayoutRejectsExcess) {
    Inventory inv;
    inv.grid()[0] = InvSlot{ "stone", 300 };
    MsgInvLayout m = InvLayoutOf(inv);
    m.cells[0].centi = 400;
    EXPECT_FALSE(ApplyInvLayout(inv, m));
    EXPECT_EQ(inv.grid()[0].centi, 300);
}
// (#6929) A data cell must hold exactly one unit (100 centi).
TEST(HostServer, InvLayoutRejectsDataCentis) {
    Inventory inv;
    inv.grid()[0] = InvSlot{ "sword", 100, 0.0f, "q=1" };
    MsgInvLayout m = InvLayoutOf(inv);
    m.cells[0].centi = 200;
    EXPECT_FALSE(ApplyInvLayout(inv, m));
    EXPECT_EQ(inv.grid()[0].centi, 100);
}
// (#6929) A plain cell may not outgrow the stack limit or the largest held cell, even when totals match.
TEST(HostServer, InvLayoutRejectsOversizedPlainCell) {
    UnitTest::EnsureItemDB();
    std::string block;
    for (const ItemDef& d : itemDB.items()) if (d.kind == ItemKind::Block && !IsWildcardItem(d.id)) { block = d.id; break; }
    ASSERT_FALSE(block.empty());
    Inventory inv;
    inv.grid()[0] = InvSlot{ block, 25600 };
    inv.grid()[1] = InvSlot{ block, 25600 };
    inv.grid()[2] = InvSlot{ block, 25600 };
    MsgInvLayout m = InvLayoutOf(inv);
    m.cells[0] = { block, 76800, "" }; // 768 units: over the 256-unit stack limit and over any held cell
    m.cells[1] = {}; m.cells[2] = {};
    EXPECT_FALSE(ApplyInvLayout(inv, m));
    EXPECT_EQ(inv.grid()[0].centi, 25600);
    EXPECT_EQ(inv.grid()[1].centi, 25600);
    EXPECT_EQ(inv.grid()[2].centi, 25600);
}
// (#6929) Merging cells averages heat and freshness by amount.
TEST(HostServer, InvLayoutAveragesHeatAndFreshnessByAmount) {
    Inventory inv;
    inv.grid()[0] = InvSlot{ "stone", 100, 1.0f, "", 1000 };
    inv.grid()[1] = InvSlot{ "stone", 200, 0.0f, "", 0 };
    MsgInvLayout m = InvLayoutOf(inv);
    m.cells[0] = { "stone", 300, "" };
    m.cells[1] = {};
    EXPECT_TRUE(ApplyInvLayout(inv, m));
    EXPECT_NEAR(inv.grid()[0].heat, 1.0f / 3.0f, 0.001f);
    EXPECT_EQ(inv.grid()[0].freshLeft, 333);
}
TEST(HostServer, OnlineMemberHealthReportsTheListenHostsOwnPlayer) {
    const float before = LocalSession().survival.health;
    LocalSession().survival.health = 42.0f;
    float health = 0.0f;
    EXPECT_TRUE(OnlineMemberHealth(PlayerId_Local(), health)) << "a listen host's own player is online";
    EXPECT_FLOAT_EQ(health, 42.0f) << "with the local survival's health";
    EXPECT_FALSE(OnlineMemberHealth("no-such-player-uuid", health)) << "an unknown uuid is offline";
    LocalSession().survival.health = before;
}
TEST(HostServer, DeliverOverflowDropsAtFeet6951) {
    Combat_Reset();
    EXPECT_FALSE(Host_DropDeliverOverflow("terra", { 0, 60000, 0 }, "bob", "stone", 0.0, 0.0f, -1));
    ASSERT_TRUE(Host_DropDeliverOverflow("terra", { 0, 60000, 0 }, "bob", "stone", 2.5, 0.0f, 3000));
    std::vector<InvSlot> pile;
    ASSERT_TRUE(Combat_TakePileNear("terra", Vector3{ 0, 60000, 0 }, 10.0f, pile));
    ASSERT_EQ(pile.size(), 1u);
    EXPECT_EQ(pile[0].id, "stone");
    EXPECT_EQ(pile[0].centi, 250);
    EXPECT_EQ(pile[0].freshLeft, 3000);
    Combat_Reset();
}
TEST(HostServer, RemovedPartOnFullInventoryDropsAtPart6951) {
    Combat_Reset();
    Inventory inv;
    ++inv.muted; inv.addAmount("dirt", 1e9); --inv.muted; // every cell full
    std::map<std::string, double> before;
    GiveRemovedPartServer(inv, before, "terra", DVec3{ 0, 60000, 0 }, "bob", "chest", 2);
    EXPECT_EQ(inv.count("chest"), 0);
    std::vector<InvSlot> pile;
    ASSERT_TRUE(Combat_TakePileNear("terra", Vector3{ 0, 60000, 0 }, 10.0f, pile));
    ASSERT_EQ(pile.size(), 1u);
    EXPECT_EQ(pile[0].id, "chest");
    EXPECT_EQ(pile[0].centi, 200);
    Combat_Reset();
}
TEST(HostServer, KeystoneRefundOnFullInventoryDropsAtPart6951) { // (#3859) the keystone refund now uses GiveRemovedPartServer too
    Combat_Reset();
    Inventory inv;
    ++inv.muted; inv.addAmount("dirt", 1e9); --inv.muted;
    std::map<std::string, double> before;
    const Part stone{ PartType::Arch, { 0, 0, 0 }, 0, 0 };
    GiveRemovedPartServer(inv, before, "terra", DVec3{ 0, 60000, 0 }, "bob", PartItem(stone), PartCostCount(stone.type));
    std::vector<InvSlot> pile;
    ASSERT_TRUE(Combat_TakePileNear("terra", Vector3{ 0, 60000, 0 }, 10.0f, pile));
    ASSERT_EQ(pile.size(), 1u);
    EXPECT_EQ(pile[0].id, PartItem(stone));
    EXPECT_EQ(pile[0].centi, (int64_t)PartCostCount(stone.type) * 100);
    Combat_Reset();
}
TEST(HostServer, LeyGridStoneLocalsPickOnlyAnchorStones) {
    Plot p;
    p.parts.push_back(Part{ PartType::AnchorStone, { 2, 0, 3 }, 0, 0 });
    p.parts.push_back(Part{ PartType::Chest, { 4, 0, 4 }, 0, 0 });
    p.parts.push_back(Part{ PartType::AnchorStone, { 0, 0, 0 }, 0, 0 });
    const std::vector<Vector3> locals = LeyGrid_StoneLocals(p);
    ASSERT_EQ(locals.size(), 2u);
    EXPECT_EQ(locals[0].x, 1.25f);
    EXPECT_EQ(locals[0].y, 0.25f);
    EXPECT_EQ(locals[0].z, 1.75f);
    EXPECT_EQ(locals[1].x, 0.25f);
    EXPECT_EQ(locals[1].y, 0.25f);
    EXPECT_EQ(locals[1].z, 0.25f);
}
TEST(HostServer, LeyGridSnapshotHasOneMessagePerSeenBody) {
    leyGridSeen.clear();
    leyGridSeen[77] = { Vector3{ 1.0f, 2.0f, 3.0f } };
    leyGridSeen[78] = {};
    const std::vector<MsgLeyGrid> msgs = LeyGrid_SnapshotMessages();
    ASSERT_EQ(msgs.size(), 2u);
    EXPECT_EQ(msgs[0].body, 77u);
    EXPECT_EQ(msgs[0].permille, LeyGrid_Get(77).permille);
    EXPECT_EQ(msgs[0].anchorCount, LeyGrid_Get(77).anchorCount);
    EXPECT_EQ(msgs[1].body, 78u);
    EXPECT_EQ(msgs[1].anchorCount, LeyGrid_Get(78).anchorCount);
    leyGridSeen.clear();
}

TEST(HostServer, StoppingClearsTheInterestCentres) {
    gInterestCentres = { InterestCentre{ 1, { 1.0f, 2.0f, 3.0f }, 7 } };
    Host_Stop();
    EXPECT_TRUE(gInterestCentres.empty());
}
TEST(HostServer, StoppingClearsLeyGridSeen) {
    leyGridSeen[42] = { Vector3{ 1.0f, 2.0f, 3.0f } };
    Host_Stop();
    EXPECT_TRUE(leyGridSeen.empty());
}
TEST(HostServer, ReportLeyAnchorCountReachesFactory) {
    std::map<uint64_t, uint32_t> sent;
    const uint64_t body = 987654321u;
    Factory::Start(); Factory::Reset();
    ReportLeyAnchorCount(body, 2, sent);
    EXPECT_EQ(sent[body], 2u);
    Factory::WaitTicks(1);
    EXPECT_GE(Factory::LeyGridMana(body, 0), 200u);
    const uint32_t mana = Factory::LeyGridMana(body, 0);
    ReportLeyAnchorCount(body, 0, sent);
    Factory::WaitTicks(1);
    EXPECT_EQ(Factory::LeyGridMana(body, 0), mana);
    Factory::Stop();
}
// (#1906) git abbreviates the same commit to 7 digits in a shallow clone and 8+ in a big one: the join compares by prefix.
TEST(HostBuild, TheSameCommitAbbreviatedToDifferentLengthsMatches) {
    EXPECT_EQ(Build_CommitOf("playtest-20261124b e5f5f13"), "e5f5f13");
    EXPECT_EQ(Build_CommitOf("staging e5f5f132 +local changes"), "e5f5f132") << "not \"changes\"";
    EXPECT_EQ(Build_CommitOf("detached unknown"), "unknown");
    EXPECT_TRUE(Build_SameCommit("e5f5f13", "e5f5f132"));
    EXPECT_TRUE(Build_SameCommit("E5F5F132", "e5f5f13"));
    EXPECT_FALSE(Build_SameCommit("e5f5f13", "e5f5f142")) << "a different commit";
    EXPECT_FALSE(Build_SameCommit("e5f5f1", "e5f5f132")) << "6 digits: too short to tell commits apart";
    EXPECT_FALSE(Build_SameCommit("unknown", "e5f5f13"));
    EXPECT_TRUE(Build_SameCommit("unknown", "unknown")) << "(unchanged: equal strings match)";
}

// (#1613 slice 4) The host's checks on a joined smith's forge request: an anvil, in reach, on ground he may work, the hammer of the job's tier.
TEST(HostServer, ForgeRequestsAreRefusedOutOfReachOnClaimsAndWithoutTheHammer) {
    ASSERT_TRUE(Composed_Load());
    const std::string bronzeHammer = Composed_MakeData("bronze"), stoneHammer = Composed_MakeData("stone");
    std::string claim;
    EXPECT_EQ(ForgeRefusal(true, 2.0f, "", false, "iron_hammer_head", "tool_hammer", bronzeHammer, &claim), nullptr) << "in reach, his own ground, a bronze hammer on an iron head (tier 1)";
    EXPECT_STREQ(ForgeRefusal(false, 2.0f, "", false, "iron_hammer_head", "tool_hammer", bronzeHammer, &claim), "That anvil isn't there any more") << "no anvil there";
    EXPECT_STREQ(ForgeRefusal(true, kMachineReach + 0.5f, "", false, "iron_hammer_head", "tool_hammer", bronzeHammer, &claim), "That anvil is out of reach");
    EXPECT_EQ(ForgeRefusal(true, kMachineReach, "", false, "iron_hammer_head", "tool_hammer", bronzeHammer, &claim), nullptr) << "reach is inclusive, as a machine's";
    claim.clear();
    EXPECT_NE(ForgeRefusal(true, 2.0f, "That ground is claimed by Ann's team", false, "iron_hammer_head", "tool_hammer", bronzeHammer, &claim), nullptr);
    EXPECT_EQ(claim, "That ground is claimed by Ann's team") << "another team's claim: the claim's own words go back";
    EXPECT_STREQ(ForgeRefusal(true, 2.0f, "", false, "iron_hammer_head", "", "", &claim), "Hammering needs a smith's hammer in hand") << "bare hands";
    EXPECT_STREQ(ForgeRefusal(true, 2.0f, "", false, "iron_hammer_head", "tool_pickaxe", bronzeHammer, &claim), "Hammering needs a smith's hammer in hand") << "a pickaxe is no hammer";
    EXPECT_STREQ(ForgeRefusal(true, 2.0f, "", false, "steel_ingot", "tool_hammer", stoneHammer, &claim), "This metal needs a better hammer") << "a stone hammer on steel";
    EXPECT_EQ(ForgeRefusal(true, 2.0f, "", true, "steel_ingot", "", "", &claim), nullptr) << "creative: any hammer, or none";
    EXPECT_EQ(ForgeRefusal(true, 2.0f, "", false, "", "", "", &claim), nullptr) << "no job on the anvil: nothing to gate (the stroke itself finds no session)";
}

// (#3913) A plot's MachineStates go out when its working parts or its anvil workpieces changed since the last message.
TEST(HostServer, MachineStatesGoOutWhenTheAnvilsChange) {
    std::vector<int> sent{ 3, 5 }; const std::vector<int> parts{ 3, 5 };
    const std::vector<std::pair<int, std::string>> now{ { 7, "iron_bloom" } };
    std::vector<std::pair<int, std::string>> last = now;
    EXPECT_FALSE(StatesOut(sent, parts, last, now)) << "neither the parts nor the workpieces changed";
    const std::vector<std::pair<int, std::string>> struck{ { 7, "iron_ingot" } };
    EXPECT_TRUE(StatesOut(sent, parts, last, struck)) << "the workpiece on the anvil changed";
    EXPECT_EQ(last, struck);
    EXPECT_FALSE(StatesOut(sent, parts, last, struck)) << "and it was sent";
    const std::vector<std::pair<int, std::string>> none;
    EXPECT_TRUE(StatesOut(sent, parts, last, none)) << "the workpiece was taken off";
    EXPECT_TRUE(last.empty());
    EXPECT_FALSE(StatesOut(sent, parts, last, none));
    std::vector<int> parts2{ 3 };
    EXPECT_TRUE(StatesOut(sent, parts2, last, none)) << "only the parts changed";
    EXPECT_EQ(sent, parts2) << "the parts last sent are recorded";
    EXPECT_FALSE(StatesOut(sent, parts2, last, none)) << "and nothing goes out again";
}

// (#3914) A plot's stalled or unpowered list going out again when that list changed since the last message.
TEST(HostServer, MachineStatesGoOutWhenTheStalledChange) {
    std::vector<int> sent{ 3, 8 };
    EXPECT_FALSE(ListOut(sent, std::vector<int>{ 3, 8 })) << "unchanged: no message";
    EXPECT_TRUE(ListOut(sent, std::vector<int>{ 3 })) << "a machine stopped stalling"; EXPECT_EQ(sent, (std::vector<int>{ 3 })) << "the list last sent is recorded";
    EXPECT_FALSE(ListOut(sent, std::vector<int>{ 3 })) << "and nothing goes out again";
    EXPECT_TRUE(ListOut(sent, std::vector<int>{})) << "and it was taken away"; EXPECT_TRUE(sent.empty());
}

// (#1311) Only turning parts go out, signed, in tenths of RPM.
TEST(HostServer, TurningPartsDropTheStillAndRoundToTenths) {
    EXPECT_EQ(TurningParts({ { 1, 0.0f }, { 2, 32.0f }, { 3, -16.04f }, { 4, 0.04f } }),
              (std::vector<std::pair<int32_t, int32_t>>{ { 2, 320 }, { 3, -160 } }));
}

// (#4325) TreePlantPieces chunks the plant list into pieces of at most kNetTreePlantsMax.
TEST(HostServer, TreePlantPiecesChunkOverTheCap) {
    std::vector<NetTreePlant> all; for (uint64_t i = 1; i <= kNetTreePlantsMax + 100; ++i) all.push_back({ 7, i, 2, 12.5, true }); // { body, id, variant, plantedAt, added }
    const auto pieces = TreePlantPieces(all, true); ASSERT_EQ(pieces.size(), 2u); EXPECT_TRUE(pieces[0].clear); EXPECT_FALSE(pieces[1].clear); // clear only on the first piece
    EXPECT_EQ(pieces[0].plants.size(), kNetTreePlantsMax); EXPECT_EQ(pieces[1].plants.size(), 100u);
    // Walk every plant in order: total preserved, body constant, id strictly increasing.
    uint64_t count = 0, lastId = 0; bool first = true;
    for (const auto& p : pieces) for (const auto& q : p.plants) {
        EXPECT_EQ(q.body, 7u);
        if (first) { lastId = q.id; first = false; } else EXPECT_LT(lastId, q.id);
        lastId = q.id; ++count;
    }
    EXPECT_EQ(count, kNetTreePlantsMax + 100);
    const auto changes = TreePlantPieces(all, false); EXPECT_EQ(changes.size(), 2u); for (const auto& p : changes) EXPECT_FALSE(p.clear); // a change never clears
    const auto emptySnap = TreePlantPieces({}, true); ASSERT_EQ(emptySnap.size(), 1u); EXPECT_TRUE(emptySnap[0].clear); EXPECT_TRUE(emptySnap[0].plants.empty()); // empty snapshot still clears
    EXPECT_TRUE(TreePlantPieces({}, false).empty()); // an empty change sends nothing
}

// (#1695, #3770) Net belt gate: a tube gates on its item's recipe, not the Conveyor part. Node filters (tier 4,
// logistics) names recipe:tube, so a fresh team is refused tubes; "gunpowder" stands in for another gated item.
TEST(HostBuild, TheTubeNetGateFollowsTheTubeItemNotTheConveyorPart) {
    ASSERT_TRUE(Research_Load()) << "resources/data/research.txt (tests run from the repo root)";
    const bool was = ResearchGate_On();
    ResearchGate_SetOn(true);
    ResearchState team; // nothing researched
    EXPECT_FALSE(NetBeltGateAllowed(ConduitKind::Tube, "tube", team)) << "node filters gates recipe:tube; a fresh team may not lay tubes";
    EXPECT_FALSE(NetBeltGateAllowed(ConduitKind::Tube, "gunpowder", team)) << "node gunpowder gates recipe:gunpowder; the team has not done it";
    EXPECT_EQ(NetBeltGateAllowed(ConduitKind::Belt, "conveyor", team), ResearchGate_PartAllowed(team, PartType::Conveyor)) << "the belt path is unchanged";
    team.done.insert("filters");
    EXPECT_TRUE(NetBeltGateAllowed(ConduitKind::Tube, "tube", team)) << "filters done: the team may lay tubes";
    ResearchGate_SetOn(was);
}

// (#3244) A part request's material is bounds-checked for every part that reads it as a catalog index.
TEST(HostBuild, PartMaterialOutOfRangeIsRefused) {
    ASSERT_GT(Decor_Count(), 0) << "the decor catalog (tests run from the repo root)";
    for (PartType t : { PartType::Block, PartType::Arch, PartType::Column, PartType::WindowFrame, PartType::Decor, PartType::DecorTall }) {
        const int count = (t == PartType::Decor || t == PartType::DecorTall) ? Decor_Count() : BuildMaterialCount();
        EXPECT_TRUE(PartMaterialInRange(Part{ t, { 0, 0, 0 }, 0, (uint8_t)(count - 1) })) << (int)t;
        EXPECT_FALSE(PartMaterialInRange(Part{ t, { 0, 0, 0 }, 0, (uint8_t)count })) << (int)t;
        EXPECT_FALSE(PartMaterialInRange(Part{ t, { 0, 0, 0 }, 0, 200 })) << (int)t;
    }
    EXPECT_TRUE(PartMaterialInRange(Part{ PartType::Chest, { 0, 0, 0 }, 0, 200 })) << "a chest does not index a catalog";
}

// (#3466) A part for a new plot is refused away from the anchor cell; reach and claims are only checked there.
TEST(HostBuild, ANewPlotPartOnItsAnchorCellIsAccepted) {
    EXPECT_TRUE(PartOriginAllowed(0, Part{ PartType::Block, { 0, 0, 0 }, 0, 0 }));
    EXPECT_TRUE(PartOriginAllowed(7, Part{ PartType::Block, { 200, -3, 5 }, 0, 0 })) << "an existing plot: any cell, checked where it is";
}

TEST(HostBuild, ANewPlotPartAwayFromItsAnchorIsRefused) {
    for (Int3 o : { Int3{ 200, 0, 0 }, Int3{ 0, 1, 0 }, Int3{ 0, 0, -1 } })
        EXPECT_FALSE(PartOriginAllowed(0, Part{ PartType::ClaimBanner, o, 0, 0 })) << o.x << "," << o.y << "," << o.z;
}

// (#2691) An empty server pauses after idleAfter seconds and reports the paused time when a connection arrives.
TEST(HostIdle, PausesWhenEmptyAndReportsThePauseOnTheFirstConnection) {
    ServerIdle idle;
    idle.idleAfter = 60.0;
    EXPECT_DOUBLE_EQ(idle.Update(0, 100.0), 0.0);
    EXPECT_FALSE(idle.Paused()) << "just emptied";
    EXPECT_DOUBLE_EQ(idle.Update(0, 159.0), 0.0);
    EXPECT_FALSE(idle.Paused()) << "59 s empty";
    idle.Update(0, 160.0);
    EXPECT_TRUE(idle.Paused()) << "60 s empty";
    idle.Update(0, 5000.0);
    EXPECT_TRUE(idle.Paused());
    EXPECT_DOUBLE_EQ(idle.Update(1, 7360.0), 7200.0) << "a connection: the pause (from 160 s) ends and is reported once";
    EXPECT_FALSE(idle.Paused());
    EXPECT_DOUBLE_EQ(idle.Update(1, 7400.0), 0.0) << "reported once";
    idle.Update(0, 7500.0);
    EXPECT_DOUBLE_EQ(idle.Update(1, 7530.0), 0.0) << "a short gap between players: no pause";
    idle.Update(0, 7600.0);
    EXPECT_FALSE(idle.Paused()) << "the empty time starts again from the last leave";
    ServerIdle never;
    never.idleAfter = 0.0;
    never.Update(0, 0.0);
    never.Update(0, 1e6);
    EXPECT_FALSE(never.Paused()) << "idle_pause_seconds = 0: never";
}

TEST(HostClaims, TheHostsOwnTeamCountsOnlineForDecay) {
    const bool was = gHeadless;
    const std::string me = PlayerId_Local();
    int hostTeam = Teams_Of(me);
    if (!hostTeam) hostTeam = Teams_CreateSolo(me, "host decay test");
    ASSERT_GT(hostTeam, 0);
    std::string why;
    const int64_t made = 1000000, away = made + kClaimDecaySeconds + 1;
    const auto make = [&](int team) { return Claims_Make(team, 3, "testbody", Vector3{}, kClaimRadius, made, why); };
    Claims_Reset();
    ASSERT_NE(make(hostTeam), 0u);
    gHeadless = true; // a dedicated server: no local player
    EXPECT_EQ(Claims_Update(DecayOnlineTeams({}), away), 1) << "nobody online: the claim decays";
    Claims_Reset();
    ASSERT_NE(make(hostTeam), 0u);
    gHeadless = false; // a listen host: its own team is online
    EXPECT_EQ(Claims_Update(DecayOnlineTeams({}), away), 0) << "the host's claim stays fresh";
    Claims_Reset();
    ASSERT_NE(make(hostTeam), 0u);
    Session s; s.id = 7; s.uuid = me; s.online = true;
    gHeadless = true;
    EXPECT_EQ(Claims_Update(DecayOnlineTeams({ s }), away), 0) << "an online session's team counts";
    Claims_Reset();
    ASSERT_NE(make(hostTeam), 0u);
    s.online = false;
    EXPECT_EQ(Claims_Update(DecayOnlineTeams({ s }), away), 1) << "an offline session's team does not";
    std::vector<std::string> names; // the graves' list
    gHeadless = true;
    AddHostName(names);
    EXPECT_TRUE(names.empty()) << "a dedicated server has no player";
    gHeadless = false;
    AddHostName(names);
    EXPECT_EQ(names.size(), 1u) << "a listen host's own name";
    gHeadless = was;
}

// (#2734) Frames that drop sim time for 5 s in a row warn once; a second without a drop ends the run (Recovered).
// Percentiles and steps cover the last 60 s.
TEST(ServerPerf, WarnsAfterFiveSecondsOfDropsAndReportsTheRecovery) {
    ServerPerf perf;
    double t = 0.0;
    for (; t < 10.0; t += 1.0 / 60.0) EXPECT_EQ(perf.Update(t, 2.0f, 1, 0.0), ServerPerf::None) << "a healthy minute";
    int warns = 0;
    const double slowFrom = t;
    for (; t < slowFrom + 8.0; t += 0.15) { // 150 ms frames: each drops 0.05 s
        const ServerPerf::Event e = perf.Update(t, 150.0f, 6, 0.05);
        EXPECT_NE(e, ServerPerf::Recovered);
        if (e == ServerPerf::Warn) { ++warns; EXPECT_GE(t - slowFrom, ServerPerf::kWarnAfter); EXPECT_LT(t - slowFrom, ServerPerf::kWarnAfter + 0.2); }
    }
    EXPECT_EQ(warns, 1) << "one warning a run";
    EXPECT_NEAR(perf.droppedTotal, 0.05 * 54, 0.06);
    EXPECT_EQ(perf.Update(t + 0.5, 2.0f, 1, 0.0), ServerPerf::None) << "0.5 s without a drop: the run goes on";
    EXPECT_EQ(perf.Update(t + 1.2, 2.0f, 1, 0.0), ServerPerf::Recovered) << "over 1 s without a drop: recovered";
    EXPECT_NEAR(perf.lastRunDropped, perf.droppedTotal, 1e-9);
    EXPECT_NEAR(perf.lastRunSeconds, 7.95, 0.2);
    EXPECT_FLOAT_EQ(perf.WorkPercentile(1.0), 150.0f);
    EXPECT_FLOAT_EQ(perf.WorkPercentile(0.0), 2.0f);
    ServerPerf brief;
    for (double u = 0.0; u < 3.0; u += 0.15) EXPECT_EQ(brief.Update(u, 150.0f, 6, 0.05), ServerPerf::None) << "a 3 s hitch: no warning";
    EXPECT_EQ(brief.Update(10.0, 2.0f, 1, 0.0), ServerPerf::None) << "and no recovery line for a run that never warned";
    for (double u = 10.0; u < 80.0; u += 1.0 / 60.0) brief.Update(u, 4.0f, 1, 0.0);
    EXPECT_FLOAT_EQ(brief.WorkPercentile(0.95), 4.0f) << "the slow frames left the 60 s window";
    EXPECT_NEAR(brief.StepsPerFrame(), 1.0, 1e-9);
    EXPECT_NEAR(brief.FramesPerSecond(), 60.0, 0.5);
}

TEST(HostTimeout, ALoadingClientGetsLongerThanOneInTheGame) { // (#1033)
    EXPECT_DOUBLE_EQ(Host_SilenceLimit(true, true), 15.0) << "in the game: pings every second, 15 s of silence is gone";
    EXPECT_GE(Host_SilenceLimit(true, false), 60.0) << "joined, still loading: one long frame (~37 s on the runner) must not drop it";
    EXPECT_DOUBLE_EQ(Host_SilenceLimit(false, false), 15.0) << "not joined yet: the usual limit (Hello has its own)";
}

// (#1868) The held item counts only when the server's copy of the player's inventory has it (creative players excepted), and
// stops counting once it leaves the inventory.
TEST(HostLoadout, TheHeldItemCountsOnlyWhenThePlayerHasIt) {
    const uint32_t id = 0xF1868u;
    Session s;
    s.id = id;
    s.loadout.session = id;
    s.loadout.held = "unit_pickaxe";
    sessions.push_back(s);
    Remote& r = remotes[id];
    EXPECT_EQ(HeldItem(id), "") << "claimed, not in the inventory: bare hands";
    r.inventory.grid()[3] = InvSlot{ "unit_pickaxe", 100, 0.0f };
    EXPECT_EQ(HeldItem(id), "unit_pickaxe") << "in the inventory";
    r.inventory.grid()[3] = InvSlot{};
    EXPECT_EQ(HeldItem(id), "") << "it left the inventory after the loadout came";
    r.creative = true;
    EXPECT_EQ(HeldItem(id), "unit_pickaxe") << "creative: any Catalog item";
    EXPECT_EQ(HeldItem(id + 1), "") << "no such session";
    remotes.erase(id);
    sessions.pop_back();
}

// (#5840) A remote's stagger ends by the sim time passed, so a later hit staggers him again, and worn poise comes back.
TEST(HostDefence, RemoteStaggerEndsAndPoiseRecovers) {
    ASSERT_TRUE(Combat3_On());
    ASSERT_TRUE(remotes.empty());
    const uint32_t id = 0xF5840u;
    Scene& world = UnitTest::FieldOnlyScene();
    Remote& r = remotes[id];
    DamageEvent heavy; heavy.amount = 1.0f; heavy.poise = 1000.0f;
    auto pass = [&](int seconds) { r.tick = SimTick() - seconds * kSimHz; StepRemotes(world); };
    EXPECT_TRUE(Combat_DamageFor(r.survival, r.player, heavy).staggered);
    pass(2); // the stagger ends
    EXPECT_FALSE(Poise_Staggered(r.survival.poise));
    pass(2); // and the immune window after it
    EXPECT_TRUE(Combat_DamageFor(r.survival, r.player, heavy).staggered);
    EXPECT_EQ(r.survival.staggers, 2);
    pass(2); pass(2);
    DamageEvent light; light.amount = 1.0f; light.poise = 5.0f;
    Combat_DamageFor(r.survival, r.player, light);
    EXPECT_LT(r.survival.poise.value, r.survival.poise.max);
    pass(10);
    EXPECT_FLOAT_EQ(r.survival.poise.value, r.survival.poise.max);
    remotes.erase(id);
}

// (#5840) A staggered remote walks at the stagger slow on the host, as the local path does.
TEST(HostDefence, RemoteStaggerSlowsHostWalk) {
    ASSERT_TRUE(Combat1_On());
    ASSERT_TRUE(Combat3_On());
    ASSERT_TRUE(remotes.empty());
    const uint32_t id = 0xF5841u;
    Scene& world = UnitTest::FieldOnlyScene();
    Remote& r = remotes[id];
    auto walk = [&] {
        MsgInput m; m.held = 1ull << (int)Act::Forward; m.tick = (uint32_t)SimTick();
        r.inputs.push_back(m);
        r.tick = SimTick() - 1;
        StepRemotes(world);
    };
    walk();
    EXPECT_FLOAT_EQ(r.player.statusSpeed, 1.0f);
    DamageEvent heavy; heavy.amount = 1.0f; heavy.poise = 1000.0f;
    ASSERT_TRUE(Combat_DamageFor(r.survival, r.player, heavy).staggered);
    walk(); // one tick: the stagger is still on
    EXPECT_FLOAT_EQ(r.player.statusSpeed, PoiseTune::kPlayerStaggerSlow);
    remotes.erase(id);
}

TEST(HostDefence, RemoteStaggerSentOnceFromStepRemotes) { // (#5840) a stagger from a non-ApplyRemoteHit source is reported once
    ASSERT_TRUE(Combat3_On());
    ASSERT_TRUE(remotes.empty());
    const uint32_t id = 0xF5842u;
    Scene& world = UnitTest::FieldOnlyScene();
    Remote& r = remotes[id];
    DamageEvent heavy; heavy.amount = 1.0f; heavy.poise = 1000.0f;
    ASSERT_TRUE(Combat_DamageFor(r.survival, r.player, heavy).staggered);
    StepRemotes(world);
    EXPECT_EQ(r.staggersSent, 1);
    StepRemotes(world); // no new stagger: not sent again
    EXPECT_EQ(r.staggersSent, 1);
    remotes.erase(id);
}

// (#5300) A remote's strain and taint fade on the server by the sim time passed, with no input from it.
TEST(HostMagic, RemoteStrainAndTaintDrainOnTheServer) {
    ASSERT_TRUE(Magic_Enabled());
    ASSERT_TRUE(remotes.empty());
    const uint32_t id = 0xF5300u;
    Scene& world = UnitTest::FieldOnlyScene();
    Remote& r = remotes[id];
    r.magic.strain = 50.0f; r.magic.forbidden.taint = 50.0f;
    r.tick = SimTick() - 18 * kSimHz;
    StepRemotes(world);
    EXPECT_NEAR(r.magic.strain, 44.0f, 1e-2f); // a full bar in 300 s
    EXPECT_NEAR(r.magic.forbidden.taint, 49.0f, 1e-2f); // a full bar in 1800 s
    StepRemotes(world); // no sim time since: nothing more
    EXPECT_NEAR(r.magic.strain, 44.0f, 1e-2f);
    EXPECT_NE(Host_TestMagicText(id).find("magic_burden 44.000"), std::string::npos) << "what SendMagic sends";
    remotes.erase(id);
}

// (#5300) A remote's mana pool refills on the server, faster on a ley line, slower when burdened, up to its maximum.
TEST(HostMagic, RemotePoolRefillsOnTheServer) {
    ASSERT_TRUE(Magic_Enabled());
    ASSERT_TRUE(remotes.empty());
    static const auto field = std::make_shared<PlanetField>(7u, 100.0f, false); // outlives the mana field built from it
    Scene& world = UnitTest::FieldOnlyScene();
    world.objects.clear();
    auto* body = new Planetoid("refill", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 100.0f);
    body->field = field;
    world.objects.push_back(std::unique_ptr<Object>(body));
    const uint32_t id = 0xF5301u;
    Remote& r = remotes[id];
    r.player.nearest = body;
    const ManaField* mana = Magic_Field(world);
    ASSERT_NE(mana, nullptr);
    float flow = 0.0f;
    DVec3 best = r.player.position;
    for (int i = 0; i < 4000; ++i) { // the strongest of 4000 spots: on a ley line
        const float y = 1.0f - 2.0f * ((float)i + 0.5f) / 4000.0f, a = 2.39996f * (float)i, w = sqrtf(1.0f - y * y);
        r.player.position = DVec3(101.0f * w * cosf(a), 101.0f * y, 101.0f * w * sinf(a));
        uint64_t net = 0; Vector3 local{}; double scale = 1.0;
        ASSERT_TRUE(RemoteLocal(r, net, local, scale));
        if (const float here = MagicSight_Flow(*mana, local); here > flow) { flow = here; best = r.player.position; }
    }
    r.player.position = best;
    ASSERT_GE(flow, 0.02f); // enough to tell it from the base rate below
    r.magic.pool = 10.0f; r.magic.poolMax = 100.0f;
    r.tick = SimTick() - 10 * kSimHz;
    StepRemotes(world);
    const float onLine = 10.0f + 10.0f * 0.5f * (1.0f + 3.0f * std::min(flow, 2.0f));
    EXPECT_NEAR(r.magic.pool, onLine, 1e-3f);
    r.player.nearest = nullptr; // off the planet: the base rate, 10% slower once Unsettled
    r.magic.pool = 10.0f; r.magic.burden = 25.0f;
    r.tick = SimTick() - 10 * kSimHz;
    StepRemotes(world);
    EXPECT_NEAR(r.magic.pool, 14.5f, 1e-2f);
    r.magic.pool = 99.0f;
    r.tick = SimTick() - 10 * kSimHz;
    StepRemotes(world);
    EXPECT_FLOAT_EQ(r.magic.pool, 100.0f);
    // Drift alone (refill, strain drain, taint fade) is not resent; a cast-sized change is.
    r.magic.pool = 40.0f; r.magic.strain = 30.0f; r.magic.forbidden.taint = 20.0f;
    EXPECT_FALSE(MagicDue(r).empty()) << "never sent";
    MagicMarkSent(r);
    for (int i = 0; i < 3; ++i) {
        r.tick = SimTick() - 7 * kSimHz;
        StepRemotes(world);
        EXPECT_TRUE(MagicDue(r).empty()) << "drift only";
    }
    EXPECT_GT(r.magic.pool, 45.0f);
    EXPECT_LT(r.magic.strain, 25.0f);
    r.magic.pool -= 12.0f; // a cast
    EXPECT_FALSE(MagicDue(r).empty());
    MagicMarkSent(r);
    Strain_Add(r.magic, 6.0f);
    EXPECT_FALSE(MagicDue(r).empty());
    remotes.erase(id);
    world.objects.clear();
}

// (#3668) The server's survival step for a joined player in a CO2 pocket: 3x the oxygen drain, 1x with the draught or the affix.
TEST(HostMagic, GasProtectionReachesAJoinedPlayer) {
    ASSERT_TRUE(remotes.empty());
    ASSERT_TRUE(Armour_Load());
    CaveGas_Reset();
    Scene& world = UnitTest::FieldOnlyScene();
    world.objects.clear();
    auto* body = new Planetoid("gas", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 100.0f);
    world.objects.push_back(std::unique_ptr<Object>(body));
    CaveGasPocket p; p.centre = { 0, 101.0f, 0 }; p.up = { 0, 1, 0 }; p.radius = 10.0f; p.kind = CaveGasKind::CO2;
    CaveGas_TestAdd(*body, p);
    const uint32_t id = 0xF3668u;
    Remote& r = remotes[id];
    r.player.nearest = body;
    r.player.position = DVec3(0.0, 100.0, 0.0);
    auto used = [&] {
        r.survival.oxygen = 100.0f;
        RemoteSurvivalStep(world, r, PlayerInput::None(), 1.0f);
        EXPECT_TRUE(r.survival.inGas);
        EXPECT_FALSE(r.survival.breathable);
        return 100.0f - r.survival.oxygen;
    };
    const float normal = r.survival.oxygenDrainPerSec / Potion_Suit(r.potions, r.suitStats).oxygen;
    EXPECT_NEAR(used(), 3.0f * normal, 1e-3f);
    r.potions.left[(int)PotionEffect::GasFilter] = 30.0f;
    EXPECT_NEAR(used(), normal, 1e-3f) << "the draught";
    r.potions.left.clear();
    Armour_Dress(r.survival.worn, "leather");
    r.survival.worn.data[1] = ItemData::Set(r.survival.worn.data[1], "a", "gas_filter:1000");
    EXPECT_NEAR(used(), normal, 1e-3f) << "the affix on the server's copy of the worn armour";
    remotes.erase(id);
    world.objects.clear();
    CaveGas_Reset();
}

// (#3668) The server's survival step for a joined player in vacuum: the 60 s grace lapses without a rating, the affix on the
// server's copy of the worn armour (or the draught) holds it, and taking the affix off restarts the grace.
TEST(HostMagic, VacuumRatingReachesAJoinedPlayer) {
    ASSERT_TRUE(remotes.empty());
    ASSERT_TRUE(Armour_Load());
    Scene& world = UnitTest::FieldOnlyScene();
    world.objects.clear(); // no atmosphere on the shared scene, so the player is in vacuum
    Remote& r = remotes[0xF3669u];
    r.player.position = DVec3(0.0, 100.0, 0.0);
    auto step61 = [&] {
        r.survival.health = 100.0f; r.survival.oxygen = 100.0f; r.survival.vacuumTime = 0.0f;
        for (int i = 0; i < 61; ++i) RemoteSurvivalStep(world, r, PlayerInput::None(), 1.0f);
        return r.survival.health;
    };
    step61();
    EXPECT_TRUE(r.survival.inVacuum);
    EXPECT_LT(step61(), 99.0f); // the 60 s grace lapses
    Armour_Dress(r.survival.worn, "leather");
    r.survival.worn.data[1] = ItemData::Set(r.survival.worn.data[1], "a", "vacuum_seal:1000");
    EXPECT_FLOAT_EQ(step61(), 100.0f) << "the affix on the server's copy of the worn armour";
    EXPECT_LT(r.survival.oxygen, 100.0f); // a rating is not air
    r.survival.worn.data[1] = ItemData::Set(r.survival.worn.data[1], "a", ""); // taking it off starts the grace
    r.survival.health = 100.0f; r.survival.oxygen = 100.0f; // vacuumTime stays as it is (0)
    for (int i = 0; i < 60; ++i) RemoteSurvivalStep(world, r, PlayerInput::None(), 1.0f);
    EXPECT_FLOAT_EQ(r.survival.health, 100.0f);
    RemoteSurvivalStep(world, r, PlayerInput::None(), 1.0f);
    EXPECT_LT(r.survival.health, 99.0f);
    r.potions.left[(int)PotionEffect::VacuumSeal] = 100.0f; // the draught on the server
    EXPECT_FLOAT_EQ(step61(), 100.0f);
    EXPECT_LT(r.survival.oxygen, 100.0f);
    r.potions.left.clear();
    remotes.erase(0xF3669u);
    world.objects.clear();
}

// (#3906) A joined player's food ages on the server; the rot and the freshness reach the client's copy by the deltas.
TEST(HostServer, AJoinedPlayersFoodSpoilsAndItsClientFollows) {
    Remote r;
    r.inventory.addAmount("berries", 3.0, 0.0f, true, 100);
    Inventory client;
    ApplyInventoryDelta(client, MsgInventoryDelta{ "berries", 3.0 }); // (a full shelf life until the server says)
    NetWriter w; NetWrite(w, ItemDelta(r.inventory, "berries", 1.0));
    NetReader rd(w.bytes.data() + 1, w.bytes.size() - 1);
    MsgInventoryDelta d;
    ASSERT_TRUE(NetRead(rd, d));
    EXPECT_EQ(d.fresh, 100);
    d.amount = 0.0;
    ApplyInventoryDelta(client, d);
    EXPECT_EQ(client.freshOf("berries"), 100);

    SpoilRemote(0, r, 40);
    client.ageMirror(40);
    EXPECT_EQ(r.inventory.freshOf("berries"), 60);
    EXPECT_EQ(client.freshOf("berries"), 60) << "in step between deltas";

    client.ageMirror(1000);
    EXPECT_EQ(client.amount("berries"), 3.0) << "a client never rots its own copy";
    SpoilRemote(0, r, 60);
    EXPECT_EQ(r.inventory.amount("berries"), 0.0);
    EXPECT_EQ(r.inventory.amount("rot"), 3.0);
    ApplyInventoryDelta(client, ItemDelta(r.inventory, "berries", -3.0));
    ApplyInventoryDelta(client, ItemDelta(r.inventory, "rot", 3.0));
    EXPECT_EQ(client.amount("berries"), 0.0);
    EXPECT_EQ(client.amount("rot"), 3.0);
}

// (#5327) The server counts a study only for a sighted player, on a target it finds itself, and not twice in one hold.
TEST(HostMagic, StudyIsCheckedAndCountedByTheServer) {
    ASSERT_TRUE(Magic_Enabled());
    ASSERT_TRUE(remotes.empty());
    static const auto field = std::make_shared<PlanetField>(7u, 100.0f, false);
    Scene& world = UnitTest::FieldOnlyScene();
    world.objects.clear();
    auto* body = new Planetoid("study", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 100.0f);
    body->field = field;
    world.objects.push_back(std::unique_ptr<Object>(body));
    const uint32_t id = 0xF5327u;
    Remote& r = remotes[id];
    r.player.nearest = body;
    r.player.position = DVec3(0.0, 101.0, 0.0);
    const MsgStudy rock{ 2, 0, { 0.0f, 100.0f, 0.0f } };
    const std::string type = MagicSight_RockType(*field, { 0.0f, 100.0f, 0.0f });
    ASSERT_FALSE(type.empty());
    EXPECT_FALSE(Host_Study(world, id, r, rock)) << "no sight";
    r.magic.sight = true;
    EXPECT_FALSE(Host_Study(world, id, r, { 2, 0, { 0.0f, -100.0f, 0.0f } })) << "out of reach";
    EXPECT_FALSE(Host_Study(world, id, r, { 0, 12345, {} })) << "no such creature";
    EXPECT_FALSE(Host_Study(world, id, r, { 1, 12345, { 0.0f, 1.0f, 0.0f } })) << "no such node";
    EXPECT_TRUE(r.magic.studied.empty());
    Session s; s.id = id; s.uuid = PlayerId_FromName("unit-study"); sessions.push_back(s);
    const int team = Teams_CreateSolo(s.uuid, "unit-study");
    Research_Team(team) = ResearchState{};
    EXPECT_TRUE(Host_Study(world, id, r, rock));
    EXPECT_EQ(r.magic.studied[type], 1);
    EXPECT_DOUBLE_EQ(Research_Team(team).insight, kInsightPerStudy) << "(#3666) a joined player's study gives their team insight";
    sessions.pop_back(); Research_Team(team) = ResearchState{};
    EXPECT_FALSE(Host_Study(world, id, r, rock)) << "within the same hold's time";
    EXPECT_EQ(r.magic.studied[type], 1);
    r.potions.left[(int)PotionEffect::NightVision] = 30.0f;
    r.tick = SimTick() - 10 * kSimHz;
    StepRemotes(world);
    EXPECT_NEAR(Potion_Left(r.potions, (int)PotionEffect::NightVision), 20.0f, 0.1f) << "potion timers run on the server";
    remotes.erase(id);
    world.objects.clear();
}

TEST(HostMagic, SpendItemIsCheckedByTheServer) {
    ASSERT_TRUE(Magic_Enabled());
    ASSERT_TRUE(remotes.empty());
    UnitTest::EnsureItemDB();
    ASSERT_TRUE(Tome_Load());
    static const auto field = std::make_shared<PlanetField>(7u, 100.0f, false);
    Scene& world = UnitTest::FieldOnlyScene();
    world.objects.clear();
    auto* body = new Planetoid("spend", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 100.0f);
    body->field = field;
    world.objects.push_back(std::unique_ptr<Object>(body));
    const uint32_t id = 0xF5329u;
    Remote& r = remotes[id];
    r.player.nearest = body;
    r.player.position = DVec3(0.0, 101.0, 0.0);
    r.inventory.add("iron_ingot", 2);
    Session s; s.id = id; s.uuid = PlayerId_FromName("unit-spend"); sessions.push_back(s);
    const int team = Teams_CreateSolo(s.uuid, "unit-spend");
    EXPECT_FALSE(Host_SpendItem(world, id, r, "iron_ingot")) << "no research_table page";
    EXPECT_EQ(r.inventory.count("iron_ingot"), 2);
    EXPECT_TRUE(r.magic.aspects.empty());
    Tome_Team(team).pages.insert("research_table");
    EXPECT_FALSE(Host_SpendItem(world, id, r, "iron_ingot")) << "no table nearby";
    EXPECT_EQ(r.inventory.count("iron_ingot"), 2);
    EXPECT_TRUE(r.magic.aspects.empty());
    sessions.pop_back();
    remotes.erase(id);
    world.objects.clear();
}

// (#5327) The first find, the shrine's night and a circle's hand-take change the server's copy of a joined player.
TEST(HostMagic, FindShrineAndCircleStrainAreTheServers) {
    ASSERT_TRUE(Magic_Enabled());
    ASSERT_TRUE(remotes.empty());
    ASSERT_TRUE(Tome_Load()); // aspects: Transmute_Points / Transmute_HandStrain read Aspects_Of
    ASSERT_TRUE(Transmute_Load());
    UnitTest::EnsureItemDB();
    static const auto field = std::make_shared<PlanetField>(7u, 47000.0f, false); // start-planet size: a small one has no ley node
    Scene& world = UnitTest::FieldOnlyScene();
    world.objects.clear();
    auto* body = new Planetoid("events", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 47000.0f);
    body->field = field;
    body->plots = std::make_unique<PlotSet>();
    world.objects.push_back(std::unique_ptr<Object>(body));
    const Vector3 sun = world.sunDirection;
    const uint32_t id = 0xF5328u;
    Remote& r = remotes[id];
    r.player.nearest = body;
    r.player.position = DVec3(0.0, 60000.0, 0.0); // far above the ground: no node under it
    Host_RemoteMagicEvents(world, id, r, 0.0f);
    EXPECT_FALSE(r.magic.found);
    const ManaField* mana = Magic_Field(world);
    ASSERT_NE(mana, nullptr);
    std::vector<ManaNode> nodes;
    mana->nodesNear({ 0.0f, 1.0f, 0.0f }, 6000.0f, nodes);
    ASSERT_FALSE(nodes.empty());
    const Vector3 n = nodes[0].dir;
    const float ground = field->radius + field->elevation(n, 2.0f) + 1.0f;
    r.player.position = DVec3(n.x * ground, n.y * ground, n.z * ground);
    Host_RemoteMagicEvents(world, id, r, 0.0f);
    EXPECT_TRUE(r.magic.found) << "standing on a node";
    EXPECT_NE(Host_TestMagicText(id).find("magic_found 1"), std::string::npos) << "what SendMagic sends";
    const bool itemKnown = itemDB.find(kFirstSightPage) != nullptr;
    EXPECT_EQ(r.inventory.count(kFirstSightPage), itemKnown ? 1 : 0);
    Host_RemoteMagicEvents(world, id, r, 0.0f);
    EXPECT_EQ(r.inventory.count(kFirstSightPage), itemKnown ? 1 : 0) << "the page comes once";

    // A night in a shrine's ward.
    Plot* plot = body->plots->createAt(1, Vector3{ 0.0f, 47000.0f, 0.0f });
    ASSERT_NE(plot, nullptr);
    ASSERT_GE(plot->place(Part{ PartType::Shrine, { 0, 0, 0 }, 0, 0 }), 0);
    r.player.position = DVec3(plot->toBody(Vector3{ 0.5f, 0.75f, 0.5f }));
    r.magic.burden = 30.0f;
    world.sunDirection = { 0.0f, -1.0f, 0.0f };
    Host_RemoteMagicEvents(world, id, r, 60.0f);
    EXPECT_FLOAT_EQ(r.magic.burden, 30.0f) << "not before dawn";
    world.sunDirection = { 0.0f, 1.0f, 0.0f };
    Host_RemoteMagicEvents(world, id, r, 1.0f);
    EXPECT_FLOAT_EQ(r.magic.burden, 20.0f);

    // Taking a circle's output: strain, then a backlash.
    Host_CircleStrain(0, id, r, "iron_ingot", 10); // (the take through the factory: scenario net/magic-state)
    EXPECT_FLOAT_EQ(r.magic.strain, Transmute_HandStrain("iron_ingot", 10));
    r.magic.strain = 90.0f; r.magic.pool = 50.0f; r.survival.health = 100.0f;
    Host_CircleStrain(0, id, r, "iron_ingot", 20);
    EXPECT_FLOAT_EQ(r.magic.pool, 0.0f);
    EXPECT_LT(r.survival.health, 100.0f);
    world.sunDirection = sun;
    remotes.erase(id);
    world.objects.clear();
}

// (#2596) A held focus casts, never blocks.
TEST(SpellHost, RemoteHoldingFocusNeverBlocks) {
    ASSERT_TRUE(Foci_Load());
    const uint64_t rmb = 1ull << (int)Act::Secondary;
    EXPECT_TRUE(Host_BlocksWith(rmb, "wooden_shield")); EXPECT_TRUE(Host_BlocksWith(rmb, ""));
    EXPECT_FALSE(Host_BlocksWith(rmb, "wand")); EXPECT_FALSE(Host_BlocksWith(rmb, "staff")); EXPECT_FALSE(Host_BlocksWith(0, ""));
    const uint32_t id = 0xF2596u; Session s; s.id = id; s.loadout.session = id; s.loadout.held = "wand"; sessions.push_back(s);
    Remote& r = remotes[id]; ASSERT_GE(r.inventory.addInstance("wand", "b=7"), 0);
    HostSpellCaster c; ASSERT_TRUE(Host_SpellCaster(id, c));
    EXPECT_EQ(c.held, "wand"); EXPECT_EQ(c.heldData, "b=7"); EXPECT_EQ(c.magic, &r.magic); EXPECT_EQ(c.survival, &r.survival); EXPECT_EQ(c.inventory, &r.inventory); EXPECT_EQ(c.player, &r.player);
    EXPECT_EQ(c.body, 0u) << "not on a body";
    EXPECT_FALSE(Host_SpellCaster(id + 1, c)) << "no such session";
    Vector3 at{}; EXPECT_FALSE(Host_SpellTouch(id, 0x123456789ull, Vector3{ 0, 0, 0 }, 3.0f, at)) << "no such creature";
    remotes.erase(id); sessions.pop_back();
}

TEST(HostDefence, RemoteParryPaysXp) {
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    SetAnimalTargets(UnitTest::FieldOnlyScene());
    // installs the hook gAnimalDamageRemote; it never touches the scene with RAYLIBGAME_JOIN_CREATURE unset
    // and no online sessions
    const uint32_t id = 77;
    Remote& r = remotes[id];
    r.survival.parryStartedAt = SimTime();
    r.survival.blocking = true;
    r.lastHeld = 0;
    DamageEvent e;
    e.amount = 12.0f;
    e.hasSource = true;
    e.source = DVec3(0, 0, 5); // the player stands at the origin facing +z, so the source is in front
    const RemoteHit rh = gAnimalDamageRemote(id, e);
    EXPECT_TRUE(rh.known);
    EXPECT_TRUE(rh.parried);
    EXPECT_NEAR(r.skills.xp["shields"], 10.8, 1e-9); // "xp shields parry 6" x tier-2 scale 1.8 x worldXpRate 1.0
    EXPECT_TRUE(r.skillsDirty);
    EXPECT_TRUE(r.survival.blocking); // the old hook overwrote it from lastHeld
    remotes.erase(id);
}

TEST(HostServer, MachinePlacePaysOnceAcrossSaveRoundTrip) { // (#3361) joined place pays once; a removal blocks the next place, even across a record write/read
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    const uint32_t id = 81;
    Remote& r = remotes[id];
    auto xp = [&] { auto it = r.skills.xp.find("engineering"); return it == r.skills.xp.end() ? 0.0 : it->second; };
    RemoteMachinePlace(id, 7);
    EXPECT_NEAR(xp(), 5.0 * worldXpRate, 1e-9) << "first place of type 7 pays 5 XP";
    RemoteNoteMachineRemoved(id, 7);
    { SkillState loaded; std::istringstream in(Skills_SaveText(r.skills)); std::string line; while (std::getline(in, line)) EXPECT_TRUE(Skills_LoadLine(loaded, line.c_str())); r.skills = loaded; } // a player-record write and read
    double before = xp();
    RemoteMachinePlace(id, 7);
    EXPECT_NEAR(xp() - before, 0.0, 1e-9) << "re-placing a removed type 7 pays 0, credit kept across the save";
    before = xp();
    RemoteMachinePlace(id, 7);
    EXPECT_NEAR(xp() - before, 5.0 * worldXpRate, 1e-9) << "the one credit is spent, so the next place pays again";
    r.creative = true;
    RemoteNoteMachineRemoved(id, 9);
    before = xp();
    RemoteMachinePlace(id, 9);
    EXPECT_NEAR(xp() - before, 0.0, 1e-9) << "creative pays nothing";
    r.creative = false;
    RemoteMachinePlace(id, 9);
    EXPECT_NEAR(xp() - before, 5.0 * worldXpRate, 1e-9) << "the creative removal spent no credit";
    remotes.erase(id);
}

// (#3685) A held hit is judged when due, against the press that arrived meanwhile; a dead defender's is dropped.
TEST(HostDefence, HeldHitWaitsForTheDefender) {
    if (!Combat4_On()) return;
    const uint32_t id = 78;
    Remote& r = remotes[id];
    DamageEvent e; e.amount = 12.0f; e.hasSource = true; e.source = DVec3(0, 0, 5);
    const double now = SimTime();
    HoldRemoteHit(id, e, nullptr, now + 0.1);
    ResolveHeldHits(now);
    EXPECT_EQ(heldHits.size(), 1u) << "not due";
    r.survival.parryStartedAt = now + 0.05; // after the strike
    ResolveHeldHits(now + 0.1);
    EXPECT_TRUE(heldHits.empty());
    EXPECT_EQ(r.survival.parries, 1);
    const float health = r.survival.health;
    HoldRemoteHit(id, e, nullptr, now + 0.1);
    r.survival.dead = true;
    ResolveHeldHits(now + 0.1);
    EXPECT_TRUE(heldHits.empty());
    EXPECT_FLOAT_EQ(r.survival.health, health);
    r.survival.dead = false; r.survival.parryStartedAt = -1e9;
    HoldRemoteHit(id, e, nullptr, now + 0.1);
    ResolveHeldHits(now, id); // leaving: it lands at once
    EXPECT_TRUE(heldHits.empty());
    EXPECT_LT(r.survival.health, health);
    remotes.erase(id);
}
// (#3685) Disconnect: Drop resolves only the leaving session's held hits (due far ahead), then erases it; the other player's hit stays held.
TEST(HostDefence, DropResolvesOnlyTheLeavingPlayersHeldHits) {
    if (!Combat4_On()) return;
    const uint32_t id1 = 0xD9001, id2 = 0xD9002, conn = 0xD9001;
    DamageEvent e; e.amount = 12.0f; e.hasSource = true; e.source = DVec3(0, 0, 5);
    const double now = SimTime();
    remotes.erase(id1); remotes.erase(id2);
    Remote& r1 = remotes[id1]; Remote& r2 = remotes[id2];
    const float health2 = r2.survival.health;
    Session s1; s1.id = id1; s1.name = "leaver"; s1.conn = conn; s1.online = true;
    Session s2; s2.id = id2; s2.name = "stayer"; s2.conn = 0xD9002; s2.online = true;
    sessions.push_back(s1); sessions.push_back(s2);
    Peer p; p.session = id1; p.joined = true; peers[conn] = p;
    HoldRemoteHit(id1, e, nullptr, now + 60.0);
    HoldRemoteHit(id2, e, nullptr, now + 60.0);
    ASSERT_EQ(heldHits.size(), 2u);
    Drop(conn, NetBye::Quit);
    EXPECT_EQ(heldHits.size(), 1u) << "only the leaver's held hit was resolved";
    EXPECT_EQ(heldHits[0].session, id2);
    EXPECT_EQ(remotes.find(id1), remotes.end()) << "the leaver is erased after its hits land";
    EXPECT_FLOAT_EQ(remotes[id2].survival.health, health2) << "the stayer's hit has not landed";
    remotes.erase(id2);
    sessions.erase(std::remove_if(sessions.begin(), sessions.end(), [&](const Session& s) { return s.id == id1 || s.id == id2; }), sessions.end());
    peers.erase(conn);
    heldHits.clear();
}

// (#3685) A held hit takes a dodge or a block from the strike or from the judging time (Planner, board 16480).
TEST(HostDefence, HeldHitKeepsEarlyDodgeAndBlock) {
    if (!Combat4_On()) return;
    enum class Def { None, Dodge, Block };
    enum class When { Early, Late };
    const uint32_t id = 79;
    DamageEvent e; e.amount = 12.0f; e.hasSource = true; e.source = DVec3(0, 0, 5);
    // One strike at `rtt`; Early: the defence is up at the strike and over after it; Late: it starts after the strike.
    struct Out { RemoteHit atStrike; float lost, spent; };
    auto run = [&](int rtt, Def def, When when) {
        remotes.erase(id);
        Remote& r = remotes[id];
        r.player.position = DVec3{ 0, 0, 0 }; r.player.up = Vector3{ 0, 1, 0 }; r.player.forward = Vector3{ 0, 0, 1 };
        auto set = [&](bool on) {
            if (def == Def::Dodge) r.survival.dodgeInvuln = on ? DefenseTune::kDodgeInvuln : 0.0f;
            if (def == Def::Block) r.survival.blocking = on;
        };
        const float health = r.survival.health, stamina = r.survival.stamina;
        Host_TestSetPing(rtt);
        set(when == When::Early);
        Out o; o.atStrike = RemoteStrike(id, e);
        if (rtt > 0) {
            EXPECT_EQ(heldHits.size(), 1u) << "held";
            set(when == When::Late);
            ResolveHeldHits(SimTime() + Combat_ParryHoldSec(rtt));
        }
        EXPECT_TRUE(heldHits.empty());
        o.lost = health - r.survival.health; o.spent = stamina - r.survival.stamina;
        return o;
    };
    for (int rtt : { 150, 200 }) {
        const Out none = run(rtt, Def::None, When::Early);
        EXPECT_GT(none.lost, 0.0f) << "neither: the full hit";
        EXPECT_FLOAT_EQ(none.spent, 0.0f);
        const Out atOnce = run(0, Def::Block, When::Early);
        for (When when : { When::Early, When::Late }) {
            EXPECT_FLOAT_EQ(run(rtt, Def::Dodge, when).lost, 0.0f) << "dodge, rtt " << rtt << " late " << (when == When::Late);
            const Out block = run(rtt, Def::Block, when);
            EXPECT_FLOAT_EQ(block.lost, atOnce.lost) << "block, rtt " << rtt << " late " << (when == When::Late);
            EXPECT_FLOAT_EQ(block.spent, atOnce.spent) << "charged once";
            EXPECT_LT(block.lost, none.lost);
        }
    }
    // RTT 0: judged at the strike, nothing held; a defence raised after it does nothing.
    const Out early = run(0, Def::Dodge, When::Early), late = run(0, Def::Dodge, When::Late);
    EXPECT_TRUE(early.atStrike.known); EXPECT_TRUE(early.atStrike.dodged);
    EXPECT_TRUE(late.atStrike.known); EXPECT_FALSE(late.atStrike.dodged);
    EXPECT_TRUE(run(0, Def::Block, When::Early).atStrike.blocked);
    EXPECT_FALSE(run(0, Def::Block, When::Late).atStrike.blocked);
    Host_TestSetPing(-1);
    remotes.erase(id);
}

// (#3685) Held hits: parry, then dodge, then block; blocking and facing come from one moment.
TEST(HostDefence, HeldHitOrderAndOneMoment) {
    if (!Combat4_On()) return;
    SurvivalState sv; Player p;
    p.position = DVec3{ 0, 0, 0 }; p.up = Vector3{ 0, 1, 0 }; p.forward = Vector3{ 0, 0, 1 };
    DamageEvent e; e.amount = 12.0f; e.hasSource = true; e.source = DVec3(0, 0, 5);
    const double now = SimTime();
    StrikeDefence both; both.dodging = true; both.guarding = true; both.shieldStops = 0.75f;
    sv.parryStartedAt = now - 0.05;
    const DamageResult parried = Combat_DamageFor(sv, p, e, nullptr, now, &both);
    EXPECT_TRUE(parried.parried); EXPECT_FALSE(parried.dodged); EXPECT_FALSE(parried.blocked);
    sv.parryStartedAt = -1e9; sv.parryLanded = false;
    const DamageResult dodged = Combat_DamageFor(sv, p, e, nullptr, now, &both);
    EXPECT_TRUE(dodged.dodged); EXPECT_FALSE(dodged.blocked);
    EXPECT_FLOAT_EQ(sv.stamina, 100.0f) << "a dodged hit charges no block";
    // At the strike: blocking, facing away. At judging: facing it, block down.
    sv.blocking = true; p.forward = Vector3{ 0, 0, -1 };
    const StrikeDefence away = Combat_DefenceNow(sv, p, e);
    EXPECT_FALSE(away.guarding);
    sv.blocking = false; p.forward = Vector3{ 0, 0, 1 };
    EXPECT_FALSE(Combat_DamageFor(sv, p, e, nullptr, now, &away).blocked);
}

TEST(HostStatus, TheHitByteCarriesTheStatusTheHitBrings) {
    DamageEvent heat; heat.type = DamageType::Heat;
    EXPECT_EQ((int)Host_DamageStatusByte(heat), (int)StatusKind::Burn);
    DamageEvent bite; bite.kind = DamageKind::Bite;
    EXPECT_EQ((int)Host_DamageStatusByte(bite), (int)StatusKind::Poison);
    DamageEvent blunt;
    EXPECT_EQ((int)Host_DamageStatusByte(blunt), (int)StatusKind::None);
}

TEST(HostStatus, RemoteStatusTimersDecayHere) {
    const uint32_t id = 0xF4021;
    Remote& r = remotes[id];
    r.survival.status.burn = 2.0f;
    Host_StepRemoteStatus(r, 1.0f);
    EXPECT_NEAR(r.survival.status.burn, 1.0f, 1e-4f);
    r.survival.dead = true;
    r.survival.status.poison = 5.0f;
    Host_StepRemoteStatus(r, 1.0f);
    EXPECT_FLOAT_EQ(r.survival.status.poison, 5.0f) << "a dead player's timers stand still";
    remotes.erase(id);
}

TEST(HostStatus, RemoteStatusDamageLandsUnlessInvulnerable) {
    const uint32_t id = 0xF4022;
    Remote& r = remotes[id];
    r.survival.health = 100.0f;
    r.survival.status.poison = 5.0f;
    Host_StepRemoteStatus(r, 2.0f);
    EXPECT_NEAR(r.survival.health, 100.0f - 2.0f * StatusTune::kPoisonDps, 1e-4f);
    EXPECT_STREQ(r.survival.lastHarm, "poison");
    r.survival.invulnerable = true; // creative
    const float before = r.survival.health;
    Host_StepRemoteStatus(r, 2.0f);
    EXPECT_FLOAT_EQ(r.survival.health, before);
    EXPECT_NEAR(r.survival.status.poison, 1.0f, 1e-4f) << "the timer still runs";
    remotes.erase(id);
}

TEST(HostStatus, RemoteStatusSpeedFollowsChillAndReturnsToOne) {
    const uint32_t id = 0xF4023;
    Remote& r = remotes[id];
    r.survival.status.chill = 2.0f;
    Host_StepRemoteStatus(r, 1.0f);
    EXPECT_FLOAT_EQ(r.player.statusSpeed, 0.7f);
    Host_StepRemoteStatus(r, 1.5f); // chill expires
    EXPECT_FLOAT_EQ(r.survival.status.chill, 0.0f);
    EXPECT_FLOAT_EQ(r.player.statusSpeed, 1.0f);
    remotes.erase(id);
}

TEST(HostStatus, RemoteStatusBurnAndBleedDamageLand) {
    const uint32_t id = 0xF4024;
    Remote& r = remotes[id];
    r.survival.health = 100.0f;
    r.survival.status.burn = 2.0f;
    Host_StepRemoteStatus(r, 1.0f);
    EXPECT_NEAR(r.survival.health, 100.0f - StatusTune::kBurnDps, 1e-4f);
    EXPECT_STREQ(r.survival.lastHarm, "burn");
    r.survival.status.bleed = 2.0f;
    r.survival.status.bleedStacks = 1;
    Host_StepRemoteStatus(r, 1.0f);
    EXPECT_NEAR(r.survival.health, 100.0f - 2.0f * StatusTune::kBurnDps - StatusTune::kBleedDps, 1e-4f); // burn still active on second step
    EXPECT_STREQ(r.survival.lastHarm, "bleed");
    remotes.erase(id);
}

TEST(HostDefence, ParryHoldIsZeroWithoutAKnownPing) {
    // (#3685) No session: no connection, no hold.
    EXPECT_FLOAT_EQ(Host_ParryHoldFor(0xF3685u), 0.0f) << "no such session";
    // A session with a connection but no transport (unit tests never init GameNetworkingSockets): ping unknown, 0.
    const uint32_t id = 0xF3686u; Session s; s.id = id; s.online = true; s.conn = 999u; sessions.push_back(s);
    EXPECT_FLOAT_EQ(Host_ParryHoldFor(id), 0.0f) << "connection, unknown ping";
    sessions.pop_back();
}

// (#5637) A joined player's rules, as their message sets them, on kill loot: stone left, ore kept up to 2.
TEST(HostLoot, AJoinedKillersPickupRulesApply) {
    const uint32_t id = 0xF5637;
    Session s; s.id = id; s.name = "unit-bob"; sessions.push_back(s);
    Remote& r = remotes[id];
    SetPickupRules(r.inventory.pickup, MsgPickupRules{ { { "stone", 0 }, { "iron_ore", 2 }, { "no_such_item", 0 } } });
    EXPECT_EQ(r.inventory.pickup.keepUpTo.size(), 2u);
    CreditKill(id, 1, { { "stone", 3 }, { "iron_ore", 3 }, { "oak_log", 3 } }, {});
    CreditKill(id, 1, { { "stone", 3 }, { "iron_ore", 3 } }, {});
    EXPECT_DOUBLE_EQ(r.inventory.amount("stone"), 0.0);
    EXPECT_DOUBLE_EQ(r.inventory.amount("iron_ore"), 2.0);
    EXPECT_DOUBLE_EQ(r.inventory.amount("oak_log"), 3.0);
    CreditKill(id, 1, {}, { InvSlot{ "stone", 300 } }); // a thief's returned goods come back whatever the rules say
    EXPECT_DOUBLE_EQ(r.inventory.amount("stone"), 3.0);
    remotes.erase(id); sessions.pop_back();
}

// (#3474) A joined player's kill credit: the drops go into the bag the server keeps for them.
TEST(HostLoot, AJoinedKillersDropsGoIntoTheirBag) {
    const uint32_t id = 0xF3474;
    Session s; s.id = id; s.name = "unit-bob"; sessions.push_back(s);
    Remote& r = remotes[id];
    CreditKill(id, 1, { { "stone", 3 } }, {});
    EXPECT_DOUBLE_EQ(r.inventory.amount("stone"), 3.0);
    remotes.erase(id); sessions.pop_back();
}

// (#3474) Gear that does not fit goes into a pile owned by that player, at their anchored feet.
TEST(HostLoot, OverflowMakesAnOwnedPile) {
    Combat_Reset();
    EXPECT_TRUE(DropOverflowGear("terra", DVec3(0, 60000, 0), "unit-bob", InvSlot{ "stone", 100 }));
    const std::vector<GraveInfo> list = Combat_GraveList();
    ASSERT_EQ(list.size(), 1u);
    EXPECT_TRUE(list[0].dropped);
    EXPECT_EQ(list[0].owner, "unit-bob");
    ASSERT_EQ(list[0].items.size(), 1u);
    EXPECT_EQ(list[0].items[0], "stone");
    Combat_Reset();
}

// (#3474) A full bag and no body to set the gear down on: the credit goes on, and no pile is left.
TEST(HostLoot, NoSpotMeansNoPileNoCrash) {
    Combat_Reset();
    const uint32_t id = 0xF3475;
    Session s; s.id = id; s.name = "unit-bob"; sessions.push_back(s);
    Remote& r = remotes[id];
    for (auto& c : r.inventory.grid()) c = InvSlot{ "stone", 100 };
    InvSlot g; g.id = "sword"; g.centi = 100; g.data = "x=1";
    CreditKill(id, 1, {}, { g });
    EXPECT_TRUE(Combat_GraveList().empty());
    remotes.erase(id); sessions.pop_back();
    Combat_Reset();
}

// (#5294) A plain drop that does not fit (a thief's returned goods) lies in the player's own pile, not lost.
TEST(HostLoot, AFullBagSetsPlainDropsDown) {
    Combat_Reset();
    const uint32_t id = 0xF5294;
    Session s; s.id = id; s.name = "unit-bob"; sessions.push_back(s);
    Planetoid body("unit5294", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 7u, 20.0f);
    body.netId = 0xF5294;
    Scene* const prevWorld = hostWorld;
    hostWorld = &UnitTest::FieldOnlyScene();
    Remote& r = remotes[id]; r.player.nearest = &body; r.player.position = DVec3{ 0, 21, 0 };
    for (auto& c : r.inventory.grid()) { c = InvSlot{ "stone", 100 }; c.data = "unit-filler"; } // nothing merges, nothing is free
    EXPECT_TRUE(CreditKill(id, 1, { { "stone", 3 } }, {}));
    std::vector<InvSlot> pile;
    EXPECT_TRUE(Combat_TakePileNear("unit5294", body.toLocalD(r.player.position).toFloat(), 1.0f, pile));
    ASSERT_EQ(pile.size(), 1u);
    EXPECT_EQ(pile[0].id, "stone");
    EXPECT_EQ(pile[0].centi, 300);
    hostWorld = prevWorld;
    remotes.erase(id); sessions.pop_back();
    Combat_Reset();
}

// (#3515) A session that is gone: nothing is credited (its drops fall where the animal died).
TEST(HostLoot, UnknownSessionIsNotCredited) {
    const uint32_t id = 0xF3516;
    remotes.erase(id);
    EXPECT_FALSE(CreditKill(id, 1, { { "stone", 3 } }, {}));
}

// (#3515) A joined session: the drops go into the bag the server keeps.
TEST(HostLoot, KnownSessionIsCredited) {
    const uint32_t id = 0xF3517;
    Session s; s.id = id; s.name = "unit-bob"; sessions.push_back(s);
    Remote& r = remotes[id];
    EXPECT_TRUE(CreditKill(id, 1, { { "stone", 3 } }, {}));
    EXPECT_DOUBLE_EQ(r.inventory.amount("stone"), 3.0);
    remotes.erase(id); sessions.pop_back();
}

// (#3700) The live resend: a team's graves always, everyone else's only on their body within range.
TEST(HostGraves, TeamAlwaysAndOthersWithinRange) {
    const auto prev = gSameTeam;
    gSameTeam = [](const std::string& a, const std::string& b) {
        if (a == "alice" && b == "bob") return true;
        if (a == "bob" && b == "alice") return true;
        if (a == "carol" && b == "dave") return true;
        if (a == "dave" && b == "carol") return true;
        return false;
    };
    std::vector<GraveInfo> graves;
    for (double z : { 0.0, 50.0, 90.0 }) { GraveInfo g; g.id = 1; g.body = "terra"; g.local = DVec3(0, 60000, z); g.owner = "alice"; g.name = "alice's grave"; graves.push_back(g); }
    graves.push_back(GraveInfo{ 4, "terra", DVec3(0, 60000, 100), "carol", "carol's grave 1", 0, 0 });
    graves.push_back(GraveInfo{ 5, "terra", DVec3(0, 60000, 200), "carol", "carol's grave 2", 0, 0 });
    graves.push_back(GraveInfo{ 6, "terra", DVec3(0, 60000, 9000), "carol", "carol's grave 3", 0, 0 });
    graves.push_back(GraveInfo{ 7, "terra", DVec3(0, 60000, 20000), "carol", "carol's pile", 0, 0, true, { "stone" } });
    graves.push_back(GraveInfo{ 8, "mars", DVec3(0, 60000, 0), "erin", "erin's grave", 0, 0 });
    auto count = [&](const std::string& me, double z) {
        int n = 0;
        for (const GraveInfo& g : graves) if (GraveVisibleTo(g, me, "terra", DVec3(0, 60000, z))) ++n;
        return n;
    };
    EXPECT_EQ(count("bob", 0), 5) << "alice's three team graves at any distance, carol's at 100 m and 200 m; the 9000 m grave and the pile are not";
    EXPECT_EQ(count("dave", 9000), 3) << "carol's three team graves; the 11 km pile is not";
    EXPECT_EQ(count("dave", 0), 6) << "dave, the other player of carol's team, out of range: carol's three team graves at any distance, the 11 km pile (within 400 m), the 20 km pile and erin's mars grave are not";
    gSameTeam = prev;
}

// (#3700) The 2 Hz resend: a client walking into range of an unchanged grave learns of it at the next resend.
TEST(HostGraves, ResendWhenAPlayerWalksIntoRange) {
    const auto prev = gSameTeam;
    gSameTeam = [](const std::string& a, const std::string& b) { return a == b; };
    Combat_Reset();
    Combat_TestAddGrave("terra", DVec3(0, 60000, 0), 0, "alice");
    ASSERT_EQ(Combat_GraveList().size(), 1u);
    const uint32_t id = 0xF3700;
    Session s; s.id = id; s.name = "bob"; sessions.push_back(s);
    Remote& r = remotes[id];
    Scene& world = UnitTest::FieldOnlyScene();
    world.objects.push_back(std::make_unique<Planetoid>("terra", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 7u, 20.0f));
    Planetoid& body = *static_cast<Planetoid*>(world.objects.back().get());
    body.netId = NetId_Make(NetKind::Body, 1);
    r.player.nearest = &body;
    std::string bytes;
    r.player.position = body.toWorldD(DVec3(0, 60000, 500)); // 500 m away: out of the 400 m send range
    EXPECT_TRUE(GravesListChanged(r, world, id, bytes)) << "the first call sends the filtered list (empty at 500 m)";
    r.gravesSeen = bytes;
    r.player.position = body.toWorldD(DVec3(0, 60000, 300)); // 300 m away: in range now
    EXPECT_TRUE(GravesListChanged(r, world, id, bytes)) << "walking into range changes the list";
    r.gravesSeen = bytes;
    EXPECT_FALSE(GravesListChanged(r, world, id, bytes)) << "nothing changed: gravesSeen suppresses the resend";
    remotes.erase(id); sessions.pop_back();
    Combat_Reset();
    gSameTeam = prev;
}

TEST(HostDamage, FeedbackCarriesStagger) { // (#5840) the host tells the client when a hit broke poise
    DamageEvent e; e.amount = 12.0f; e.type = DamageType::Blunt;
    Planetoid body("unit", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 7u, 20.0f);
    DamageResult broke; broke.dealt = 12.0f; broke.staggered = true;
    EXPECT_EQ(Host_DamageMsgFeedback(e, broke, body, Vector3{ 0, 0, 0 }).stagger, 1);
    DamageResult held; held.dealt = 12.0f;
    EXPECT_EQ(Host_DamageMsgFeedback(e, held, body, Vector3{ 0, 0, 0 }).stagger, 0);
}

// (#3907) The feedback message carries the server's roll and the shove the hit added.
TEST(HostDamage, FeedbackCarriesDealtTypeOutcome) {
    DamageEvent e; e.amount = 12.0f; e.type = DamageType::Pierce; e.extraAmount = 4.0f; e.extraType = DamageType::Cold;
    Planetoid body("unit", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 7u, 20.0f);
    DamageResult dr; dr.dealt = 9.0f; dr.blocked = true;
    MsgDamage m = Host_DamageMsgFeedback(e, dr, body, Vector3{ 0, 0, 0 });
    EXPECT_FLOAT_EQ(m.dealt, 9.0f);
    EXPECT_EQ(m.type, (uint8_t)DamageType::Pierce);
    EXPECT_FLOAT_EQ(m.extraAmount, 4.0f);
    EXPECT_EQ(m.extraType, (uint8_t)DamageType::Cold);
    EXPECT_EQ(m.outcome, 4) << "blocked bit";
    EXPECT_EQ(m.hitFx, 2) << "blocked";
    EXPECT_EQ(m.shot, 0);
    e.shot = 3; EXPECT_EQ(Host_DamageMsgFeedback(e, dr, body, Vector3{ 0, 0, 0 }).shot, 3) << "(#3907) the shot is named"; e.shot = 0;
    EXPECT_FLOAT_EQ(Vector3Length(Vector3{ m.knockX, m.knockY, m.knockZ }), 0.0f) << "no shove: no knock";
    DamageResult dr2; dr2.dealt = 12.0f; dr2.parried = true; dr2.dodged = true;
    m = Host_DamageMsgFeedback(e, dr2, body, Vector3{ 0, 0, 3 });
    EXPECT_EQ(m.outcome, 3) << "parried 1 | dodged 2";
    EXPECT_EQ(m.hitFx, 3) << "parried or dodged";
    EXPECT_FLOAT_EQ(Vector3Length(Vector3{ m.knockX, m.knockY, m.knockZ }), 3.0f) << "the shove's length kept";
}

// (#1868) Admission: the per-address cap and the cap on connections that haven't joined yet; loopback exempt.
TEST(HostAdmission, PerAddressAndPendingCaps) {
    if (getenv("RAYLIBGAME_MAX_PER_ADDRESS") || getenv("RAYLIBGAME_MAX_PENDING")) GTEST_SKIP() << "limits overridden by the environment";
    EXPECT_EQ(AdmitVerdict(false, 0, 0), 0);
    EXPECT_EQ(AdmitVerdict(false, 7, 15), 0) << "under both caps";
    EXPECT_EQ(AdmitVerdict(false, 8, 0), 1) << "the 9th from one address";
    EXPECT_EQ(AdmitVerdict(false, 0, 16), 2) << "the 17th not joined yet, from anywhere";
    EXPECT_EQ(AdmitVerdict(true, 100, 100), 0) << "loopback: the host's own machine and the tests";
}

// (#1857 M21) Plant reach: body-local distance times scale is metres
TEST(HostServerPlants, PlantReachIsInMetres) {
    EXPECT_TRUE(PlantInReach(14.0f, 1.0)) << "scale 1: 14 m is in reach";
    EXPECT_FALSE(PlantInReach(14.1f, 1.0)) << "scale 1: 14.1 m is out of reach";
    EXPECT_TRUE(PlantInReach(20.0f, 0.5)) << "scale 0.5: 20 * 0.5 = 10 m is in reach";
    EXPECT_FALSE(PlantInReach(30.0f, 0.5)) << "scale 0.5: 30 * 0.5 = 15 m is out of reach";
    EXPECT_TRUE(PlantInReach(28.0f, 0.5)) << "scale 0.5: 28 * 0.5 = 14 m is in reach (14/0.5=28)";
    EXPECT_TRUE(PlantInReach(7.0f, 2.0)) << "scale 2: 7 * 2 = 14 m is in reach";
    EXPECT_FALSE(PlantInReach(7.5f, 2.0)) << "scale 2: 7.5 * 2 = 15 m is out of reach";
}

// (#1860) Animal use: successful takes don't send failure messages
TEST(HostServerAnimals, ASuccessfulUseSendsNoFailureMessage) {
    EXPECT_EQ(AnimalUseFailure(true, 1, ""), "") << "done, action 1: no message";
    EXPECT_EQ(AnimalUseFailure(true, 2, ""), "") << "done, action 2: no message";
    EXPECT_EQ(AnimalUseFailure(false, 1, "full"), "It won't eat: full") << "not done, action 1";
    EXPECT_EQ(AnimalUseFailure(false, 2, "nothing yet"), "Nothing to take: nothing yet") << "not done, action 2";
}

// (#3472) The held copy the server picks is the one the melee hit reads.
TEST(HostMelee, TheHeldCopyIsTheOneTheClientSwung) {
    ASSERT_TRUE(Composed_Load());
    const std::string rare = ItemData::Set(ItemData::Set(Composed_MakeData("bronze"), "r", "2"), "a", "add_heat:2000");
    const std::string plain = Composed_MakeData("bronze");

    // The rare copy first: the swung record wins over the first cell.
    const uint32_t id = 0xF3472u;
    Session s; s.id = id; s.loadout.session = id; s.loadout.held = "weapon_sword"; sessions.push_back(s);
    Remote& r = remotes[id];
    ASSERT_GE(r.inventory.addInstance("weapon_sword", rare), 0);
    ASSERT_GE(r.inventory.addInstance("weapon_sword", plain), 0);
    EXPECT_EQ(RemoteHeldData(id, "weapon_sword", "weapon_sword", plain), plain);
    EXPECT_FLOAT_EQ(Weapon_HitEvent("weapon_sword", RemoteHeldData(id, "weapon_sword", "weapon_sword", plain)).extraAmount, 0.0f);
    EXPECT_EQ(RemoteHeldData(id, "weapon_sword", "weapon_sword", rare), rare);
    EXPECT_NEAR(Weapon_HitEvent("weapon_sword", RemoteHeldData(id, "weapon_sword", "weapon_sword", rare)).extraAmount, 2.0f, 1e-4f);
    remotes.erase(id); sessions.pop_back();

    // The plain copy first: the swung record still wins.
    const uint32_t reverse = 0xF3473u;
    Session s2; s2.id = reverse; s2.loadout.session = reverse; s2.loadout.held = "weapon_sword"; sessions.push_back(s2);
    Remote& r2 = remotes[reverse];
    ASSERT_GE(r2.inventory.addInstance("weapon_sword", plain), 0);
    ASSERT_GE(r2.inventory.addInstance("weapon_sword", rare), 0);
    EXPECT_EQ(RemoteHeldData(reverse, "weapon_sword", "weapon_sword", plain), plain);
    EXPECT_FLOAT_EQ(Weapon_HitEvent("weapon_sword", RemoteHeldData(reverse, "weapon_sword", "weapon_sword", plain)).extraAmount, 0.0f);
    EXPECT_EQ(RemoteHeldData(reverse, "weapon_sword", "weapon_sword", rare), rare);
    EXPECT_NEAR(Weapon_HitEvent("weapon_sword", RemoteHeldData(reverse, "weapon_sword", "weapon_sword", rare)).extraAmount, 2.0f, 1e-4f);
    remotes.erase(reverse); sessions.pop_back();
}

// (#3472) Without a known record, the first held copy serves; another item's record is ignored.
TEST(HostMelee, NoRecordOrAnUnknownOneTakesTheFirstCopy) {
    ASSERT_TRUE(Composed_Load());
    const std::string rare = ItemData::Set(ItemData::Set(Composed_MakeData("bronze"), "r", "2"), "a", "add_heat:2000");
    const std::string plain = Composed_MakeData("bronze");

    const uint32_t id = 0xF3472u;
    Session s; s.id = id; s.loadout.session = id; s.loadout.held = "weapon_sword"; sessions.push_back(s);
    Remote& r = remotes[id];
    ASSERT_GE(r.inventory.addInstance("weapon_sword", rare), 0);
    ASSERT_GE(r.inventory.addInstance("weapon_sword", plain), 0);
    EXPECT_EQ(RemoteHeldData(id, "weapon_sword"), rare) << "the first copy with a record";
    EXPECT_EQ(RemoteHeldData(id, "weapon_sword", "weapon_sword", "r=9;a=add_cold:1"), rare) << "an unknown record";
    EXPECT_EQ(RemoteHeldData(id, "weapon_sword", "weapon_axe", plain), rare) << "another item's record is ignored";
    EXPECT_EQ(RemoteHeldData(id, "stone"), "") << "not composed";
    remotes.erase(id); sessions.pop_back();
}

// (#3472) A joined player swinging a plain weapon with no record: the copy without one is theirs, not the bag's rare copy.
TEST(HostMelee, ARecordlessCopyIsNotTheRareOne) {
    ASSERT_TRUE(Composed_Load());
    const std::string rare = ItemData::Set(ItemData::Set(Composed_MakeData("bronze"), "r", "2"), "a", "add_heat:2000");

    const uint32_t id = 0xF3474u;
    Session s; s.id = id; s.loadout.session = id; s.loadout.held = "weapon_sword"; sessions.push_back(s);
    Remote& r = remotes[id];
    ASSERT_GE(r.inventory.addInstance("weapon_sword", rare), 0);
    r.inventory.add("weapon_sword", 1);
    EXPECT_EQ(RemoteHeldData(id, "weapon_sword", "weapon_sword", ""), "");
    EXPECT_FLOAT_EQ(Weapon_HitEvent("weapon_sword", "").extraAmount, 0.0f);
    EXPECT_EQ(RemoteHeldData(id, "weapon_sword", "weapon_sword", rare), rare);
    remotes.erase(id); sessions.pop_back();
}

// (#3433) The hit cooldown is per creature: one swing of an area ability lands on each creature it reaches.
TEST(HostMelee, TheHitCooldownIsPerCreature) {
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    FILE* f = UnitTest::ScratchFile();
    fprintf(f, "animal thornback earth 1 2 3 0 500 1 0 0 0\nanimal_id 7134331\nanimal thornback earth 1 2 4 0 500 1 0 0 0\nanimal_id 7134332\n");
    rewind(f);
    char tok[64];
    while (fscanf(f, " %63s", tok) == 1) Animals_LoadLine(tok, f);
    fclose(f);
    const uint32_t id = 0xF3433;
    Session s; s.id = id; sessions.push_back(s);
    Planetoid body("earth", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 7u, 20.0f);
    Remote& r = remotes[id]; r.player.nearest = &body;
    r.player.position = DVec3{ 1, 2, 3.5 }; // animals 0.5 m away, health 500
    // Preconditions: name the gate that refused.
    const int iA = Animals_FindNet(7134331), iB = Animals_FindNet(7134332);
    ASSERT_GE(iA, 0) << "the animal lines did not load";
    ASSERT_GE(iB, 0) << "the animal lines did not load";
    EXPECT_EQ(Animals_Body(iA), "earth");
    EXPECT_EQ(Animals_Body(iB), "earth");
    const Vector3 at = body.toLocalD(r.player.position).toFloat(); // what RemoteLocal returns
    EXPECT_LE(Vector3Distance(Animals_Position(iA), at), kAnimalReach) << "reach gate";
    EXPECT_FALSE(ClaimBlocks(id, &body, Animals_Position(iA), false)) << "claim gate";
    // GetTime()'s epoch differs per platform: seed both creatures as hit 1000 s ago.
    lastAnimalHit[{ id, 7134331ULL }] = GetTime() - 1000.0;
    lastAnimalHit[{ id, 7134332ULL }] = GetTime() - 1000.0;
    const int hits0 = animalHits, refused0 = animalHitsRefused;
    OnAnimalHit(UnitTest::FieldOnlyScene(), id, 7134331);
    EXPECT_EQ(animalHits, hits0 + 1) << "first hit lands";
    OnAnimalHit(UnitTest::FieldOnlyScene(), id, 7134332);
    EXPECT_EQ(animalHits, hits0 + 2) << "creature B lands too";
    OnAnimalHit(UnitTest::FieldOnlyScene(), id, 7134331);
    EXPECT_EQ(animalHits, hits0 + 2) << "second hit on A refused";
    EXPECT_EQ(animalHitsRefused, refused0 + 1);
    remotes.erase(id); sessions.pop_back();
    Animals_Despawn(7134331); Animals_Despawn(7134332);
    lastAnimalHit.erase({ id, 7134331ULL }); lastAnimalHit.erase({ id, 7134332ULL });
}

// (#4545) A reach check uses the feet the last step left on the body, not the world position the planet has turned from.
TEST(HostReach, AStaleWorldPositionDoesNotPutAPlayerOutOfReach) {
    Planetoid body("reach4545", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 7u, 20.0f);
    body.netId = 454501;
    Plot plot;
    Part lever{}; lever.type = PartType::Lever;
    plot.parts.push_back(lever);
    const Vector3 at = plot.toBody({ 0.5f * kCellSize, 0.5f * kCellSize, 0.5f * kCellSize });
    Remote rm;
    Player::NetState feet;
    feet.body = body.netId; feet.local = DVec3(at) + DVec3{ 1, 0, 0 };
    ASSERT_TRUE(rm.player.applyNetState(UnitTest::FieldOnlyScene(), feet));
    rm.player.position = body.toWorldD(DVec3(at) + DVec3{ 100, 0, 0 }); // a second of rotation later
    MsgMachineAction a; a.action = kMachineActPullLever; a.part = 0;
    const int done0 = machineActions, refused0 = machineActionsRefused;
    OnDungeonAction(0, rm, body, plot, a);
    EXPECT_EQ(machineActionsRefused, refused0);
    EXPECT_EQ(machineActions, done0 + 1);
}

// (#3924) Joined sessions' feet in Host_ListPlayers order; offline sessions and sessions with no body are left out.
TEST(HostFluidFoci, JoinedSessionsFeetInFixedOrder) {
    Planetoid bodyA("fociA", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 7u, 20.0f);
    Planetoid bodyB("fociB", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 7u, 20.0f);
    bodyA.netId = 924001;
    bodyB.netId = 924002;

    const uint32_t idA = 0xF39241u;
    const uint32_t idB = 0xF39242u;
    const uint32_t idOff = 0xF39243u;
    Session a; a.id = idA; a.online = true; sessions.push_back(a);
    Session b; b.id = idB; b.online = true; sessions.push_back(b);
    Session off; off.id = idOff; off.online = false; sessions.push_back(off);

    Remote& ra = remotes[idA]; ra.player.nearest = &bodyA; ra.player.position = DVec3{ 1, 0, 0 };
    Remote& rb = remotes[idB]; rb.player.nearest = &bodyB; rb.player.position = DVec3{ 0, 2, 0 };

    // RemoteLocal's fallback: hostWorld null in unit tests.
    const DVec3 la = bodyA.toLocalD(DVec3{ 1, 0, 0 });
    const DVec3 lb = bodyB.toLocalD(DVec3{ 0, 2, 0 });

    const std::vector<Fluid::Focus> f = HostFluidFoci();
    ASSERT_EQ(f.size(), 2u);
    EXPECT_EQ(f[0].body, bodyA.id);
    EXPECT_EQ(f[1].body, bodyB.id);
    EXPECT_DOUBLE_EQ(f[0].local.x, la.x);
    EXPECT_DOUBLE_EQ(f[0].local.y, la.y);
    EXPECT_DOUBLE_EQ(f[0].local.z, la.z);
    EXPECT_DOUBLE_EQ(f[1].local.x, lb.x);
    EXPECT_DOUBLE_EQ(f[1].local.y, lb.y);
    EXPECT_DOUBLE_EQ(f[1].local.z, lb.z);

    remotes.erase(idA); remotes.erase(idB);
    sessions.pop_back(); sessions.pop_back(); sessions.pop_back();
}
// (#5124) A session with no team crafts nothing, direct or recursive; the same session with a team does both.
TEST(HostCraft, ATeamlessSessionCraftsNothingOnEitherPath) {
    UnitTest::EnsureItemDB();
    const auto& recipes = itemDB.recipes();
    const uint32_t id = 0xF5124u, conn = 0xF5124u;
    Session s; s.id = id; s.name = "unit-craft"; s.online = true; sessions.push_back(s); // no uuid: no team
    for (const char u : CraftUnlockedFor(id, recipes.data(), recipes.size())) ASSERT_FALSE(u) << "no team: nothing is known";
    const std::string uuid = PlayerId_FromName("unit-craft");
    Teams_Join(uuid, "unit-craft", 0);
    sessions.back().uuid = uuid;
    const std::vector<char> teamed = CraftUnlockedFor(id, recipes.data(), recipes.size());
    size_t k = 0;
    const auto plain = [](const Recipe& rc) { for (const auto& in : rc.inputs) if (!itemDB.find(in.first)) return false; return !rc.inputs.empty(); };
    while (k < recipes.size() && !(teamed[k] && plain(recipes[k]))) ++k;
    ASSERT_LT(k, recipes.size()) << "a recipe a new team has unlocked";
    const Recipe& rc = recipes[k];

    peers[conn].session = id; peers[conn].joined = true;
    Remote& rm = remotes[id];
    for (const auto& [in, n] : rc.inputs) rm.inventory.add(in, 2 * n);
    const int before = rm.inventory.count(rc.output);
    const auto ask = [&](bool recursive) {
        MsgCraftRequest q; q.recipe = (uint32_t)k; q.output = rc.output; q.count = 1; q.recursive = recursive;
        NetWriter w; NetWrite(w, q);
        OnMessage(UnitTest::FieldOnlyScene(), NetMessage{ conn, w.bytes }, GetTime());
    };
    sessions.back().uuid.clear();
    ask(false); ask(true);
    EXPECT_EQ(rm.inventory.count(rc.output), before) << "teamless: both refused";
    sessions.back().uuid = uuid;
    ask(false);
    const int direct = rm.inventory.count(rc.output);
    EXPECT_GT(direct, before) << "teamed: direct crafts";
    ask(true);
    EXPECT_GT(rm.inventory.count(rc.output), direct) << "teamed: recursive crafts";
    peers.erase(conn); remotes.erase(id); sessions.pop_back();
}
// (#5403) A host stalled 6 s takes a client's 60 inputs a second all at once: nothing is dropped, because the guard times
// them by arrival. The same number that did arrive at once is still a flood.
TEST(HostGuard, AStallsBacklogIsNotAFloodButABurstThatArrivedAtOnceIs) {
    const uint32_t id = 0xF5403u, conn = 0xF5403u;
    peers[conn].session = id; peers[conn].joined = true;
    MsgInputs in; MsgInput step; step.tick = 1; in.steps.push_back(step);
    NetWriter w; NetWrite(w, in);
    const int dropped = Host_GuardDropped(), kicks = Host_GuardKicks();
    constexpr double kNow = 100.0, kStall = 6.0;
    for (int i = 0; i < (int)(kStall * 60); ++i)
        OnMessage(UnitTest::FieldOnlyScene(), NetMessage{ conn, w.bytes, kStall - i / 60.0 }, kNow);
    EXPECT_EQ(Host_GuardDropped(), dropped);
    EXPECT_EQ(Host_GuardKicks(), kicks);
    for (int i = 0; i < 400 && Host_GuardKicks() == kicks; ++i)
        OnMessage(UnitTest::FieldOnlyScene(), NetMessage{ conn, w.bytes, 0.0 }, kNow);
    EXPECT_EQ(Host_GuardKicks(), kicks + 1);
    peers.erase(conn); remotes.erase(id);
}
#ifdef RAYLIBGAME_GNS // (no transport without it)
// (#3839) A drive that will not lift tells a joined player nearby why, over the loopback transport.
TEST(HostContraption, AJoinedPlayerHearsWhyADriveWillNotLift) {
    std::string error;
    ASSERT_TRUE(Net_Init(error)) << error;
    ASSERT_TRUE(Net_Host(27991));
    const uint32_t client = Net_Connect("127.0.0.1:27991");
    ASSERT_NE(client, 0u);
    std::vector<uint32_t> incoming;
    const auto pump = [](const auto& done) {
        const double until = GetTime() + 30.0;
        for (int i = 0; i < 6000 && !done() && GetTime() < until; ++i) { Net_Poll(); std::this_thread::sleep_for(std::chrono::milliseconds(5)); }
        return done();
    };
    ASSERT_TRUE(pump([&] { Net_TakeNewIncoming(incoming); return !incoming.empty() && Net_IsConnected(client); }));
    const uint32_t conn = incoming.front();

    Scene& world = UnitTest::FieldOnlyScene();
    Contraption_Reset();
    world.objects.clear();
    auto* b = new Planetoid("unit", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 7u, 100.0f);
    b->netId = 383901;
    b->plots = std::make_unique<PlotSet>();
    Plot* plot = b->plots->createAt(7u, { 0.0f, 160.0f, 0.0f });
    plot->up = { 0, 1, 0 }; plot->east = { 1, 0, 0 }; plot->north = { 0, 0, 1 };
    world.objects.push_back(std::unique_ptr<Object>(b));
    plot->place({ PartType::Piston, { 0, 0, 0 }, (uint8_t)RotationPlot_OrientFor({ 1, 0, 0 }), 0 });
    plot->place({ PartType::Cube, { 1, 0, 0 }, 0, 1, 3 });
    Contraption c;
    ASSERT_TRUE(Contraption_Assemble(*plot, b->netId, 0, c));
    plot->remove(1); // nothing left to push

    const uint32_t id = 0xF3839u;
    peers[conn].session = id; peers[conn].joined = true;
    Remote& rm = remotes[id];
    rm.player.nearest = b;
    rm.player.position = b->toWorldD(DVec3(plot->toBody({ 0.0f, 0.0f, 0.0f })));
    Scene* const hostWas = hostWorld;
    hostWorld = nullptr; // RemoteLocal's fallback: the position above
    const NetRole was = gNetRole;
    gNetRole = NetRole::Host;
    gContraptionSpeed = [](uint64_t, uint32_t, int, int& milli) { milli = 17 * kPistonMilliPerUnit; return true; };
    gContraptionRefused = [](const Contraption& d, const char* why) { SendContraptionRefusal(d, why); };
    for (int i = 0; i < 3 * kPistonRetryTicks; ++i) Contraption_UpdateWorld(world);

    std::vector<std::string> heard;
    std::vector<NetMessage> in;
    const auto take = [&] {
        in.clear();
        Net_Receive(in, 16);
        for (const NetMessage& m : in) {
            if (m.conn != client || m.data.empty() || m.data[0] != (uint8_t)NetMsg::Chat) continue;
            NetReader r(m.data.data() + 1, m.data.size() - 1);
            MsgChat chat;
            if (NetRead(r, chat)) heard.push_back(chat.text);
        }
        return !heard.empty();
    };
    EXPECT_TRUE(pump(take));
    for (int i = 0; i < 40; ++i) { Net_Poll(); std::this_thread::sleep_for(std::chrono::milliseconds(5)); take(); }

    gContraptionRefused = nullptr; gContraptionSpeed = nullptr; gNetRole = was; hostWorld = hostWas;
    peers.erase(conn); remotes.erase(id);
    Contraption_Reset();
    world.objects.clear();
    Net_Close(client); Net_Close(conn);
    Net_Shutdown();
    EXPECT_EQ(heard, (std::vector<std::string>{ "Nothing to move" })) << "once, not once a retry";
}
#endif

// (#3134) Relay byte count: 20 ms frames, 50/s, nominal 60-byte Opus frame (24 kbit/s).
TEST(HostServer, VoiceRelayBytesForFourAndEightPlayersAndNothingBeyondFiftyMetres) {
    const MsgVoiceChat frame{ 1, 1, kNetVoiceContinue, std::vector<uint8_t>(60, 7) };
    NetWriter w; NetWrite(w, frame);
    const size_t frameBytes = w.bytes.size(); // id + from + seq + talk + varu length + opus
    EXPECT_EQ(frameBytes, 71u);
    const auto perListenerPerSecond = [&](int players) {
        std::vector<VoiceListener> all;
        for (int i = 0; i < players; ++i) all.push_back(VoiceListener{ true, (uint32_t)(i + 1), 42, Vector3{ (float)(i * 7), 0, 0 }, 1.0 }); // 7 m apart: all 8 within 50 m
        const size_t oneSpeaker = VoiceRelayFrameBytes(frame, 42, Vector3{ 0, 0, 0 }, all);
        EXPECT_EQ(oneSpeaker, (size_t)(players - 1) * frameBytes) << "every other player in range gets the frame";
        return (size_t)(players - 1) * frameBytes * 50; // 50 frames/s
    };
    const size_t four = perListenerPerSecond(4), eight = perListenerPerSecond(8);
    printf("voice relay: 4 players = %zu bytes/listener/s, 8 players = %zu bytes/listener/s\n", four, eight);
    EXPECT_EQ(four, 3u * 71u * 50u);
    EXPECT_EQ(eight, 7u * 71u * 50u);
    const auto only = [&](const VoiceListener& l) { return VoiceRelayFrameBytes(frame, 42, Vector3{ 0, 0, 0 }, { l }); };
    EXPECT_EQ(only(VoiceListener{ true, 2, 42, Vector3{ 51, 0, 0 }, 1.0 }), 0u) << "51 m: nothing";
    EXPECT_EQ(only(VoiceListener{ true, 2, 42, Vector3{ 50, 0, 0 }, 1.0 }), frameBytes) << "50 m exactly: in range";
    EXPECT_EQ(only(VoiceListener{ true, 2, 42, Vector3{ 30, 0, 0 }, 2.0 }), 0u) << "scale doubles the distance";
    EXPECT_EQ(only(VoiceListener{ true, 2, 43, Vector3{ 10, 0, 0 }, 1.0 }), 0u) << "another body";
    EXPECT_EQ(only(VoiceListener{ false, 2, 42, Vector3{ 10, 0, 0 }, 1.0 }), 0u) << "not joined";
    EXPECT_EQ(only(VoiceListener{ true, 1, 42, Vector3{ 10, 0, 0 }, 1.0 }), 0u) << "the speaker";
}
#endif
