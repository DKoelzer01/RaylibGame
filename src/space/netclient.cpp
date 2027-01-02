#include "netclient.h"
#include "navigation.h" // (#3105) Nav_PinName for the map pin name
#include "contraption.h" // (#3839)
#include "composed.h"
#include "caravan.h" // (#3781) the mirror of the host's caravan
#include "settlerarrival.h" // (#5576) Arrival_Hear
#include "settlerbody.h"    // (#5576) the mirror of the host's settlers
#include "focusbooks.h"
#include "mana.h"
#include "spellfx.h"
#include "spelltokens.h"
#include "playerrecord.h"
#include "commandline.h"
#include "terraintool.h"
#include "animals.h"
#include "combat.h"
#include "armour.h" // (#4024) Combat_CueArmourBreaks / ArmourWorn
#include "itemdata.h" // (#4024 test) ItemData::SetInt for wear
#include "damagenumbers.h"
#include "menus.h" // (#3391 test) settings.damageNumbers
#include "teamquests.h"
#include "spelllibrary.h"
#include "teamstore.h"
#include "tome.h"
#include "treeplants.h" // (#4325)
#include "factory.h"
#include "dungeontraps.h"
#include "farming.h"
#include "claims.h"
#include "trees.h"
#include "flares.h"
#include "ritual.h"  // (#5443) a done weather call is applied here too
#include "spellsounds.h"
#include "weather.h" // (#5443)
#ifdef _WIN32
#include <process.h> // _getpid
#else
#include <unistd.h>
#define _getpid getpid // (#1025) the Linux server build
#endif
#include "survival.h"
#include "playersession.h"
#include "hostserver.h"
#include "ruincache.h" // RuinCache_TakeHostLine: the NetClientChat test below
#include "cavegas.h"
#include "explosives.h" // (#4235)
#include "net.h"
#include "textsafe.h"
#include "inflate_safe.h"
#include "world.h"
#include "rocktug.h"
#include "inventory.h"
#include "voxel.h"
#include "erosion.h"
#include "plots.h"
#include "buildtool.h"
#include "belttool.h" // (#1695) kTubeWidth
#include "multiblock.h"
#include "player.h"
#include "scene.h"
#include "simclock.h"
#include "audio.h"
#include "ambience.h"
#include "playercues.h"
#include "creaturecues.h"
#include "creaturesounds.h" // (#5255) the shot cue
#include "subtitles.h"
#include "creatures.h"
#include "worldtypes.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <chrono>
#include <unordered_map>

#include <raylib.h>
#include <cstdio>
#include <vector>
#include <map>
#include <set>
#include <random>

// The server's inventory is the truth: ours follows its deltas. Plain items by amount (hundredths); an item with its own
// record (#1446) one at a time: +1 into a free cell, -1 the cell holding exactly that record, 0 that record rewritten.
void ApplyInventoryDelta(Inventory& inv, const MsgInventoryDelta& d) {
    if (d.data.empty()) {
        if (d.amount > 0.0) inv.addAmount(d.item, d.amount); else inv.removeAmount(d.item, -d.amount);
        if (d.fresh >= 0) inv.setFresh(d.item, d.fresh); // (#3906) the server's freshness of what is held
        return;
    }
    if (d.amount > 0.0) { ++inv.muted; inv.addInstance(d.item, d.data); --inv.muted; return; } // (the pickup feed: from the server's own)
    const int cell = inv.findInstance(d.item, d.data);
    if (cell < 0) return; // not here (a client that joined after it changed): nothing to follow
    if (d.amount < 0.0) inv.takeInstance(cell);
    else inv.setInstanceData(cell, d.newData);
}

extern const char* kGameVersion; // "<branch> <commit>" (#501)
#include "buildcommit.h"

// #3550: inflate one SyncData entry to exactly its stored size; anything else leaves plain empty.
static void SyncInflate(const std::vector<uint8_t>& buf, uint32_t storedSize, std::vector<uint8_t>& plain) {
    plain.clear();
    if (buf.empty()) return;
    InflateChecked(buf.data(), (int)buf.size(), (int)std::min<uint32_t>(storedSize, 0x3FFFFFFFu), plain);
    if (plain.size() != storedSize) plain.clear();
}

namespace {
    // A player's state from the server - its own message, or decoded from a snapshot (#769): the same handling either way.
    void OnPlayerState(NetClient& c, const MsgPlayerState& s) {
        if (s.session == c.welcome.session) {
            if (!c.haveOwn || s.tick > c.own.tick) { c.own = s; c.haveOwn = true; } // (unreliable: may arrive out of order)
            ++c.states;
        } else {
            auto& q = c.others[s.session];
            if (q.empty() || (s.tick > q.back().tick && s.ackInput > q.back().ackInput)) q.push_back(s); // (newer, and moved on: a state per step taken)
            while (q.size() > 32) q.pop_front();
        }
    }
    template <class M> void SendMsg(const NetClient& c, const M& m) {
        NetWriter w; NetWrite(w, m);
        Net_Send(c.conn, w.bytes.data(), (uint32_t)w.bytes.size(), true);
    }
    std::string Commit() { return Build_CommitOf(kGameVersion); } // (#1906) the hash, not "changes" from " +local changes"
    void BakeEnd(NetClient& c, bool whole) { // (#998) the download's end: the file goes into the cache, or away
        if (c.bakeFile) fclose(c.bakeFile);
        c.bakeFile = nullptr;
        uint64_t hash = 0;
        uint64_t there = 0;
        if (whole && PlanetErosion::PeekHash(c.bakePath, there) && there == c.welcome.bakeHash) remove(c.bakeTmp.c_str()); // (another client on this PC got it first)
        else if (whole && PlanetErosion::PeekHash(c.bakeTmp, hash) && hash == c.welcome.bakeHash) {
            remove(c.bakePath.c_str()); // (rename does not replace a file on Windows)
            whole = rename(c.bakeTmp.c_str(), c.bakePath.c_str()) == 0;
            if (!whole) remove(c.bakeTmp.c_str());
        } else { whole = false; remove(c.bakeTmp.c_str()); }
        c.bake = whole ? NetClient::Bake::Done : NetClient::Bake::Failed;
    }
    // The host's ley grid per body: the client never computes a grid.
    using LeyGridStore = std::map<uint64_t, MsgLeyGrid>;
    void LeyGridStorePut(LeyGridStore& store, const MsgLeyGrid& m) { store[m.body] = m; } // (keyed by body: body X never overwrites body Y)
    MsgLeyGrid LeyGridStoreGet(const LeyGridStore& store, uint64_t body) {
        auto it = store.find(body);
        return it == store.end() ? MsgLeyGrid{} : it->second; // (permille/anchorCount 0 for an unknown body)
    }
    void LeyGridStoreClear(LeyGridStore& store) { store.clear(); }
    LeyGridStore gLeyGridStore;
    void End(NetClient& c, NetClient::State s) {
        LeyGridStoreClear(gLeyGridStore); // (covers leaving, Bye, Reject, disconnect)
        if (c.bake == NetClient::Bake::Fetching) BakeEnd(c, false);
        if (c.conn) Net_Close(c.conn);
        if (gNetRole == NetRole::Client) Caravan_ResetMirror(); // (#3781) the mirrored visit goes with the connection
        if (gNetRole == NetRole::Client) Settlers_ResetMirror(); // (#5576) and the settlers
        c.conn = 0;
        c.state = s;
        if (gNetRole == NetRole::Client) TeamStore_ResetLocalTeam(); // (#1886) the research tab goes back to our own teams
    }
    // (#3916) Cue a remote plot edit makes on this client: 1 = Sfx::Build, 2 = Sfx::Dismantle, 0 = silent.
    // The actor's own session is silent (their tool predicted the sound); session 0 is the server's
    // own edit; NewPlot is silent. `formed`: Form formed, or Micro adding (mode 0). NetPartOp: netproto.h.
    static int EditCueOf(NetPartOp op, bool formed, uint32_t session, uint32_t ownSession) {
        if (session == ownSession || session == 0) return 0;
        switch (op) {
            case NetPartOp::Place: case NetPartOp::BeltAdd: return 1;
            case NetPartOp::Form: case NetPartOp::Micro: return formed ? 1 : 2;
            case NetPartOp::Remove: case NetPartOp::BeltRemove: return 2;
            default: return 0; // NewPlot, TubeFilter, unknown
        }
    }
    // (#3916) Where a remote edit sounds, plot-local metres; read before the edit is applied (a removed thing is still there).
    static bool EditCuePoint(const Plot& plot, const MsgPlotEdit& e, Vector3& at) {
        auto cell = [&](float x, float y, float z) { at = { x * kCellSize, y * kCellSize, z * kCellSize }; return true; };
        constexpr float kSlot = 1.0f / 8.0f, kBit = 1.0f / 16.0f; // cells: a belt point's slot, a micro bit
        switch (e.op) {
            case NetPartOp::Place: return cell(e.part.x + 0.5f, e.part.y + 0.5f, e.part.z + 0.5f);
            case NetPartOp::Form: case NetPartOp::Remove: {
                if (e.partIndex >= plot.parts.size()) return false;
                const Int3 o = plot.parts[e.partIndex].origin;
                return cell(o.x + 0.5f, o.y + 0.5f, o.z + 0.5f);
            }
            case NetPartOp::BeltAdd: // a run sounds at its first corner
                return e.belt.points.size() >= 3 && cell(e.belt.points[0] * kSlot, e.belt.points[1] * kSlot, e.belt.points[2] * kSlot);
            case NetPartOp::BeltRemove:
                for (const ConduitRun& b : plot.belts)
                    if (b.id == (int)e.belt.id && !b.points.empty()) return cell(b.points[0].x * kSlot, b.points[0].y * kSlot, b.points[0].z * kSlot);
                return false;
            case NetPartOp::Micro: {
                if (e.micro.boxes.empty()) return false;
                const NetMicroBox& b = e.micro.boxes[0];
                return cell((e.micro.x + b.ox + b.sx * 0.5f) * kBit, (e.micro.y + b.oy + b.sy * 0.5f) * kBit, (e.micro.z + b.oz + b.sz * 0.5f) * kBit);
            }
            default: return false;
        }
    }
    // (#3916) Audible range: 48 m from the listener.
    static bool EditCueAudible(const DVec3& at) {
        return Vector3Distance(at.toFloat(), Audio_GetListener().pos.toFloat()) <= 48.0f;
    }
    // (#4021) The status a creature's hit brings to the joined victim: the wire byte is a StatusKind (damage.h); 0 (none) or past Shock (5) applies nothing.
    static void NetClient_ApplyHitStatus(SurvivalState& sv, uint8_t status) {
        if (status == 0 || status > 5) return;
        Status_Apply(sv.status, (StatusKind)status);
    }
    // (#5840) The host broke our poise: stagger outright for the host's duration, so the predicted walk
    // speed matches the host's x0.3 (never recompute wear from the damage: the host's roll is the truth).
    static void NetClient_ApplyHitStagger(SurvivalState& sv, uint8_t stagger) {
        if (stagger != 0) Poise_Stagger(sv.poise, PoiseTune::kPlayerStaggerTime);
    }
    // (#4021) The turned-aside melee caption, as the host's (animals.cpp:2359-2361); "" for none of the three.
    static std::string HitTurnedCaption(uint8_t outcome, const std::string& name, bool resists = false) {
        if (outcome & 1) return resists ? "You parry the " + name : "Parried! The " + name + " staggers"; // (#3686, GUESS wording) a resister may hold, and the wire does not say
        if (outcome & 2) return "You dodge the " + name;
        if (outcome & 4) return "You block the " + name;
        return "";
    }
    // (#3907) The caption of a creature's strike, as the host's (animals.cpp): missed, turned aside (melee kinds only) or landed; "" none.
    static std::string HitMeleeCaption(const MsgDamage& dm, const std::string& name, const std::string& sayHit, bool resists = false) {
        if (dm.hitFx == 4) return name + " misses";
        const bool melee = dm.kind == (uint8_t)DamageKind::Bite || dm.kind == (uint8_t)DamageKind::Melee;
        if (dm.hitFx != 1) return melee ? HitTurnedCaption(dm.outcome, name, resists) : std::string(); // (#4021) turned aside reads by caption too; never a toast
        return name + " " + (!sayHit.empty() ? sayHit : std::string(dm.kind == (uint8_t)DamageKind::Bite ? "bites you" : "hits you"));
    }
    // The hit's sound and shove and its caption (returned; "" none).
    static std::string NetClient_ApplyHitFx(Player& pl, const MsgDamage& dm, const Planetoid* pb) {
        if (dm.hitFx == 0) return "";
        if (dm.hitFx != 4) { // (#3907) a miss is a caption only
            const bool parried = (dm.outcome & 1) != 0, dodged = (dm.outcome & 2) != 0, blocked = (dm.outcome & 4) != 0; // as the host's (animals.cpp)
            if (dm.kind == (uint8_t)DamageKind::Projectile && Audio_V2()) CreatureCue_Play(CreatureSound_ShotCue(parried, dodged, blocked)); // (#5255) v2 only
            else PlayerCue_PlayHit(parried, dodged, blocked);
            if (pb) { const Vector3 loc{ dm.knockX, dm.knockY, dm.knockZ }; const float len = Vector3Length(loc);
                if (len > 0.0f) pl.pendingPush = Vector3Add(pl.pendingPush, Vector3Scale(pb->dirToWorld(loc), len)); } // rescale: dirToWorld normalises
        }
        DVec3 at{};
        if (Planetoid* sb = Planetoid::findNet(dm.body)) at = sb->toWorldD(dm.local); // the host's e.source place
        std::string line;
        if (dm.shot != 0) // (#3907) a shot names itself: it reads even if its thrower is not mirrored here
            line = Animals_ShotCaption(dm.shot, (dm.outcome & 1) != 0, (dm.outcome & 2) != 0, (dm.outcome & 4) != 0);
        else {
            const int ai = dm.sourceId ? Animals_FindNet(dm.sourceId) : -1;
            if (ai < 0) return "";
            const auto sp = Animals_SpeciesOf(ai);
            if (sp.second.empty()) return "";
            const CreatureSpec* cs = Creature_Spec(sp.first);
            line = HitMeleeCaption(dm, sp.second, cs ? cs->sayHit : std::string(), cs && cs->parryResist);
        }
        if (!line.empty()) Subtitles_Event(line, dm.hitFx != 4, &at, Audio_GetListener()); // (a miss is not important, as the host's)
        return line;
    }
    // (#3391) The host's answer to our own hit: the number it dealt floats on the creature, and the hit-stop reads it. A
    // melee hit-stop started at the swing (lastDealtAt, animals.cpp), so only a shot starts one here; a spell has none in
    // solo play either, so it only floats. A 0 is recorded as sent (Combat_HitStop reads 0 as none recorded).
    static void NetClient_ApplyHitResult(SurvivalState& sv, const MsgHitResult& m) {
        if (m.source != kNetHitSpell) sv.lastDealtDamage = m.dealt + m.extraDealt;
        if (m.source == kNetHitShot) sv.lastDealtAt = SimTime();
        if (Planetoid* b = Planetoid::findNet(m.body))
            DamageNumbers_Spawn(m.body, m.pos, b->dirToWorld(Vector3Normalize(m.pos.toFloat())), m.dealt, (DamageType)m.type,
                                m.extraDealt, (DamageType)m.extraType, (m.flags & kNetHitCrit) != 0, false);
    }
    // (#3907) The victim's floating number from the server's hit: nothing when nothing was dealt or the hit was turned
    // aside (parried bit 1, dodged bit 2); else Split scales dealt across the two components and Taken floats them.
    static void DamageFeedbackNumbers(const Planetoid* pb, const DVec3& local, const MsgDamage& dm) {
        if (!pb || dm.dealt <= 0.0f || (dm.outcome & 3) != 0) return;
        float p1 = 0.0f, p2 = 0.0f;
        DamageNumbers_Split(dm.dealt, dm.amount, dm.extraAmount, p1, p2);
        DVec3 src{}; bool has = dm.hasSource;
        if (has) { if (Planetoid* sb = Planetoid::findNet(dm.body)) src = pb->toLocalD(sb->toWorldD(dm.local)); else has = false; }
        DamageNumbers_Taken(pb->netId, local, has, src, p1, (DamageType)dm.type, p2, (DamageType)dm.extraType);
    }
    double gFlushGroundTotal = 0.0; // (#2720) running total of FlushGround apply time: a message's timer subtracts how much it grew, so nested OnMessage calls (SyncDone, Resync) keep terrain out of their own time too
    bool SlowMsgOver(double elapsed, double excluded) { return elapsed - excluded > 1.0; }
    // (#5637) The host's saved rules replace ours once; then every change of ours goes to it, two a second at most.
    void SyncPickupRules(NetClient& c) {
        if (!c.inventory || !c.pickupSynced) return;
        auto& mine = c.inventory->pickup.keepUpTo;
        if (c.pickupPending) { mine = c.pickupSent; c.pickupPending = false; return; }
        if (c.state != NetClient::State::Joined || mine == c.pickupSent || GetTime() - c.pickupSentAt < 0.5) return;
        c.pickupSent = mine; c.pickupSentAt = GetTime();
        MsgPickupRules m;
        for (const auto& [item, n] : mine) m.rules.emplace_back(item, (uint32_t)std::min(n, 1000000));
        SendMsg(c, m);
    }
    // (#6929) The fingerprint of a cell layout: id, centi and data per cell, joined by `|` (the layout is sent only when it changes).
    std::string InvLayoutKey(const Inventory& inv) {
        std::string key;
        for (const InvSlot& s : inv.grid()) {
            if (!key.empty()) key += '|';
            key += s.id; key += ':'; key += std::to_string(s.centi); key += ':'; key += s.data;
        }
        return key;
    }
    MsgInvLayout InvLayoutOf(const Inventory& inv) {
        MsgInvLayout m;
        for (const InvSlot& s : inv.grid()) m.cells.push_back({ s.id, s.centi, s.data });
        return m;
    }
    // (#6929) heat/freshness follow the (id, data) key, not the cell: aggregate the old grid by key, then write the
    // message cells, taking heat (amount-weighted) and freshLeft from the key's aggregate.
    void ApplyInvLayout(Inventory& inv, const MsgInvLayout& m) {
        const std::vector<InvSlot> old = inv.grid(); // snapshot before writing
        struct Agg { int64_t total = 0; double heatSum = 0.0; int64_t fresh = -1; }; // fresh folded with MixFresh in old-cell order
        std::map<std::pair<std::string, std::string>, Agg> byKey;
        for (const InvSlot& s : old) {
            if (s.empty()) continue;
            Agg& a = byKey[{ s.id, s.data }];
            a.total += s.centi;
            a.heatSum += (double)s.centi * (double)s.heat;
            a.fresh = MixFresh(a.total - s.centi, a.fresh, s.centi, s.freshLeft); // fold in old-cell order
        }
        auto& g = inv.grid();
        for (size_t i = 0; i < m.cells.size() && i < g.size(); ++i) {
            g[i].id = m.cells[i].id; g[i].centi = m.cells[i].centi; g[i].data = m.cells[i].data;
            if (m.cells[i].id.empty()) { g[i].centi = 0; g[i].heat = 0.0f; g[i].freshLeft = -1; continue; }
            auto it = byKey.find({ m.cells[i].id, m.cells[i].data });
            if (it == byKey.end() || it->second.total <= 0) { g[i].heat = 0.0f; g[i].freshLeft = -1; }
            else { g[i].heat = (float)(it->second.heatSum / (double)it->second.total); g[i].freshLeft = it->second.fresh; }
        }
    }
    void SyncInvLayout(NetClient& c) {
        if (c.hasPendingLayout) return;
        if (c.state != NetClient::State::Joined || !c.inventory) return;
        const std::string key = InvLayoutKey(*c.inventory);
        if (key == c.layoutSent || GetTime() - c.layoutSentAt < 0.5) return; // unchanged, or two a second at most
        c.layoutSent = key; c.layoutSentAt = GetTime();
        SendMsg(c, InvLayoutOf(*c.inventory));
    }
    void FlushGround(NetClient& c) { // (#5621)
        if (c.ground.empty()) return;
        const size_t edits = c.ground.size(); const double started = GetTime(); // (#2720) timed here, with its own line
        if (Planetoid* p = Planetoid::findNet(c.groundBody)) ApplyTerrainEdits(*p, c.ground.data(), c.ground.size(), EditCause::Remote);
        c.ground.clear();
        const double dt = GetTime() - started;
        gFlushGroundTotal += dt;
        if (dt > 1.0) printf("join: slow terrain apply: %zu edits in %.2f s\n", edits, dt);
    }
    // (#3699) The desync dump: one line per region whose checksum differs from the server's (0: that side has no edits).
    // At 256 KiB it becomes desync_dump.old.txt (replacing that) and a new one starts.
    void DumpDesync(NetClient& c, uint64_t body, uint64_t key, uint64_t mine, uint64_t host) {
        ++c.resyncDiffered;
        if (!DirectoryExists("saves")) MakeDirectory("saves");
        if (FileExists("saves/desync_dump.txt") && GetFileLength("saves/desync_dump.txt") >= 256 * 1024) {
            remove("saves/desync_dump.old.txt");
            rename("saves/desync_dump.txt", "saves/desync_dump.old.txt");
        }
        FILE* f = fopen("saves/desync_dump.txt", "a");
        if (!f) return;
        int rx, ry, rz;
        TerrainDeltas::Unpack(key, rx, ry, rz);
        fprintf(f, "resync %.1f body %llu region %d %d %d mine %016llx host %016llx\n", WorldTime(), (unsigned long long)body, rx, ry, rz,
                (unsigned long long)mine, (unsigned long long)host);
        fclose(f);
    }
    // (#3699) Pure desync dump from two (body, region key) -> hash tables: a header counting every difference
    // (differing, missing on either side), then at most 20 detail lines in sorted key order. Empty when equal.
    std::vector<std::string> DesyncDumpLines(const std::map<std::pair<uint64_t, uint64_t>, uint64_t>& mine,
                                             const std::map<std::pair<uint64_t, uint64_t>, uint64_t>& host) {
        std::vector<std::pair<uint64_t, uint64_t>> keys;
        for (const auto& [k, v] : mine) keys.push_back(k);
        for (const auto& [k, v] : host) if (!mine.count(k)) keys.push_back(k);
        std::vector<std::string> detail;
        for (const auto& k : keys) {
            const auto mi = mine.find(k), hi = host.find(k);
            if (mi != mine.end() && hi != host.end() && mi->second == hi->second) continue;
            char buf[160];
            std::snprintf(buf, sizeof(buf), "resync desync body %llu region %llu mine %016llx host %016llx%s%s",
                          (unsigned long long)k.first, (unsigned long long)k.second,
                          (unsigned long long)(mi == mine.end() ? 0 : mi->second),
                          (unsigned long long)(hi == host.end() ? 0 : hi->second),
                          mi == mine.end() ? " missing locally" : "", hi == host.end() ? " missing on host" : "");
            detail.push_back(buf);
        }
        if (detail.empty()) return {};
        std::vector<std::string> out{ "resync desync: " + std::to_string(detail.size()) + " regions differ" };
        for (size_t i = 0; i < detail.size() && i < 20; ++i) out.push_back(detail[i]);
        return out;
    }
    // (#3699) Seconds between automatic compares, from RAYLIBGAME_RESYNC_EVERY: 0 or less = off, else at least 10 (the
    // server takes one per 10 s); unset or not a number: 10 minutes.
    double ResyncEvery(const char* s) {
        if (!s) return 600.0;
        char* end = nullptr;
        const double v = strtod(s, &end);
        if (end == s || *end || !std::isfinite(v)) return 600.0;
        return v > 0.0 ? std::max(v, 10.0) : 0.0;
    }
    // (#3699) True: the automatic compare already refetched this exact difference and it came back (see resyncSeen).
    bool ResyncKnown(NetClient& c, uint64_t body, uint64_t key, uint64_t mine, uint64_t host) {
        std::pair<uint64_t, uint64_t>& seen = c.resyncSeen[{ body, key }];
        const std::pair<uint64_t, uint64_t> now{ mine, host };
        if (c.resyncQuiet && seen == now) return true;
        seen = now;
        return false;
    }
    // The index is in: which entries do we lack? One we already hold with the same hash is skipped (a cached client save).
    // `held`: a resync's worker hashes; null (the join sync): hashed here.
    void SendWant(NetClient& c, const NetResyncHashes* held) {
        const bool install = !Host_Listening(); // (a host in this process: same world; fetched to check, not installed)
        MsgSyncWant want; want.snapshot = c.syncSnapshot; want.total = (uint32_t)c.syncIndex.size();
        want.bits.assign((c.syncIndex.size() + 7) / 8, 0);
        c.syncWanted.assign(c.syncIndex.size(), 0);
        std::map<uint64_t, std::set<uint64_t>> listed; // regions in the snapshot, by body
        for (size_t i = 0; i < c.syncIndex.size(); ++i) {
            const NetSyncEntry& e = c.syncIndex[i];
            Planetoid* p = Planetoid::findNet(e.body);
            uint64_t mine = 0;
            if (e.kind == NetSyncKind::Region) {
                listed[e.body].insert(e.key);
                if (held) { const auto it = held->mine.find({ e.body, e.key }); if (it != held->mine.end()) mine = it->second; }
                else if (p && p->edits && !c.syncAssumeEmpty) { const std::vector<uint8_t> b = Region_Encode(*p->edits, e.key); if (b.size() > 8) mine = Region_Hash(b); }
            } else if (p && p->plots && !c.syncAssumeEmpty) mine = Region_Hash(Plots_Blob(*p->plots, p->netId));
            if (mine == e.hash) continue;
            if (held) {
                if (p && ResyncKnown(c, e.body, e.key, mine, e.hash)) continue; // (no body: nothing to refetch into yet)
                DumpDesync(c, e.body, e.key, mine, e.hash);
            }
            want.bits[i / 8] |= (uint8_t)(1u << (i % 8));
            c.syncWanted[i] = 1; ++c.syncEntriesWanted; c.syncBytesWanted += e.size;
        }
        // Regions we hold that the server has no edits in: back to the generated ground.
        if (install && held) {
            for (const auto& [at, mine] : held->mine) {
                const auto& [body, k] = at;
                Planetoid* p = Planetoid::findNet(body);
                if (!p || listed[body].count(k) || ResyncKnown(c, body, k, mine, 0)) continue;
                DumpDesync(c, body, k, mine, 0);
                if (Region_Install(*p, k, nullptr, 0)) ++c.syncCleared;
                else c.resyncSeen.erase(at);
            }
        } else if (install && !c.syncAssumeEmpty) {
            for (Planetoid* p : Planetoid::All()) {
                if (!p->edits || !p->netId) continue;
                for (TerrainDeltas::Key k : Regions_List(*p->edits))
                    if (!listed[p->netId].count(k) && Region_Install(*p, k, nullptr, 0)) ++c.syncCleared;
            }
        }
        if (held) {
            std::map<std::pair<uint64_t, uint64_t>, uint64_t> host;
            for (const NetSyncEntry& e : c.syncIndex) if (e.kind == NetSyncKind::Region) host[{ e.body, e.key }] = e.hash;
            for (const std::string& line : DesyncDumpLines(held->mine, host)) printf("%s\n", line.c_str());
        }
        c.resyncWanted = held != nullptr;
        SendMsg(c, want);
    }
    // (#3134) A from-0 "[team] <name>: <text>" line from a blocked roster session is hidden on this client only.
    bool TeamChatFromBlocked(const NetClient& c, const std::string& text) {
        if (text.rfind("[team] ", 0) != 0) return false;
        uint32_t bestSession = 0; size_t bestLen = 0; bool have = false; // the longest roster name this line starts with
        for (const auto& [session, rosterName] : c.roster) {
            const std::string prefix = "[team] " + rosterName + ": ";
            if (text.rfind(prefix, 0) == 0 && rosterName.size() > bestLen) { bestSession = session; bestLen = rosterName.size(); have = true; }
        }
        return have && NetClient_SessionBlocked(c, bestSession);
    }
    void OnMessage(NetClient& c, const NetMessage& m) {
        c.lastHeard = GetTime();
        const NetMsg kind = NetPeek(m.data);
        // (#2720) name the message a joined client stands in: one line per message handled over 1 s, with type and size.
        struct SlowMsg { NetMsg kind; size_t bytes; double started; double flushAtStart; ~SlowMsg() { if (SlowMsgOver(GetTime() - started, gFlushGroundTotal - flushAtStart)) printf("join: slow net message %s %zu bytes in %.2f s\n", NetMsgName(kind), bytes, GetTime() - started - (gFlushGroundTotal - flushAtStart)); } };
        SlowMsg slow{ kind, m.data.size(), GetTime(), gFlushGroundTotal };
        if (kind != NetMsg::TerrainEdit) FlushGround(c); // (#5621: the server's order holds; the apply is timed inside FlushGround, not charged here)
        // (#4758) SyncIndex is on the streaming lane: it can overtake the Welcome (lane 0), so it waits for it.
        if (c.state == NetClient::State::AwaitingWelcome && kind == NetMsg::SyncIndex) { c.syncHeld.push_back(m); return; }
        if (c.syncHold && (kind == NetMsg::SyncIndex || kind == NetMsg::SyncData || kind == NetMsg::SyncDone || kind == NetMsg::Plants || kind == NetMsg::FarmFields || kind == NetMsg::Claims)) { c.syncHeld.push_back(m); return; } // (#776; #335: plants and fields need the bodies too)
        // (#3699) a resync's index may overtake the server's Resync (another lane): it waits for it.
        if (c.resyncAsked && (kind == NetMsg::SyncIndex || kind == NetMsg::SyncData || kind == NetMsg::SyncDone)) { c.syncHeld.push_back(m); return; }
        NetReader r(m.data.data() + (m.data.empty() ? 0 : 1), m.data.empty() ? 0 : m.data.size() - 1);
        switch (kind) {
            case NetMsg::Resync: { // (#3699) the server's snapshot is taken: live edits from here wait for its SyncDone
                MsgResync q;
                if (c.state != NetClient::State::Joined || !NetRead(r, q) || !c.resyncAsked) return;
                c.resyncAsked = false; c.syncing = c.resyncing = true; c.syncStartedAt = GetTime();
                c.syncPages = c.syncPagesGot = 0; c.syncSnapshot = 0; c.resyncDiffered = 0;
                c.syncEntriesWanted = c.syncEntriesDone = c.syncHashBad = c.syncInstalled = c.syncCleared = c.syncQueued = 0;
                c.syncBytes = c.syncBytesWanted = 0;
                std::vector<NetMessage> early;
                early.swap(c.syncHeld);
                for (const NetMessage& e : early) OnMessage(c, e);
                return;
            }
            case NetMsg::Welcome: {
                MsgWelcome w;
                if (c.state != NetClient::State::AwaitingWelcome || !NetRead(r, w)) return;
                LeyGridStoreClear(gLeyGridStore); // (a new world load: the host sends the grid only after SyncDone)
                c.welcome = w; c.serverTick = w.serverTick; c.state = NetClient::State::Joined;
                if (gNetRole == NetRole::Client) Caravan_ResetMirror(); // (#3781) a new host's seq starts low
                if (gNetRole == NetRole::Client) Settlers_ResetMirror(); // (#5576)
                c.syncing = true; c.syncStartedAt = GetTime(); c.syncDoneAt = -1.0; // (#776) the world's edits come next
                if (gNetRole == NetRole::Client) SetWorldTime(w.worldTime); // #339: the server's clock (spin, orbits, sun, weather derive from it)
                if (gNetRole == NetRole::Client) worldDifficulty = (int)w.settings.difficulty; // (#3306) the host's difficulty (NetRead already rejects out-of-range): AllMut and the creature rows resolve from it
                return;
            }
            case NetMsg::LeyGrid: { // (#6727) the host's ley grid for one body: stored, never computed here
                MsgLeyGrid m;
                if (c.state != NetClient::State::Joined || !NetRead(r, m)) return;
                LeyGridStorePut(gLeyGridStore, m);
                return;
            }
            case NetMsg::BakeData: { // (#998) the next piece of the server's erosion bake, in order (reliable)
                MsgBakeData d;
                if (c.bake != NetClient::Bake::Fetching || !NetRead(r, d) || d.hash != c.welcome.bakeHash) return;
                if (d.total == 0 || d.offset != c.bakeGot || (c.bakeTotal != 0 && d.total != c.bakeTotal)) { BakeEnd(c, false); return; } // (refused, or out of step)
                c.bakeTotal = d.total;
                if (fwrite(d.bytes.data(), 1, d.bytes.size(), c.bakeFile) != d.bytes.size()) { BakeEnd(c, false); return; }
                c.bakeGot += d.bytes.size();
                if (c.bakeGot == c.bakeTotal) BakeEnd(c, true);
                return;
            }
            case NetMsg::Reject: {
                MsgReject j;
                if (!NetRead(r, j)) return;
                c.reject = j;
                End(c, NetClient::State::Rejected);
                return;
            }
            case NetMsg::Bye: { MsgBye b; if (NetRead(r, b)) { c.bye = b.reason; End(c, NetClient::State::Closed); } return; }
            case NetMsg::Pong: {
                MsgPong p;
                if (!NetRead(r, p)) return;
                c.rttMs = (GetTime() - p.clientTime) * 1000.0; c.serverTick = p.serverTick; ++c.pongs;
                { // #339: keep following the server's world clock (slewed: the sky never jumps); a host's own clients only measure it
                    if (!c.clockFilter.Use(c.rttMs)) return;
                    const double est = p.worldTime + 0.0005 * c.rttMs;
                    ++c.clockPongs; c.clockError = est - WorldTime(); if (c.pongs > 1) c.worstClockError = std::max(c.worstClockError, std::abs(c.clockError));
                    if (gNetRole == NetRole::Client) WorldTime_Follow(est);
                }
                return;
            }
            case NetMsg::Shower: { MsgShower s; if (NetRead(r, s)) c.shower = s; return; }
            case NetMsg::Chat: { MsgChat m; if (c.state == NetClient::State::Joined && NetRead(r, m)) {
                if (m.from != 0 && NetClient_SessionBlocked(c, m.from)) return; // (#3134) blocked player: drop on this client only
                if (m.from == 0 && TeamChatFromBlocked(c, m.text)) return; // (#3134) blocked teammate's [team] line: drop on this client only
                if (m.from == 0) { // host/system: keep the leading indent (a cache's "  " reward lines, RuinCache_TakeHostLine) but still sanitise the rest
                    size_t indent = 0; while (indent < m.text.size() && m.text[indent] == ' ') ++indent;
                    m.text = m.text.substr(0, indent) + TextSafe_Sanitize(m.text.substr(indent), TextKind::Chat);
                } else m.text = TextSafe_Sanitize(m.text, TextKind::Chat);
                c.chat.push_back(m); if (c.chat.size() > 64) c.chat.pop_front(); } return; } // (#326)
            case NetMsg::VoiceChat: { // (#3134) a nearby player's voice frame
                MsgVoiceChat m;
                if (c.state != NetClient::State::Joined || !NetRead(r, m)) return;
                if (NetClient_SessionBlocked(c, m.from)) return; // (#3134) blocked voice is neither queued nor counted
                ++c.voiceMsgs;
                c.voice.push_back(std::move(m)); if (c.voice.size() > 64) c.voice.pop_front();
                return;
            }
            case NetMsg::Roster: {
                MsgRoster ro;
                if (c.state != NetClient::State::Joined || !NetRead(r, ro)) return;
                c.roster.clear();
                c.rosterPublicIds.clear();
                for (const auto& e : ro.players) {
                    c.roster[e.session] = e.name;
                    if (!e.publicId.empty()) c.rosterPublicIds[e.session] = e.publicId;
                }
                // Gone: forget their states and loadout (a reconnect starts them fresh).
                for (auto it = c.others.begin(); it != c.others.end();) it = c.roster.count(it->first) ? std::next(it) : c.others.erase(it);
                for (auto it = c.loadouts.begin(); it != c.loadouts.end();) it = c.roster.count(it->first) ? std::next(it) : c.loadouts.erase(it);
                ++c.rosters;
                return;
            }
            case NetMsg::Loadout: {
                MsgLoadout l;
                if (c.state != NetClient::State::Joined || !NetRead(r, l) || l.session == 0) return;
                if (l.session != c.welcome.session) c.loadouts[l.session] = l;
                return;
            }
            case NetMsg::TerrainEdit: { // (#329) in the server's order; a host in this process already changed the world
                MsgTerrainEdit t;
                if (c.state != NetClient::State::Joined || !NetRead(r, t)) return;
                if (c.syncing) { c.syncQueue.push_back(m); ++c.syncQueued; return; } // (#776) after the join snapshot
                ++c.editsSeen;
                c.editOrder = c.editOrder * 1099511628211ull ^ (((uint64_t)t.session << 32) | t.seq); // the order, to compare clients
                if (t.session == c.welcome.session) ++c.editsOwn;
                if (!(t.flags & 3) && t.strength > 0.0f) ++c.placesSeen;
                if (c.keepPlotLog) c.terrainLog.push_back(t);
                if (Host_Listening()) return;
                if (t.body != c.groundBody) FlushGround(c); // (#2720) the previous body's apply is timed inside FlushGround, not charged to this TerrainEdit
                c.groundBody = t.body; c.ground.push_back(NetClient_ToEdit(t)); // (#5621: a site's hundreds go in as one fold)
                return;
            }
            case NetMsg::EditRefused: {
                MsgEditRefused f;
                if (c.state != NetClient::State::Joined || !NetRead(r, f)) return;
                ++c.editsRefused; c.lastRefusal = f.why; c.refusedWhy |= 1u << (unsigned)f.why;
                return;
            }
            case NetMsg::InventoryDelta: { // the server's inventory is the truth: ours follows it exactly (hundredths)
                MsgInventoryDelta d;
                if (c.state != NetClient::State::Joined || !NetRead(r, d)) return;
                ++c.inventoryDeltas;
                if (c.inventory) ApplyInventoryDelta(*c.inventory, d);
                else c.pendingInventory.push_back(d); // (#803) before the game attached its inventory: kept for then
                return;
            }
            case NetMsg::PickupRules: { // (#5637) the rules the host has saved for us, at the join
                MsgPickupRules m;
                if (c.state != NetClient::State::Joined || !NetRead(r, m)) return;
                c.pickupSent.clear();
                for (const auto& [item, n] : m.rules) c.pickupSent[item] = (int)n;
                c.pickupSynced = c.pickupPending = true;
                SyncPickupRules(c);
                return;
            }
            case NetMsg::InvLayout: { // (#6929) the host's saved cell layout for us, at the join: heat/freshness stay ours
                MsgInvLayout m;
                if (c.state != NetClient::State::Joined || !NetRead(r, m)) return;
                if (!c.inventory) { c.pendingLayout = m; c.hasPendingLayout = true; return; } // before attach: kept for then
                ApplyInvLayout(*c.inventory, m);
                return;
            }
            case NetMsg::Contraption: { // (#3839) the host's lifted bodies; a host in this process already has them
                MsgContraption x;
                if (c.state != NetClient::State::Joined || !NetRead(r, x)) { ++c.contraptionDropped; printf("contraption: dropped %d\n", c.contraptionDropped); return; } // (#5967)
                if (c.syncing) { c.syncQueue.push_back(m); ++c.syncQueued; return; } // (#776) after the join snapshot
                if (c.keepContraptionLog) c.contraptionLog.push_back(x);
                if (!Host_Listening() && c.scene) NetClient_ApplyContraption(*c.scene, x);
                return;
            }
            case NetMsg::PlotEdit: { // (#330) in the server's order; a host in this process already changed the world
                MsgPlotEdit e;
                if (c.state != NetClient::State::Joined || !NetRead(r, e)) return;
                if (c.syncing) { c.syncQueue.push_back(m); ++c.syncQueued; return; } // (#776) after the join snapshot
                ++c.plotEdits;
                c.plotOrder = c.plotOrder * 1099511628211ull ^ (((uint64_t)e.session << 40) ^ ((uint64_t)e.seq << 8) ^ (uint64_t)e.op);
                if (e.session == c.welcome.session) { ++c.plotEditsOwn; if (e.op == NetPartOp::NewPlot) c.lastNewPlot = e.plot; }
                if (c.keepPlotLog) c.plotLog.push_back(e);
                if (Host_Listening()) return;
                Planetoid* p = Planetoid::findNet(e.body);
                if (!p) return;
                if (NetClient_ApplyBuilt(*p, e)) return;
                Plot* plot = p->plots ? p->plots->byId(e.plot) : nullptr;
                if (!plot) { printf("join: a plot edit (op %d) for plot %u we don't have: dropped\n", (int)e.op, e.plot); return; } // (#5927)
                const int cue = EditCueOf(e.op, e.op == NetPartOp::Micro ? e.micro.mode == 0 : e.formed != 0, e.session, c.welcome.session);
                DVec3 at{};
                Vector3 local{};
                const bool have = cue && EditCuePoint(*plot, e, local);
                if (have) at = p->toWorldD(DVec3(plot->toBody(local)));
                if (e.op == NetPartOp::Place) {
                    Part part{}; part.type = (PartType)e.part.type; part.origin = { e.part.x, e.part.y, e.part.z }; part.orient = e.part.orient; part.material = e.part.material;
                    BuildTool_ApplyPart(*p, *plot, part);
                } else if (e.op == NetPartOp::BeltAdd || e.op == NetPartOp::BeltRemove || e.op == NetPartOp::TubeFilter) { // (#2054, #1695) the server's belt layout
                    NetClient_ApplyBeltEdit(*plot, e);
                } else if (e.op == NetPartOp::Form) { // (#1429 PR 3) a controller formed or unformed (the server's verdict)
                    const bool changed = Multiblock_SetFormed(*plot, (int)e.partIndex, e.formed != 0);
                    if (changed || e.session == c.welcome.session) BuildTool_NoteFormed(*p, *plot, (int)e.partIndex, e.formed != 0); // (our own wrench says so again)
                } else if (e.op == NetPartOp::Micro) {
                    plot->microApplyNet(e.micro);
                } else plot->remove((int)e.partIndex);
                // (#3916) hear it: gate the #776 join-sync replay burst (GetTime() - syncDoneAt > 1.0).
                // Values: buildtool.cpp:825 Build 0.5/1.2; :585/:607 Dig 0.5/1.3.
                if (have && EditCueAudible(at) && GetTime() - c.syncDoneAt > 1.0)
                    Audio_PlayAt(cue == 1 ? Sfx::Build : Sfx::Dismantle, at, 0.5f, cue == 1 ? 1.2f : 1.3f);
                return;
            }
            case NetMsg::SyncIndex: { // (#776) a page of the join snapshot's entries; all in: say which we need
                MsgSyncIndex x;
                if (c.state != NetClient::State::Joined || !NetRead(r, x) || !c.syncing) return;
                if (x.snapshot != c.syncSnapshot || c.syncPages == 0) { c.syncSnapshot = x.snapshot; c.syncPages = x.pages; c.syncPagesGot = 0; c.syncIndex.assign(x.total, NetSyncEntry{}); }
                const size_t base = (size_t)x.page * kSyncIndexPage;
                for (size_t i = 0; i < x.entries.size() && base + i < c.syncIndex.size(); ++i) c.syncIndex[base + i] = x.entries[i];
                if (++c.syncPagesGot < c.syncPages) return;
                if (!c.resyncing) { SendWant(c, nullptr); return; }
                // (#3699) In play: hashing every region held the frame, so a worker does it, on the immutable snapshots.
                std::vector<std::pair<uint64_t, std::shared_ptr<const TerrainDeltas>>> snaps;
                if (!c.syncAssumeEmpty)
                    for (Planetoid* p : Planetoid::All())
                        if (p->edits && p->netId) snaps.push_back({ p->netId, p->edits });
                c.resyncHashes = std::async(std::launch::async, [snaps] {
                    NetResyncHashes out;
                    const auto t0 = std::chrono::steady_clock::now();
                    for (const auto& [body, snap] : snaps)
                        for (TerrainDeltas::Key k : Regions_List(*snap)) out.mine[{ body, k }] = Region_Hash(Region_Encode(*snap, k));
                    out.ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
                    return out;
                });
                return;
            }
            case NetMsg::SyncData: {
                MsgSyncData d;
                if (c.state != NetClient::State::Joined || !NetRead(r, d) || d.snapshot != c.syncSnapshot || d.entry >= c.syncIndex.size() || d.entry >= c.syncWanted.size() || !c.syncWanted[d.entry]) return; // (#3481) syncWanted is sized only once the index is complete
                const NetSyncEntry& e = c.syncIndex[d.entry]; // (e.size: as stored; d.size: as sent, compressed)
                std::vector<uint8_t>& buf = c.syncBuf[d.entry];
                if (c.syncGot[d.entry] == 0 && buf.empty()) buf.assign(d.size, 0);
                if (buf.size() != d.size) return; // (pieces of one entry all carry its sent size)
                std::copy(d.bytes.begin(), d.bytes.end(), buf.begin() + d.offset);
                c.syncBytes += d.bytes.size();
                if ((c.syncGot[d.entry] += (uint32_t)d.bytes.size()) < d.size) return;
                // Complete: check it, install it.
                c.syncWanted[d.entry] = 0; ++c.syncEntriesDone;
                std::vector<uint8_t> plain; // (sent DEFLATE-compressed; hashed as stored)
                SyncInflate(buf, e.size, plain); // #3550: capped; a damaged stream leaves plain empty, the hash check counts it bad
                bool installed = false;
                if (Region_Hash(plain) != e.hash) ++c.syncHashBad;
                else if (!Host_Listening()) {
                    if (Planetoid* p = Planetoid::findNet(e.body)) {
                        const bool ok = e.kind == NetSyncKind::Region ? Region_Install(*p, e.key, plain.data(), plain.size()) : Plots_Install(*p, plain);
                        if (ok) ++c.syncInstalled; else ++c.syncHashBad;
                        installed = ok;
                    }
                }
                if (c.resyncing && !installed) c.resyncSeen.erase({ e.body, e.key }); // (not refetched after all)
                c.syncBuf.erase(d.entry); c.syncGot.erase(d.entry);
                return;
            }
            case NetMsg::SyncDone: { // everything asked for is here: the live edits held since the snapshot apply now, in order
                MsgSyncDone d;
                if (c.state != NetClient::State::Joined || !NetRead(r, d) || d.snapshot != c.syncSnapshot) return;
                c.syncing = false;
                if (!c.resyncing) c.syncDoneAt = GetTime(); // the join's: remote edit sounds are muted for 1 s after it
                if (c.resyncing) {
                    c.resyncing = false;
                    for (size_t i = 0; c.resyncWanted && i < c.syncWanted.size(); ++i) // (asked for, never completed)
                        if (c.syncWanted[i]) c.resyncSeen.erase({ c.syncIndex[i].body, c.syncIndex[i].key });
                    c.resyncWanted = false;
                    const std::string result = c.resyncDiffered ? "resync: " + std::to_string(c.resyncDiffered) + " terrain regions differed (saves/desync_dump.txt)"
                                                                : std::string("resync: the terrain matches the server's");
                    if (!c.resyncQuiet) c.chat.push_back(MsgChat{ 0, result });
                    else if (c.resyncDiffered) printf("join: automatic %s\n", result.c_str());
                    c.resyncQuiet = false;
                    // Oil-seep basins are cut on this side only (ambience.cpp): a refetched region lost its basin, so the seeps re-check.
                    if (c.resyncDiffered && !Host_Listening()) Ambience_Reset();
                }
                std::vector<NetMessage> held;
                held.swap(c.syncQueue);
                for (const NetMessage& q : held) OnMessage(c, q);
                if (c.resyncAgain) { c.resyncAgain = false; NetClient_Resync(c); } // (#3699) typed during an automatic one
                return;
            }
            case NetMsg::PartRefused: {
                MsgPartRefused f;
                if (c.state != NetClient::State::Joined || !NetRead(r, f)) return;
                ++c.partsRefused; c.partRefusedWhy |= 1u << (unsigned)f.why;
                return;
            }
            case NetMsg::PlayerState: {
                MsgPlayerState s;
                if (c.state != NetClient::State::Joined || !NetRead(r, s)) return;
                OnPlayerState(c, s);
                return;
            }
            case NetMsg::Animals: { // (#334) the server's animals near us; only a client process keeps copies (a host here owns the real ones)
                MsgAnimals am;
                if (c.state != NetClient::State::Joined || !NetRead(r, am)) return;
                ++c.animalMsgs;
                for (const MsgAnimals::Entry& e : am.entries) c.animalFlags[e.netId] = e.flags; // (#3622) the flags a joined client decodes (net/elite-tells): recorded even when this process also hosts
                if (!gAnimalsReplicated) return;
                static std::vector<AnimalNet> in; in.clear();
                for (const MsgAnimals::Entry& e : am.entries) in.push_back({ e.netId, e.species, e.body, e.pos.toFloat(), e.heading, e.state, e.health, e.age, e.flags });
                Animals_ApplyNet(in, am.removed);
                return;
            }
            case NetMsg::CreatureFx: { // (#1343, #1364) the server's creature shots (flown here) and creature events (heard here)
                MsgCreatureFx fx;
                if (c.state != NetClient::State::Joined || !NetRead(r, fx)) return;
                ++c.creatureFxMsgs;
                for (const MsgCreatureFx::Shot& s : fx.shots) if (s.kind > 2) ++c.playerShotsHeard; // (#1222: past the creature rows)
                if (gAnimalsReplicated) Animals_ApplyFx(fx);
                return;
            }
            case NetMsg::Damage: { // (#334 slice 2) a hit on our player (an animal's bite): the damage here (shield, health), the shove the server's
                MsgDamage dm;
                if (c.state != NetClient::State::Joined || !NetRead(r, dm)) return;
                if (dm.hitFx == 4) { // (#3907) a strike that missed: its caption, nothing of a hit
                    ++c.missesHeard;
                    if (gNetRole == NetRole::Client) { Player& pl = LocalSession().player; DVec3 local{}; const Planetoid* pb = pl.bodyLocal(local); NetClient_ApplyHitFx(pl, dm, pb); }
                    return;
                }
                ++c.damageTaken;
                c.lastDamageShot = dm.shot;
                c.lastDamage = dm.amount;
                c.lastDamageDealt = dm.dealt; c.lastDamageType = dm.type; c.lastDamageExtraType = dm.extraType;
                c.lastDamageExtraAmount = dm.extraAmount; c.lastDamageOutcome = dm.outcome;
                c.lastDamageBlocked = (dm.outcome & 4) != 0;
                if (gNetRole != NetRole::Client) return; // (a host's in-process test client: the host's own player isn't the one hit)
                // (#337) the server's copy took the damage (its health arrives in Vitals) and the shove: here only the hit's feel
                // (the camera shake and the hit-stop read these).
                SurvivalState& sv = LocalSession().survival;
                sv.lastHitAt = SimTime(); sv.lastHitStrength = std::min(1.0f, dm.amount / 20.0f);
                NetClient_ApplyHitStatus(sv, dm.status); // (#4021) the hit's status effect lands on our survival; the host stays the truth for health
                NetClient_ApplyHitStagger(sv, dm.stagger); // (#5840) the host's stagger byte: 1 broke our poise
                // (#3388) the number floats over our player, shifted toward the attacker: the message carries no type, so the unknown colour.
                { Player& pl = LocalSession().player; DVec3 local{}; const Planetoid* pb = pl.bodyLocal(local); DamageFeedbackNumbers(pb, local, dm); }
                { Player& pl = LocalSession().player; DVec3 local{}; const Planetoid* pb = pl.bodyLocal(local); NetClient_ApplyHitFx(pl, dm, pb); }
                return;
            }
            case NetMsg::CaveGasBlast: { // (#3907) a methane pocket went off on the host's body: the same burn, sound and particles here
                MsgCaveGasBlast k;
                if (c.state != NetClient::State::Joined || !NetRead(r, k)) return;
                if (gNetRole != NetRole::Client) return;
                if (Planetoid* b = Planetoid::findNet(k.body)) CaveGas_BlastSeen(*b, k.id, k.local.toFloat(), k.radius);
                return;
            }
            case NetMsg::HitResult: { // (#3391) what our own hit on a creature dealt, as the host resolved it
                MsgHitResult m;
                if (c.state != NetClient::State::Joined || !NetRead(r, m)) return;
                ++c.hitResults;
                c.lastHitResult = m;
                if (gNetRole != NetRole::Client) return; // (a host's in-process test client: its hit isn't the host player's)
                NetClient_ApplyHitResult(LocalSession().survival, m);
                return;
            }
            case NetMsg::ChargeFx: { // (#4235) an explosion the host resolved: the same dust and boom here
                MsgChargeFx m;
                if (c.state != NetClient::State::Joined || !NetRead(r, m)) return;
                ++c.chargeFxMsgs; c.lastChargeFx = m;
                if (gNetRole != NetRole::Client || m.kind != kChargeFxBlast) return; // (no fuse visuals yet)
                if (Planetoid* b = Planetoid::findNet(m.body)) Explosives_Fx(*b, m.local.toFloat(), m.radius);
                return;
            }
            case NetMsg::FlareThrow: { // (#2079) the host's flare thrown on that body: the same flare here
                MsgFlareThrow t;
                if (c.state != NetClient::State::Joined || !NetRead(r, t)) return;
                if (Planetoid* b = Planetoid::findNet(t.body)) Flares_Throw(*b, t.from, t.vel, -1.0f);
                return;
            }
            case NetMsg::MachineView: { // (#332) the machine we watch, as the server simulates it (its screen, the look-at panel)
                MsgMachineView v;
                if (c.state != NetClient::State::Joined || !NetRead(r, v)) return;
                ++c.machineViews;
                c.lastMachineView = v;
                if (Planetoid* b = Planetoid::findNet(v.body)) Factory::SetRemoteView({ b->id, v.plot, v.part }, v.view);
                return;
            }
            case NetMsg::MachineStates: { // (#332) which machines of a plot work now (models, smoke)
                MsgMachineStates s;
                if (c.state != NetClient::State::Joined || !NetRead(r, s)) return;
                ++c.machineStates;
                c.lastMachineStates = s;
                if (Planetoid* b = Planetoid::findNet(s.body)) {
                    Factory::SetRemoteWorking(b->id, s.plot, std::vector<int>(s.working.begin(), s.working.end()));
                    std::vector<std::pair<int, std::string>> anvils; anvils.reserve(s.anvils.size()); // (#3913) the piece drawn on each anvil
                    for (const auto& a : s.anvils) anvils.push_back({ (int)a.first, a.second });
                    Factory::SetRemoteAnvils(b->id, s.plot, anvils);
                    Factory::SetRemoteStalled(b->id, s.plot, std::vector<int>(s.stalled.begin(), s.stalled.end()), std::vector<int>(s.unpowered.begin(), s.unpowered.end())); // (#3914)
                    Factory::SetRemoteWorkRates(b->id, s.plot, std::vector<int>(s.working.begin(), s.working.end()), s.rates); // (#4211)
                    if (s.hasSpeeds) Factory::SetRemoteSpeeds(b->id, s.plot, s.speeds); // (#1311) shafts and gears turn as the host's
                }
                return;
            }
            case NetMsg::ForgeState: { // (#1613) the host's forge session of the anvil we watch (or the word that it has none)
                MsgForgeState f;
                if (c.state != NetClient::State::Joined || !NetRead(r, f)) return;
                ++c.forgeStates; c.lastForge = f;
                if (Planetoid* b = Planetoid::findNet(f.body)) {
                    const ForgePattern* pat = f.active ? Forge_Pattern(f.pattern) : nullptr;
                    if (!pat || (int)f.h.size() != kForgeW * kForgeH) { Factory::SetRemoteForge(b->id, f.plot, f.part, nullptr); return; } // (none, or a pattern we don't know)
                    Factory::ForgeSessionView v; v.pattern = pat; v.quick = f.quick; v.finished = f.finished; v.anvilCap = f.anvilCap; v.metalTier = f.metalTier;
                    std::copy(f.h.begin(), f.h.end(), v.state.h.begin());
                    v.state.heat = f.heat; v.state.tick = f.tick; v.state.strokes = (int)f.strokes; v.state.waste = (int)f.waste; v.state.reheats = (int)f.reheats; v.state.inputUnits = (int)f.inputUnits;
                    Factory::SetRemoteForge(b->id, f.plot, f.part, &v);
                }
                return;
            }
            case NetMsg::BeltSnapshot: { // (#1735) a near plot's belts to replay from
                MsgBeltSnapshot s;
                if (c.state != NetClient::State::Joined || !NetRead(r, s)) return;
                c.belts.onSnapshot({ s.body, s.plot }, s.snap, s.names, GetTime());
                return;
            }
            case NetMsg::BeltSteps: { // (#1735) the next belt steps of a plot (NetClient_Update plays them)
                MsgBeltSteps s;
                if (c.state != NetClient::State::Joined || !NetRead(r, s)) return;
                c.belts.onSteps({ s.body, s.plot }, s.epoch, s.first, s.steps, s.checksum, s.names, GetTime());
                return;
            }
            case NetMsg::Plants: { // (#335) plants the server removed (felled, picked up): gone here too, regrowing on the shared clock
                MsgPlants p;
                if (c.state != NetClient::State::Joined || !NetRead(r, p)) return;
                ++c.plantLists; c.plantsRemoved += (int)p.removed.size();
                if (gNetRole != NetRole::Client) return; // (a host in this process has them already)
                Planetoid* b = Planetoid::findNet(p.body);
                if (!b || !b->trees) return;
                const bool mine = p.session != 0 && p.session == c.welcome.session;
                if (p.removed.size() == 1) TerrainTool_PlantRemoved(*b, p.removed[0].first, p.removed[0].second, mine);
                else b->trees->mergeRemovals(p.removed);
                return;
            }
            case NetMsg::SkillState: { // (#920) our skills as the server counts them: the whole state, replacing ours
                MsgSkillState k;
                if (c.state != NetClient::State::Joined || !NetRead(r, k)) return;
                SkillState s;
                size_t a = 0;
                while (a < k.text.size()) {
                    size_t b = k.text.find('\n', a);
                    if (b == std::string::npos) b = k.text.size();
                    Skills_LoadLine(s, k.text.substr(a, b - a).c_str());
                    a = b + 1;
                }
                Skills_ValidateSlots(s); // (#3377) a slot line the table no longer allows is dropped
                c.skills = s;
                ++c.skillStates;
                return;
            }
            case NetMsg::MagicState: { // (#2400) our magic state as the server keeps it: the whole state, replacing ours
                MsgMagicState k;
                if (c.state != NetClient::State::Joined || !NetRead(r, k)) return;
                MagicPlayerState m;
                PotionState p;
                size_t a = 0;
                while (a < k.text.size()) {
                    size_t b = k.text.find('\n', a);
                    if (b == std::string::npos) b = k.text.size();
                    const std::string line = k.text.substr(a, b - a);
                    if (!Potion_LoadLine(p, line.c_str())) MagicSight_LoadLine(m, line.c_str());
                    a = b + 1;
                }
                const bool shown = c.magic.shown; // (#5327) the host never sets shown: keep the client's own toggle
                c.magic = m;
                if (c.magic.sight) c.magic.shown = shown;
                c.potions = p;
                ++c.magicStates;
                CastGate_MagicState(c.cast); // (#2597) the pool is the server's again: nothing spent is pending
                return;
            }
            case NetMsg::CastResult: { // (#2597) what became of our cast request: the wind-up bar, the gate, the HUD's toasts
                MsgCastResult k;
                if (c.state != NetClient::State::Joined || !NetRead(r, k)) return;
                ++c.castResultMsgs;
                c.lastCastResult = k;
                CastGate_Result(c.cast, k, GetTime());
                c.castResults.push_back(k);
                while (c.castResults.size() > 64) c.castResults.pop_front();
                return;
            }
            case NetMsg::BarterResult: { // (#3781) the host's answer to a barter click
                MsgBarterResult t; if (c.state != NetClient::State::Joined || !NetRead(r, t)) return;
                c.lastBarter = t; c.barters.push_back(t); while (c.barters.size() > 8) c.barters.pop_front(); return;
            }
            case NetMsg::CaravanState: { // (#3781) the host's visiting caravan: a client mirrors it (a host in this process has the real one)
                MsgCaravanState t; if (c.state != NetClient::State::Joined || !NetRead(r, t)) return;
                ++c.caravanMsgs;
                c.lastCaravan = t;
                if (gNetRole == NetRole::Client) Caravan_ApplyMirror(t);
                return;
            }
            case NetMsg::SettlerState: { // (#5576) the host's settlers near us: a client mirrors them (a host in this process has the real ones)
                MsgSettlerState t; if (c.state != NetClient::State::Joined || !NetRead(r, t)) return;
                ++c.settlerMsgs;
                c.lastSettlers = t;
                if (gNetRole == NetRole::Client) Settlers_ApplyMirror(t, SimTime());
                return;
            }
            case NetMsg::RecruitResult: { // (#5576) the host's answer to our E at a survivor: the same subtitle as the host's player gets
                MsgRecruitResult t; if (c.state != NetClient::State::Joined || !NetRead(r, t)) return;
                ++c.recruitResults;
                c.lastRecruit = t;
                if (gNetRole == NetRole::Client) Arrival_Hear(t.code, Planetoid::findNet(t.body), t.pos);
                return;
            }
            case NetMsg::Wallet: { // (#5643) our copper and the traders' purses, as the host has them
                MsgWallet t; if (c.state != NetClient::State::Joined || !NetRead(r, t)) return;
                c.wallet = t; ++c.wallets; return;
            }
            case NetMsg::RockTugState: { // (#1279) the host's held rocks: RockTug::Update mirrors them (a host in this process has the real ones)
                MsgRockTugState t; if (c.state != NetClient::State::Joined || !NetRead(r, t)) return;
                ++c.rockTugMsgs; c.lastRockTug = t;
                if (gNetRole == NetRole::Client) RockTug::SetMirror(t);
                return;
            }
            case NetMsg::TradeResult: { // (#4032) the host's answer to a trade command
                MsgTradeResult t; if (c.state != NetClient::State::Joined || !NetRead(r, t)) return;
                c.lastTrade = t; c.trades.push_back(t); while (c.trades.size() > 8) c.trades.pop_front(); return;
            }
            case NetMsg::RiftState: { // (#3859) the built rift ends and which are repaired
                MsgRiftState m;
                if (c.state != NetClient::State::Joined || !NetRead(r, m)) return;
                if (m.clear) c.riftEnds.clear();
                for (const NetRiftEnd& e : m.ends) c.riftEnds[{ e.body, e.end }] = e;
                ++c.riftStates;
                return;
            }
            case NetMsg::RiftResult: { // (#3859) the answer to our rift request, or a repair by a player nearby
                MsgRiftResult m;
                if (c.state != NetClient::State::Joined || !NetRead(r, m)) return;
                c.lastRift = m; ++c.riftResultMsgs;
                c.riftResults.push_back(m); while (c.riftResults.size() > 8) c.riftResults.pop_front();
                if (m.code == NetRiftCode::Travelled && m.session == c.welcome.session) c.respawnGraceUntil = GetTime() + 3.0; // the server moved us: no prediction miss
                return;
            }
            case NetMsg::RitualResult: { // (#5443) the server's answer to our ritual
                MsgRitualResult m;
                if (c.state != NetClient::State::Joined || !NetRead(r, m)) return;
                ++c.ritualResults; c.lastRitual = m;
                if (m.glyph) { c.glyphPending = false; c.lastGlyph = m; }
                c.chat.push_back(MsgChat{ 0, m.text }); if (c.chat.size() > 64) c.chat.pop_front();
                // The weather override is per process: the caller's sky follows the call as the host's does.
                const RitualDef* d = m.done && gNetRole == NetRole::Client ? Ritual_Find(m.id) : nullptr;
                if (d && d->effect == RitualEffect::Weather) Weather_CallRitual(d->amount, d->duration);
                if (gNetRole == NetRole::Client) // (#5254) the caller's own start or refusal cue
                    SpellSounds_Cue(m.done ? "ritual_start" : "ritual_refuse", m.done ? Sfx::Craft : Sfx::Error, m.done ? 0.7f : 0.5f);
                return;
            }
            case NetMsg::SpellFx: { // (#2597) a spell's effect near us: its particles or its light (an unknown kind or code shows nothing)
                MsgSpellFx f;
                if (c.state != NetClient::State::Joined || !NetRead(r, f)) return;
                ++c.spellFxMsgs;
                c.lastSpellFx = f;
                if (gNetRole != NetRole::Client) return; // (a host in this process showed it itself)
                const Planetoid* b = Planetoid::findNet(f.body);
                if (!b) return;
                std::string code;
                for (char ch : f.code) if (ch) code.push_back(ch);
                const Vector3 at{ (float)f.x, (float)f.y, (float)f.z };
                if (f.kind == kNetSpellFxDeliver) SpellFx_Deliver(code, *b, at);
                else if (f.kind == kNetSpellFxLight) {
                    const int t = SpellTokens_FindCode(code);
                    const int kind = t >= 0 ? SpellTokens_All()[t].kind : -1;
                    SpellFx_Light(b, at, f.a, f.b, kind >= 0 ? Mana_Kind(kind).colour : 0xFFFFFFu);
                } else if (f.kind == kNetSpellFxBurst) { // (#2808) a burst's ring, radius `a` dm, in its first effect's colour
                    const int t = SpellTokens_FindCode(code);
                    const int kind = t >= 0 ? SpellTokens_All()[t].kind : -1;
                    SpellFx_Ring(b, at, f.a, kind >= 0 ? Mana_Kind(kind).colour : 0xFFFFFFu);
                }
                return;
            }
            case NetMsg::TrapFx: { // (#3945) dungeon trap effect near us: a falling block or dart to animate
                MsgTrapFx k;
                if (c.state != NetClient::State::Joined || !NetRead(r, k)) return;
                ++c.trapFxMsgs;
                if (gNetRole != NetRole::Client) return;
                DungeonTraps_NetFx(k);
                return;
            }
            case NetMsg::Claims: { // (#343) the land claims: the map's circles and the border near another team's
                MsgClaims k;
                if (c.state != NetClient::State::Joined || !NetRead(r, k)) return;
                ++c.claimLists;
                std::vector<ClaimView> list;
                for (const NetClaim& n : k.claims) {
                    Planetoid* b = Planetoid::findNet(n.body);
                    if (!b) continue;
                    ClaimView v; v.id = n.id; v.team = n.team; v.teamName = n.teamName; v.colour = n.colour; v.body = b->name;
                    v.centre = { n.centre[0], n.centre[1], n.centre[2] }; v.radius = n.radius; v.ours = n.flags & 1; v.allowed = n.flags & 2;
                    list.push_back(std::move(v));
                }
                Claims_SetMirror(list);
                return;
            }
            case NetMsg::FarmFields: { // (#335) the crops near us as the server grows them
                MsgFarmFields f;
                if (c.state != NetClient::State::Joined || !NetRead(r, f)) return;
                ++c.farmLists;
                if (gNetRole != NetRole::Client) return;
                if (Planetoid* b = Planetoid::findNet(f.body)) Farm_SetRemoteFields(*b, f.fields);
                return;
            }
            case NetMsg::QuestBook: { // (#338) our team's quest book as the server keeps it: the Quests tab and HUD show it
                MsgQuestBook q;
                if (c.state != NetClient::State::Joined || !NetRead(r, q)) return;
                ++c.questBooks; c.questTeam = (int)q.team;
                if (gNetRole == NetRole::Client) TeamQuests_ApplyText(q.text); // (a host in this process keeps the real ones)
                return;
            }
            case NetMsg::TeamStore: { // (#1886) our team's research, explored map and blueprint library as the server keeps them
                MsgTeamStore t;
                if (c.state != NetClient::State::Joined || !NetRead(r, t)) return;
                if ((int)t.team != c.teamStoreTeam) { c.tomeVersion = 0; c.tomePages.clear(); } // (#2592) another team's tome has its own versions: the TomePages after this store replaces it
                ++c.teamStores; c.teamStoreTeam = (int)t.team; c.teamStoreText = t.text;
                if (gNetRole == NetRole::Client) TeamStore_ApplyFromHost((int)t.team, t.text); // (a host in this process has the real ones)
                return;
            }
            case NetMsg::TomePages: { // (#2592) our team's written tome pages as the server keeps them: the whole set, replacing ours
                MsgTomePages t;
                if (c.state != NetClient::State::Joined || !NetRead(r, t)) return;
                if (t.version < c.tomeVersion) return; // (an older set that arrived late)
                ++c.tomePageMsgs; c.tomeVersion = t.version; c.tomePages = t.pages;
                if (gNetRole == NetRole::Client && c.teamStoreTeam) { // (a host in this process has the real tome)
                    TomeState& tome = Tome_Team(c.teamStoreTeam);
                    tome.pages.clear(); tome.pages.insert(t.pages.begin(), t.pages.end()); tome.version = t.version; // (its effects come with MagicState and magicsight.cpp's Tome_ApplyEffects)
                }
                return;
            }
            case NetMsg::TreePlants: { // (#4325) the host's planted trees: a snapshot piece (clear first) or changes; a host in this process has the real store
                MsgTreePlants t;
                if (c.state != NetClient::State::Joined || !NetRead(r, t)) return;
                ++c.treePlantMsgs;
                if (gNetRole != NetRole::Client) return;
                if (t.clear) gTreePlants.Clear();
                for (const NetTreePlant& p : t.plants) {
                    if (p.added) { gTreePlants.Remove(p.body, p.id); gTreePlants.Add(p.body, PlantedTree{ p.id, p.variant, p.plantedAt }); } // (an Add replaces)
                    else gTreePlants.Remove(p.body, p.id);
                }
                return;
            }
            case NetMsg::FocusSlot: { // (#2595) one slot of a focus book as the server keeps it; a client mirrors it (a host in this process has the real table)
                MsgFocusSlot f;
                if (c.state != NetClient::State::Joined || !NetRead(r, f)) return;
                ++c.focusSlotMsgs;
                c.lastFocusSlot = f;
                c.focusBooksHeard.insert(f.book);
                if (gNetRole == NetRole::Client) FocusBooks_Mirror(f.book, f.slot, f.program);
                return;
            }
            case NetMsg::SpellLibrary: { // (#2920) our personal library as the server keeps it (a host in this process has the real one)
                MsgSpellLibrary l;
                if (c.state != NetClient::State::Joined || !NetRead(r, l)) return;
                ++c.spellLibraryMsgs;
                c.spellLibraryText = l.text;
                if (gNetRole == NetRole::Client) SpellLibrary_SetText(SpellLibrary_Personal(PlayerId_Local()), l.text);
                return;
            }
            case NetMsg::Graves: { // (#804) the server's graves: drawn here; ours (and our team's) marked on the compass
                MsgGraves g;
                if (c.state != NetClient::State::Joined || !NetRead(r, g)) return;
                ++c.gravesMsgs;
                std::vector<GraveInfo> list;
                for (const auto& e : g.graves) { GraveInfo gi{ e.id, e.body, e.local, e.owner, e.name, e.style, e.diedAt }; gi.dropped = e.dropped; gi.items = e.items; list.push_back(std::move(gi)); }
                c.lastGraves = (int)list.size();
                c.graveEntries += c.lastGraves;
                if (gNetRole == NetRole::Client) Combat_SetGraveMirror(list, c.name); // (a host in this process has the real list)
                return;
            }
            case NetMsg::TeamState: { // (#604) our team: the Team screen and the HUD's teammates show it
                MsgTeamState t;
                if (c.state != NetClient::State::Joined || !NetRead(r, t)) return;
                if (!t.invite.empty() && t.invite != c.team.invite) c.chat.push_back(MsgChat{ 0, "You're invited to join " + t.invite + ": /team accept (or the Team screen)" });
                c.team = t; ++c.teamMsgs;
                return;
            }
            case NetMsg::Vitals: { // (#337) our player's survival as the server simulates it: the bars follow it
                MsgVitals v;
                if (c.state != NetClient::State::Joined || !NetRead(r, v)) return;
                c.vitals = v; ++c.vitalsMsgs;
                if (v.flags & 1) c.respawnGraceUntil = GetTime() + 3.0; // (#828) dead: the respawn teleport that follows is no prediction miss
                if (gNetRole != NetRole::Client) return; // (a host's in-process test client: not the host's own player)
                SurvivalState& sv = LocalSession().survival;
                sv.health = v.health; sv.food = v.food; sv.oxygen = v.oxygen; sv.power = v.power; sv.temperature = v.temperature;
                sv.breathable = v.flags & 2; sv.inVacuum = v.flags & 4; sv.underwater = v.flags & 8; sv.inLifeSupport = v.flags & 16;
                const bool dead = v.flags & 1;
                if (dead && !sv.dead) { sv.dead = true; sv.deathTime = SimTime(); }
                else if (!dead && sv.dead) sv.dead = false; // (respawned: the server put the player at the start; its state carries it)
                sv.deaths = v.deaths;
                Survival_ApplySickFlag(sv, (v.flags & 32) != 0); // (#3907) sick from raw meat: the host's flag, the client's drain and SICK indicator follow it
                if (((v.flags & 128) != 0) != terrainTool.creative) GameMode_SetCreative((v.flags & 128) != 0); // (#823) the server's /gamemode for us
                return;
            }
            case NetMsg::ArmourWorn: { // (#3345) the server's worn armour set
                MsgArmourWorn m;
                if (c.state != NetClient::State::Joined || !NetRead(r, m)) return;
                for (int i = 0; i < kNetArmourSlots; ++i) { c.worn.id[i] = m.item[i]; c.worn.data[i] = m.data[i]; }
                if (gNetRole != NetRole::Client) return; // (a host's in-process test client: not the host's own player)
                const ArmourWorn before = LocalSession().survival.worn; // (#4024) cue only a slot that newly breaks, never the first sync
                for (int i = 0; i < kNetArmourSlots; ++i) { LocalSession().survival.worn.id[i] = m.item[i]; LocalSession().survival.worn.data[i] = m.data[i]; }
                Combat_CueArmourBreaks(before, LocalSession().survival.worn);
                return;
            }
            case NetMsg::PlayerSnapshot: { // (#769) the states of one snapshot, each against one we acknowledged (or full)
                if (c.state != NetClient::State::Joined) return;
                MsgPlayerSnapshot snap;
                const bool ok = NetRead(r, snap, [&](uint32_t session, uint32_t seq, PlayerStateQ& out) {
                    auto h = c.snapHistory.find(session);
                    if (h == c.snapHistory.end()) return false;
                    for (const auto& [s, q] : h->second) if (s == seq) { out = q; return true; }
                    return false;
                });
                if (!ok) { ++c.snapUndecodable; return; } // (a base we no longer have: not acked, so the server keeps to older bases or resends full)
                // Acknowledge it (the newest sequence and a mask of the 32 before), keep its states as future bases, apply them.
                if (snap.seq > c.snapNewest) {
                    const uint32_t d = snap.seq - c.snapNewest;
                    c.snapMask = d >= 33 ? 0u : (d == 32 ? 0u : (c.snapMask << d)) | (c.snapNewest && d <= 32 ? 1u << (d - 1) : 0u);
                    c.snapNewest = snap.seq;
                } else if (snap.seq < c.snapNewest && c.snapNewest - snap.seq <= 32) c.snapMask |= 1u << (c.snapNewest - snap.seq - 1);
                for (const MsgPlayerSnapshot::Entry& e : snap.entries) {
                    auto& h = c.snapHistory[e.s.session];
                    h.push_back({ snap.seq, e.s });
                    while (h.size() > 32) h.pop_front();
                    OnPlayerState(c, NetDequantize(e.s, snap.tick));
                }
                ++c.snapshots;
                return;
            }
            default: return;
        }
    }
}

const char* NetClient_StateName(NetClient::State s) {
    switch (s) {
        case NetClient::State::Idle: return "idle"; case NetClient::State::Connecting: return "connecting";
        case NetClient::State::AwaitingWelcome: return "awaiting welcome"; case NetClient::State::Joined: return "joined";
        case NetClient::State::Rejected: return "rejected"; case NetClient::State::Closed: return "closed";
    }
    return "?";
}

bool NetClient_Connect(NetClient& c, const char* address, const std::string& name, const std::string& password) {
    if (!Host_Listening()) { std::string err; if (!Net_Init(err)) { c.state = NetClient::State::Closed; return false; } }
    c.name = name; c.password = password;
    c.pickupSynced = c.pickupPending = false; c.pickupSent.clear(); // (#5637)
    c.layoutSent.clear(); c.layoutSentAt = -1e9; c.hasPendingLayout = false; // (#6929) a new join sends its layout afresh
    c.conn = Net_Connect(address);
    if (!c.conn) { c.state = NetClient::State::Closed; return false; }
    if (Host_Listening()) Host_SetLocalClient(c.conn); // a host in this process receives for us
    c.state = NetClient::State::Connecting;
    c.started = c.lastHeard = GetTime();
    return true;
}

void NetClient_Update(NetClient& c) {
    if (c.state == NetClient::State::Idle || c.state == NetClient::State::Rejected || c.state == NetClient::State::Closed) return;
    if (c.inventory && !c.pendingInventory.empty()) { // (#803) deltas that arrived before the inventory was attached
        for (const MsgInventoryDelta& d : c.pendingInventory) ApplyInventoryDelta(*c.inventory, d);
        c.pendingInventory.clear();
    }
    if (c.inventory && c.hasPendingLayout) { // (#6929) a layout heard before attach: apply it, and mark it sent so it is not echoed back
        ApplyInvLayout(*c.inventory, c.pendingLayout);
        c.layoutSent = InvLayoutKey(*c.inventory); c.layoutSentAt = GetTime();
        c.hasPendingLayout = false;
    }
    SyncPickupRules(c);
    SyncInvLayout(c);
    if (!c.syncHold && c.state != NetClient::State::AwaitingWelcome && !c.syncHeld.empty()) { // (#776) the world is ready now: the sync's messages held so far, in order
        std::vector<NetMessage> held;
        held.swap(c.syncHeld);
        for (const NetMessage& m : held) OnMessage(c, m);
    }
    // Each other player's playback clock, in that player's own steps (ackInput: the server steps a player only by its
    // inputs, so by the server's tick it moves in bursts as they arrive; by its own steps evenly, at 60 a second). It runs
    // at real time and eases toward kInterpDelay behind the newest state heard (a 1 s time constant, per second: per
    // frame it was frame-rate bound); 2 s off, it jumps (half a second snapped after one long frame: the ease catches up at most ~1.5x).
    for (auto it = c.viewTicks.begin(); it != c.viewTicks.end();) it = c.others.count(it->first) ? std::next(it) : c.viewTicks.erase(it);
    for (const auto& [session, q] : c.others) {
        if (q.empty() || q.back().ackInput == 0) continue;
        const double target = q.back().ackInput - kInterpDelay * kSimHz;
        double& v = c.viewTicks[session];
        v += GetFrameTime() * kSimHz;
        if (v <= 0.0 || fabs(v - target) > 120.0) v = target;
        else v += (target - v) * (1.0 - exp(-GetFrameTime() / 1.0));
    }
    std::vector<NetMessage> in;
    if (Host_Listening()) in = Host_TakeLocalClientMessages(c.conn);
    else { // several clients in one process (#348: a bot swarm): one poll, each message kept for its own client
        static std::unordered_map<uint32_t, std::vector<NetMessage>> inbox;
        Net_Poll();
        std::vector<NetMessage> got; Net_Receive(got, 1024);
        for (NetMessage& m : got) inbox[m.conn].push_back(std::move(m));
        auto it = inbox.find(c.conn); if (it != inbox.end()) { in.swap(it->second); inbox.erase(it); }
    }
    for (const NetMessage& m : in) {
        if (m.conn != c.conn) continue;
        OnMessage(c, m);
        if (c.state == NetClient::State::Rejected || c.state == NetClient::State::Closed) return;
    }
    FlushGround(c);
    const double now = GetTime();
    if (c.state == NetClient::State::Connecting) {
        if (Net_IsConnected(c.conn)) {
            SendMsg(c, MsgHello{ c.protocol, c.build.empty() ? Commit() : c.build, c.name, c.password, c.uuid.empty() ? PlayerId_FromName(c.name) : c.uuid });
            c.state = NetClient::State::AwaitingWelcome;
            c.lastHeard = now;
        } else if (now - c.started > kClientConnectTimeout) { c.bye = NetBye::TimedOut; End(c, NetClient::State::Closed); }
        return;
    }
    if (c.state == NetClient::State::Joined && now - c.lastPing >= 1.0) { SendMsg(c, MsgPing{ ++c.pingSeq, now }); c.lastPing = now; }
    // (#3699) The automatic compare: /resync without the chat lines, every 10 minutes after the last one (tests:
    // RAYLIBGAME_RESYNC_EVERY seconds; 0 = off). Not with a host in this process: the same world.
    static const double autoResync = ResyncEvery(getenv("RAYLIBGAME_RESYNC_EVERY"));
    if (c.state == NetClient::State::Joined && c.resyncHashes.valid() && c.resyncHashes.wait_for(std::chrono::seconds(0)) == std::future_status::ready) {
        const NetResyncHashes held = c.resyncHashes.get();
        printf("join: resync: %zu regions held, hashed in %.1f ms on a worker\n", held.mine.size(), held.ms);
        SendWant(c, &held);
    }
    if (autoResync > 0.0 && c.state == NetClient::State::Joined && !Host_Listening() && !c.syncing && c.syncDoneAt >= 0.0 &&
        now - std::max(c.syncDoneAt, c.resyncAskedAt) >= autoResync) {
        c.resyncAsked = c.resyncQuiet = true; c.resyncAskedAt = now;
        SendMsg(c, MsgResync{});
    }
    if (c.state == NetClient::State::Joined) // (#1735) the belts play on; a drifted replica asks for a snapshot
        for (const BeltClient::Key& k : c.belts.advance(GetFrameTime(), now)) SendMsg(c, MsgBeltResync{ k.first, k.second });
    if (c.state == NetClient::State::Joined && !c.bpQueue.empty() && now >= c.bpNext) {
        // One blueprint part per 0.25 s (4/s): the host's kPartRate/kPartBurst, far under NetGuard's 30/s burst 60.
        // Refusals arrive as PartRefused and are not retried.
        const Part part = c.bpQueue.front(); c.bpQueue.erase(c.bpQueue.begin());
        MsgPartRequest q;
        q.seq = ++c.partSeq; q.op = NetPartOp::Place; q.body = c.bpBody; q.plot = c.bpPlot;
        q.part = NetPart{ (uint8_t)part.type, part.origin.x, part.origin.y, part.origin.z, part.orient, part.material };
        q.partIndex = 0;
        SendMsg(c, q);
        c.bpNext = now + 0.25;
    }
    if (now - c.lastHeard > kClientSilentTimeout || !Net_IsConnected(c.conn)) { c.bye = NetBye::TimedOut; End(c, NetClient::State::Closed); }
}

bool NetClient_FetchBake(NetClient& c, const std::string& path) {
    if (c.state != NetClient::State::Joined || c.welcome.bakeHash == 0 || c.bake == NetClient::Bake::Fetching) return false;
    c.bakePath = path;
    c.bakeTmp = path + ".dl" + std::to_string(std::random_device{}() & 0xFFFFFu); // (per download: two clients on one PC share the cache)
    c.bakeFile = fopen(c.bakeTmp.c_str(), "wb");
    if (!c.bakeFile) { c.bake = NetClient::Bake::Failed; return false; }
    c.bakeGot = c.bakeTotal = 0;
    c.bake = NetClient::Bake::Fetching;
    SendMsg(c, MsgBakeWant{ c.welcome.bakeHash });
    return true;
}

void NetClient_Disconnect(NetClient& c) {
    if (!c.conn) return;
    SendMsg(c, MsgBye{ NetBye::Quit });
    c.bye = NetBye::Quit;
    End(c, NetClient::State::Closed);
}

// ---- Movement (#327) ----

MsgPlayerState NetClient_ToMsg(const Player::NetState& n) {
    MsgPlayerState s;
    s.body = n.body; s.local = n.local;
    s.vx = n.vel.x; s.vy = n.vel.y; s.vz = n.vel.z;
    s.jumpBuffer = n.jumpBuffer; s.coyote = n.coyote; s.jumpLock = n.jumpLock; s.jetpackFuel = n.jetpackFuel;
    s.flags = (n.grounded ? 1 : 0) | (n.hovering ? 16 : 0) | ((n.posture & 3) << 5);
    return s;
}
Player::NetState NetClient_FromMsg(const MsgPlayerState& s) {
    Player::NetState n;
    n.body = s.body; n.local = s.local;
    n.vel = { s.vx, s.vy, s.vz };
    n.grounded = (s.flags & 1) != 0; n.hovering = (s.flags & 16) != 0; n.posture = (uint8_t)((s.flags >> 5) & 3);
    n.jumpBuffer = s.jumpBuffer; n.coyote = s.coyote; n.jumpLock = s.jumpLock; n.jetpackFuel = s.jetpackFuel;
    return n;
}

// (#3701) A predicted step's position in `to`'s frame. A step is recorded on the body the player was nearest to before
// it, the host names the body it is on after it: the two differ where the player changes body.
static DVec3 InBodyFrame(const NetPredicted& h, const Planetoid& to) {
    const Planetoid* from = h.body == to.netId ? nullptr : Planetoid::findNet(h.body);
    return from ? to.toLocalD(from->toWorldD(h.local)) : h.local;
}

// (#3701) Prediction off: no physics here; the player moves toward the host's newest state, on the host's body.
static void NetClient_Follow(const NetClient& c, Scene& world, Player& self) {
    Planetoid* body = Planetoid::findNet(c.own.body);
    if (!body) return;
    // From where the last step left the player, body-local: its world position is stale by now (the body has turned on).
    DVec3 at;
    const Planetoid* on = self.bodyLocal(at);
    if (!on) return;
    if (on != body) at = body->toLocalD(on->toWorldD(at));
    const DVec3 gap = c.own.local - at;
    const double k = gap.length() > kBigCorrection ? 1.0 : 1.0 - std::exp(-SimDt() / kFollowTau);
    Player::NetState s = NetClient_FromMsg(c.own);
    s.local = at + gap * k;
    if (!self.applyNetState(world, s)) return;
    // What update() would have kept current: the view's "up", and the flags it sets each step.
    const Vector3 up = body->flat ? Vector3{ 0, 1, 0 } : body->dirToWorld(Vector3Normalize(s.local.toFloat()));
    self.forward = Vector3Normalize(Vector3RotateByQuaternion(self.forward, QuaternionFromVector3ToVector3(self.up, up)));
    self.up = up;
    self.landingSpeed = 0.0f;
    self.jetpackFiring = (c.own.flags & 128) != 0;
    self.inWater = (c.own.flags & 8) != 0;
}

static void NetClient_SendSteps(NetClient& c) {
    // The newest kInputRedundancy steps, unreliable (a lost packet is covered by the next).
    MsgInputs m;
    m.action = (uint8_t)std::clamp(c.action, 0, 3); m.actionPhase = std::clamp(c.actionPhase, 0.0f, 1.0f);
    m.ackSnap = c.snapNewest; m.ackMask = c.snapMask; // (#769)
    for (auto it = c.history.rbegin(); it != c.history.rend() && (int)m.steps.size() < kInputRedundancy; ++it) {
        if (!m.steps.empty() && it->tick != m.steps.back().tick - 1) break; // (consecutive only)
        MsgInput s{ it->tick, it->in.held, it->in.pressed, it->fx, it->fy, it->fz };
        s.fly = it->fly; s.flyBody = it->flyBody; s.flyLocal = it->flyLocal; s.fvx = it->flyVel.x; s.fvy = it->flyVel.y; s.fvz = it->flyVel.z;
        s.aboard = it->aboard; // (#3701) a rider's seat pose, flagged
        m.steps.push_back(s);
    }
    NetWriter w; NetWrite(w, m);
    Net_Send(c.conn, w.bytes.data(), (uint32_t)w.bytes.size(), false);
}

void NetClient_Step(NetClient& c, Scene& world, Player& self, const PlayerInput& in) {
    if (c.state != NetClient::State::Joined) return;
    // (#3701) The first on-foot step after a ride carries the exit spot's pose, so the host's copy is placed there
    // instead of staying at the last seat pose (a snap-back of the ride's length) until the next state.
    const bool exitPose = c.aboardLast;
    c.aboardLast = false;
    const bool follow = GetTime() < c.followUntil && !self.flyMode; // (#3701: prediction off)
    // Reconcile first: where were we, by our own reckoning, when the server applied that input?
    // (#3701: not on the exit step: the craft has just placed the player, and the exit spot is not in the history yet.)
    if (c.haveOwn && !exitPose) {
        c.haveOwn = false;
        Planetoid* body = Planetoid::findNet(c.own.body);
        while (!c.history.empty() && c.history.front().tick < c.own.ackInput) c.history.pop_front();
        if (body && !c.history.empty() && c.history.front().tick == c.own.ackInput) {
            const DVec3 predicted = InBodyFrame(c.history.front(), *body); // (#3701: in the host's body's frame)
            const DVec3 d = predicted - c.own.local;
            c.lastError = d.length();
            if (GetTime() >= c.respawnGraceUntil) c.worstError = std::max(c.worstError, c.lastError); // (#828: not around a death's respawn)
            if (c.lastError > kBigCorrection && !c.bigCorrectionLogged) { // (#797)
                c.bigCorrectionLogged = true;
                const DVec3 mine = predicted;
                // The predicted step nearest to where the host has us: a host copy that is only late or early matches one.
                uint32_t nearTick = c.history.front().tick; double nearDist = c.lastError;
                for (const NetPredicted& h : c.history) {
                    const double e = (InBodyFrame(h, *body) - c.own.local).length();
                    if (e < nearDist) { nearDist = e; nearTick = h.tick; }
                }
                printf("join: big correction (#797): %.3f m at ackInput %u (server tick %u, client tick %u, %zu unacked, body %llu, flags %u, respawn grace %d)\n",
                       c.lastError, c.own.ackInput, c.own.tick, c.tick, c.history.size() - 1, (unsigned long long)c.own.body,
                       (unsigned)c.own.flags, (int)(GetTime() < c.respawnGraceUntil));
                printf("join: big correction (#797): predicted %.3f %.3f %.3f, host %.3f %.3f %.3f; nearest unacked prediction to host: tick %u at %.3f m\n",
                       mine.x, mine.y, mine.z, c.own.local.x, c.own.local.y, c.own.local.z, nearTick, nearDist);
                printf("join: big correction (#797): previous ack %u (server tick %u): predicted %.3f %.3f %.3f, host %.3f %.3f %.3f\n",
                       c.prevAckInput, c.prevAckTick, c.prevAckPredicted.x, c.prevAckPredicted.y, c.prevAckPredicted.z,
                       c.prevAckHost.x, c.prevAckHost.y, c.prevAckHost.z);
                fflush(stdout);
            }
            c.prevAckInput = c.own.ackInput; c.prevAckTick = c.own.tick; c.prevAckHost = c.own.local; c.prevAckPredicted = predicted;
            c.history.pop_front(); // acknowledged
            if (c.lastError > kReconcileError && !follow) {
                ++c.corrections;
                const double now = GetTime();
                if (now >= c.respawnGraceUntil && !self.flyMode) { // (#3701) correction after correction: stop predicting for a while (not counted in flight)
                    if (now - c.fixWindowStart > kFallbackWindow) { c.fixWindowStart = now; c.fixWindow = 0; }
                    if (++c.fixWindow >= kFallbackCorrections) {
                        c.followUntil = now + kFallbackHold; c.fixWindow = 0; ++c.fallbacks;
                        printf("join: prediction off for %.0f s (#3701): %d corrections within %.0f s, last %.3f m\n",
                               kFallbackHold, kFallbackCorrections, kFallbackWindow, c.lastError);
                        fflush(stdout);
                    }
                }
                // Back to the server's state, then replay what it hasn't applied yet, each step with the view it was
                // sent with (the view now is the newest; replaying with it turned every replayed step).
                const Vector3 viewLocal = body->dirToLocal(self.forward);
                self.applyNetState(world, NetClient_FromMsg(c.own));
                for (NetPredicted& h : c.history) {
                    if (h.aboard) { // (#3701) a rider's step is its pose, as the host takes it (RiderPoseTo): no walking
                        Player::NetState s;
                        if (self.netState(world, s)) {
                            s.body = h.flyBody; s.local = h.flyLocal; s.vel = h.flyVel; s.grounded = false;
                            self.applyNetState(world, s);
                        }
                        continue;
                    }
                    Planetoid* ref = self.nearest ? self.nearest : body;
                    Planetoid* from = Planetoid::findNet(h.body); // (#3701) the body the view was recorded against
                    self.forward = (from ? from : ref)->dirToWorld({ h.fx, h.fy, h.fz });
                    if (from && from != ref) { const Vector3 f = ref->dirToLocal(self.forward); h.fx = f.x; h.fy = f.y; h.fz = f.z; } // (h.body becomes ref below)
                    RenderOriginScope frame(world, self.position);
                    self.update(world, h.in, SimDt());
                    h.body = ref->netId; h.local = ref->toLocalD(self.position);
                }
                self.forward = body->dirToWorld(viewLocal);
            }
        }
    }
    // Then this step: send it, and predict it.
    Planetoid* body = self.nearest;
    NetPredicted step;
    step.tick = ++c.tick; step.in = in;
    if (body) { const Vector3 f = body->dirToLocal(self.forward); step.fx = f.x; step.fy = f.y; step.fz = f.z; }
    // (Until the host has applied the exit step its states are still the seat's: predict, so the player moves with the body.)
    if (follow && !exitPose && c.states > 0 && c.own.ackInput >= c.exitTick) {
        NetClient_Follow(c, world, self);
    } else {
        RenderOriginScope frame(world, self.position);
        self.update(world, in, SimDt());
    }
    if (body) { step.body = body->netId; step.local = body->toLocalD(self.position); }
    // (#1922) Flying in creative: the server can't step our fly camera, so it takes our pose (it checks creative itself).
    // (Not netState(): the fly path returns before update() caches it, so that would be the state from before the flight.)
    if (self.flyMode && terrainTool.creative && body) {
        const Vector3 rel = self.groundVelocity(world); // (against the ground, as netState() has it airborne)
        step.fly = true; step.flyBody = body->netId; step.flyLocal = step.local;
        step.flyVel = Vector3RotateByQuaternion(rel, QuaternionInvert(body->rotationQuat()));
    }
    if (exitPose && body) { // (#3701) the exit spot, as a rider's pose (the fly fields carry it)
        c.exitTick = step.tick;
        const Vector3 rel = self.groundVelocity(world); // (as the flyer's: surface-relative, on the body's axes)
        step.aboard = true; step.flyBody = body->netId; step.flyLocal = step.local;
        step.flyVel = Vector3RotateByQuaternion(rel, QuaternionInvert(body->rotationQuat()));
    }
    c.history.push_back(step);
    while (c.history.size() > 600) c.history.pop_front(); // 10 s unacknowledged: something is wrong; don't grow forever
    NetClient_SendSteps(c);
}

// (#3701) Aboard: the craft (ship pilot seat, rocket cockpit) moves the player, so no prediction here; each step
// sends the seat pose as the flyer's pose is sent (#1922), flagged aboard, and the host's copy rides with it.
void NetClient_AboardStep(NetClient& c, Scene& world, Player& self, const PlayerInput& in) {
    if (c.state != NetClient::State::Joined) return;
    Planetoid* body = self.nearest;
    NetPredicted step;
    step.tick = ++c.tick; step.in = in;
    if (body) { const Vector3 f = body->dirToLocal(self.forward); step.fx = f.x; step.fy = f.y; step.fz = f.z; }
    if (body) {
        step.body = body->netId;
        step.local = body->toLocalD(self.position); // (the seat pose, where the craft carries the player)
        step.aboard = true; step.flyBody = body->netId; step.flyLocal = step.local;
        const Vector3 rel = self.groundVelocity(world); // (as the flyer's: surface-relative, on the body's axes)
        step.flyVel = Vector3RotateByQuaternion(rel, QuaternionInvert(body->rotationQuat()));
    }
    c.aboardLast = true;
    c.history.push_back(step);
    while (c.history.size() > 600) c.history.pop_front(); // (the same cap as NetClient_Step)
    NetClient_SendSteps(c);
}

bool NetClient_OtherState(const NetClient& c, uint32_t session, MsgPlayerState& out) {
    auto it = c.others.find(session);
    if (it == c.others.end() || it->second.empty()) return false;
    const auto& q = it->second;
    // kInterpDelay behind the newest state, in the player's own steps (its playback clock, NetClient_Update).
    auto v = c.viewTicks.find(session);
    const double t = v != c.viewTicks.end() ? v->second : (double)q.back().ackInput - kInterpDelay * kSimHz;
    if (t <= q.front().ackInput) { out = q.front(); return true; }
    for (size_t i = 1; i < q.size(); ++i) {
        if (q[i].ackInput < t) continue;
        const MsgPlayerState& a = q[i - 1];
        const MsgPlayerState& b = q[i];
        out = b; // flags, posture, the hands: the state being moved toward
        if (a.body != b.body) return true; // (a new body: no blending across frames)
        const double k = b.ackInput == a.ackInput ? 1.0 : (t - a.ackInput) / (double)(b.ackInput - a.ackInput);
        const float kf = (float)k;
        out.local = a.local + (b.local - a.local) * k;
        out.vx = a.vx + (b.vx - a.vx) * kf; out.vy = a.vy + (b.vy - a.vy) * kf; out.vz = a.vz + (b.vz - a.vz) * kf;
        float dyaw = b.yaw - a.yaw; // the short way round
        if (dyaw > PI) dyaw -= 2.0f * PI; else if (dyaw < -PI) dyaw += 2.0f * PI;
        out.yaw = a.yaw + dyaw * kf;
        out.pitch = a.pitch + (b.pitch - a.pitch) * kf;
        return true;
    }
    // Past the newest (the next state is late): carry on along its velocity for up to kExtrapolate, then hold. Holding at
    // once stopped the player and then jumped them ahead when the late state came in.
    out = q.back();
    const double ahead = std::min((t - q.back().ackInput) / kSimHz, kExtrapolate);
    if (ahead > 0.0) out.local = out.local + DVec3{ out.vx * ahead, out.vy * ahead, out.vz * ahead };
    return true;
}

bool NetClient_OtherView(const NetClient& c, uint32_t session, uint64_t& body, DVec3& local) {
    MsgPlayerState s;
    if (!NetClient_OtherState(c, session, s)) return false;
    body = s.body; local = s.local;
    return true;
}

void NetClient_FillAvatars(const NetClient& c, Scene& world, std::vector<AvatarState>& out) {
    if (c.state != NetClient::State::Joined) return;
    for (const auto& [session, q] : c.others) {
        if (session == c.welcome.session) continue;
        MsgPlayerState s;
        if (!NetClient_OtherState(c, session, s)) continue;
        Planetoid* b = Planetoid::findNet(s.body);
        if (!b) continue;
        AvatarState a;
        a.session = session;
        if (auto r = c.roster.find(session); r != c.roster.end()) a.name = r->second;
        a.position = b->toWorldD(s.local);
        const double len = s.local.length();
        a.up = len > 1e-6 ? b->dirToWorld(Vector3Normalize(s.local.toFloat())) : Vector3{ 0, 1, 0 };
        // The view from its body-local angles, then flattened onto the ground for the body; its tilt is the look pitch.
        const Vector3 viewLocal{ sinf(s.yaw) * cosf(s.pitch), sinf(s.pitch), cosf(s.yaw) * cosf(s.pitch) };
        const Vector3 view = b->dirToWorld(viewLocal);
        const Vector3 flat = Vector3Subtract(view, Vector3Scale(a.up, Vector3DotProduct(view, a.up)));
        if (Vector3Length(flat) > 1e-4f) a.facing = Vector3Normalize(flat);
        a.lookPitch = asinf(std::clamp(Vector3DotProduct(view, a.up), -1.0f, 1.0f));
        const Vector3 vl{ s.vx, s.vy, s.vz };
        a.velocity = Vector3RotateByQuaternion(vl, b->rotationQuat()); // (relative to the ground already)
        a.grounded = (s.flags & 1) != 0; a.flying = (s.flags & 2) != 0 || (s.flags & 16) != 0; a.swimming = (s.flags & 8) != 0;
        a.jetpack = (s.flags & 128) != 0;
        a.posture = (Player::Posture)std::min((s.flags >> 5) & 3, (int)Player::Posture::Prone);
        a.action = s.action; a.actionPhase = s.actionPhase;
        if (auto l = c.loadouts.find(session); l != c.loadouts.end()) {
            a.held = l->second.held; a.headlamp = l->second.headlamp; a.suitTier = l->second.suitTier;
            const uint32_t sc = l->second.suitColor;
            if (sc) a.suitColor = Color{ (unsigned char)(sc >> 16), (unsigned char)(sc >> 8), (unsigned char)sc, 255 };
        }
        out.push_back(a);
    }
}

void NetClient_SetLoadout(NetClient& c, const std::string& held, bool headlamp, int suitTier) {
    if (c.state != NetClient::State::Joined) return;
    MsgLoadout l; l.held = held; l.headlamp = headlamp; l.suitTier = (uint8_t)std::clamp(suitTier, 0, 255);
    l.suitColor = c.suitColor & 0xFFFFFFu;
    if (c.loadoutSent && l.held == c.loadout.held && l.headlamp == c.loadout.headlamp && l.suitTier == c.loadout.suitTier && l.suitColor == c.loadout.suitColor) return;
    c.loadout = l; c.loadoutSent = true;
    SendMsg(c, l);
}

NetClient* gNetClient = nullptr;

uint32_t NetClient_RequestEdit(NetClient& c, NetEditKind kind, const Planetoid& body, Vector3 hit, Vector3 centre, float radius, const std::string& item) {
    if (c.state != NetClient::State::Joined) return 0;
    MsgEditRequest q;
    q.seq = ++c.editSeq; q.kind = kind; q.body = body.netId;
    q.hit = DVec3(hit); q.center = DVec3(centre); q.radius = radius; q.item = item;
    SendMsg(c, q);
    return q.seq;
}

uint32_t NetClient_RequestPart(NetClient& c, const Planetoid& body, const Plot* plot, Vector3 anchor, const Part& part, bool remove, int partIndex, Vector3 facing) {
    if (c.state != NetClient::State::Joined) return 0;
    MsgPartRequest q;
    q.seq = ++c.partSeq; q.op = remove ? NetPartOp::Remove : NetPartOp::Place; q.body = body.netId;
    q.plot = plot ? plot->id : 0;
    q.anchor[0] = anchor.x; q.anchor[1] = anchor.y; q.anchor[2] = anchor.z;
    q.facing[0] = facing.x; q.facing[1] = facing.y; q.facing[2] = facing.z;
    q.part = NetPart{ (uint8_t)part.type, part.origin.x, part.origin.y, part.origin.z, part.orient, part.material };
    q.partIndex = partIndex < 0 ? 0u : (uint32_t)partIndex;
    if (remove && !plot) return 0;
    SendMsg(c, q);
    return q.seq;
}

int NetClient_QueueBlueprintParts(NetClient& c, const Planetoid& body, const Plot& plot, const std::vector<Part>& parts, Int3 origin) {
    if (c.state != NetClient::State::Joined) return 0;
    std::vector<Part> kept;
    for (Part p : parts) { // support order: lower parts first
        p.origin.x += origin.x; p.origin.y += origin.y; p.origin.z += origin.z;
        if (plot.canPlace(p)) kept.push_back(p); // already there or blocked: skipped, as Blueprint_Place does
    }
    std::stable_sort(kept.begin(), kept.end(), [](const Part& a, const Part& b) { return a.origin.y < b.origin.y; });
    c.bpQueue = std::move(kept); // a new blueprint replaces any pending queue
    c.bpBody = body.netId; c.bpPlot = plot.id;
    c.bpNext = GetTime(); // the first part may go at once
    return (int)c.bpQueue.size();
}

bool NetClient_ApplyBeltEdit(Plot& plot, const MsgPlotEdit& e) {
    if (e.op == NetPartOp::BeltRemove) return plot.removeBelt((int)e.belt.id);
    if (e.op == NetPartOp::TubeFilter) return plot.setRunFilter((int)e.belt.id, e.belt.filter); // (#1695)
    if (e.op != NetPartOp::BeltAdd || e.belt.id == 0) return false;
    ConduitRun run;
    run.material = e.belt.material;
    for (size_t i = 0; i + 2 < e.belt.points.size(); i += 3) run.points.push_back({ e.belt.points[i], e.belt.points[i + 1], e.belt.points[i + 2] });
    // (#1695) Kind and size follow the material (the wire carries neither); addBelt would force Belt.
    const ConduitMaterial* mat = Conduit_Materials().find(run.material);
    if (mat && mat->kind == ConduitKind::Tube) { run.kind = ConduitKind::Tube; run.size = kTubeWidth; }
    const int id = run.kind == ConduitKind::Tube ? plot.addRun(std::move(run)) : plot.addBelt(std::move(run));
    if (id == 0) return false;
    // The server's id (the same one when both plots hold the same belts: addBelt gives the next free id); kept so a
    // later BeltRemove finds it either way.
    if (id != (int)e.belt.id) for (ConduitRun& b : plot.belts) if (b.id == id) b.id = (int)e.belt.id;
    return true;
}

uint32_t NetClient_RequestBelt(NetClient& c, const Planetoid& body, const Plot& plot, const ConduitRun& run, int removeId) {
    if (c.state != NetClient::State::Joined) return 0;
    MsgPartRequest q;
    q.seq = ++c.partSeq; q.body = body.netId; q.plot = plot.id;
    if (removeId > 0) { q.op = NetPartOp::BeltRemove; q.belt.id = (uint32_t)removeId; }
    else {
        if (run.points.size() < 2 || run.points.size() > kNetBeltPointsMax) return 0;
        q.op = NetPartOp::BeltAdd; q.belt.material = run.material;
        for (const CInt3& p : run.points) { q.belt.points.push_back(p.x); q.belt.points.push_back(p.y); q.belt.points.push_back(p.z); }
    }
    SendMsg(c, q);
    return q.seq;
}

uint32_t NetClient_RequestTubeFilter(NetClient& c, const Planetoid& body, const Plot& plot, int runId, const std::vector<std::string>& filter) {
    if (c.state != NetClient::State::Joined || runId <= 0 || filter.size() > kNetTubeFilterMax) return 0;
    MsgPartRequest q;
    q.seq = ++c.partSeq; q.op = NetPartOp::TubeFilter; q.body = body.netId; q.plot = plot.id; q.belt.id = (uint32_t)runId; q.belt.filter = filter;
    SendMsg(c, q);
    return q.seq;
}

uint32_t NetClient_RequestForm(NetClient& c, const Planetoid& body, const Plot& plot, int partIndex, bool formed) {
    if (c.state != NetClient::State::Joined || partIndex < 0) return 0;
    MsgPartRequest q;
    q.seq = ++c.partSeq; q.op = NetPartOp::Form; q.body = body.netId; q.plot = plot.id; q.partIndex = (uint32_t)partIndex; q.formed = formed ? 1 : 0;
    SendMsg(c, q);
    return q.seq;
}

uint32_t NetClient_RequestMicro(NetClient& c, const Planetoid& body, const Plot& plot, const NetMicro& m) {
    if (c.state != NetClient::State::Joined) return 0;
    if (m.mode > 2 || (m.boxes.empty() && m.stamp.empty())) return 0;
    MsgPartRequest q;
    q.seq = ++c.partSeq; q.op = NetPartOp::Micro; q.body = body.netId; q.plot = plot.id; q.micro = m;
    SendMsg(c, q);
    return q.seq;
}

bool NetClient_SendVoice(NetClient& c, const uint8_t* opus, int len, uint8_t talk) { // (#3134)
    if (c.state != NetClient::State::Joined || !c.conn || !opus || len <= 0 || (size_t)len > kNetVoiceOpusMax || talk > kNetVoiceEnd) return false;
    NetWriter w; NetWrite(w, MsgVoiceChat{ 0, ++c.voiceSeq, talk, std::vector<uint8_t>(opus, opus + len) });
    Net_Send(c.conn, w.bytes.data(), (uint32_t)w.bytes.size(), false);
    return true;
}

void NetClient_Resync(NetClient& c) {
    if (c.state != NetClient::State::Joined) return;
    if (c.syncing || (c.resyncAsked && GetTime() - c.resyncAskedAt < 10.0)) {
        // An automatic one is running: it answers this ask, unless it already chose what to fetch (and may have left
        // regions alone), then a full one follows it.
        if (c.resyncQuiet && c.resyncWanted) { c.resyncAgain = true; c.chat.push_back(MsgChat{ 0, "resync: runs after the one in progress" }); }
        else if (c.resyncQuiet) c.resyncQuiet = false;
        else c.chat.push_back(MsgChat{ 0, "resync: already running, try again shortly" });
        return;
    }
    c.resyncAsked = true; c.resyncQuiet = false; c.resyncAskedAt = GetTime();
    SendMsg(c, MsgResync{});
}
void NetClient_SendChat(NetClient& c, const std::string& text) {
    if (text == "/resync") { NetClient_Resync(c); return; } // (#3699)
    if (c.state != NetClient::State::Joined || text.empty()) return;
    SendMsg(c, MsgChat{ 0, TextSafe_Sanitize(text, TextKind::Chat) });
}

bool TestJoin_ShouldStart(bool wantPeer, bool peerReady, double waitedSeconds, double deadlineSeconds) {
    return !wantPeer || peerReady || waitedSeconds >= deadlineSeconds;
}

MsgMapPin NetClient_MakeMapPin(bool add, const std::string& body, Vector3 dir, const std::string& name) {
    MsgMapPin m; m.add = add; m.body = body; m.name = Nav_PinName(name);
    m.dir[0] = dir.x; m.dir[1] = dir.y; m.dir[2] = dir.z;
    return m;
}

bool NetClient_SendMapPin(NetClient& c, bool add, const std::string& body, Vector3 dir, const std::string& name) {
    if (c.state != NetClient::State::Joined || !c.conn) return false;
    SendMsg(c, NetClient_MakeMapPin(add, body, dir, name));
    ++c.mapPinsSent;
    return true;
}

bool NetClient_SendSpellLibraryEdit(NetClient& c, int scope, int op, const std::string& name, const std::string& program) {
    if (c.state != NetClient::State::Joined || !c.conn || scope < 0 || scope > 1 || op < 0 || op > 1 || name.empty()) return false;
    SendMsg(c, MsgSpellLibraryEdit{ (uint8_t)scope, (uint8_t)op, name, program });
    return true;
}

bool NetClient_SendFocusEdit(NetClient& c, const std::string& item, uint32_t book, int slot, const std::string& program) {
    if (c.state != NetClient::State::Joined || !c.conn || item.empty() || slot < 0 || slot >= kFocusBookSlots) return false;
    SendMsg(c, MsgFocusEdit{ item, book, (uint8_t)slot, program });
    return true;
}

// ---- (#2597) the cast gate ----
bool CastGate_MaySend(const CastGate& g, double now) {
    if (g.winding && now <= g.windEnd + kCastGateTimeout) return false; // (past that: the answer never came)
    return now >= g.readyAt;
}
uint32_t CastGate_Sent(CastGate& g, double now, int predictedWindupMs) {
    if (++g.seq == 0) g.seq = 1;
    g.winding = true;
    g.windStart = now;
    g.windEnd = now + std::max(0, predictedWindupMs) / 1000.0;
    return g.seq;
}
void CastGate_Result(CastGate& g, const MsgCastResult& m, double now) {
    const NetCastOutcome o = (NetCastOutcome)m.outcome;
    if (o == NetCastOutcome::Refunded) { g.pendingSpentTenths = std::max(0, g.pendingSpentTenths - (int)m.refundTenths); return; }
    if (o == NetCastOutcome::Cast || o == NetCastOutcome::Fizzled) g.pendingSpentTenths += m.spentTenths;
    if (m.seq != g.seq) return;
    if (o == NetCastOutcome::WindupStarted) { g.windEnd = g.windStart + m.waitMs / 1000.0; return; } // (the bar's true length)
    g.winding = false;
    g.readyAt = now + m.waitMs / 1000.0;
}
void CastGate_MagicState(CastGate& g) { g.pendingSpentTenths = 0; }
bool CastGate_Winding(const CastGate& g, double now, float& fraction) {
    fraction = 0.0f;
    if (!g.winding || now > g.windEnd + kCastGateTimeout) return false;
    fraction = g.windEnd > g.windStart ? (float)std::min(1.0, std::max(0.0, (now - g.windStart) / (g.windEnd - g.windStart))) : 1.0f;
    return true;
}

uint32_t NetClient_Cast(NetClient& c, uint32_t book, int slot, uint64_t hint, int predictedWindupMs) {
    if (c.state != NetClient::State::Joined || !c.conn || slot < 0 || slot >= kFocusSlots) return 0;
    const double now = GetTime();
    if (!CastGate_MaySend(c.cast, now)) return 0;
    const uint32_t seq = CastGate_Sent(c.cast, now, predictedWindupMs);
    SendMsg(c, MsgCastRequest{ seq, book, (uint8_t)slot, hint });
    ++c.castsSent;
    return seq;
}
bool NetClient_SendCastRaw(NetClient& c, const MsgCastRequest& m) {
    if (c.state != NetClient::State::Joined || !c.conn) return false;
    SendMsg(c, m);
    return true;
}

bool NetClient_SendTomeUnlock(NetClient& c, const std::string& page) {
    if (c.state != NetClient::State::Joined || !c.conn || page.empty() || page.size() > kMaxTomePageId) return false;
    SendMsg(c, MsgTomeUnlock{ page });
    return true;
}

bool NetClient_SendResearchQueue(NetClient& c, uint8_t op, const std::string& node) {
    if (c.state != NetClient::State::Joined || !c.conn) return false;
    SendMsg(c, MsgResearchQueue{ op, node });
    return true;
}

TerrainEdit NetClient_ToEdit(const MsgTerrainEdit& t) {
    TerrainEdit e{};
    e.center = t.center.toFloat(); e.radius = t.radius; e.strength = t.strength; e.paint = t.paint; e.maxTier = t.maxTier;
    e.carve = (t.flags & 1) != 0; e.fill = (t.flags & 2) != 0; e.box = (t.flags & 4) != 0; e.softOnly = (t.flags & 8) != 0; e.till = (t.flags & 16) != 0; e.unfill = (t.flags & 32) != 0;
    if (e.box) {
        e.half = { t.hx, t.hy, t.hz };
        e.ax = { t.ax[0], t.ax[1], t.ax[2] }; e.ay = { t.ay[0], t.ay[1], t.ay[2] };
        e.az = Vector3CrossProduct(e.ax, e.ay);
    }
    return e;
}

bool NetClient_ApplyBuilt(Planetoid& body, const MsgPlotEdit& e) {
    if (e.op == NetPartOp::NewPlot) {
        if (!body.plots) body.plots = std::make_unique<PlotSet>();
        body.plots->createAt(e.plot, Vector3{ e.anchor[0], e.anchor[1], e.anchor[2] }, Vector3{ e.facing[0], e.facing[1], e.facing[2] });
        return true;
    }
    if (e.op != NetPartOp::Place || e.session != 0 || e.seq != kPlotEditGroundSent) return false;
    if (Plot* plot = body.plots ? body.plots->byId(e.plot) : nullptr)
        plot->place(Part{ (PartType)e.part.type, { e.part.x, e.part.y, e.part.z }, e.part.orient, e.part.material });
    return true;
}

// ---- Join sync (#776) helpers ----

// A body's plots as the save writes them (text; the same file mode both ways, so equal plots give equal bytes).
std::vector<uint8_t> Plots_Blob(const PlotSet& plots, uint64_t bodyNetId) {
    static const std::string kTempS = "saves/.netsync_plots." + std::to_string(_getpid()) + ".tmp"; // (#837) per process: a host and clients share the folder
    const char* kTemp = kTempS.c_str();
    if (!DirectoryExists("saves")) MakeDirectory("saves");
    std::vector<uint8_t> out;
    FILE* f = fopen(kTemp, "w");
    if (!f) return out;
    plots.save(f, bodyNetId, true, true); // (#5576) with the founding numbers (#5422). (#5927) Emptied plots too.
    fclose(f);
    if ((f = fopen(kTemp, "rb"))) {
        uint8_t buf[4096];
        size_t n;
        while ((n = fread(buf, 1, sizeof buf, f)) > 0) out.insert(out.end(), buf, buf + n);
        fclose(f);
    }
    std::remove(kTemp);
    return out;
}

static std::unique_ptr<PlotSet> Plots_Parse(const std::vector<uint8_t>& blob) {
    static const std::string kTempS = "saves/.netsync_plots_in." + std::to_string(_getpid()) + ".tmp"; // (#837) per process
    const char* kTemp = kTempS.c_str();
    if (!DirectoryExists("saves")) MakeDirectory("saves");
    FILE* f = fopen(kTemp, "wb");
    if (!f) return nullptr;
    fwrite(blob.data(), 1, blob.size(), f);
    fclose(f);
    auto set = std::make_unique<PlotSet>();
    bool ok = false;
    if ((f = fopen(kTemp, "r"))) { ok = set->load(f); fclose(f); }
    std::remove(kTemp);
    return ok ? std::move(set) : nullptr;
}

bool Plots_Install(Planetoid& body, const std::vector<uint8_t>& blob) {
    auto set = Plots_Parse(blob);
    if (!set) return false;
    body.plots = std::move(set);
    return true;
}

static int dropped = 0; // (#5967) progress/landing messages with no known lift

void NetClient_ApplyContraption(Scene& world, const MsgContraption& m) { // (#3839)
    static_assert(kNetContraptionPartsMax == kContraptionMaxParts && kNetContraptionStrokeMax == kPistonStroke && kNetContraptionTurnMax == kFullTurn && kNetContraptionRateMax == kContraptionMaxRpm * 1000 && kNetContraptionReachMax == kGantryReach);
    Contraption c;
    c.netId = m.body; c.plotId = m.plot; c.anchor = (int)m.anchor; c.axis = m.axis; c.dir = m.forward ? 1 : -1;
    c.state = m.state; c.progress = (int)m.progress; c.from = (int)m.from; c.rate = m.rate; c.vehicleNetId = m.vehicle;
    c.parts.assign(m.parts.begin(), m.parts.end());
    if (c.parts.empty()) // a progress or landing message: the parts are the lift's
        if (const Contraption* have = Contraption_Find(c.netId, c.plotId, c.anchor); have && have->vehicleNetId == c.vehicleNetId) c.parts = have->parts;
    if (c.parts.empty()) { ++dropped; printf("contraption: dropped %d\n", dropped); return; } // (#5967)
    Contraption_ApplyNet(world, c, m.landed != 0, m.blob.empty() ? nullptr : Plots_Parse(m.blob));
}

uint64_t NetSync_TerrainFingerprintOf(const std::vector<NetSyncEntry>& entries) {
    uint64_t h = 14695981039346656037ull;
    for (const NetSyncEntry& e : entries) {
        if (e.kind != NetSyncKind::Region) continue;
        h = (h ^ e.body) * 1099511628211ull;
        h = (h ^ e.key) * 1099511628211ull;
        h = (h ^ e.hash) * 1099511628211ull;
    }
    return h;
}

uint64_t NetSync_TerrainFingerprint(Scene& world) {
    uint64_t h = 14695981039346656037ull;
    for (auto& o : world.objects) {
        Planetoid* p = dynamic_cast<Planetoid*>(o.get());
        if (!p || !p->edits) continue;
        for (TerrainDeltas::Key k : Regions_List(*p->edits)) {
            h = (h ^ p->netId) * 1099511628211ull;
            h = (h ^ k) * 1099511628211ull;
            h = (h ^ Region_Hash(Region_Encode(*p->edits, k))) * 1099511628211ull;
        }
    }
    return h;
}

// The client's cache (#776): its copy of the server's terrain edits, kept beside its client save (the regions as the
// save writes them), so a rejoin fetches only what changed. Keyed by the server's world (seed and bodies fingerprint):
// another world's cache is ignored. Bodies are numbered as the save numbers them.
static bool CachedBody(const Planetoid* p) { return p && p->ringRock < 0 && !p->vehicle; }
int NetClient_LoadCache(Scene& world, const std::string& save, uint32_t seed, uint64_t fingerprint) {
    FILE* f = fopen((save + ".synced").c_str(), "r");
    if (!f) return 0;
    unsigned s = 0; unsigned long long fp = 0;
    const bool same = fscanf(f, "%u %llu", &s, &fp) == 2 && s == seed && fp == (unsigned long long)fingerprint;
    fclose(f);
    if (!same) return 0;
    const std::string dir = save + ".regions";
    int index = 0, regions = 0;
    for (auto& o : world.objects) {
        Planetoid* p = dynamic_cast<Planetoid*>(o.get());
        if (!CachedBody(p)) continue;
        std::shared_ptr<const TerrainDeltas> d = LoadRegionsFor(index++, dir, 0);
        if (!d || d->empty()) continue;
        regions += (int)Regions_List(*d).size();
        p->edits = d;
        p->regionsSavedTo = dir; p->allRegionsDirty = false; p->dirtyRegions.clear();
        p->lodDirty = true;
    }
    return regions;
}
int NetClient_SaveCache(Scene& world, const std::string& save, uint32_t seed, uint64_t fingerprint) {
    if (!DirectoryExists("saves")) MakeDirectory("saves");
    const std::string dir = save + ".regions";
    if (!DirectoryExists(dir.c_str())) MakeDirectory(dir.c_str());
    int index = 0, written = 0;
    for (auto& o : world.objects) {
        Planetoid* p = dynamic_cast<Planetoid*>(o.get());
        if (!CachedBody(p) || !p->edits) { if (CachedBody(p)) ++index; continue; }
        written += SaveRegionsFor(*p->edits, p->dirtyRegions, p->allRegionsDirty, p->regionsSavedTo, index++, dir);
    }
    if (FILE* f = fopen((save + ".synced").c_str(), "w")) { fprintf(f, "%u %llu\n", seed, (unsigned long long)fingerprint); fclose(f); }
    return written;
}

int NetSync_ScatterStrokes(Scene& world, int strokes, uint32_t seed) {
    Planetoid* p = nullptr;
    for (auto& o : world.objects) if ((p = dynamic_cast<Planetoid*>(o.get()))) break;
    const auto* pf = p ? dynamic_cast<const PlanetField*>(p->field.get()) : nullptr;
    if (!pf || strokes <= 0) return 0;
    const Vector3 home = pf->findSpawnDir(p->seed);
    Vector3 e1 = Vector3CrossProduct({ 0, 1, 0 }, home);
    e1 = Vector3Normalize(Vector3Length(e1) < 1e-3f ? Vector3{ 1, 0, 0 } : e1);
    const Vector3 e2 = Vector3CrossProduct(home, e1);
    std::vector<TerrainEdit> edits;
    uint32_t s = seed * 2654435761u + 1u;
    auto next = [&]() { s ^= s << 13; s ^= s >> 17; s ^= s << 5; return s; }; // xorshift: the same strokes everywhere
    for (int i = 0; i < strokes; ++i) {
        const float a = (float)(next() % 60001) / 100.0f - 300.0f, b = (float)(next() % 60001) / 100.0f - 300.0f;
        const Vector3 d = Vector3Normalize(Vector3Add(home, Vector3Add(Vector3Scale(e1, a / pf->radius), Vector3Scale(e2, b / pf->radius))));
        TerrainEdit e{}; e.center = Vector3Scale(d, pf->radius + pf->elevation(d)); e.radius = 1.5f + (float)(next() % 100) / 100.0f; e.carve = true;
        edits.push_back(e);
    }
    ApplyTerrainEdits(*p, edits.data(), edits.size(), EditCause::Test);
    return (int)edits.size();
}

void NetClient_HitAnimal(NetClient& c, uint64_t netId, int flags, const std::string& item, const std::string& data) {
    if (c.state != NetClient::State::Joined || !netId) return;
    SendMsg(c, MsgAnimalHit{ netId, 0, (uint8_t)(flags & 3), item, data });
}
void NetClient_Fire(NetClient& c, const MsgFire& f) {
    if (c.state != NetClient::State::Joined || !f.body) return;
    SendMsg(c, f);
}
void NetClient_UseAnimal(NetClient& c, uint64_t netId, int action) {
    if (c.state != NetClient::State::Joined || !netId || action < 1 || action > 2) return;
    SendMsg(c, MsgAnimalHit{ netId, (uint8_t)action });
}
void NetClient_UseItem(NetClient& c, const std::string& item) {
    if (c.state != NetClient::State::Joined || item.empty()) return;
    SendMsg(c, MsgUseItem{ item });
}
void NetClient_Study(NetClient& c, const MsgStudy& m) {
    if (c.state == NetClient::State::Joined) SendMsg(c, m);
}
void NetClient_SpendItem(NetClient& c, const std::string& item) {
    if (c.state != NetClient::State::Joined || item.empty()) return;
    SendMsg(c, MsgResearchSpend{ item });
}
bool NetClient_SendRift(NetClient& c, NetRiftOp op, uint64_t body, uint8_t end) {
    if (c.state != NetClient::State::Joined) return false;
    SendMsg(c, MsgRiftRequest{ ++c.riftSeq, op, body, end });
    return true;
}
void NetClient_Ritual(NetClient& c, const std::string& id) {
    if (c.state == NetClient::State::Joined && !id.empty()) SendMsg(c, MsgRitualRequest{ id });
}
bool NetClient_CastGlyph(NetClient& c, const MsgGlyphCast& m) {
    if (c.state != NetClient::State::Joined || (c.glyphPending && GetTime() - c.glyphSentAt < 10.0)) return false;
    c.glyphPending = true; c.glyphSentAt = GetTime();
    SendMsg(c, m);
    return true;
}
void NetClient_UseBed(NetClient& c, const std::string& body, uint32_t plot, const int cell[3]) { // (#800)
    if (c.state != NetClient::State::Joined || body.empty()) return;
    MsgBedUse b; b.body = body; b.plot = plot;
    for (int i = 0; i < 3; ++i) b.cell[i] = cell[i];
    SendMsg(c, b);
}
void NetClient_Craft(NetClient& c, int index, const std::string& output, int count, bool useChests, bool recursive) { // (#338)
    if (c.state != NetClient::State::Joined || index < 0 || output.empty()) return;
    MsgCraftRequest q; q.recipe = (uint32_t)index; q.output = output; q.count = (uint8_t)std::clamp(count, 1, 64); q.useChests = useChests; q.recursive = recursive;
    SendMsg(c, q);
}
void NetClient_SkillSpend(NetClient& c, const std::string& perk) { // (#920)
    if (c.state != NetClient::State::Joined || perk.empty()) return;
    MsgSkillSpend q; q.perk = perk;
    SendMsg(c, q);
}
void NetClient_Assemble(NetClient& c, const std::string& cls, const AssemblySlots& slots) { // (#5589)
    if (c.state != NetClient::State::Joined || cls.empty()) return;
    MsgAssembleRequest q; q.cls = cls; q.head = slots.head; q.handle = slots.handle; q.binding = slots.binding;
    SendMsg(c, q);
}
void NetClient_SkillSlot(NetClient& c, const std::string& perk, bool slot) { // (#3377)
    if (c.state != NetClient::State::Joined || perk.empty()) return;
    MsgSkillSlot q; q.perk = perk; q.slot = slot;
    SendMsg(c, q);
}
void NetClient_Trade(NetClient& c, uint32_t reqId, uint8_t side, const std::string& item, int64_t qty, int64_t price) { // (#4032)
    if (c.state != NetClient::State::Joined || item.empty() || side > 1 || qty <= 0 || price <= 0) return;
    MsgTradeRequest q; q.reqId = reqId; q.side = side; q.item = item; q.qty = qty; q.price = price;
    SendMsg(c, q);
}
void NetClient_Recruit(NetClient& c, uint64_t netId) { // (#5576)
    if (c.state != NetClient::State::Joined || !netId) return;
    SendMsg(c, MsgRecruit{ netId });
}
void NetClient_Barter(NetClient& c, uint32_t reqId, uint8_t side, const std::string& item, int64_t qty) { // (#3781)
    if (c.state != NetClient::State::Joined || item.empty() || side > 1 || qty <= 0) return;
    MsgBarterRequest q; q.reqId = reqId; q.side = side; q.item = item; q.qty = qty;
    SendMsg(c, q);
}
void NetClient_GearBench(NetClient& c, int op, const std::string& item, const std::string& data, const std::string& affix, const std::string& item2, const std::string& data2) { // (#3353)
    if (c.state != NetClient::State::Joined || (op < 1 || op > 6) || item.empty()) return; // (#3353; op 6 is the bench socket (#3354))
    MsgGearBench q; q.op = (uint8_t)op; q.item = item; q.data = data; q.affix = affix; q.item2 = item2; q.data2 = data2;
    SendMsg(c, q);
}
void NetClient_SendArmourOp(NetClient& c, uint8_t op, uint8_t slot, const std::string& item, const std::string& data) { // (#3345)
    if (c.state != NetClient::State::Joined || (op != 1 && op != 2) || slot >= kNetArmourSlots) return;
    if (op == 1 && item.empty()) return;
    MsgArmourOp q; q.op = op; q.slot = slot; q.item = item; q.data = data;
    SendMsg(c, q);
}
void NetClient_DropItems(NetClient& c, const std::string& item, int64_t centi, const std::string& data) { // (#865; #1446 data)
    if (c.state != NetClient::State::Joined || item.empty() || centi <= 0) return;
    MsgDropItems q; q.item = item; q.centi = data.empty() ? centi : 100; q.data = data;
    SendMsg(c, q);
}
void NetClient_CreativeGive(NetClient& c, const std::string& item, int count) { // (#866)
    if (c.state != NetClient::State::Joined) return;
    MsgCreativeGive q; q.item = item; q.count = (uint32_t)std::max(0, count);
    SendMsg(c, q);
}
void NetClient_SetGem(NetClient& c, const std::string& item, const std::string& data, const std::string& gem) { // (#1219)
    if (c.state != NetClient::State::Joined) return;
    MsgSetGem q; q.item = item; q.data = data; q.gem = gem;
    SendMsg(c, q);
}
void NetClient_MachineAction(NetClient& c, uint64_t bodyNetId, uint32_t plot, int part, int action, const std::string& item, int count, int slot, int which, const std::string& data, int centi) { // (#332; #1446 data)
    if (c.state != NetClient::State::Joined || part < 0) return;
    MsgMachineAction a; a.body = bodyNetId; a.plot = plot; a.part = part; a.action = (uint8_t)action; a.item = item; a.data = data; a.centi = (uint8_t)std::clamp(centi, 0, 99);
    a.count = (uint16_t)std::clamp(count, 0, 65535); a.slot = (uint8_t)std::clamp(slot, 0, 255); a.which = (uint8_t)std::clamp(which, 0, 2);
    SendMsg(c, a);
}
void NetClient_ForgeAction(NetClient& c, uint64_t bodyNetId, uint32_t plot, int part, int op, int stroke, int x, int y, int dx, int dy) { // (#1613)
    if (c.state != NetClient::State::Joined || part < 0) return;
    MsgForgeAction a; a.body = bodyNetId; a.plot = plot; a.part = part; a.op = (uint8_t)op; a.stroke = (uint8_t)stroke;
    a.x = (int8_t)x; a.y = (int8_t)y; a.dx = (int8_t)dx; a.dy = (int8_t)dy;
    SendMsg(c, a);
}
void NetClient_PlantAction(NetClient& c, int action, uint64_t bodyNetId, uint64_t plant, Vector3 ground, const std::string& seed) { // (#335; #1085: the ground)
    if (c.state != NetClient::State::Joined) return;
    MsgPlantAction a; a.action = (uint8_t)action; a.body = bodyNetId; a.plant = plant; a.x = ground.x; a.y = ground.y; a.z = ground.z; a.seed = seed;
    SendMsg(c, a);
}

bool SlowLoop_IsSlow(double totalSeconds) { return totalSeconds > kSlowLoopSeconds; }
std::string SlowLoop_Phase(NetClient::State state, NetClient::Bake bake, bool loading, bool inGame, bool paused) {
    if (state == NetClient::State::Connecting || state == NetClient::State::AwaitingWelcome) return "connecting";
    if (bake == NetClient::Bake::Fetching) return "bake download";
    if (loading) return "loading screen";
    if (paused) return "pause menu";
    if (inGame) return "in game";
    return "world generation";
}
std::string SlowLoop_Summary(const SlowLoopStats& prior) {
    if (prior.count == 0) return "no prior iterations";
    char buf[128];
    std::snprintf(buf, sizeof buf, "prior %lld iterations avg %.2f s, largest under %.2f s %.2f s",
                  prior.count, prior.Average(), kSlowLoopSeconds, prior.maxUnder);
    return buf;
}
double SlowLoop_LoadAvg1() {
#if defined(__linux__)
    std::FILE* f = std::fopen("/proc/loadavg", "r");
    if (!f) return -1.0;
    double load = -1.0;
    if (std::fscanf(f, "%lf", &load) != 1) load = -1.0;
    std::fclose(f);
    return load;
#else
    return -1.0;
#endif
}
std::string SlowLoop_Line(const std::string& phase, double total, double net, double world, double drawCmd, double endDrawing, const SlowLoopStats& prior, double loadAvg) {
    char loadBuf[32];
    if (loadAvg >= 0) std::snprintf(loadBuf, sizeof loadBuf, "load 1m %.2f", loadAvg);
    else std::snprintf(loadBuf, sizeof loadBuf, "load n/a");
    char buf[512];
    std::snprintf(buf, sizeof buf, "slow loop: %s %.2f s (net %.2f s, world %.2f s, draw commands %.2f s, EndDrawing %.2f s, other %.2f s) [%s; %s]",
                  phase.c_str(), total, net, world, drawCmd, endDrawing,
                  std::max(0.0, total - net - world - drawCmd - endDrawing),
                  SlowLoop_Summary(prior).c_str(), loadBuf);
    return buf;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
TEST(SlowLoop, ThresholdAndPhaseAndLine) { // (#2720)
    EXPECT_FALSE(SlowLoop_IsSlow(5.0));
    EXPECT_TRUE(SlowLoop_IsSlow(5.01));
    EXPECT_EQ(SlowLoop_Phase(NetClient::State::Connecting, NetClient::Bake::None, false, false), "connecting");
    EXPECT_EQ(SlowLoop_Phase(NetClient::State::Joined, NetClient::Bake::Fetching, false, false), "bake download");
    EXPECT_EQ(SlowLoop_Phase(NetClient::State::Joined, NetClient::Bake::None, true, true), "loading screen");
    EXPECT_EQ(SlowLoop_Phase(NetClient::State::Joined, NetClient::Bake::None, false, true), "in game");
    EXPECT_EQ(SlowLoop_Phase(NetClient::State::Joined, NetClient::Bake::None, false, false), "world generation");
    EXPECT_EQ(SlowLoop_Phase(NetClient::State::Joined, NetClient::Bake::None, false, false, true), "pause menu");
    EXPECT_EQ(SlowLoop_Phase(NetClient::State::Joined, NetClient::Bake::None, true, false, true), "loading screen");
    EXPECT_EQ(SlowLoop_Line("in game", 7.5, 1.0, 5.0, 1.0, 0.0, SlowLoopStats{}, -1.0),
              "slow loop: in game 7.50 s (net 1.00 s, world 5.00 s, draw commands 1.00 s, EndDrawing 0.00 s, other 0.50 s) [no prior iterations; load n/a]");
    EXPECT_EQ(SlowLoop_Line("connecting", 6.0, 9.0, 0.0, 0.0, 0.0, SlowLoopStats{}, -1.0),
              "slow loop: connecting 6.00 s (net 9.00 s, world 0.00 s, draw commands 0.00 s, EndDrawing 0.00 s, other 0.00 s) [no prior iterations; load n/a]");
}
TEST(SlowLoop, SplitDrawStatsAndLoadFormat) {
    SlowLoopStats stats;
    stats.Add(0.1); stats.Add(0.3); stats.Add(7.0);
    EXPECT_EQ(stats.count, 3);
    EXPECT_NEAR(stats.Average(), 2.47, 0.01);
    EXPECT_DOUBLE_EQ(stats.maxUnder, 0.3);
    EXPECT_EQ(SlowLoop_Summary(stats), "prior 3 iterations avg 2.47 s, largest under 5.00 s 0.30 s");
    EXPECT_EQ(SlowLoop_Summary(SlowLoopStats{}), "no prior iterations");
    SlowLoopStats prior; prior.Add(0.1); prior.Add(0.3);
    EXPECT_EQ(SlowLoop_Line("in game", 7.5, 1.0, 5.0, 0.6, 0.4, prior, -1.0),
              "slow loop: in game 7.50 s (net 1.00 s, world 5.00 s, draw commands 0.60 s, EndDrawing 0.40 s, other 0.50 s) [prior 2 iterations avg 0.20 s, largest under 5.00 s 0.30 s; load n/a]");
    std::string loaded = SlowLoop_Line("in game", 7.5, 1.0, 5.0, 0.6, 0.4, prior, 1.5);
    EXPECT_EQ(loaded.substr(loaded.size() - std::string("load 1m 1.50]").size()), "load 1m 1.50]");
    double load = SlowLoop_LoadAvg1();
    EXPECT_TRUE(load == -1.0 || load >= 0.0);
}
// ---- Unit tests (#1446): a client follows the server's items with their own data ----
#include "unit_helpers.h"

TEST(NetClientSlowMsg, TerrainTimeDoesNotMakeAMessageSlow) { // (#2720) only the message's own handling counts: a FlushGround apply inside it is excluded
    EXPECT_FALSE(SlowMsgOver(1.5, 0.6)); // 1.5 s elapsed, 0.6 s of it terrain apply: not slow
    EXPECT_TRUE(SlowMsgOver(1.5, 0.4)); // 1.1 s of own handling: slow
    EXPECT_FALSE(SlowMsgOver(1.0, 0.0)); // exactly 1 s is not over
}

TEST(NetClientInventory, ReplayingTheServersJournalGivesTheSameItems) {
    UnitTest::EnsureItemDB();
    Inventory server; server.journal = true;
    Inventory client;
    const int a = server.addInstance("stone_pickaxe", "h=flint;w=0");
    server.addInstance("stone_pickaxe", "h=granite;w=5");
    server.setInstanceData(a, "h=flint;w=9");
    server.takeInstance(server.findInstance("stone_pickaxe", "h=granite;w=5"));
    server.addInstance("iron_ingot", "q=104");
    for (const Inventory::InstanceChange& ch : server.instanceLog)
        ApplyInventoryDelta(client, MsgInventoryDelta{ ch.id, (double)ch.sign, ch.data, ch.newData });
    EXPECT_EQ(client.countInstances("stone_pickaxe"), 1);
    EXPECT_GE(client.findInstance("stone_pickaxe", "h=flint;w=9"), 0) << "the wear update followed";
    EXPECT_LT(client.findInstance("stone_pickaxe", "h=granite;w=5"), 0) << "the taken one went";
    EXPECT_GE(client.findInstance("iron_ingot", "q=104"), 0);
    // Plain deltas keep working beside them.
    ApplyInventoryDelta(client, MsgInventoryDelta{ "iron_ingot", 3.0, {}, {} });
    EXPECT_EQ(client.count("iron_ingot"), 3);
    EXPECT_EQ(client.countInstances("iron_ingot"), 1);
    // A change to an item the client never heard of: nothing happens.
    ApplyInventoryDelta(client, MsgInventoryDelta{ "stone_pickaxe", -1.0, "h=nothing", {} });
    EXPECT_EQ(client.countInstances("stone_pickaxe"), 1);
}

TEST(NetClientArmourBreak, NewlyBrokenSlotCuesOnce) {
    ASSERT_TRUE(Armour_Load());
    ArmourWorn before, after;
    Armour_Dress(before, "leather");
    for (int i = 0; i < kArmourSlots; ++i)
        before.data[i] = ItemData::SetInt(before.data[i], "w", ArmourStatsOf(before.id[i], before.data[i]).durability - 1);
    after = before;
    after.data[0] = ItemData::SetInt(after.data[0], "w", ArmourStatsOf(after.id[0], after.data[0]).durability);
    const SubtitleLevel lvl = Subtitles_Level();
    Subtitles_SetLevel(SubtitleLevel::All);
    const int p0 = Audio_TestPlayCount();
    Combat_CueArmourBreaks(before, after);
    EXPECT_EQ(Audio_TestPlayCount(), p0 + 1);
    float ang = 0.0f; bool dir = false;
    EXPECT_TRUE(Subtitles_DebugLine("Your head armour breaks", &ang, &dir));
    Subtitles_SetLevel(lvl);
}

TEST(NetClientArmourBreak, FirstSyncOfAlreadyBrokenArmourIsSilent) {
    ASSERT_TRUE(Armour_Load());
    ArmourWorn before; // empty: the first sync on join
    ArmourWorn after;
    Armour_Dress(after, "leather");
    for (int i = 0; i < kArmourSlots; ++i)
        after.data[i] = ItemData::SetInt(after.data[i], "w", ArmourStatsOf(after.id[i], after.data[i]).durability);
    const int p0 = Audio_TestPlayCount();
    Combat_CueArmourBreaks(before, after);
    EXPECT_EQ(Audio_TestPlayCount(), p0);
}

TEST(NetClientArmourBreak, AlreadyBrokenStaysSilent) {
    ASSERT_TRUE(Armour_Load());
    ArmourWorn before, after;
    Armour_Dress(before, "leather");
    for (int i = 0; i < kArmourSlots; ++i)
        before.data[i] = ItemData::SetInt(before.data[i], "w", ArmourStatsOf(before.id[i], before.data[i]).durability);
    after = before;
    const int p0 = Audio_TestPlayCount();
    Combat_CueArmourBreaks(before, after);
    EXPECT_EQ(Audio_TestPlayCount(), p0);
}

TEST(NetClientStatus, TheHitByteAppliesTheStatusToOurSurvival) {
    SurvivalState sv;
    NetClient_ApplyHitStatus(sv, 4); // StatusKind::Poison
    EXPECT_GT(sv.status.poison, 0.0f);
    NetClient_ApplyHitStatus(sv, (uint8_t)StatusKind::Burn);
    EXPECT_GT(sv.status.burn, 0.0f);
    sv.status = StatusState{};
    NetClient_ApplyHitStatus(sv, 0); // none: nothing
    EXPECT_FALSE(sv.status.any());
    NetClient_ApplyHitStatus(sv, 6); // past Shock: a malformed byte applies nothing
    EXPECT_FALSE(sv.status.any());
}

TEST(NetClientHitFx, TurnedHitsReadByTheHostsCaptions) {
    EXPECT_EQ(HitTurnedCaption(1, "boar"), "Parried! The boar staggers");
    EXPECT_EQ(HitTurnedCaption(1, "sentinel", true), "You parry the sentinel") << "(#3686) no stagger claimed for a resister";
    EXPECT_EQ(HitTurnedCaption(2, "boar"), "You dodge the boar");
    EXPECT_EQ(HitTurnedCaption(4, "boar"), "You block the boar");
    EXPECT_EQ(HitTurnedCaption(0, "boar"), "") << "a landed hit is not one of the three";
}

// #3550: a SyncData entry inflates to exactly its stored size; a short or over-long result leaves plain empty.
TEST(NetClientResync, IntervalFromTheEnvironment) {
    EXPECT_EQ(ResyncEvery(nullptr), 600.0);
    EXPECT_EQ(ResyncEvery(""), 600.0);
    EXPECT_EQ(ResyncEvery("ten"), 600.0);
    EXPECT_EQ(ResyncEvery("30s"), 600.0);
    EXPECT_EQ(ResyncEvery("nan"), 600.0);
    EXPECT_EQ(ResyncEvery("0"), 0.0);
    EXPECT_EQ(ResyncEvery("-5"), 0.0);
    EXPECT_EQ(ResyncEvery("0.01"), 10.0);
    EXPECT_EQ(ResyncEvery("8"), 10.0);
    EXPECT_EQ(ResyncEvery("90"), 90.0);
}

TEST(NetClientResync, TheAutomaticOneLeavesARecurringDifferenceAlone) {
    NetClient c; c.resyncQuiet = true;
    EXPECT_FALSE(ResyncKnown(c, 1, 2, 10, 20));
    EXPECT_TRUE(ResyncKnown(c, 1, 2, 10, 20)) << "refetched, and the same difference is back";
    EXPECT_FALSE(ResyncKnown(c, 1, 2, 11, 20)) << "ours changed";
    EXPECT_FALSE(ResyncKnown(c, 1, 2, 11, 21)) << "the server's changed";
    EXPECT_FALSE(ResyncKnown(c, 1, 3, 11, 21)) << "another region";
    c.resyncQuiet = false;
    EXPECT_FALSE(ResyncKnown(c, 1, 2, 11, 21)) << "a typed /resync fetches all that differs";
}

TEST(NetClientResync, DumpLinesListsDifferencesAndCapsAt20) {
    using Table = std::map<std::pair<uint64_t, uint64_t>, uint64_t>;
    const Table same{ {{1, 2}, 0xaa}, {{1, 3}, 0xbb} };
    EXPECT_TRUE(DesyncDumpLines(same, same).empty());
    const Table mine{ {{1, 2}, 0xaa}, {{1, 3}, 0x11}, {{2, 1}, 0x22} };
    const Table host{ {{1, 2}, 0xaa}, {{1, 3}, 0x33}, {{3, 1}, 0x44} };
    const std::vector<std::string> lines = DesyncDumpLines(mine, host);
    ASSERT_EQ(lines.size(), 4u);
    EXPECT_EQ(lines[0], "resync desync: 3 regions differ");
    EXPECT_EQ(lines[1], "resync desync body 1 region 3 mine 0000000000000011 host 0000000000000033");
    EXPECT_EQ(lines[2], "resync desync body 2 region 1 mine 0000000000000022 host 0000000000000000 missing on host");
    EXPECT_EQ(lines[3], "resync desync body 3 region 1 mine 0000000000000000 host 0000000000000044 missing locally");
    Table manyMine, manyHost;
    for (uint64_t k = 1; k <= 25; ++k) { manyMine[{7, k}] = k; manyHost[{7, k}] = k + 100; }
    const std::vector<std::string> capped = DesyncDumpLines(manyMine, manyHost);
    EXPECT_EQ(capped.size(), 21u);
    EXPECT_EQ(capped[0], "resync desync: 25 regions differ");
    EXPECT_EQ(capped[20], "resync desync body 7 region 20 mine 0000000000000014 host 0000000000000078");
}

TEST(NetClientResync, OnlyAnInstalledRefetchIsRemembered) {
    Planetoid body("unit", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 42u, 500.0f);
    body.netId = 4242;
    NetClient c; c.state = NetClient::State::Joined; c.syncing = c.resyncing = c.resyncQuiet = true; c.syncSnapshot = 7;
    c.syncIndex = { { NetSyncKind::Region, 4242, 1, 4, 11 }, { NetSyncKind::Region, 999999, 2, 4, 22 } }; // (no body 999999)
    const NetResyncHashes held;
    SendWant(c, &held);
    EXPECT_EQ(c.resyncSeen.count({ 4242, 1 }), 1u);
    EXPECT_EQ(c.resyncSeen.count({ 999999, 2 }), 0u) << "no body: nothing was refetched";
    MsgSyncDone d; d.snapshot = 7; // the entry never came
    NetWriter wr; NetWrite(wr, d); NetMessage m; m.data = wr.bytes;
    OnMessage(c, m);
    EXPECT_TRUE(c.resyncSeen.empty()) << "the fetch failed: the next compare tries again";
}

TEST(NetClientResync, TypedAfterTheAutomaticOneChoseRunsAFullOneNext) {
    NetClient c; c.state = NetClient::State::Joined; c.syncing = c.resyncing = c.resyncQuiet = true; c.syncSnapshot = 7;
    NetClient_Resync(c);
    EXPECT_FALSE(c.resyncQuiet) << "nothing chosen yet: the running one answers";
    c.resyncQuiet = c.resyncWanted = true;
    NetClient_Resync(c);
    EXPECT_TRUE(c.resyncQuiet);
    EXPECT_TRUE(c.resyncAgain);
    MsgSyncDone d; d.snapshot = 7;
    NetWriter wr; NetWrite(wr, d); NetMessage m; m.data = wr.bytes;
    OnMessage(c, m);
    EXPECT_FALSE(c.resyncAgain);
    EXPECT_TRUE(c.resyncAsked) << "the full one is asked for";
    EXPECT_FALSE(c.resyncQuiet);
}

TEST(NetClientResync, ItsEndKeepsTheJoinSyncTime) {
    NetClient c; c.state = NetClient::State::Joined; c.syncing = c.resyncing = c.resyncQuiet = true; c.syncSnapshot = 7; c.syncDoneAt = -1234.0;
    MsgSyncDone d; d.snapshot = 7;
    NetWriter wr; NetWrite(wr, d); NetMessage m; m.data = wr.bytes;
    OnMessage(c, m);
    EXPECT_FALSE(c.syncing);
    EXPECT_EQ(c.syncDoneAt, -1234.0) << "a resync must not restart the edit-sound mute";
}

TEST(NetClientSync, SyncInflateCapsAtTheStoredSize) {
    std::vector<unsigned char> raw(2048);
    for (size_t i = 0; i < raw.size(); ++i) raw[i] = (unsigned char)(i * 3 + 11);
    int z = 0;
    unsigned char* comp = CompressData(raw.data(), (int)raw.size(), &z);
    ASSERT_TRUE(comp != nullptr && z > 0);
    const std::vector<uint8_t> buf(comp, comp + z);
    std::vector<uint8_t> plain;
    SyncInflate(buf, (uint32_t)raw.size(), plain);
    EXPECT_EQ(plain, raw); // a valid stream round-trips
    SyncInflate(buf, 16, plain);
    EXPECT_TRUE(plain.empty()) << "over the stored-size cap";
    SyncInflate(buf, (uint32_t)raw.size() + 1, plain);
    EXPECT_TRUE(plain.empty()) << "short of the stored size";
    SyncInflate(std::vector<uint8_t>(), 64, plain);
    EXPECT_TRUE(plain.empty()) << "empty entry";
    MemFree(comp);
}

// #3550: damaged SyncData bytes and stored sizes: the entry is exact or empty, with no large allocation.
#include "fuzz_util.h"
TEST(FuzzNet, DamagedSyncEntriesStayBounded_3550) {
    std::vector<unsigned char> raw(40000);
    for (size_t i = 0; i < raw.size(); ++i) raw[i] = (unsigned char)((i * 7) ^ (i >> 5));
    int z = 0;
    unsigned char* comp = CompressData(raw.data(), (int)raw.size(), &z);
    ASSERT_TRUE(comp != nullptr && z > 0);
    const std::vector<uint8_t> valid(comp, comp + z);
    MemFree(comp);
    const int iters = Fuzz::Iterations(2000);
    const uint32_t seed = Fuzz::Seed(3550);
    for (int i = 0; i < iters; ++i) {
        std::mt19937 rng = Fuzz::RngFor(seed, i);
        const std::vector<uint8_t> m = Fuzz::MutateBytes(valid, rng);
        const std::vector<uint8_t> buf(m.begin(), m.end()); // no spare capacity: ASan sees a read past the end
        const uint32_t sizes[] = { (uint32_t)raw.size(), (uint32_t)raw.size(), 1u, (uint32_t)raw.size() + 1, (uint32_t)rng(), 0xFFFFFFFFu };
        const uint32_t stored = sizes[rng() % 6];
        std::vector<uint8_t> plain;
        const std::string why = Fuzz::Guarded((size_t)65 << 20, [&] { SyncInflate(buf, stored, plain); });
        ASSERT_EQ(why, "") << "iteration " << i << ", seed " << seed;
        ASSERT_TRUE(plain.empty() || plain.size() == stored) << "iteration " << i << ", seed " << seed;
    }
}

TEST(NetSyncFingerprint, SnapshotFoldMatchesWorld) {
    auto body = std::make_unique<Planetoid>("unit", DVec3{0, 0, 0}, Vector3{0, 0, 0}, 1.0f, 42u, 100.0f);
    body->netId = 4242;
    auto makeEdits = [](const std::vector<std::pair<TerrainDeltas::Key, int16_t>>& chunks) {
        auto d = std::make_shared<TerrainDeltas>();
        for (const auto& [k, v] : chunks) { auto c = std::make_shared<DeltaChunk>(); c->set(5, v); d->chunks[k] = c; }
        return d;
    };
    auto entriesOf = [](const TerrainDeltas& d, uint64_t bodyId) {
        std::vector<NetSyncEntry> out{ { NetSyncKind::Plots, bodyId, 0, 99, 3 } }; // skipped by the fold
        for (TerrainDeltas::Key k : Regions_List(d)) { const auto b = Region_Encode(d, k); out.push_back({ NetSyncKind::Region, bodyId, k, Region_Hash(b), (uint32_t)b.size() }); }
        return out;
    };
    Scene& world = UnitTest::FieldOnlyScene();
    const size_t before = world.objects.size();
    body->edits = makeEdits({ { TerrainDeltas::KeyOf(0, 0, 0), 100 }, { TerrainDeltas::KeyOf(1, 0, 0), 200 }, { TerrainDeltas::KeyOf(16, 0, 0), 300 } });
    world.objects.push_back(std::move(body));
    const uint64_t first = NetSync_TerrainFingerprint(world);
    Planetoid* p = static_cast<Planetoid*>(world.objects.back().get());
    EXPECT_EQ(NetSync_TerrainFingerprintOf(entriesOf(*p->edits, 4242)), first);
    p->edits = makeEdits({ { TerrainDeltas::KeyOf(0, 0, 0), 100 }, { TerrainDeltas::KeyOf(1, 0, 0), 200 }, { TerrainDeltas::KeyOf(16, 0, 0), 300 }, { TerrainDeltas::KeyOf(32, 0, 0), 50 } });
    const uint64_t second = NetSync_TerrainFingerprint(world);
    EXPECT_NE(second, first);
    EXPECT_EQ(NetSync_TerrainFingerprintOf(entriesOf(*p->edits, 4242)), second);
    world.objects.resize(before);
}
#endif

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#2597): the client's cast gate (spec 5.2) ----
#include <gtest/gtest.h>

namespace {
MsgCastResult GateResult(uint32_t seq, NetCastOutcome o, int waitMs, int spent = 0, int refund = 0) {
    MsgCastResult m; m.seq = seq; m.outcome = (uint8_t)o; m.waitMs = (uint16_t)waitMs; m.spentTenths = (uint16_t)spent; m.refundTenths = (uint16_t)refund;
    return m;
}
}

TEST(CastGate, NoSendWhileAWindupIsShown) {
    CastGate g;
    EXPECT_TRUE(CastGate_MaySend(g, 10.0)) << "nothing sent yet";
    const uint32_t seq = CastGate_Sent(g, 10.0);
    EXPECT_EQ(seq, 1u);
    float f = -1.0f;
    EXPECT_TRUE(CastGate_Winding(g, 10.0, f));
    EXPECT_FLOAT_EQ(f, 0.0f);
    for (double t = 10.0; t < 10.35; t += 1.0 / 60.0) EXPECT_FALSE(CastGate_MaySend(g, t)) << "a held key sends nothing more, t " << t;
    EXPECT_FALSE(CastGate_MaySend(g, 11.0)) << "the bar is over but the answer is still awaited";
}

TEST(CastGate, WindupStartedCorrectsTheBarLength) {
    CastGate g;
    const uint32_t seq = CastGate_Sent(g, 10.0, 350);
    CastGate_Result(g, GateResult(seq, NetCastOutcome::WindupStarted, 800), 10.05);
    float f = 0.0f;
    EXPECT_TRUE(CastGate_Winding(g, 10.4, f));
    EXPECT_NEAR(f, 0.5f, 1e-4f) << "half of the server's 800 ms, from the press";
    EXPECT_FALSE(CastGate_MaySend(g, 10.4));
    EXPECT_TRUE(CastGate_Winding(g, 10.9, f));
    EXPECT_FLOAT_EQ(f, 1.0f) << "full while the cast's answer is on its way";
}

TEST(CastGate, NoSendBeforeTheWaitHasPassed) {
    CastGate g;
    const uint32_t seq = CastGate_Sent(g, 10.0);
    CastGate_Result(g, GateResult(seq, NetCastOutcome::WindupStarted, 350), 10.02);
    CastGate_Result(g, GateResult(seq, NetCastOutcome::Cast, 500, 120), 10.37);
    float f = 0.0f;
    EXPECT_FALSE(CastGate_Winding(g, 10.38, f)) << "the cast ends the bar";
    EXPECT_EQ(g.pendingSpentTenths, 120);
    EXPECT_FALSE(CastGate_MaySend(g, 10.38));
    EXPECT_FALSE(CastGate_MaySend(g, 10.86));
    EXPECT_TRUE(CastGate_MaySend(g, 10.88)) << "500 ms after the cast";
    EXPECT_EQ(CastGate_Sent(g, 10.88), seq + 1);
}

TEST(CastGate, ARefusalOrAnInterruptEndsTheBarAndWaits) {
    CastGate g;
    uint32_t seq = CastGate_Sent(g, 10.0);
    CastGate_Result(g, GateResult(seq, NetCastOutcome::Refused, 200), 10.03);
    float f = 0.0f;
    EXPECT_FALSE(CastGate_Winding(g, 10.04, f));
    EXPECT_FALSE(CastGate_MaySend(g, 10.2));
    EXPECT_TRUE(CastGate_MaySend(g, 10.24));
    seq = CastGate_Sent(g, 10.24);
    CastGate_Result(g, GateResult(seq, NetCastOutcome::WindupStarted, 350), 10.26);
    CastGate_Result(g, GateResult(seq, NetCastOutcome::Interrupted, 200), 10.30);
    EXPECT_FALSE(CastGate_Winding(g, 10.31, f));
    EXPECT_EQ(g.pendingSpentTenths, 0) << "an interrupt spends nothing";
    EXPECT_FALSE(CastGate_MaySend(g, 10.45));
    EXPECT_TRUE(CastGate_MaySend(g, 10.51));
}

TEST(CastGate, AnotherRequestsResultLeavesTheGateAlone) {
    CastGate g;
    const uint32_t seq = CastGate_Sent(g, 10.0);
    CastGate_Result(g, GateResult(seq + 100, NetCastOutcome::Refused, 0), 10.01); // (a raw send's answer)
    float f = 0.0f;
    EXPECT_TRUE(CastGate_Winding(g, 10.02, f));
    EXPECT_FALSE(CastGate_MaySend(g, 10.02));
}

TEST(CastGate, TheGateOpensAgainWhenNoAnswerComes) {
    CastGate g;
    CastGate_Sent(g, 10.0, 350);
    EXPECT_FALSE(CastGate_MaySend(g, 10.35 + kCastGateTimeout - 0.01));
    EXPECT_TRUE(CastGate_MaySend(g, 10.35 + kCastGateTimeout + 0.01));
    float f = 0.0f;
    EXPECT_FALSE(CastGate_Winding(g, 10.35 + kCastGateTimeout + 0.01, f)) << "and the bar is gone";
}

TEST(CastGate, PendingSpendUntilTheNextMagicState) {
    CastGate g;
    const uint32_t seq = CastGate_Sent(g, 10.0);
    CastGate_Result(g, GateResult(seq, NetCastOutcome::Cast, 500, 120), 10.4);
    EXPECT_EQ(g.pendingSpentTenths, 120);
    EXPECT_FLOAT_EQ(MagicSight_ShownPool(50.0f, g.pendingSpentTenths), 38.0f) << "the HUD's pool: 12.0 less";
    EXPECT_FLOAT_EQ(MagicSight_ShownPool(5.0f, g.pendingSpentTenths), 0.0f);
    CastGate_Result(g, GateResult(seq, NetCastOutcome::Refunded, 0, 0, 90), 10.5);
    EXPECT_EQ(g.pendingSpentTenths, 30) << "a refund before the state gives back";
    CastGate_Result(g, GateResult(seq, NetCastOutcome::Refunded, 0, 0, 90), 10.6);
    EXPECT_EQ(g.pendingSpentTenths, 0) << "never below nothing";
    CastGate_Result(g, GateResult(seq, NetCastOutcome::Fizzled, 500, 60), 10.7);
    EXPECT_EQ(g.pendingSpentTenths, 60);
    CastGate_MagicState(g);
    EXPECT_EQ(g.pendingSpentTenths, 0) << "the server's pool is the truth again";
}

TEST(CastGate, ClientCastNeedsAJoinedClientAndAValidSlot) {
    NetClient c;
    EXPECT_EQ(NetClient_Cast(c, 0, 0, 0), 0u) << "not joined";
    EXPECT_FALSE(NetClient_SendCastRaw(c, MsgCastRequest{ 1, 0, 0, 0 }));
    EXPECT_EQ(c.castsSent, 0);
    EXPECT_EQ(c.cast.seq, 0u);
}
#endif

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit test (#3306): a joined client takes the Welcome's difficulty ----
#include <gtest/gtest.h>
TEST(NetClientWelcome, JoinedClientTakesTheWelcomesDifficulty) {
    const NetRole savedRole = gNetRole; const int savedDiff = worldDifficulty;
    gNetRole = NetRole::Client; worldDifficulty = 1;
    NetClient c; c.state = NetClient::State::AwaitingWelcome;
    MsgWelcome w; w.settings.difficulty = 2; // (NetRead accepts 0..2 here; #3300 extends the range to Easy = 3 and should add that case)
    NetWriter wr; NetWrite(wr, w);
    NetMessage m; m.data = wr.bytes;
    OnMessage(c, m);
    EXPECT_EQ(c.state, NetClient::State::Joined);
    EXPECT_EQ(worldDifficulty, 2);
    gNetRole = savedRole; worldDifficulty = savedDiff;
}
// (#4758) A SyncIndex page that arrives before the Welcome (its own lane) is kept and handled once joined.
TEST(NetClientWelcome, ASyncIndexThatOvertakesTheWelcomeIsNotLost) {
    NetClient c; c.state = NetClient::State::AwaitingWelcome;
    auto deliver = [&](const auto& msg) { NetWriter wr; NetWrite(wr, msg); NetMessage m; m.data = wr.bytes; OnMessage(c, m); };
    MsgSyncIndex x; x.snapshot = 7; x.page = 0; x.pages = 2; x.total = 1; // (one page of two: no SyncWant yet)
    deliver(x);
    EXPECT_EQ(c.syncHeld.size(), 1u);
    deliver(MsgWelcome{});
    ASSERT_EQ(c.state, NetClient::State::Joined);
    NetClient_Update(c); // (no transport here: it replays what was held, then finds the link gone)
    EXPECT_TRUE(c.syncHeld.empty());
    EXPECT_EQ(c.syncSnapshot, 7u);
    EXPECT_EQ(c.syncPagesGot, 1);
}
// (#326) Received chat is sanitised on receive: invisible/control/bidi characters are stripped, legitimate text is kept.
TEST(NetClientChat, ReceivedChatIsSanitised) {
    NetClient c; c.state = NetClient::State::Joined;
    auto deliver = [&](const auto& msg) { NetWriter wr; NetWrite(wr, msg); NetMessage m; m.data = wr.bytes; OnMessage(c, m); };
    deliver(MsgChat{ 5, "a\xE2\x80\x8B" "b\x01" "c" }); // (zero-width space + control)
    ASSERT_FALSE(c.chat.empty());
    EXPECT_EQ(c.chat.back().text, "abc");
    deliver(MsgChat{ 0, "The vault door unlocks" });
    ASSERT_FALSE(c.chat.empty());
    EXPECT_EQ(c.chat.back().text, "The vault door unlocks");
    deliver(MsgChat{ 0, "Opened the sealed vault:" }); // a cache result title: the reward lines follow it
    ASSERT_FALSE(c.chat.empty());
    EXPECT_TRUE(RuinCache_TakeHostLine(c.chat.back().text));
    deliver(MsgChat{ 0, "  3 iron" });
    ASSERT_FALSE(c.chat.empty());
    EXPECT_EQ(c.chat.back().text, "  3 iron"); // the indent survives, so the panel takes it instead of a toast
    EXPECT_TRUE(RuinCache_TakeHostLine(c.chat.back().text));
    deliver(MsgChat{ 0, "  a\xE2\x80\xAE" "b" }); // bidi override in an indented host line: removed, indent kept
    ASSERT_FALSE(c.chat.empty());
    EXPECT_EQ(c.chat.back().text, "  ab");
}
// (#3134) A blocked player's chat and voice are dropped on this client only; system and unblocked lines still arrive.
TEST(NetClientBlock, BlockedChatAndVoiceDroppedOthersShown) {
    const GameSettings savedSettings = settings;
    NetClient c; c.state = NetClient::State::Joined;
    c.rosterPublicIds[7] = "pub-bad";
    c.rosterPublicIds[8] = "pub-good";
    BlockList_Block(settings, 0, "pub-bad", "badname");
    auto deliver = [&](const auto& msg) { NetWriter wr; NetWrite(wr, msg); NetMessage m; m.data = wr.bytes; OnMessage(c, m); };
    deliver(MsgChat{ 7, "hi" });
    deliver(MsgChat{ 0, "system line" });
    deliver(MsgChat{ 8, "hello" });
    deliver(MsgVoiceChat{ 7, 1, kNetVoiceContinue, { 1, 2, 3 } });
    deliver(MsgVoiceChat{ 8, 1, kNetVoiceContinue, { 4, 5, 6 } });
    EXPECT_EQ(c.chat.size(), 2u);
    EXPECT_EQ(c.voice.size(), 1u);
    EXPECT_EQ(c.voiceMsgs, 1);
    ASSERT_FALSE(c.voice.empty());
    EXPECT_EQ(c.voice.back().from, 8u);
    settings = savedSettings;
}
// (#3134) A blocked teammate's [team] line is dropped; an unblocked teammate's [team] line and a join line naming the blocked player are shown.
TEST(NetClientBlock, TeamChatBlockedDroppedOthersShown) {
    const GameSettings savedSettings = settings;
    NetClient c; c.state = NetClient::State::Joined;
    c.roster[7] = "badname"; c.roster[8] = "goodname";
    c.roster[9] = "a: b"; c.roster[10] = "x: y"; c.roster[11] = "x";
    c.rosterPublicIds[7] = "pub-bad"; c.rosterPublicIds[8] = "pub-good";
    c.rosterPublicIds[9] = "pub-a-b"; c.rosterPublicIds[10] = "pub-x-y"; c.rosterPublicIds[11] = "pub-x";
    BlockList_Block(settings, 0, "pub-bad", "badname");
    BlockList_Block(settings, 0, "pub-a-b", "a: b");
    BlockList_Block(settings, 0, "pub-x", "x");
    auto deliver = [&](const auto& msg) { NetWriter wr; NetWrite(wr, msg); NetMessage m; m.data = wr.bytes; OnMessage(c, m); };
    deliver(MsgChat{ 0, "[team] badname: secret" });
    deliver(MsgChat{ 0, "[team] goodname: hello" });
    deliver(MsgChat{ 0, "badname joined the team" });
    deliver(MsgChat{ 0, "[team] a: b: hidden" });
    deliver(MsgChat{ 0, "[team] x: y: shown" });
    deliver(MsgChat{ 0, "[team] x: hidden" });
    EXPECT_EQ(c.chat.size(), 3u);
    ASSERT_EQ(c.chat.size(), 3u);
    EXPECT_EQ(c.chat[0].text, "[team] goodname: hello");
    EXPECT_EQ(c.chat[1].text, "badname joined the team");
    EXPECT_EQ(c.chat[2].text, "[team] x: y: shown");
    settings = savedSettings;
}
#endif

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
// (#3105) The pin name is cleaned before it is sent: zero-width space dropped, space as '_'.
TEST(NetClientMapPin, MakeMapPinCleansTheName) {
    MsgMapPin m = NetClient_MakeMapPin(true, "terra", Vector3{ 0.0f, 1.0f, 0.0f }, "bad\xE2\x80\x8Bname hill");
    EXPECT_TRUE(m.add);
    EXPECT_EQ(m.body, "terra");
    EXPECT_EQ(m.name, "badname_hill");
    EXPECT_FLOAT_EQ(m.dir[0], 0.0f);
    EXPECT_FLOAT_EQ(m.dir[1], 1.0f);
    EXPECT_FLOAT_EQ(m.dir[2], 0.0f);
}
#endif

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"
TEST(NetClientEditSounds, OwnSessionAndServerAreSilent) {
    EXPECT_EQ(EditCueOf(NetPartOp::Place, false, 5, 5), 0); // own session: predicted already
    EXPECT_EQ(EditCueOf(NetPartOp::Place, false, 0, 7), 0); // server's own edit
}
TEST(NetClientEditSounds, RemoteOpsMapToBuildAndDig) {
    EXPECT_EQ(EditCueOf(NetPartOp::Place, false, 5, 7), 1);
    EXPECT_EQ(EditCueOf(NetPartOp::BeltAdd, false, 5, 7), 1);
    EXPECT_EQ(EditCueOf(NetPartOp::Form, true, 5, 7), 1);
    EXPECT_EQ(EditCueOf(NetPartOp::Remove, false, 5, 7), 2);
    EXPECT_EQ(EditCueOf(NetPartOp::BeltRemove, false, 5, 7), 2);
    EXPECT_EQ(EditCueOf(NetPartOp::Form, false, 5, 7), 2); // unform = removal
    EXPECT_EQ(EditCueOf(NetPartOp::NewPlot, false, 5, 7), 0);
    EXPECT_EQ(EditCueOf(NetPartOp::Micro, true, 5, 7), 1);
    EXPECT_EQ(EditCueOf(NetPartOp::Micro, false, 5, 7), 2);
}
TEST(NetClientEditSounds, BeltAndMicroEditsHaveAPlace) {
    Plot pl;
    Vector3 at{};
    MsgPlotEdit e;
    e.op = NetPartOp::BeltAdd; e.belt.id = 7; e.belt.material = "basic";
    e.belt.points = { 16, 8, 24, 40, 8, 24 };
    ASSERT_TRUE(EditCuePoint(pl, e, at));
    EXPECT_FLOAT_EQ(at.x, 2.0f * kCellSize);
    EXPECT_FLOAT_EQ(at.z, 3.0f * kCellSize);
    MsgPlotEdit r;
    r.op = NetPartOp::BeltRemove; r.belt.id = 7;
    EXPECT_FALSE(EditCuePoint(pl, r, at)); // no such run here
    ASSERT_TRUE(NetClient_ApplyBeltEdit(pl, e));
    at = {};
    ASSERT_TRUE(EditCuePoint(pl, r, at));
    EXPECT_FLOAT_EQ(at.x, 2.0f * kCellSize);
    MsgPlotEdit m;
    m.op = NetPartOp::Micro; m.micro.x = 32; m.micro.boxes = { { 16, 0, 0, 16, 16, 16 } };
    ASSERT_TRUE(EditCuePoint(pl, m, at));
    EXPECT_FLOAT_EQ(at.x, 3.5f * kCellSize);
    EXPECT_FLOAT_EQ(at.y, 0.5f * kCellSize);
}
TEST(NetClientEditSounds, CullBeyond48Metres) {
    Audio_SetListener(DVec3(Vector3{0,0,0}), Vector3{0,1,0}, Vector3{0,0,1});
    EXPECT_TRUE(EditCueAudible(DVec3(Vector3{10,0,0})));
    EXPECT_FALSE(EditCueAudible(DVec3(Vector3{60,0,0})));
}

// (#1695) A tube-material net belt edit makes a tube run on the client's plot too (the wire carries neither kind
// nor size).
TEST(NetClientBelt, ATubeMaterialEditMakesATubeRunOnTheClientsPlot) {
    Plot pl;
    MsgPlotEdit e;
    e.op = NetPartOp::BeltAdd; e.belt.id = 7; e.belt.material = "tube";
    e.belt.points = { 0, 0, 56, 40, 0, 56 };
    EXPECT_TRUE(NetClient_ApplyBeltEdit(pl, e));
    ASSERT_EQ(pl.belts.size(), 1u);
    EXPECT_EQ(pl.belts[0].kind, ConduitKind::Tube);
    EXPECT_EQ(pl.belts[0].size, kTubeWidth);
    EXPECT_EQ(pl.belts[0].id, 7) << "the server's id, fixed up at 909";
    MsgPlotEdit b;
    b.op = NetPartOp::BeltAdd; b.belt.id = 8; b.belt.material = "basic";
    b.belt.points = { 0, 0, 40, 40, 0, 40 };
    EXPECT_TRUE(NetClient_ApplyBeltEdit(pl, b));
    ASSERT_EQ(pl.belts.size(), 2u);
    EXPECT_EQ(pl.belts[1].kind, ConduitKind::Belt);
}
// (#1695) The server's filter edit lands on the client's run; one for a belt or an unknown run changes nothing.
TEST(NetClientBelt, ATubeFilterEditSetsTheReplicasFilter) {
    Plot pl;
    MsgPlotEdit e;
    e.op = NetPartOp::BeltAdd; e.belt.id = 7; e.belt.material = "tube";
    e.belt.points = { 0, 0, 56, 40, 0, 56 };
    ASSERT_TRUE(NetClient_ApplyBeltEdit(pl, e));
    e.belt.id = 8; e.belt.material = "basic"; e.belt.points = { 0, 0, 40, 40, 0, 40 };
    ASSERT_TRUE(NetClient_ApplyBeltEdit(pl, e));
    MsgPlotEdit f;
    f.op = NetPartOp::TubeFilter; f.belt.id = 7; f.belt.filter = { "stone", "sand" };
    EXPECT_TRUE(NetClient_ApplyBeltEdit(pl, f));
    EXPECT_EQ(pl.belts[0].filter, f.belt.filter);
    f.belt.id = 8;
    EXPECT_FALSE(NetClient_ApplyBeltEdit(pl, f));
    EXPECT_TRUE(pl.belts[1].filter.empty());
    f.belt.id = 99;
    EXPECT_FALSE(NetClient_ApplyBeltEdit(pl, f));
    f.belt.id = 7; f.belt.filter.clear();
    EXPECT_TRUE(NetClient_ApplyBeltEdit(pl, f));
    EXPECT_TRUE(pl.belts[0].filter.empty());
}

TEST(NetClientHitFx, TheKnockLandsInPendingPush) {
    auto b = std::make_unique<Planetoid>("terra", DVec3{0,0,0}, Vector3{0,40,0}, 1.0f, 42u, 60000.0f);
    const Vector3 w{1.0f,-2.0f,5.5f}; const Vector3 loc = Vector3Scale(b->dirToLocal(w), Vector3Length(w));
    Player pl; MsgDamage dm; dm.hitFx = 1; dm.knockX = loc.x; dm.knockY = loc.y; dm.knockZ = loc.z;
    NetClient_ApplyHitFx(pl, dm, b.get());
    EXPECT_LT(Vector3Length(Vector3Subtract(pl.pendingPush, w)), 1e-3f);
    Player pl2; MsgDamage dm2; NetClient_ApplyHitFx(pl2, dm2, b.get()); EXPECT_FLOAT_EQ(Vector3Length(pl2.pendingPush), 0.0f);
    Player pl3; MsgDamage dm3; dm3.hitFx = 2; NetClient_ApplyHitFx(pl3, dm3, b.get()); EXPECT_FLOAT_EQ(Vector3Length(pl3.pendingPush), 0.0f);
}

// (#3907) The mirror records the server's hit (Offline: the client-only half returns early).
TEST(NetClientDamage, TheMirrorRecordsTheServersHit) {
    const NetRole saved = gNetRole; gNetRole = NetRole::Offline;
    NetClient c; c.state = NetClient::State::Joined;
    MsgDamage dm; dm.amount = 12.0f; dm.kind = (uint8_t)DamageKind::Bite; dm.dealt = 9.0f;
    dm.type = (uint8_t)DamageType::Pierce; dm.extraAmount = 4.0f; dm.extraType = (uint8_t)DamageType::Cold; dm.outcome = 4; dm.hitFx = 2;
    NetWriter wr; NetWrite(wr, dm); NetMessage m; m.data = wr.bytes;
    OnMessage(c, m);
    gNetRole = saved;
    EXPECT_EQ(c.damageTaken, 1);
    EXPECT_FLOAT_EQ(c.lastDamageDealt, 9.0f);
    EXPECT_EQ(c.lastDamageType, (uint8_t)DamageType::Pierce);
    EXPECT_FLOAT_EQ(c.lastDamageExtraAmount, 4.0f);
    EXPECT_EQ(c.lastDamageExtraType, (uint8_t)DamageType::Cold);
    EXPECT_EQ(c.lastDamageOutcome, 4);
    EXPECT_TRUE(c.lastDamageBlocked);
}

TEST(NetClientDamage, StaggerFlagStaggersAndSlowsWalk) { // (#5840)
    ASSERT_TRUE(Combat3_On());
    SurvivalState sv; Poise_Init(sv.poise, 20.0f);
    NetClient_ApplyHitStagger(sv, 1);
    EXPECT_TRUE(Poise_Staggered(sv.poise));
    EXPECT_FLOAT_EQ(sv.poise.stagger, PoiseTune::kPlayerStaggerTime);
    EXPECT_FLOAT_EQ(Combat_WalkSpeedFactor(sv), PoiseTune::kPlayerStaggerSlow);
    SurvivalState plain; Poise_Init(plain.poise, 20.0f);
    NetClient_ApplyHitStagger(plain, 0);
    EXPECT_FALSE(Poise_Staggered(plain.poise));
    EXPECT_FLOAT_EQ(Combat_WalkSpeedFactor(plain), 1.0f);
}

// (#5840) Through the real handler: a MsgDamage with stagger=1 staggers the joined client's local player.
TEST(NetClientDamage, StaggerByteThroughOnMessageStaggersLocalPlayer) {
    const NetRole saved = gNetRole; gNetRole = NetRole::Client;
    SurvivalState& sv = LocalSession().survival;
    Poise_Init(sv.poise, 20.0f); sv.poise.stagger = 0.0f;
    NetClient c; c.state = NetClient::State::Joined;
    MsgDamage dm; dm.amount = 5.0f; dm.hitFx = 0; dm.stagger = 1;
    NetWriter wr; NetWrite(wr, dm); NetMessage m; m.data = wr.bytes;
    OnMessage(c, m);
    gNetRole = saved;
    EXPECT_EQ(c.damageTaken, 1);
    EXPECT_TRUE(Poise_Staggered(sv.poise));
    EXPECT_FLOAT_EQ(sv.poise.stagger, PoiseTune::kPlayerStaggerTime);
}

// (#3907) A shot's caption names the shot, with no mirrored thrower; a miss and a melee hit read by the creature's name.
TEST(NetClientDamage, ShotAndMissCaptions) {
    Player pl; MsgDamage dm; dm.kind = (uint8_t)DamageKind::Projectile; dm.hitFx = 1; dm.shot = 2;
    EXPECT_EQ(NetClient_ApplyHitFx(pl, dm, nullptr), "A spear hits you!");
    dm.shot = 3; dm.hitFx = 3; dm.outcome = 1;
    EXPECT_EQ(NetClient_ApplyHitFx(pl, dm, nullptr), "You parry a dart");
    dm.shot = 1; dm.hitFx = 2; dm.outcome = 4;
    EXPECT_EQ(NetClient_ApplyHitFx(pl, dm, nullptr), "Your shield takes a thrown stone");
    MsgDamage miss; miss.hitFx = 4;
    EXPECT_EQ(HitMeleeCaption(miss, "Thornback", "rams you"), "Thornback misses");
    MsgDamage hit; hit.hitFx = 1; hit.kind = (uint8_t)DamageKind::Bite;
    EXPECT_EQ(HitMeleeCaption(hit, "Wolf", ""), "Wolf bites you");
}

// (#3907) A miss is not a hit: it leaves the hit mirrors alone.
TEST(NetClientDamage, AMissIsNotAHit) {
    const NetRole saved = gNetRole; gNetRole = NetRole::Offline;
    NetClient c; c.state = NetClient::State::Joined;
    MsgDamage dm; dm.hitFx = 4;
    NetWriter wr; NetWrite(wr, dm); NetMessage m; m.data = wr.bytes;
    OnMessage(c, m);
    gNetRole = saved;
    EXPECT_EQ(c.missesHeard, 1);
    EXPECT_EQ(c.damageTaken, 0);
}

// (#3907) The victim's number: Split's parts when it landed; nothing when turned aside or nothing dealt.
TEST(NetClientDamage, VictimNumbersSplitAndTurnedAsideFloatNothing) {
    Planetoid body("unit", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 42u, 60000.0f);
    DVec3 local{ 1, 2, 3 };
    MsgDamage dm; dm.hasSource = false; dm.dealt = 12.0f; dm.amount = 8.0f; dm.extraAmount = 4.0f; dm.outcome = 0;
    DamageNumbers_Reset(); DamageFeedbackNumbers(&body, local, dm);
    ASSERT_EQ(DamageNumbers_Live(), 1);
    const DamageNumber* n = DamageNumbers_At(0); ASSERT_TRUE(n);
    float p1 = 0.0f, p2 = 0.0f; DamageNumbers_Split(12.0f, 8.0f, 4.0f, p1, p2);
    EXPECT_FLOAT_EQ(n->value, p1); EXPECT_FLOAT_EQ(n->extra, p2); EXPECT_TRUE(n->taken);
    DamageNumbers_Reset(); dm.outcome = 3; DamageFeedbackNumbers(&body, local, dm); // turned aside
    EXPECT_EQ(DamageNumbers_Live(), 0);
    DamageNumbers_Reset(); dm.outcome = 0; dm.dealt = 0.0f; DamageFeedbackNumbers(&body, local, dm); // nothing dealt
    EXPECT_EQ(DamageNumbers_Live(), 0);
}

// (#3391) The host's dealt amount replaces the prediction; only a shot starts a hit-stop; a resisted hit records 0.
TEST(NetClientDamage, HitResultSetsDealtDamageAndFloatsTheHostsNumber) {
    Planetoid body("unit", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 42u, 60000.0f);
    body.netId = 4242; // findNet looks bodies up by it (#317); a bare test body has none
    const bool saved = settings.damageNumbers; settings.damageNumbers = true;
    SurvivalState sv; sv.lastDealtDamage = 20.0f; sv.lastDealtAt = -5.0;
    MsgHitResult m; m.body = body.netId; m.pos = DVec3{ 0, 60000, 0 }; m.dealt = 6.0f; m.extraDealt = 2.0f; m.flags = kNetHitCrit;
    DamageNumbers_Reset(); NetClient_ApplyHitResult(sv, m); // melee
    EXPECT_FLOAT_EQ(sv.lastDealtDamage, 8.0f);
    EXPECT_DOUBLE_EQ(sv.lastDealtAt, -5.0) << "the swing set it";
    ASSERT_EQ(DamageNumbers_Live(), 1);
    const DamageNumber* n = DamageNumbers_At(0); ASSERT_TRUE(n);
    EXPECT_FLOAT_EQ(n->value, 6.0f); EXPECT_FLOAT_EQ(n->extra, 2.0f); EXPECT_TRUE(n->crit); EXPECT_FALSE(n->taken);
    DamageNumbers_Reset(); m.source = kNetHitShot; m.dealt = 0.0f; m.extraDealt = 0.0f; NetClient_ApplyHitResult(sv, m);
    EXPECT_FLOAT_EQ(sv.lastDealtDamage, 0.0f) << "a 0 from the host";
    EXPECT_DOUBLE_EQ(sv.lastDealtAt, SimTime());
    EXPECT_EQ(DamageNumbers_Live(), 0);
    sv.lastDealtDamage = 3.0f; m.source = kNetHitSpell; m.dealt = 9.0f; NetClient_ApplyHitResult(sv, m);
    EXPECT_FLOAT_EQ(sv.lastDealtDamage, 3.0f) << "a spell leaves the hit-stop alone";
    EXPECT_EQ(DamageNumbers_Live(), 1);
    DamageNumbers_Reset(); settings.damageNumbers = saved;
}

// (#4325) A joiner hears a change twice at worst (hostserver.cpp:632-633): the TreePlants apply path must leave
// the store alone on a double delivery, so a snapshot and a change are each applied twice here.
TEST(NetClientPickup, TheHostsSavedRulesReplaceOurs) { // (#5637)
    NetClient c; c.state = NetClient::State::Joined;
    NetMessage msg; NetWriter w; NetWrite(w, MsgPickupRules{ { { "stone", 200 }, { "dirt", 0 } } }); msg.data = w.bytes;
    OnMessage(c, msg); // heard before an inventory is attached
    Inventory inv; inv.pickup.leave("iron_ore");
    c.inventory = &inv;
    SyncPickupRules(c);
    EXPECT_EQ(inv.pickup.keepUpTo, (std::unordered_map<std::string, int>{ { "stone", 200 }, { "dirt", 0 } }));
}

TEST(NetClientInvLayout, HostLayoutAppliesToTheGrid) { // (#6929)
    MsgInvLayout m; m.cells.resize(61); m.cells[3] = { "stone", 200, "" };
    NetMessage msg; NetWriter w; NetWrite(w, m); msg.data = w.bytes;
    NetClient c; c.state = NetClient::State::Joined;
    Inventory inv; c.inventory = &inv;
    OnMessage(c, msg);
    EXPECT_EQ(inv.grid()[3].id, "stone");
    EXPECT_EQ(inv.grid()[3].centi, 200);
    for (size_t i = 0; i < inv.grid().size(); ++i) if (i != 3) EXPECT_TRUE(inv.grid()[i].empty()) << "cell " << i;
}

TEST(NetClientInvLayout, LayoutBeforeAttachIsAppliedAfterPendingDeltas) { // (#6929)
    MsgInvLayout m; m.cells.resize(61); m.cells[3] = { "stone", 300, "" };
    NetMessage msg; NetWriter w; NetWrite(w, m); msg.data = w.bytes;
    NetClient c; c.state = NetClient::State::Joined;
    OnMessage(c, msg); // no inventory yet: kept, nothing applied
    EXPECT_TRUE(c.hasPendingLayout);
    Inventory inv; inv.grid()[0].id = "stone"; inv.grid()[0].centi = 300; inv.grid()[0].heat = 1.0f; inv.grid()[0].freshLeft = 1000;
    c.inventory = &inv;
    NetClient_Update(c);
    EXPECT_EQ(inv.grid()[3].id, "stone");
    EXPECT_EQ(inv.grid()[3].centi, 300);
    EXPECT_FLOAT_EQ(inv.grid()[3].heat, 1.0f);
    EXPECT_EQ(inv.grid()[3].freshLeft, 1000);
    EXPECT_TRUE(inv.grid()[0].empty());
    EXPECT_EQ(c.layoutSent, InvLayoutKey(inv));
    EXPECT_FALSE(c.hasPendingLayout);
}

TEST(NetClientTreePlants, DoubleDeliveryIsIdempotent) {
    const NetRole savedRole = gNetRole; // the apply half runs only for a client (netclient.cpp:636)
    TreePlants_Reset(); gNetRole = NetRole::Client;
    NetClient c; c.state = NetClient::State::Joined;
    auto deliver = [&](MsgTreePlants t) { NetWriter wr; NetWrite(wr, t); NetMessage m; m.data = wr.bytes; OnMessage(c, m); };
    MsgTreePlants snap; snap.clear = true; snap.plants = { { 7, 1, 2, 12.5, true }, { 7, 2, 0, 3.0, true } };
    deliver(snap); ASSERT_EQ(gTreePlants.Count(), 2u);
    deliver(snap);
    EXPECT_EQ(gTreePlants.Count(), 2u) << "clear plus re-Add lands on the same set";
    EXPECT_NE(gTreePlants.Find(7, 1), nullptr); EXPECT_NE(gTreePlants.Find(7, 2), nullptr);
    EXPECT_DOUBLE_EQ(gTreePlants.Find(7, 1)->plantedAt, 12.5); // plantedAt: world s
    MsgTreePlants delta; delta.plants = { { 7, 1, 3, 99.0, true } }; // same id, new variant: an Add replaces
    deliver(delta); deliver(delta);
    EXPECT_EQ(gTreePlants.Count(), 2u); EXPECT_EQ(gTreePlants.Find(7, 1)->variant, 3);
    MsgTreePlants rm; rm.plants = { { 7, 2, 0, 0.0, false } };
    deliver(rm); deliver(rm);
    EXPECT_EQ(gTreePlants.Count(), 1u); EXPECT_EQ(gTreePlants.Find(7, 2), nullptr);
    EXPECT_EQ(c.treePlantMsgs, 6) << "every delivery counted";
    gNetRole = savedRole; TreePlants_Reset();
}

// (#5128) The server's NewPlot with a heading makes the plot here with that heading.
TEST(NetClientPlot, ANewPlotTakesTheServersHeading) {
    Planetoid body("unit", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 42u, 60000.0f);
    body.netId = 42;
    NetClient c; c.state = NetClient::State::Joined;
    const Vector3 anchor{ 30, 100, 40 }, facing = Vector3Normalize(Vector3{ 1, 0, -1 });
    MsgPlotEdit e; e.op = NetPartOp::NewPlot; e.body = 42; e.plot = 9;
    e.anchor[0] = anchor.x; e.anchor[1] = anchor.y; e.anchor[2] = anchor.z;
    e.facing[0] = facing.x; e.facing[1] = facing.y; e.facing[2] = facing.z;
    NetWriter wr; NetWrite(wr, e); NetMessage msg; msg.data = wr.bytes; OnMessage(c, msg);
    ASSERT_NE(body.plots, nullptr);
    const Plot* got = body.plots->byId(9);
    ASSERT_NE(got, nullptr);
    PlotSet ref;
    const Plot* want = ref.createAt(1, anchor, facing);
    EXPECT_NEAR(Vector3Distance(got->east, want->east), 0.0f, 1e-5f);
    EXPECT_NEAR(Vector3Distance(got->north, want->north), 0.0f, 1e-5f);
}

// (#5927) A plot emptied before a join is in the join blob, with its dead slots: a later part lands here at the host's index.
TEST(NetClientPlot, AnEmptiedPlotReachesAJoinerAndKeepsItsPartIndices) {
    Planetoid body("unit", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 42u, 60000.0f);
    body.netId = 42;
    PlotSet host;
    Plot* theirs = host.createAt(9, Vector3{ 30, 100, 40 }, Vector3Normalize(Vector3{ 1, 0, -1 }));
    ASSERT_EQ(theirs->place(Part{ PartType::Cube, { 0, 0, 0 }, 0, 0 }), 0);
    ASSERT_TRUE(theirs->remove(0));
    ASSERT_TRUE(Plots_Install(body, Plots_Blob(host)));
    ASSERT_NE(body.plots->byId(9), nullptr);
    NetClient c; c.state = NetClient::State::Joined;
    MsgPlotEdit e; e.op = NetPartOp::Place; e.body = 42; e.plot = 9;
    e.part = NetPart{ (uint8_t)PartType::Cube, 1, 0, 0, 0, 0 };
    NetWriter wr; NetWrite(wr, e); NetMessage msg; msg.data = wr.bytes; OnMessage(c, msg);
    ASSERT_EQ(theirs->place(Part{ PartType::Cube, { 1, 0, 0 }, 0, 0 }), 1);
    EXPECT_EQ(body.plots->byId(9)->partAt({ 1, 0, 0 }), 1);
    EXPECT_NEAR(Vector3Distance(body.plots->byId(9)->east, theirs->east), 0.0f, 1e-5f);
}

// (#2079) The host's flare on a body we know: the same flare here (its own burn, the default).
TEST(NetClientFlare, TheServersFlareThrowSpawnsAReplica) {
    Flares_Clear();
    Planetoid body("unit", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 42u, 60000.0f);
    body.netId = 42;
    NetClient c; c.state = NetClient::State::Joined;
    MsgFlareThrow m; m.id = 7; m.body = 42; m.from = DVec3{ 1.0, 2.0, 3.0 }; m.vel = { 0.0f, 12.0f, 0.0f };
    NetWriter wr; NetWrite(wr, m); NetMessage msg; msg.data = wr.bytes; OnMessage(c, msg);
    EXPECT_EQ(Flares_Count(), 1);
    Flares_Clear();
}
TEST(NetClientPlots, TheJoinBlobCarriesTheFoundingNumbers) { // (#5576)
    PlotSet set;
    Plot* plot = set.plotFor({ 0.0f, 100.0f, 0.0f }, 0.0f, true);
    ASSERT_NE(plot, nullptr);
    PlotSet::MarkFounded(*plot);
    plot->place(Part{ PartType::Bed, { 0, 0, 0 }, 0, 0 });
    const uint32_t founded = plot->founded;
    ASSERT_NE(founded, 0u);
    Planetoid& body = *new Planetoid("blob5576", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 7u, 100.0f);
    ASSERT_TRUE(Plots_Install(body, Plots_Blob(set)));
    ASSERT_EQ(body.plots->plots.size(), 1u);
    EXPECT_EQ(body.plots->plots[0]->founded, founded);
    delete &body;
}


// (#2708) The old filter's floor rose 2 ms a pong: a link going from 30 to 570 ms left the clock unfollowed for over 200 pongs.
TEST(NetClockFilter, SkipsAStallAndFollowsASlowerLink) {
    NetClockFilter f;
    for (int i = 0; i < 20; ++i) EXPECT_TRUE(f.Use(30.0));
    EXPECT_FALSE(f.Use(900.0)); // one stalled round trip
    EXPECT_TRUE(f.Use(32.0));
    for (int i = 0; i < NetClockFilter::kWindow - 1; ++i) EXPECT_FALSE(f.Use(570.0)) << i;
    EXPECT_TRUE(f.Use(570.0));
}

// ---- (#3839) what a joined player does with the host's contraption messages ----
#include "rotationplot.h"

namespace {
constexpr uint64_t kDriveBody = 900;
// A body with one plot 60 m over the pole: a piston facing +x (part 0) with a cube in front of it (part 1).
Plot* DrivePlot(Scene& world) {
    Contraption_Reset();
    world.objects.clear();
    auto* b = new Planetoid("unit", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 100.0f);
    auto field = std::make_shared<PlanetField>(7u, 100.0f, false);
    b->field = field;
    b->netId = kDriveBody;
    b->plots = std::make_unique<PlotSet>();
    Plot* plot = b->plots->createAt(7u, { 0.0f, field->radius + field->elevation({ 0, 1, 0 }) + 60.0f, 0.0f });
    plot->up = { 0, 1, 0 }; plot->east = { 1, 0, 0 }; plot->north = { 0, 0, 1 };
    world.objects.push_back(std::unique_ptr<Object>(b));
    plot->place({ PartType::Piston, { 0, 0, 0 }, (uint8_t)RotationPlot_OrientFor({ 1, 0, 0 }), 0 });
    plot->place({ PartType::Cube, { 1, 0, 0 }, 0, 1, 3 });
    return plot;
}
// As the host's ContraptionMsg fills it.
MsgContraption DriveMsg(const Contraption& c, bool landed, bool full) {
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
} // namespace

#endif

bool NetClient_SessionBlocked(const NetClient& c, uint32_t session) {
    const auto it = c.rosterPublicIds.find(session);
    return it != c.rosterPublicIds.end() && BlockList_IsBlocked(settings, 0, it->second);
}

#ifdef RAYLIBGAME_UNIT_TESTS
TEST(NetClientContraption, LiftProgressLandingAndALateJoinAreApplied) {
    const NetRole was = gNetRole;
    const DVec3 playerWas = player.position;
    player.position = DVec3(0.0, -5000.0, 0.0);
    Scene& world = UnitTest::FieldOnlyScene();

    // The host's messages: the lift, one in mid-move (without and with the moving plot), the landing.
    Plot* plot = DrivePlot(world);
    std::vector<MsgContraption> sent;
    gNetRole = NetRole::Host;
    gContraptionEvent = [&](const Contraption& c, bool landed) { sent.push_back(DriveMsg(c, landed, !landed)); };
    gContraptionSpeed = [&](uint64_t, uint32_t, int drive, int& milli) {
        RotationPartMsg r;
        if (!RotationPlot_Describe(plot->parts[drive], drive, r)) return false;
        milli = 17 * kPistonMilliPerUnit * r.axisSign;
        return true;
    };
    Contraption c;
    ASSERT_TRUE(Contraption_Assemble(*plot, kDriveBody, 0, c));
    for (int i = 0; i < 30; ++i) Contraption_UpdateWorld(world);
    ASSERT_EQ(Contraption_All().size(), 1u);
    MsgContraption progress = DriveMsg(Contraption_All()[0], false, false);
    const MsgContraption join = DriveMsg(Contraption_All()[0], false, true);
    for (int i = 0; i < 200; ++i) Contraption_UpdateWorld(world);
    gContraptionEvent = nullptr; gContraptionSpeed = nullptr;
    ASSERT_EQ(sent.size(), 2u);
    ASSERT_TRUE(sent[1].landed);
    ASSERT_GT(progress.progress, sent[0].progress);
    ASSERT_TRUE(progress.parts.empty());
    progress.rate = 0; // no prediction past it
    gNetRole = NetRole::Client;

    plot = DrivePlot(world);
    NetClient_ApplyContraption(world, progress); // of a lift never heard of
    EXPECT_EQ(world.objects.size(), 1u);
    EXPECT_TRUE(Contraption_All().empty());
    NetClient_ApplyContraption(world, sent[0]);
    ASSERT_EQ(world.objects.size(), 2u);
    EXPECT_EQ(plot->parts[1].type, PartType::Count);
    NetClient_ApplyContraption(world, progress);
    for (int i = 0; i < 60; ++i) Contraption_UpdateWorld(world);
    ASSERT_EQ(Contraption_All().size(), 1u);
    EXPECT_EQ(Contraption_All()[0].progress, (int)progress.progress);
    EXPECT_EQ(Contraption_All()[0].parts, (std::vector<int>{ 1 })) << "the lift's parts are kept";
    NetClient_ApplyContraption(world, sent[1]);
    EXPECT_EQ(world.objects.size(), 1u);
    EXPECT_EQ(plot->partAt({ 3, 0, 0 }), 1);

    // A late join: the synced plot already has the load off it.
    plot = DrivePlot(world);
    plot->remove(1);
    NetClient_ApplyContraption(world, join);
    ASSERT_EQ(world.objects.size(), 2u);
    ASSERT_EQ(Contraption_All().size(), 1u);
    EXPECT_EQ(Contraption_All()[0].progress, (int)join.progress);
    NetClient_ApplyContraption(world, sent[1]);
    EXPECT_EQ(world.objects.size(), 1u);
    EXPECT_EQ(plot->partAt({ 3, 0, 0 }), 1);
    EXPECT_EQ(plot->parts[1].tint, 3);

    Contraption_Reset();
    world.objects.clear();
    player.position = playerWas;
    gNetRole = was;
}

TEST(NetClient, LeyGridStoreKeyedByBodyAndClears) {
    LeyGridStore s;
    LeyGridStorePut(s, MsgLeyGrid{ 7, 250, 2 });
    LeyGridStorePut(s, MsgLeyGrid{ 9, 500, 3 });
    EXPECT_EQ(LeyGridStoreGet(s, 7).permille, 250u);
    EXPECT_EQ(LeyGridStoreGet(s, 7).anchorCount, 2u);
    EXPECT_EQ(LeyGridStoreGet(s, 9).permille, 500u);
    EXPECT_EQ(LeyGridStoreGet(s, 8).permille, 0u);
    EXPECT_EQ(LeyGridStoreGet(s, 8).anchorCount, 0u);
    LeyGridStorePut(s, MsgLeyGrid{ 7, 100, 1 });
    EXPECT_EQ(LeyGridStoreGet(s, 9).permille, 500u); // body 9 unchanged
    LeyGridStoreClear(s);
    EXPECT_EQ(LeyGridStoreGet(s, 7).permille, 0u);
}

TEST(TestJoinBarrier, StartsWithoutPeerOnReadyOrDeadline) {
    EXPECT_TRUE(TestJoin_ShouldStart(false, false, 0.0, 150.0));
    EXPECT_FALSE(TestJoin_ShouldStart(true, false, 0.0, 150.0));
    EXPECT_FALSE(TestJoin_ShouldStart(true, false, 149.9, 150.0));
    EXPECT_TRUE(TestJoin_ShouldStart(true, true, 0.0, 150.0));
    EXPECT_TRUE(TestJoin_ShouldStart(true, false, 150.0, 150.0));
    EXPECT_TRUE(TestJoin_ShouldStart(true, false, 200.0, 150.0));
}
#endif
