#include "netproto.h"
#include "itemdata.h"
#include "netid.h" // (#5576) a settler id is checked on read
#include "rotation.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <random>

std::string NetProtocolText(uint32_t v) {
    char buf[32];
    if (v >> 20) std::snprintf(buf, sizeof buf, "%u (%05x)", (unsigned)(v >> 20), (unsigned)(v & 0xFFFFFu));
    else std::snprintf(buf, sizeof buf, "%u", (unsigned)v); // a hand-numbered build from before #5619
    return buf;
}
std::string NetProtocolRefusalText(uint32_t server, uint32_t client) {
    const auto count = [](uint32_t v) { return (v >> 20) ? v >> 20 : v; };
    const char* why = count(server) == count(client) ? "different build" : count(server) < count(client) ? "the server is older" : "the client is older";
    return "server " + NetProtocolText(server) + ", client " + NetProtocolText(client) + ": " + why;
}

const char* NetMsgName(NetMsg m) {
    switch (m) {
        case NetMsg::Hello: return "hello"; case NetMsg::Welcome: return "welcome"; case NetMsg::Reject: return "reject";
        case NetMsg::Bye: return "bye"; case NetMsg::Ping: return "ping"; case NetMsg::Pong: return "pong";
        case NetMsg::Input: return "input"; case NetMsg::PlayerState: return "player state"; case NetMsg::TerrainEdit: return "terrain edit"; case NetMsg::Shower: return "shower"; case NetMsg::Roster: return "roster"; case NetMsg::Loadout: return "loadout";
        case NetMsg::PartRequest: return "part request"; case NetMsg::PartRefused: return "part refused"; case NetMsg::PlotEdit: return "plot edit";
        case NetMsg::EditRequest: return "edit request"; case NetMsg::EditRefused: return "edit refused"; case NetMsg::InventoryDelta: return "inventory delta"; case NetMsg::Chat: return "chat"; case NetMsg::PlayerSnapshot: return "player snapshot"; case NetMsg::Animals: return "animals"; case NetMsg::AnimalHit: return "animal hit"; case NetMsg::Damage: return "damage"; case NetMsg::Vitals: return "vitals"; case NetMsg::UseItem: return "use item"; case NetMsg::BedUse: return "bed use"; case NetMsg::Graves: return "graves"; case NetMsg::QuestBook: return "quest book"; case NetMsg::CraftRequest: return "craft request"; case NetMsg::AssembleRequest: return "assemble request"; case NetMsg::MachineAction: return "machine action"; case NetMsg::MachineView: return "machine view"; case NetMsg::MachineStates: return "machine states"; case NetMsg::TeamState: return "team state"; case NetMsg::PlantAction: return "plant action"; case NetMsg::Plants: return "plants"; case NetMsg::FarmFields: return "farm fields"; case NetMsg::Claims: return "claims"; case NetMsg::DropItems: return "drop items"; case NetMsg::CreativeGive: return "creative give"; case NetMsg::SkillState: return "skill state"; case NetMsg::SkillSpend: return "skill spend"; case NetMsg::CreatureFx: return "creature fx"; case NetMsg::SetGem: return "set gem"; case NetMsg::TeamStore: return "team store"; case NetMsg::PickupRules: return "pickup rules";
        case NetMsg::MapPin: return "map pin"; case NetMsg::ResearchQueue: return "research queue"; case NetMsg::BeltSnapshot: return "belt snapshot"; case NetMsg::BeltSteps: return "belt steps"; case NetMsg::BeltResync: return "belt resync"; // (#1735)
        case NetMsg::SyncIndex: return "sync index"; case NetMsg::SyncWant: return "sync want"; case NetMsg::SyncData: return "sync data"; case NetMsg::SyncDone: return "sync done";
        case NetMsg::BakeWant: return "bake want"; case NetMsg::BakeData: return "bake data";
        case NetMsg::Resync: return "resync"; // (#3699)
        case NetMsg::Contraption: return "contraption"; // (#3839)
        case NetMsg::LeyGrid: return "ley grid"; // (#6727)
        case NetMsg::InvLayout: return "inv layout"; // (#6929)
        case NetMsg::TomeUnlock: return "tome unlock"; case NetMsg::TomePages: return "tome pages"; // (#2592)
        case NetMsg::ResearchSpend: return "research spend"; // (#5327)
        case NetMsg::FocusEdit: return "focus edit"; case NetMsg::FocusSlot: return "focus slot"; // (#2595)
        case NetMsg::MagicState: return "magic state"; case NetMsg::Fire: return "fire";
        case NetMsg::CastRequest: return "cast request"; case NetMsg::CastResult: return "cast result"; case NetMsg::SpellFx: return "spell fx"; // (#2597)
        case NetMsg::SkillSlot: return "skill slot"; // (#3377)
        case NetMsg::GearBench: return "gear bench"; // (#3353)
        case NetMsg::TrapFx: return "trap fx"; // (#3945)
        case NetMsg::ArmourOp: return "armour op"; // (#3345)
        case NetMsg::ArmourWorn: return "armour worn"; // (#3345)
        case NetMsg::CaveGasBlast: return "cave gas blast"; // (#3907)
        case NetMsg::ChargeFx: return "charge fx"; // (#4235)
        case NetMsg::TradeRequest: return "trade request";
        case NetMsg::TradeResult: return "trade result"; // (#4032)
        case NetMsg::FluidStamp: return "fluid stamp"; case NetMsg::FluidMismatch: return "fluid mismatch"; case NetMsg::FluidResyncWant: return "fluid resync want"; case NetMsg::FluidState: return "fluid state"; case NetMsg::FluidAction: return "fluid action"; // (#333)
        case NetMsg::TreePlants: return "tree plants"; // (#4325)
        case NetMsg::FlareThrow: return "flare throw"; // (#2079)
        case NetMsg::HitResult: return "hit result"; // (#3391)
        case NetMsg::VoiceChat: return "voice chat"; // (#3134)
        case NetMsg::BarterRequest: return "barter request"; // (#3781)
        case NetMsg::BarterResult: return "barter result";
        case NetMsg::Wallet: return "wallet"; // (#5643)
        case NetMsg::CaravanState: return "caravan state"; // (#3781)
        case NetMsg::ForgeAction: return "forge action"; case NetMsg::ForgeState: return "forge state"; // (#1613)
        case NetMsg::RockTugState: return "rock tug state"; // (#1279)
        case NetMsg::Study: return "study"; // (#5327)
        case NetMsg::RitualRequest: return "ritual request"; case NetMsg::RitualResult: return "ritual result"; // (#5443)
        case NetMsg::GlyphCast: return "glyph cast"; // (#5443)
        case NetMsg::SettlerState: return "settler state"; // (#5576)
        case NetMsg::Recruit: return "recruit"; case NetMsg::RecruitResult: return "recruit result";
        case NetMsg::RiftRequest: return "rift request"; case NetMsg::RiftResult: return "rift result"; case NetMsg::RiftState: return "rift state"; // (#3859)
        case NetMsg::SpellLibraryEdit: return "spell library edit"; case NetMsg::SpellLibrary: return "spell library"; // (#2920)
        default: return "?";
    }
}
const char* NetRejectText(NetReject r) {
    switch (r) {
        case NetReject::Protocol: return "a different game version (network protocol)";
        case NetReject::Build: return "a different game build";
        case NetReject::Password: return "wrong password";
        case NetReject::Full: return "the server is full";
        case NetReject::Banned: return "banned from this server";
        case NetReject::NameTaken: return "that name is taken"; // (#346: playing now, or another player's on this server; the detail says which)
        case NetReject::Malformed: return "a garbled join request";
        case NetReject::Starting: return "server is starting";
    }
    return "?";
}
const char* NetByeText(NetBye r) {
    switch (r) {
        case NetBye::Quit: return "left"; case NetBye::ServerClosed: return "the server closed";
        case NetBye::TimedOut: return "timed out"; case NetBye::Kicked: return "kicked";
    }
    return "?";
}

// ---- Writer / reader ----

void NetWriter::f32(float v) { uint32_t b; memcpy(&b, &v, 4); u32(b); }
void NetWriter::f64(double v) { uint64_t b; memcpy(&b, &v, 8); u64(b); }
void NetWriter::pos(const DVec3& p) { vari(llround(p.x * 1000.0)); vari(llround(p.y * 1000.0)); vari(llround(p.z * 1000.0)); }
static int16_t Q16(float v) { return (int16_t)lroundf(std::fmax(-1.0f, std::fmin(1.0f, v)) * 32767.0f); }
void NetWriter::unit(float x, float y, float z) { u16((uint16_t)Q16(x)); u16((uint16_t)Q16(y)); u16((uint16_t)Q16(z)); }
void NetWriter::angle(float a) {
    const float turn = 2.0f * 3.14159265358979f;
    float t = std::fmod(a, turn); if (t < 0.0f) t += turn;
    u16((uint16_t)((uint32_t)lroundf(t / turn * 65536.0f) & 0xFFFF));
}
void NetWriter::speed(float v) { vari(lroundf(v * 100.0f)); }

uint64_t NetReader::varu() {
    uint64_t v = 0;
    for (int shift = 0; shift < 64; shift += 7) {
        const uint8_t b = u8();
        if (!ok) return 0;
        v |= (uint64_t)(b & 0x7F) << shift;
        if (!(b & 0x80)) return v;
    }
    ok = false; // more than 10 bytes: not a varint
    return 0;
}
float NetReader::f32() { const uint32_t b = u32(); float v; memcpy(&v, &b, 4); return ok && std::isfinite(v) ? v : (ok = false, 0.0f); }
double NetReader::f64() { const uint64_t b = u64(); double v; memcpy(&v, &b, 8); return ok && std::isfinite(v) ? v : (ok = false, 0.0); }
std::string NetReader::str(size_t maxLen) {
    const uint64_t n = varu();
    if (!ok || n > maxLen || !need((size_t)n)) { ok = false; return {}; }
    std::string s((const char*)p, (size_t)n);
    p += n;
    return s;
}
DVec3 NetReader::pos() { const int64_t x = vari(), y = vari(), z = vari(); return ok ? DVec3{ x / 1000.0, y / 1000.0, z / 1000.0 } : DVec3{}; }
void NetReader::unit(float& x, float& y, float& z) {
    x = (int16_t)u16() / 32767.0f; y = (int16_t)u16() / 32767.0f; z = (int16_t)u16() / 32767.0f;
    if (!ok) x = y = z = 0.0f;
}
float NetReader::angle() { return u16() / 65536.0f * 2.0f * 3.14159265358979f; }
float NetReader::speed() { return vari() / 100.0f; }

// ---- Messages ----

static void Id(NetWriter& w, NetMsg m) { w.u8((uint8_t)m); }
// After the fields: the message must end exactly there (trailing bytes mean a layout mismatch).
static bool Done(NetReader& r) { if (!r.atEnd()) r.ok = false; return r.ok; }

void NetWrite(NetWriter& w, const MsgHello& m) { Id(w, NetMsg::Hello); w.u32(m.protocol); w.str(m.build); w.str(m.name); w.str(m.password); w.str(m.uuid); }
bool NetRead(NetReader& r, MsgHello& m) {
    m.protocol = r.u32();
    // An older or newer protocol: read nothing more (its layout may differ), the server answers Reject::Protocol.
    if (r.ok && m.protocol != kNetProtocol) return true;
    m.build = r.str(64); m.name = r.str(32); m.password = r.str(64); m.uuid = r.str(40);
    return Done(r) && !m.name.empty();
}

void NetWrite(NetWriter& w, const MsgWelcome& m) {
    Id(w, NetMsg::Welcome);
    w.u32(m.protocol); w.u32(m.session); w.boolean(m.reconnected); w.u32(m.seed);
    w.varu(m.bodies.size()); for (const std::string& b : m.bodies) w.str(b);
    w.u64(m.fingerprint); w.u32(m.serverTick); w.f64(m.worldTime); w.str(m.worldgen); w.boolean(m.sandbox); w.str(m.motd.substr(0, 200));
    w.u8(m.settings.difficulty); w.boolean(m.settings.pvp); w.boolean(m.settings.claims); w.u8(m.settings.maxPlayers);
    w.u64(m.bakeHash); w.varu(m.bakeBytes);
}
bool NetRead(NetReader& r, MsgWelcome& m) {
    m.protocol = r.u32(); m.session = r.u32(); m.reconnected = r.boolean(); m.seed = r.u32();
    const uint64_t n = r.varu();
    if (n > 256) r.ok = false;
    m.bodies.clear();
    for (uint64_t i = 0; i < n && r.ok; ++i) m.bodies.push_back(r.str(1024));
    m.fingerprint = r.u64(); m.serverTick = r.u32(); m.worldTime = r.f64(); m.worldgen = r.str(4096); m.sandbox = r.boolean(); m.motd = r.str(200);
    m.settings.difficulty = r.u8(); m.settings.pvp = r.boolean(); m.settings.claims = r.boolean(); m.settings.maxPlayers = r.u8();
    if (m.settings.difficulty > 3) r.ok = false; // (#3278) 3 = easy, appended after hard; a host sends 0..3
    m.bakeHash = r.u64(); m.bakeBytes = r.varu();
    if (m.bakeBytes > kBakeMaxBytes) r.ok = false;
    return Done(r);
}

void NetWrite(NetWriter& w, const MsgReject& m) { Id(w, NetMsg::Reject); w.u8((uint8_t)m.reason); w.str(m.detail); }
bool NetRead(NetReader& r, MsgReject& m) {
    const uint8_t v = r.u8();
    if (v < (uint8_t)NetReject::Protocol || v > (uint8_t)NetReject::Starting) r.ok = false;
    m.reason = (NetReject)v; m.detail = r.str(256);
    return Done(r);
}

void NetWrite(NetWriter& w, const MsgBye& m) { Id(w, NetMsg::Bye); w.u8((uint8_t)m.reason); }
bool NetRead(NetReader& r, MsgBye& m) {
    const uint8_t v = r.u8();
    if (v < (uint8_t)NetBye::Quit || v > (uint8_t)NetBye::Kicked) r.ok = false;
    m.reason = (NetBye)v;
    return Done(r);
}

void NetWrite(NetWriter& w, const MsgPing& m) { Id(w, NetMsg::Ping); w.u32(m.seq); w.f64(m.clientTime); }
bool NetRead(NetReader& r, MsgPing& m) { m.seq = r.u32(); m.clientTime = r.f64(); return Done(r); }
void NetWrite(NetWriter& w, const MsgPong& m) { Id(w, NetMsg::Pong); w.u32(m.seq); w.f64(m.clientTime); w.u32(m.serverTick); w.f64(m.worldTime); }
bool NetRead(NetReader& r, MsgPong& m) { m.seq = r.u32(); m.clientTime = r.f64(); m.serverTick = r.u32(); m.worldTime = r.f64(); return Done(r); }

void NetWrite(NetWriter& w, const MsgInputs& m) { // newest tick, then the steps newest first (ticks implicit)
    Id(w, NetMsg::Input);
    const size_t n = std::min<size_t>(m.steps.size(), 8);
    w.u32(n ? m.steps[0].tick : 0); w.u8((uint8_t)n);
    for (size_t i = 0; i < n; ++i) {
        const MsgInput& s = m.steps[i]; w.varu(s.held); w.varu(s.pressed); w.unit(s.fx, s.fy, s.fz);
        w.boolean(s.fly); // (#1922)
        w.boolean(s.aboard); // (#3701)
        if (s.fly || s.aboard) { w.varu(s.flyBody); w.pos(s.flyLocal); w.speed(s.fvx); w.speed(s.fvy); w.speed(s.fvz); }
    }
    w.u8(m.action); w.u8((uint8_t)std::clamp((int)std::lround(m.actionPhase * 255.0f), 0, 255));
    w.u32(m.ackSnap); w.u32(m.ackMask); // (#769)
}
bool NetRead(NetReader& r, MsgInputs& m) {
    const uint32_t newest = r.u32();
    const uint8_t n = r.u8();
    if (n == 0 || n > 8 || n > newest) r.ok = false;
    m.steps.clear();
    for (uint32_t i = 0; i < n && r.ok; ++i) {
        MsgInput s; s.tick = newest - i;
        s.held = r.varu(); s.pressed = r.varu(); r.unit(s.fx, s.fy, s.fz);
        s.fly = r.boolean(); // (#1922)
        s.aboard = r.boolean(); // (#3701)
        if (s.fly || s.aboard) { s.flyBody = r.varu(); s.flyLocal = r.pos(); s.fvx = r.speed(); s.fvy = r.speed(); s.fvz = r.speed(); }
        m.steps.push_back(s);
    }
    m.action = r.u8(); m.actionPhase = r.u8() / 255.0f;
    m.ackSnap = r.u32(); m.ackMask = r.u32(); // (#769)
    if (m.action > 3) r.ok = false;
    return Done(r);
}

void NetWrite(NetWriter& w, const MsgPlayerState& m) {
    Id(w, NetMsg::PlayerState);
    w.varu(m.session); w.u32(m.tick); w.u32(m.ackInput); w.varu(m.body); w.pos(m.local);
    w.speed(m.vx); w.speed(m.vy); w.speed(m.vz); w.angle(m.yaw); w.u16((uint16_t)Q16(m.pitch / 1.6f)); w.u8(m.flags);
    auto ms = [&](float s) { w.u8((uint8_t)std::clamp((int)std::lround(s * 1000.0f), 0, 255)); };
    ms(m.jumpBuffer); ms(m.coyote); ms(m.jumpLock);
    w.u8((uint8_t)std::clamp((int)std::lround(m.jetpackFuel * 255.0f), 0, 255));
    w.u8(m.action); w.u8((uint8_t)std::clamp((int)std::lround(m.actionPhase * 255.0f), 0, 255));
}
bool NetRead(NetReader& r, MsgPlayerState& m) {
    m.session = (uint32_t)r.varu(); m.tick = r.u32(); m.ackInput = r.u32(); m.body = r.varu(); m.local = r.pos();
    m.vx = r.speed(); m.vy = r.speed(); m.vz = r.speed(); m.yaw = r.angle(); m.pitch = (int16_t)r.u16() / 32767.0f * 1.6f; m.flags = r.u8();
    m.jumpBuffer = r.u8() / 1000.0f; m.coyote = r.u8() / 1000.0f; m.jumpLock = r.u8() / 1000.0f; m.jetpackFuel = r.u8() / 255.0f;
    m.action = r.u8(); m.actionPhase = r.u8() / 255.0f;
    if (m.action > 3) r.ok = false;
    return Done(r);
}

// ---- #769 player snapshots ----
bool PlayerStateQ::operator==(const PlayerStateQ& o) const {
    return session == o.session && ackInput == o.ackInput && body == o.body && p[0] == o.p[0] && p[1] == o.p[1] && p[2] == o.p[2] &&
           v[0] == o.v[0] && v[1] == o.v[1] && v[2] == o.v[2] && yaw == o.yaw && pitch == o.pitch && flags == o.flags && jumpBuffer == o.jumpBuffer &&
           coyote == o.coyote && jumpLock == o.jumpLock && fuel == o.fuel && action == o.action && phase == o.phase;
}
// Through the PlayerState message itself: the quantised values are exactly what it carries, and back exactly what it reads.
PlayerStateQ NetQuantize(const MsgPlayerState& m) {
    NetWriter w; NetWrite(w, m);
    NetReader r(w.bytes); r.u8(); // (the id)
    PlayerStateQ q;
    q.session = (uint32_t)r.varu(); r.u32(); q.ackInput = r.u32(); q.body = r.varu();
    for (int64_t& x : q.p) x = r.vari();
    for (int64_t& x : q.v) x = r.vari();
    q.yaw = r.u16(); q.pitch = r.u16(); q.flags = r.u8();
    q.jumpBuffer = r.u8(); q.coyote = r.u8(); q.jumpLock = r.u8(); q.fuel = r.u8(); q.action = r.u8(); q.phase = r.u8();
    return q;
}
MsgPlayerState NetDequantize(const PlayerStateQ& q, uint32_t tick) {
    NetWriter w; Id(w, NetMsg::PlayerState);
    w.varu(q.session); w.u32(tick); w.u32(q.ackInput); w.varu(q.body);
    for (int64_t x : q.p) w.vari(x);
    for (int64_t x : q.v) w.vari(x);
    w.u16(q.yaw); w.u16(q.pitch); w.u8(q.flags);
    w.u8(q.jumpBuffer); w.u8(q.coyote); w.u8(q.jumpLock); w.u8(q.fuel); w.u8(q.action); w.u8(q.phase);
    NetReader r(w.bytes); r.u8();
    MsgPlayerState m; NetRead(r, m);
    return m;
}
// Entry: session, the base's age in snapshots (0 = full), a mask of the fields present, then those fields - against the base:
// differences for the numbers that move (input tick, position, velocity), new values for the rest.
namespace {
enum : uint16_t { kQAck = 1, kQBody = 2, kQPos = 4, kQVel = 8, kQYaw = 16, kQPitch = 32, kQFlags = 64, kQTimers = 128, kQFuel = 256, kQHands = 512, kQAll = 1023 };
}
void NetWrite(NetWriter& w, const MsgPlayerSnapshot& m) {
    Id(w, NetMsg::PlayerSnapshot);
    w.u32(m.seq); w.u32(m.tick); w.varu(m.entries.size());
    for (const MsgPlayerSnapshot::Entry& e : m.entries) {
        const PlayerStateQ& s = e.s; const PlayerStateQ b = e.baseSeq ? e.base : PlayerStateQ{};
        uint16_t mask = kQAll;
        if (e.baseSeq) {
            mask = 0;
            if (s.ackInput != b.ackInput) mask |= kQAck;
            if (s.body != b.body) mask |= kQBody;
            if (s.p[0] != b.p[0] || s.p[1] != b.p[1] || s.p[2] != b.p[2]) mask |= kQPos;
            if (s.v[0] != b.v[0] || s.v[1] != b.v[1] || s.v[2] != b.v[2]) mask |= kQVel;
            if (s.yaw != b.yaw) mask |= kQYaw;
            if (s.pitch != b.pitch) mask |= kQPitch;
            if (s.flags != b.flags) mask |= kQFlags;
            if (s.jumpBuffer != b.jumpBuffer || s.coyote != b.coyote || s.jumpLock != b.jumpLock) mask |= kQTimers;
            if (s.fuel != b.fuel) mask |= kQFuel;
            if (s.action != b.action || s.phase != b.phase) mask |= kQHands;
        }
        w.varu(s.session); w.varu(e.baseSeq ? m.seq - e.baseSeq : 0); w.varu(mask);
        if (mask & kQAck) w.vari((int64_t)s.ackInput - (int64_t)b.ackInput);
        if (mask & kQBody) w.varu(s.body);
        if (mask & kQPos) for (int i = 0; i < 3; ++i) w.vari(s.p[i] - b.p[i]);
        if (mask & kQVel) for (int i = 0; i < 3; ++i) w.vari(s.v[i] - b.v[i]);
        if (mask & kQYaw) w.u16(s.yaw);
        if (mask & kQPitch) w.u16(s.pitch);
        if (mask & kQFlags) w.u8(s.flags);
        if (mask & kQTimers) { w.u8(s.jumpBuffer); w.u8(s.coyote); w.u8(s.jumpLock); }
        if (mask & kQFuel) w.u8(s.fuel);
        if (mask & kQHands) { w.u8(s.action); w.u8(s.phase); }
    }
}
bool NetRead(NetReader& r, MsgPlayerSnapshot& m, const std::function<bool(uint32_t, uint32_t, PlayerStateQ&)>& lookup) {
    m.seq = r.u32(); m.tick = r.u32();
    const uint64_t n = r.varu();
    if (n > 256) r.ok = false;
    m.entries.clear();
    for (uint64_t i = 0; i < n && r.ok; ++i) {
        MsgPlayerSnapshot::Entry e;
        const uint32_t session = (uint32_t)r.varu();
        const uint64_t age = r.varu();
        const uint64_t mask = r.varu();
        if (mask > kQAll || age > m.seq || (age == 0 && mask != kQAll)) { r.ok = false; break; }
        PlayerStateQ b;
        if (age) { e.baseSeq = m.seq - (uint32_t)age; if (lookup && !lookup(session, e.baseSeq, b)) { r.ok = false; break; } e.base = b; }
        PlayerStateQ s = b; s.session = session;
        if (mask & kQAck) s.ackInput = (uint32_t)((int64_t)b.ackInput + r.vari());
        if (mask & kQBody) s.body = r.varu();
        if (mask & kQPos) for (int k = 0; k < 3; ++k) s.p[k] = b.p[k] + r.vari();
        if (mask & kQVel) for (int k = 0; k < 3; ++k) s.v[k] = b.v[k] + r.vari();
        if (mask & kQYaw) s.yaw = r.u16();
        if (mask & kQPitch) s.pitch = r.u16();
        if (mask & kQFlags) s.flags = r.u8();
        if (mask & kQTimers) { s.jumpBuffer = r.u8(); s.coyote = r.u8(); s.jumpLock = r.u8(); }
        if (mask & kQFuel) s.fuel = r.u8();
        if (mask & kQHands) { s.action = r.u8(); s.phase = r.u8(); if (s.action > 3) r.ok = false; }
        e.s = s;
        m.entries.push_back(e);
    }
    return Done(r);
}

void NetWrite(NetWriter& w, const MsgTerrainEdit& m) {
    Id(w, NetMsg::TerrainEdit);
    w.varu(m.body); w.pos(m.center); w.f32(m.radius); w.u8(m.flags); w.u8((uint8_t)m.paint); w.u8(m.maxTier);
    if (m.flags & 4) { w.f32(m.hx); w.f32(m.hy); w.f32(m.hz); w.unit(m.ax[0], m.ax[1], m.ax[2]); w.unit(m.ay[0], m.ay[1], m.ay[2]); }
    w.f32(m.strength); w.varu(m.session); w.u32(m.seq); w.u32(m.fluidTick);
}
bool NetRead(NetReader& r, MsgTerrainEdit& m) {
    m.body = r.varu(); m.center = r.pos(); m.radius = r.f32(); m.flags = r.u8(); m.paint = (int8_t)r.u8(); m.maxTier = r.u8();
    if (m.flags & 4) { m.hx = r.f32(); m.hy = r.f32(); m.hz = r.f32(); r.unit(m.ax[0], m.ax[1], m.ax[2]); r.unit(m.ay[0], m.ay[1], m.ay[2]); }
    m.strength = r.f32();
    const uint64_t s = r.varu();
    m.session = (uint32_t)s; m.seq = r.u32();
    m.fluidTick = r.u32();
    if (m.radius < 0.0f || m.radius > 64.0f || (m.flags & ~0x3F) /* 32: an unfill (#2789, #3010) */ || !(std::fabs(m.strength) <= 4.0f) || s > 0xFFFFFFFFull || m.maxTier > 4) r.ok = false; // a dig is metres, not a planet
    return Done(r);
}

const char* NetEditRefusalText(NetEditRefusal r) {
    switch (r) {
        case NetEditRefusal::Reach: return "out of reach"; case NetEditRefusal::Rate: return "too fast";
        case NetEditRefusal::Tool: return "the tool in hand can't dig that"; case NetEditRefusal::Cost: return "not enough to place";
        case NetEditRefusal::Body: return "no such body"; case NetEditRefusal::Mantle: return "the mantle can't be dug";
        case NetEditRefusal::Claim: return "another team has claimed this land";
        case NetEditRefusal::Shape: return "not a stroke the tool makes";
        default: return "?";
    }
}
void NetWrite(NetWriter& w, const MsgEditRequest& m) {
    Id(w, NetMsg::EditRequest);
    w.u32(m.seq); w.u8((uint8_t)m.kind); w.varu(m.body); w.pos(m.hit); w.pos(m.center); w.f32(m.radius); w.str(m.item.substr(0, 48));
}
bool NetRead(NetReader& r, MsgEditRequest& m) {
    m.seq = r.u32();
    const uint8_t k = r.u8();
    if (k >= (uint8_t)NetEditKind::Count) r.ok = false;
    m.kind = (NetEditKind)k; m.body = r.varu(); m.hit = r.pos(); m.center = r.pos(); m.radius = r.f32(); m.item = r.str(48);
    if (!(m.radius > 0.0f && m.radius <= 16.0f)) r.ok = false;
    return Done(r);
}
void NetWrite(NetWriter& w, const MsgEditRefused& m) { Id(w, NetMsg::EditRefused); w.u32(m.seq); w.u8((uint8_t)m.why); }
bool NetRead(NetReader& r, MsgEditRefused& m) {
    m.seq = r.u32();
    const uint8_t why = r.u8();
    if (why >= (uint8_t)NetEditRefusal::Count) r.ok = false;
    m.why = (NetEditRefusal)why;
    return Done(r);
}
void NetWrite(NetWriter& w, const MsgInventoryDelta& m) { Id(w, NetMsg::InventoryDelta); w.str(m.item.substr(0, 48)); w.f64(m.amount); w.str(m.data.substr(0, 255)); w.str(m.newData.substr(0, 255)); w.vari(m.fresh); } // (#1446) data, (#3906) fresh
std::string ChatCut(const std::string& s) { // (#3105) cap at 256 bytes, backing off over UTF-8 continuation bytes so a character is never split
    size_t n = std::min(s.size(), size_t(256));
    while (n > 0 && n < s.size() && (uint8_t)s[n] >= 0x80 && (uint8_t)s[n] < 0xC0) --n;
    return s.substr(0, n);
}
void NetWrite(NetWriter& w, const MsgChat& m) { Id(w, NetMsg::Chat); w.u32(m.from); w.str(ChatCut(m.text)); }
bool NetRead(NetReader& r, MsgChat& m) { m.from = r.u32(); m.text = r.str(256); return Done(r); }
void NetWrite(NetWriter& w, const MsgVoiceChat& m) { // (#3134)
    Id(w, NetMsg::VoiceChat); w.u32(m.from); w.u32(m.seq); w.u8(m.talk); w.blob(m.opus.data(), m.opus.size());
}
bool NetRead(NetReader& r, MsgVoiceChat& m) {
    m.from = r.u32(); m.seq = r.u32(); m.talk = r.u8(); m.opus = r.blob(kNetVoiceOpusMax);
    if (m.talk > kNetVoiceEnd || m.opus.empty()) r.ok = false;
    return Done(r);
}

// ---- Join sync (#776) ----
void NetWrite(NetWriter& w, const MsgSyncIndex& m) {
    Id(w, NetMsg::SyncIndex);
    w.u32(m.snapshot); w.u16(m.page); w.u16(m.pages); w.varu(m.total);
    const size_t n = std::min(m.entries.size(), kSyncIndexPage);
    w.varu(n);
    for (size_t i = 0; i < n; ++i) { const NetSyncEntry& e = m.entries[i]; w.u8((uint8_t)e.kind); w.varu(e.body); w.u64(e.key); w.u64(e.hash); w.varu(e.size); }
}
bool NetRead(NetReader& r, MsgSyncIndex& m) {
    m.snapshot = r.u32(); m.page = r.u16(); m.pages = r.u16();
    const uint64_t total = r.varu(), n = r.varu();
    if (total > kSyncMaxEntries || n > kSyncIndexPage || m.pages == 0 || m.page >= m.pages) r.ok = false;
    m.total = (uint32_t)total;
    m.entries.clear();
    for (uint64_t i = 0; i < n && r.ok; ++i) {
        NetSyncEntry e;
        const uint8_t kind = r.u8();
        if (kind >= (uint8_t)NetSyncKind::Count) r.ok = false;
        e.kind = (NetSyncKind)kind; e.body = r.varu(); e.key = r.u64(); e.hash = r.u64();
        const uint64_t size = r.varu();
        if (size > (64u << 20)) r.ok = false; // a region or a plot set: megabytes at most
        e.size = (uint32_t)size;
        m.entries.push_back(e);
    }
    return Done(r);
}
void NetWrite(NetWriter& w, const MsgSyncWant& m) { Id(w, NetMsg::SyncWant); w.u32(m.snapshot); w.varu(m.total); w.blob(m.bits.data(), m.bits.size()); }
bool NetRead(NetReader& r, MsgSyncWant& m) {
    m.snapshot = r.u32();
    const uint64_t total = r.varu();
    if (total > kSyncMaxEntries) r.ok = false;
    m.total = (uint32_t)total;
    m.bits = r.blob(kSyncMaxEntries / 8);
    if (m.bits.size() != (size_t)((m.total + 7) / 8)) r.ok = false;
    return Done(r);
}
void NetWrite(NetWriter& w, const MsgSyncData& m) {
    Id(w, NetMsg::SyncData);
    w.u32(m.snapshot); w.varu(m.entry); w.varu(m.offset); w.varu(m.size); w.blob(m.bytes.data(), m.bytes.size());
}
bool NetRead(NetReader& r, MsgSyncData& m) {
    m.snapshot = r.u32();
    const uint64_t entry = r.varu(), offset = r.varu(), size = r.varu();
    if (entry >= kSyncMaxEntries || size > (64u << 20) || offset > size) r.ok = false;
    m.entry = (uint32_t)entry; m.offset = (uint32_t)offset; m.size = (uint32_t)size;
    m.bytes = r.blob(kSyncPiece);
    if ((uint64_t)m.offset + m.bytes.size() > m.size) r.ok = false;
    return Done(r);
}
void NetWrite(NetWriter& w, const MsgResync&) { Id(w, NetMsg::Resync); }
bool NetRead(NetReader& r, MsgResync&) { return Done(r); }
void NetWrite(NetWriter& w, const MsgLeyGrid& m) { Id(w, NetMsg::LeyGrid); w.u64(m.body); w.u32(m.permille); w.u32(m.anchorCount); }
bool NetRead(NetReader& r, MsgLeyGrid& m) {
    m.body = r.u64(); m.permille = r.u32(); m.anchorCount = r.u32();
    if (m.permille > 1000) r.ok = false; // permille is a fraction of a whole: 0-1000
    return Done(r);
}
void NetWrite(NetWriter& w, const MsgContraption& m) { // (#3839)
    Id(w, NetMsg::Contraption); w.u8(m.landed); w.varu(m.body); w.u32(m.plot); w.u32(m.anchor); w.u8(m.axis); w.u8(m.forward); w.u8(m.state);
    w.u32(m.progress); w.u32(m.from); w.vari(m.rate); w.varu(m.vehicle);
    w.varu(m.parts.size());
    for (uint32_t i : m.parts) w.varu(i);
    w.blob(m.blob.data(), m.blob.size());
}
bool NetRead(NetReader& r, MsgContraption& m) {
    m.landed = r.u8(); m.body = r.varu(); m.plot = r.u32(); m.anchor = r.u32(); m.axis = r.u8(); m.forward = r.u8(); m.state = r.u8();
    m.progress = r.u32(); m.from = r.u32();
    const int64_t rate = r.vari();
    m.vehicle = r.varu();
    const uint64_t n = r.varu();
    if (n > kNetContraptionPartsMax) r.ok = false;
    m.parts.clear();
    for (uint64_t i = 0; r.ok && i < n; ++i) {
        const uint64_t part = r.varu();
        if (part > 1000000 || (!m.parts.empty() && part <= m.parts.back())) r.ok = false;
        m.parts.push_back((uint32_t)part);
    }
    m.blob = r.blob(kNetContraptionBlobMax);
    if (rate < -kNetContraptionRateMax || rate > kNetContraptionRateMax) r.ok = false;
    m.rate = (int32_t)rate;
    if (m.landed > 1 || m.anchor > 1000000 || m.axis > 2 || m.forward > 1 || m.state < 1 || m.state > 4 || m.from > kNetContraptionStrokeMax) r.ok = false;
    if (m.state == 4 ? (int32_t)m.progress < -kNetContraptionReachMax || (int32_t)m.progress > kNetContraptionReachMax
        : m.state == 3 ? m.progress >= kNetContraptionTurnMax : m.progress > kNetContraptionStrokeMax) r.ok = false;
    if (m.blob.empty() != m.parts.empty()) r.ok = false;
    return Done(r);
}
void NetWrite(NetWriter& w, const MsgSyncDone& m) { Id(w, NetMsg::SyncDone); w.u32(m.snapshot); w.varu(m.entries); w.varu(m.bytes); }
bool NetRead(NetReader& r, MsgSyncDone& m) {
    m.snapshot = r.u32();
    const uint64_t e = r.varu();
    if (e > kSyncMaxEntries) r.ok = false;
    m.entries = (uint32_t)e; m.bytes = r.varu();
    return Done(r);
}
void NetWrite(NetWriter& w, const MsgBakeWant& m) { Id(w, NetMsg::BakeWant); w.u64(m.hash); }
bool NetRead(NetReader& r, MsgBakeWant& m) { m.hash = r.u64(); return Done(r); }
void NetWrite(NetWriter& w, const MsgBakeData& m) {
    Id(w, NetMsg::BakeData);
    w.u64(m.hash); w.varu(m.offset); w.varu(m.total); w.blob(m.bytes.data(), m.bytes.size());
}
bool NetRead(NetReader& r, MsgBakeData& m) {
    m.hash = r.u64(); m.offset = r.varu(); m.total = r.varu();
    if (m.total > kBakeMaxBytes || m.offset > m.total) r.ok = false;
    m.bytes = r.blob(kBakePiece);
    if (m.offset + m.bytes.size() > m.total) r.ok = false;
    return Done(r);
}
bool NetRead(NetReader& r, MsgInventoryDelta& m) {
    m.item = r.str(48); m.amount = r.f64(); m.data = r.str(255); m.newData = r.str(255);
    m.fresh = r.vari(); // (#3906)
    if (m.fresh < -1) r.ok = false;
    if (m.item.empty() || !(std::fabs(m.amount) < 1e6)) r.ok = false;
    if (!ItemData::Valid(m.data) || !ItemData::Valid(m.newData)) r.ok = false; // (#1446)
    if (!m.data.empty() && m.amount != 1.0 && m.amount != -1.0 && !(m.amount == 0.0 && !m.newData.empty())) r.ok = false;
    return Done(r);
}

// ---- Building (#330) ----
const char* NetPartRefusalText(NetPartRefusal r) {
    switch (r) {
        case NetPartRefusal::Reach: return "out of reach"; case NetPartRefusal::Cost: return "not enough to build it";
        case NetPartRefusal::Blocked: return "something is in the way"; case NetPartRefusal::NoPlot: return "no such plot";
        case NetPartRefusal::NoPart: return "no such part"; case NetPartRefusal::Body: return "no such body";
        case NetPartRefusal::Claim: return "another team has claimed this land";
        case NetPartRefusal::Kind: return "not a part players build"; case NetPartRefusal::Rate: return "too fast";
        default: return "?";
    }
}
static void WritePart(NetWriter& w, const NetPart& p) { w.u8(p.type); w.vari(p.x); w.vari(p.y); w.vari(p.z); w.u8(p.orient); w.u8(p.material); }
static void ReadPart(NetReader& r, NetPart& p) {
    p.type = r.u8();
    const int64_t x = r.vari(), y = r.vari(), z = r.vari();
    if (std::llabs(x) > 1000000 || std::llabs(y) > 1000000 || std::llabs(z) > 1000000) r.ok = false; // cells: half a metre each
    p.x = (int32_t)x; p.y = (int32_t)y; p.z = (int32_t)z;
    p.orient = r.u8(); p.material = r.u8();
    if (p.orient >= 24) r.ok = false;
}
// (#2054) A belt run: its id; BeltAdd also its material and corners.
static bool IsBeltOp(NetPartOp op) { return op == NetPartOp::BeltAdd || op == NetPartOp::BeltRemove || op == NetPartOp::TubeFilter; }
static void WriteBelt(NetWriter& w, NetPartOp op, const NetBelt& b) {
    w.varu(b.id);
    if (op == NetPartOp::TubeFilter) { // (#1695)
        const size_t n = std::min(b.filter.size(), kNetTubeFilterMax);
        w.varu(n);
        for (size_t i = 0; i < n; ++i) w.str(b.filter[i]);
    }
    if (op != NetPartOp::BeltAdd) return;
    w.str(b.material);
    const size_t n = std::min(b.points.size() / 3, kNetBeltPointsMax);
    w.varu(n);
    for (size_t i = 0; i < n * 3; ++i) w.vari(b.points[i]);
}
static void ReadBelt(NetReader& r, NetPartOp op, NetBelt& b) {
    const uint64_t id = r.varu();
    if (id > 0xFFFFFFFFull) r.ok = false;
    b.id = (uint32_t)id;
    if (op == NetPartOp::TubeFilter) { // (#1695)
        const uint64_t n = r.varu();
        if (n > kNetTubeFilterMax) { r.ok = false; return; }
        b.filter.resize((size_t)n);
        for (std::string& s : b.filter) s = r.str(48);
    }
    if (op != NetPartOp::BeltAdd) return;
    b.material = r.str(32);
    const uint64_t n = r.varu();
    if (n < 2 || n > kNetBeltPointsMax) { r.ok = false; return; }
    b.points.resize((size_t)n * 3);
    for (int32_t& v : b.points) {
        const int64_t s = r.vari();
        if (std::llabs(s) > 8000000) r.ok = false; // slots: 1/8 of ReadPart's cell bound
        v = (int32_t)s;
    }
}
// (#3405) Micro: bits of 1/16 cell. A Stamp (mode 2) is a request only - the host expands the name into boxes itself, so a
// PlotEdit always carries the boxes. request: false reads a PlotEdit.
static void WriteMicro(NetWriter& w, const NetMicro& u) {
    w.u8(u.mode); w.u8(u.material); w.u8(u.orient); w.vari(u.x); w.vari(u.y); w.vari(u.z);
    if (u.mode == 2) { w.str(u.stamp); return; }
    const size_t n = std::min(u.boxes.size(), kNetMicroBoxesMax); // a request never asks for more than one message carries
    w.varu(n);
    for (size_t i = 0; i < n; ++i) { const NetMicroBox& b = u.boxes[i]; w.u8(b.ox); w.u8(b.oy); w.u8(b.oz); w.u8(b.sx); w.u8(b.sy); w.u8(b.sz); }
}
static void ReadMicro(NetReader& r, NetMicro& u, bool request) {
    u = NetMicro{};
    u.mode = r.u8(); u.material = r.u8(); u.orient = r.u8();
    const int64_t x = r.vari(), y = r.vari(), z = r.vari();
    if (u.mode > 2) r.ok = false;
    if (u.mode == 2 && !request) r.ok = false; // a stamp is the client's ask, never the host's edit
    if ((u.orient & 0x7F) >= 24) r.ok = false; // bit 7 is the mirror, not an orientation
    if (std::llabs(x) > 16000000 || std::llabs(y) > 16000000 || std::llabs(z) > 16000000) r.ok = false; // plot bits: 1000000 cells * 16
    u.x = (int32_t)x; u.y = (int32_t)y; u.z = (int32_t)z;
    if (u.mode == 2) {
        u.stamp = r.str(32);
        if (u.stamp.empty() || u.stamp.size() > 32) r.ok = false;
        return;
    }
    const uint64_t n = r.varu();
    if (n == 0 || n > kNetMicroBoxesMax) { r.ok = false; return; }
    u.boxes.resize((size_t)n);
    for (NetMicroBox& b : u.boxes) {
        b.ox = r.u8(); b.oy = r.u8(); b.oz = r.u8(); b.sx = r.u8(); b.sy = r.u8(); b.sz = r.u8();
        if (b.sx == 0 || b.sy == 0 || b.sz == 0 || b.sx > 64 || b.sy > 64 || b.sz > 64) r.ok = false; // a box is 1..64 bits
    }
}
static void ReadAnchor(NetReader& r, float a[3]) { a[0] = r.f32(); a[1] = r.f32(); a[2] = r.f32(); for (int i = 0; i < 3; ++i) if (!(std::fabs(a[i]) < 1e8f)) r.ok = false; }
// (#5128) a new plot's heading: each component finite and within -1.01..1.01; the vector's length is not checked.
static void ReadFacing(NetReader& r, float f[3]) { for (int i = 0; i < 3; ++i) { f[i] = r.f32(); if (!(std::fabs(f[i]) <= 1.01f)) r.ok = false; } }
void NetWrite(NetWriter& w, const MsgPartRequest& m) {
    Id(w, NetMsg::PartRequest);
    w.u32(m.seq); w.u8((uint8_t)m.op); w.varu(m.body); w.varu(m.plot);
    if (m.op == NetPartOp::Place) { if (m.plot == 0) { for (float v : m.anchor) w.f32(v); for (float v : m.facing) w.f32(v); } WritePart(w, m.part); }
    else if (IsBeltOp(m.op)) WriteBelt(w, m.op, m.belt);
    else if (m.op == NetPartOp::Micro) WriteMicro(w, m.micro);
    else { w.varu(m.partIndex); if (m.op == NetPartOp::Form) w.u8(m.formed); }
}
bool NetRead(NetReader& r, MsgPartRequest& m) {
    m.seq = r.u32();
    const uint8_t op = r.u8();
    if (op >= (uint8_t)NetPartOp::Count || op == (uint8_t)NetPartOp::NewPlot) r.ok = false; // (NewPlot: the server's, never asked for)
    m.op = (NetPartOp)op; m.body = r.varu();
    const uint64_t plot = r.varu();
    if (plot > 0xFFFFFFFFull) r.ok = false;
    m.plot = (uint32_t)plot;
    if (m.op == NetPartOp::Place) { if (m.plot == 0) { ReadAnchor(r, m.anchor); ReadFacing(r, m.facing); } ReadPart(r, m.part); }
    else if (IsBeltOp(m.op)) { if (m.plot == 0) r.ok = false; ReadBelt(r, m.op, m.belt); } // (#2054) into a plot there is
    else if (m.op == NetPartOp::Micro) { if (m.plot == 0) r.ok = false; ReadMicro(r, m.micro, true); } // (#3405) into a plot there is
    else {
        const uint64_t i = r.varu();
        if (i > 0xFFFFFFFFull || m.plot == 0) r.ok = false;
        m.partIndex = (uint32_t)i;
        if (m.op == NetPartOp::Form) { m.formed = r.u8(); if (m.formed > 1) r.ok = false; }
    }
    return Done(r);
}
void NetWrite(NetWriter& w, const MsgPartRefused& m) { Id(w, NetMsg::PartRefused); w.u32(m.seq); w.u8((uint8_t)m.why); }
bool NetRead(NetReader& r, MsgPartRefused& m) {
    m.seq = r.u32();
    const uint8_t why = r.u8();
    if (why >= (uint8_t)NetPartRefusal::Count) r.ok = false;
    m.why = (NetPartRefusal)why;
    return Done(r);
}
void NetWrite(NetWriter& w, const MsgPlotEdit& m) {
    Id(w, NetMsg::PlotEdit);
    w.varu(m.session); w.u32(m.seq); w.u8((uint8_t)m.op); w.varu(m.body); w.varu(m.plot);
    if (m.op == NetPartOp::NewPlot) { for (float v : m.anchor) w.f32(v); for (float v : m.facing) w.f32(v); }
    else if (m.op == NetPartOp::Place) WritePart(w, m.part);
    else if (IsBeltOp(m.op)) WriteBelt(w, m.op, m.belt);
    else if (m.op == NetPartOp::Micro) WriteMicro(w, m.micro);
    else { w.varu(m.partIndex); if (m.op == NetPartOp::Form) w.u8(m.formed); }
}
bool NetRead(NetReader& r, MsgPlotEdit& m) {
    const uint64_t s = r.varu();
    m.session = (uint32_t)s; m.seq = r.u32();
    const uint8_t op = r.u8();
    if (op >= (uint8_t)NetPartOp::Count || s > 0xFFFFFFFFull) r.ok = false;
    m.op = (NetPartOp)op; m.body = r.varu();
    const uint64_t plot = r.varu();
    if (plot == 0 || plot > 0xFFFFFFFFull) r.ok = false;
    m.plot = (uint32_t)plot;
    if (m.op == NetPartOp::NewPlot) { ReadAnchor(r, m.anchor); ReadFacing(r, m.facing); }
    else if (m.op == NetPartOp::Place) ReadPart(r, m.part);
    else if (IsBeltOp(m.op)) ReadBelt(r, m.op, m.belt);
    else if (m.op == NetPartOp::Micro) ReadMicro(r, m.micro, false); // (#3405) the host's expanded boxes
    else { const uint64_t i = r.varu(); if (i > 0xFFFFFFFFull) r.ok = false; m.partIndex = (uint32_t)i; if (m.op == NetPartOp::Form) { m.formed = r.u8(); if (m.formed > 1) r.ok = false; } }
    return Done(r);
}

void NetWrite(NetWriter& w, const MsgShower& m) { Id(w, NetMsg::Shower); w.f64(m.start); w.f64(m.end); w.u32(m.id); }
bool NetRead(NetReader& r, MsgShower& m) { m.start = r.f64(); m.end = r.f64(); m.id = r.u32(); return Done(r); }

MsgRoster::Entry RosterEntryFor(uint32_t session, const std::string& name, const std::string& uuid) {
    MsgRoster::Entry e; e.session = session; e.name = name; e.publicId = PlayerPublicId(uuid); return e;
}

constexpr size_t kMaxRoster = 64, kMaxNameLen = 32, kMaxItemLen = 48, kMaxPublicIdLen = 32;
void NetWrite(NetWriter& w, const MsgRoster& m) {
    Id(w, NetMsg::Roster);
    const size_t n = std::min(m.players.size(), kMaxRoster);
    w.varu(n);
    for (size_t i = 0; i < n; ++i) { w.varu(m.players[i].session); w.str(m.players[i].name.substr(0, kMaxNameLen)); w.str(m.players[i].publicId.substr(0, kMaxPublicIdLen)); }
}
bool NetRead(NetReader& r, MsgRoster& m) {
    const uint64_t n = r.varu();
    if (n > kMaxRoster) r.ok = false;
    m.players.clear();
    for (uint64_t i = 0; i < n && r.ok; ++i) {
        MsgRoster::Entry e;
        const uint64_t s = r.varu();
        if (s == 0 || s > 0xFFFFFFFFull) r.ok = false;
        e.session = (uint32_t)s; e.name = r.str(kMaxNameLen); e.publicId = r.str(kMaxPublicIdLen);
        m.players.push_back(e);
    }
    return Done(r);
}
void NetWrite(NetWriter& w, const MsgLoadout& m) {
    Id(w, NetMsg::Loadout);
    w.varu(m.session); w.str(m.held.substr(0, kMaxItemLen)); w.boolean(m.headlamp); w.u8(m.suitTier);
    w.u8((uint8_t)(m.suitColor >> 16)); w.u8((uint8_t)(m.suitColor >> 8)); w.u8((uint8_t)m.suitColor); // (#341, last)
}
bool NetRead(NetReader& r, MsgLoadout& m) {
    const uint64_t s = r.varu();
    if (s > 0xFFFFFFFFull) r.ok = false;
    m.session = (uint32_t)s; m.held = r.str(kMaxItemLen); m.headlamp = r.boolean(); m.suitTier = r.u8();
    const uint32_t cr = r.u8(), cg = r.u8(), cb = r.u8();
    m.suitColor = (cr << 16) | (cg << 8) | cb;
    return Done(r);
}

NetMsg NetPeek(const std::vector<uint8_t>& b) {
    if (b.empty() || b[0] == 0 || b[0] >= (uint8_t)NetMsg::Count) return NetMsg::Count;
    return (NetMsg)b[0];
}

// ---- Test ----

namespace {
template <class M> bool RoundTrip(const M& m, M& out, std::vector<uint8_t>* bytes = nullptr) {
    NetWriter w; NetWrite(w, m);
    if (bytes) *bytes = w.bytes;
    NetReader r(w.bytes.data() + 1, w.bytes.size() - 1);
    return NetRead(r, out);
}
// Parses any message with its reader (as the receive loop will).
bool ParseAny(const std::vector<uint8_t>& b) {
    const NetMsg id = NetPeek(b);
    if (id == NetMsg::Count) return false;
    NetReader r(b.data() + 1, b.size() - 1);
    switch (id) {
        case NetMsg::Hello: { MsgHello m; return NetRead(r, m); }
        case NetMsg::Welcome: { MsgWelcome m; return NetRead(r, m); }
        case NetMsg::Reject: { MsgReject m; return NetRead(r, m); }
        case NetMsg::Bye: { MsgBye m; return NetRead(r, m); }
        case NetMsg::Ping: { MsgPing m; return NetRead(r, m); }
        case NetMsg::Pong: { MsgPong m; return NetRead(r, m); }
        case NetMsg::Input: { MsgInputs m; return NetRead(r, m); }
        case NetMsg::PlayerState: { MsgPlayerState m; return NetRead(r, m); }
        case NetMsg::TerrainEdit: { MsgTerrainEdit m; return NetRead(r, m); }
        case NetMsg::Shower: { MsgShower m; return NetRead(r, m); }
        case NetMsg::Roster: { MsgRoster m; return NetRead(r, m); }
        case NetMsg::Loadout: { MsgLoadout m; return NetRead(r, m); }
        case NetMsg::EditRequest: { MsgEditRequest m; return NetRead(r, m); }
        case NetMsg::EditRefused: { MsgEditRefused m; return NetRead(r, m); }
        case NetMsg::InventoryDelta: { MsgInventoryDelta m; return NetRead(r, m); }
        case NetMsg::PartRequest: { MsgPartRequest m; return NetRead(r, m); }
        case NetMsg::PartRefused: { MsgPartRefused m; return NetRead(r, m); }
        case NetMsg::PlotEdit: { MsgPlotEdit m; return NetRead(r, m); }
        case NetMsg::Chat: { MsgChat m; return NetRead(r, m); }
        case NetMsg::VoiceChat: { MsgVoiceChat m; return NetRead(r, m); } // (#3134)
        case NetMsg::SyncIndex: { MsgSyncIndex m; return NetRead(r, m); }
        case NetMsg::SyncWant: { MsgSyncWant m; return NetRead(r, m); }
        case NetMsg::SyncData: { MsgSyncData m; return NetRead(r, m); }
        case NetMsg::SyncDone: { MsgSyncDone m; return NetRead(r, m); }
        case NetMsg::Resync: { MsgResync m; return NetRead(r, m); }
        case NetMsg::Contraption: { MsgContraption m; return NetRead(r, m); } // (#3839)
        case NetMsg::LeyGrid: { MsgLeyGrid m; return NetRead(r, m); } // (#6727)
        case NetMsg::InvLayout: { MsgInvLayout m; return NetRead(r, m); } // (#6929)
        case NetMsg::BakeWant: { MsgBakeWant m; return NetRead(r, m); }
        case NetMsg::BakeData: { MsgBakeData m; return NetRead(r, m); }
        case NetMsg::PlayerSnapshot: { MsgPlayerSnapshot m; return NetRead(r, m); }
        case NetMsg::Animals: { MsgAnimals m; return NetRead(r, m); }
        case NetMsg::AnimalHit: { MsgAnimalHit m; return NetRead(r, m); }
        case NetMsg::Damage: { MsgDamage m; return NetRead(r, m); }
        case NetMsg::CreatureFx: { MsgCreatureFx m; return NetRead(r, m); }
        case NetMsg::SetGem: { MsgSetGem m; return NetRead(r, m); }
        case NetMsg::Vitals: { MsgVitals m; return NetRead(r, m); }
        case NetMsg::UseItem: { MsgUseItem m; return NetRead(r, m); }
        case NetMsg::Study: { MsgStudy m; return NetRead(r, m); }
        case NetMsg::RitualRequest: { MsgRitualRequest m; return NetRead(r, m); }
        case NetMsg::RitualResult: { MsgRitualResult m; return NetRead(r, m); }
        case NetMsg::GlyphCast: { MsgGlyphCast m; return NetRead(r, m); }
        case NetMsg::SettlerState: { MsgSettlerState m; return NetRead(r, m); } // (#5576)
        case NetMsg::Recruit: { MsgRecruit m; return NetRead(r, m); }
        case NetMsg::RecruitResult: { MsgRecruitResult m; return NetRead(r, m); }
        case NetMsg::RiftRequest: { MsgRiftRequest m; return NetRead(r, m); }
        case NetMsg::RiftResult: { MsgRiftResult m; return NetRead(r, m); }
        case NetMsg::RiftState: { MsgRiftState m; return NetRead(r, m); }
        case NetMsg::BedUse: { MsgBedUse m; return NetRead(r, m); }
        case NetMsg::Graves: { MsgGraves m; return NetRead(r, m); }
        case NetMsg::QuestBook: { MsgQuestBook m; return NetRead(r, m); }
        case NetMsg::TeamStore: { MsgTeamStore m; return NetRead(r, m); }
        case NetMsg::MapPin: { MsgMapPin m; return NetRead(r, m); }
        case NetMsg::ResearchQueue: { MsgResearchQueue m; return NetRead(r, m); }
        case NetMsg::CraftRequest: { MsgCraftRequest m; return NetRead(r, m); }
        case NetMsg::AssembleRequest: { MsgAssembleRequest m; return NetRead(r, m); }
        case NetMsg::MachineAction: { MsgMachineAction m; return NetRead(r, m); }
        case NetMsg::MachineView: { MsgMachineView m; return NetRead(r, m); }
        case NetMsg::MachineStates: { MsgMachineStates m; return NetRead(r, m); }
        case NetMsg::TeamState: { MsgTeamState m; return NetRead(r, m); }
        case NetMsg::PlantAction: { MsgPlantAction m; return NetRead(r, m); }
        case NetMsg::Plants: { MsgPlants m; return NetRead(r, m); }
        case NetMsg::FarmFields: { MsgFarmFields m; return NetRead(r, m); }
        case NetMsg::DropItems: { MsgDropItems m; return NetRead(r, m); }
        case NetMsg::CreativeGive: { MsgCreativeGive m; return NetRead(r, m); }
        case NetMsg::Claims: { MsgClaims m; return NetRead(r, m); }
        case NetMsg::SkillState: { MsgSkillState m; return NetRead(r, m); }
        case NetMsg::SkillSpend: { MsgSkillSpend m; return NetRead(r, m); }
    case NetMsg::SkillSlot: { MsgSkillSlot m; return NetRead(r, m); } // (#3377)
    case NetMsg::TradeRequest: { MsgTradeRequest m; return NetRead(r, m); } // (#4032)
    case NetMsg::TradeResult: { MsgTradeResult m; return NetRead(r, m); } // (#4032)
    case NetMsg::Wallet: { MsgWallet m; return NetRead(r, m); } // (#5643)
    case NetMsg::GearBench: { MsgGearBench m; return NetRead(r, m); } // (#3353)
    case NetMsg::ArmourOp: { MsgArmourOp m; return NetRead(r, m); } // (#3345)
    case NetMsg::ArmourWorn: { MsgArmourWorn m; return NetRead(r, m); } // (#3345)
    case NetMsg::PickupRules: { MsgPickupRules m; return NetRead(r, m); } // (#5637)
        case NetMsg::MagicState: { MsgMagicState m; return NetRead(r, m); }
        case NetMsg::TomeUnlock: { MsgTomeUnlock m; return NetRead(r, m); }
        case NetMsg::ResearchSpend: { MsgResearchSpend m; return NetRead(r, m); }
        case NetMsg::TomePages: { MsgTomePages m; return NetRead(r, m); }
        case NetMsg::FocusEdit: { MsgFocusEdit m; return NetRead(r, m); }
        case NetMsg::FocusSlot: { MsgFocusSlot m; return NetRead(r, m); }
        case NetMsg::SpellLibraryEdit: { MsgSpellLibraryEdit m; return NetRead(r, m); }
        case NetMsg::SpellLibrary: { MsgSpellLibrary m; return NetRead(r, m); }
        case NetMsg::Fire: { MsgFire m; return NetRead(r, m); }
        case NetMsg::CastRequest: { MsgCastRequest m; return NetRead(r, m); }
        case NetMsg::CastResult: { MsgCastResult m; return NetRead(r, m); }
        case NetMsg::SpellFx: { MsgSpellFx m; return NetRead(r, m); }
        case NetMsg::TrapFx: { MsgTrapFx m; return NetRead(r, m); } // (#3945)
        case NetMsg::BeltSnapshot: { MsgBeltSnapshot m; return NetRead(r, m); }
        case NetMsg::BeltSteps: { MsgBeltSteps m; return NetRead(r, m); }
        case NetMsg::BeltResync: { MsgBeltResync m; return NetRead(r, m); }
        case NetMsg::CaveGasBlast: { MsgCaveGasBlast m; return NetRead(r, m); } // (#3907)
        case NetMsg::ChargeFx: { MsgChargeFx m; return NetRead(r, m); } // (#4235)
        case NetMsg::FluidStamp: { MsgFluidStamp m; return NetRead(r, m); } // (#333)
        case NetMsg::FluidMismatch: { MsgFluidMismatch m; return NetRead(r, m); } // (#333)
        case NetMsg::FluidResyncWant: { MsgFluidResyncWant m; return NetRead(r, m); } // (#333)
        case NetMsg::FluidState: { MsgFluidState m; return NetRead(r, m); } // (#333)
        case NetMsg::FluidAction: { MsgFluidAction m; return NetRead(r, m); } // (#333)
        case NetMsg::TreePlants: { MsgTreePlants m; return NetRead(r, m); } // (#4325)
        case NetMsg::FlareThrow: { MsgFlareThrow m; return NetRead(r, m); } // (#2079)
        case NetMsg::HitResult: { MsgHitResult m; return NetRead(r, m); } // (#3391)
        case NetMsg::BarterRequest: { MsgBarterRequest m; return NetRead(r, m); } // (#3781)
        case NetMsg::BarterResult: { MsgBarterResult m; return NetRead(r, m); }
        case NetMsg::CaravanState: { MsgCaravanState m; return NetRead(r, m); } // (#3781)
        case NetMsg::ForgeAction: { MsgForgeAction m; return NetRead(r, m); } // (#1613)
        case NetMsg::ForgeState: { MsgForgeState m; return NetRead(r, m); } // (#1613)
        case NetMsg::RockTugState: { MsgRockTugState m; return NetRead(r, m); } // (#1279)
        default: return false;
    }
}
}

bool NetProto_Test() {
    bool ok = true;
    auto check = [&](bool c, const char* what) { if (!c) { printf("bench: netproto: %s: NO\n", what); ok = false; } };
    std::vector<std::vector<uint8_t>> samples; // each message's bytes, for the truncation and fuzz passes
    {
        MsgHello a{ kNetProtocol, "m84-integration abc1234", "Dewey", "hunter2", "0f0f0f0f-1234-4abc-8def-0123456789ab" }, b; std::vector<uint8_t> s;
        check(RoundTrip(a, b, &s) && b.protocol == a.protocol && b.build == a.build && b.name == a.name && b.password == a.password && b.uuid == a.uuid, "hello");
        samples.push_back(s);
        MsgHello old{ 1, "x", "y", "" }, ob;
        check(RoundTrip(old, ob) && ob.protocol == 1, "an old protocol's hello still reads its version (to reject it clearly)");
    }
    {
        MsgWelcome a; a.session = 7; a.reconnected = true; a.seed = 42; a.bodies = { "planet Terra 0 0 0 60000", "moon Luna 1 2 3 9000" };
        a.fingerprint = 0x1234567890abcdefull; a.serverTick = 123456; a.worldTime = 4321.5; a.worldgen = "ocean 0.5\nkarst 0\n"; a.sandbox = true; a.motd = "be nice"; a.settings = { 2, true, false, 16 };
        a.bakeHash = 0xfeedfacecafebeefull; a.bakeBytes = 41234567;
        MsgWelcome b; std::vector<uint8_t> s;
        check(RoundTrip(a, b, &s) && b.bakeHash == a.bakeHash && b.bakeBytes == a.bakeBytes && b.session == 7 && b.reconnected && b.seed == 42 && b.bodies == a.bodies && b.fingerprint == a.fingerprint &&
              b.serverTick == 123456 && b.worldTime == 4321.5 && b.worldgen == a.worldgen && b.sandbox && b.motd == "be nice" && b.settings.difficulty == 2 && b.settings.pvp && !b.settings.claims && b.settings.maxPlayers == 16, "welcome");
        samples.push_back(s);
    }
    { MsgReject a{ NetReject::Password, "try again" }, b; std::vector<uint8_t> s; check(RoundTrip(a, b, &s) && b.reason == a.reason && b.detail == a.detail, "reject"); samples.push_back(s); }
    { MsgBye a{ NetBye::ServerClosed }, b; std::vector<uint8_t> s; check(RoundTrip(a, b, &s) && b.reason == a.reason, "bye"); samples.push_back(s); }
    { MsgPing a{ 99, 12.5 }, b; std::vector<uint8_t> s; check(RoundTrip(a, b, &s) && b.seq == 99 && b.clientTime == 12.5, "ping"); samples.push_back(s); }
    { MsgPong a{ 99, 12.5, 777, 86400.25 }, b; std::vector<uint8_t> s; check(RoundTrip(a, b, &s) && b.seq == 99 && b.clientTime == 12.5 && b.serverTick == 777 && b.worldTime == 86400.25, "pong"); samples.push_back(s); }
    {
        MsgInputs a, b; std::vector<uint8_t> s;
        a.steps = { { 5000, 0x1234ull, 0x10ull, 0.6f, 0.0f, -0.8f }, { 4999, 0x1234ull, 0ull, 0.0f, 1.0f, 0.0f }, { 4998, 0x1ull, 0ull, 1.0f, 0.0f, 0.0f } };

        a.action = 2; a.actionPhase = 0.5f;
        const bool rt = RoundTrip(a, b, &s);
        check(rt && b.steps.size() == 3 && b.steps[0].tick == 5000 && b.steps[2].tick == 4998 && b.steps[0].held == 0x1234ull && b.action == 2 && fabsf(b.actionPhase - 0.5f) < 3e-3f && b.steps[0].pressed == 0x10ull &&
              b.steps[2].held == 1ull && fabsf(b.steps[0].fx - 0.6f) < 1e-3f && fabsf(b.steps[0].fz + 0.8f) < 1e-3f && fabsf(b.steps[1].fy - 1.0f) < 1e-3f, "inputs (3 steps)");
        samples.push_back(s);
    }
    { // (#1922) a creative flyer's pose rides on its step; the steps around it carry none
        MsgInputs a, b; std::vector<uint8_t> s;
        a.steps = { { 7001, 0ull, 0ull, 0.0f, 0.0f, 1.0f }, { 7000, 0ull, 0ull, 0.0f, 0.0f, 1.0f } };
        a.steps[0].fly = true; a.steps[0].flyBody = 0xABCDull; a.steps[0].flyLocal = { 60012.3456, -123.4567, 0.0005 };
        a.steps[0].fvx = 12.34f; a.steps[0].fvy = -0.5f; a.steps[0].fvz = 250.0f;
        const bool rt = RoundTrip(a, b, &s);
        const double dp = b.steps.empty() ? 1.0 : std::fmax(std::fabs(b.steps[0].flyLocal.x - 60012.3456), std::fabs(b.steps[0].flyLocal.y + 123.4567));
        check(rt && b.steps.size() == 2 && b.steps[0].fly && !b.steps[1].fly && b.steps[0].flyBody == 0xABCDull && dp <= 0.0005 + 1e-9 &&
              fabsf(b.steps[0].fvx - 12.34f) < 0.006f && fabsf(b.steps[0].fvz - 250.0f) < 0.006f && b.steps[1].flyBody == 0, "inputs (a flying step, 1 mm, 1 cm/s)");
        samples.push_back(s);
    }
    {
        MsgPlayerState a; a.session = 3; a.tick = 9001; a.ackInput = 8999; a.body = 0xABCDull; a.local = { 60012.3456, -123.4567, 0.0005 };
        a.vx = 4.21f; a.vy = -9.81f; a.vz = 0.0f; a.yaw = 6.0f; a.pitch = 1.2f; a.flags = 0b1011; a.jumpBuffer = 0.15f; a.jumpLock = 0.08f; a.jetpackFuel = 0.5f; a.action = 1; a.actionPhase = 0.25f;
        MsgPlayerState b; std::vector<uint8_t> s;
        const bool rt = RoundTrip(a, b, &s);
        const double dp = std::fmax(std::fabs(b.local.x - a.local.x), std::fmax(std::fabs(b.local.y - a.local.y), std::fabs(b.local.z - a.local.z)));
        check(rt && b.session == 3 && b.tick == 9001 && b.ackInput == 8999 && b.body == a.body && dp <= 0.0005 + 1e-9 &&
              fabsf(b.vx - a.vx) < 0.006f && fabsf(b.vy - a.vy) < 0.006f && fabsf(b.yaw - a.yaw) < 1e-3f && fabsf(b.pitch - a.pitch) < 1e-3f && b.flags == a.flags && fabsf(b.jumpBuffer - 0.15f) < 1e-3f && fabsf(b.jumpLock - 0.08f) < 1e-3f && b.coyote == 0.0f && fabsf(b.jetpackFuel - 0.5f) < 3e-3f && b.action == 1 && fabsf(b.actionPhase - 0.25f) < 3e-3f,
              "player state (1 mm, 1 cm/s, 1e-3 rad at 60 km)");
        printf("bench: netproto: a player state is %zu bytes (position error %.4f mm at 60 km)\n", s.size(), dp * 1000.0);
        samples.push_back(s);
    }
    {
        MsgTerrainEdit a; a.body = 1; a.center = { 100.25, 59950.5, -3.75 }; a.radius = 1.5f; a.flags = 1 | 4; a.hx = 0.25f; a.hy = 0.5f; a.hz = 0.25f;
        a.ay[0] = 0.0f; a.ay[1] = 0.6f; a.ay[2] = 0.8f; a.paint = 3; a.maxTier = 2; a.strength = 0.6f; a.session = 4; a.seq = 77; a.fluidTick = 4242;
        MsgTerrainEdit b; std::vector<uint8_t> s;
        check(RoundTrip(a, b, &s) && b.body == 1 && std::fabs(b.center.y - a.center.y) < 0.001 && b.radius == a.radius && b.flags == a.flags &&
              b.hy == a.hy && fabsf(b.ay[2] - 0.8f) < 1e-3f && b.paint == 3 && b.maxTier == 2 && b.strength == 0.6f && b.session == 4 && b.seq == 77 && b.fluidTick == 4242, "terrain edit (box)");
        samples.push_back(s);
    }
    { MsgShower a{ 3600.5, 3900.25, 17 }, b; std::vector<uint8_t> s; check(RoundTrip(a, b, &s) && b.start == a.start && b.end == a.end && b.id == 17, "shower"); samples.push_back(s); }
    {
        MsgEditRequest a, b; a.seq = 9; a.kind = NetEditKind::Place; a.body = 2; a.hit = { 10.5, 60000.25, -2.0 }; a.center = { 10.5, 60000.5, -2.0 }; a.radius = 0.65f; a.item = "dirt";
        std::vector<uint8_t> s;
        check(RoundTrip(a, b, &s) && b.seq == 9 && b.kind == NetEditKind::Place && b.body == 2 && std::fabs(b.center.y - a.center.y) < 0.001 && b.radius == a.radius && b.item == "dirt", "edit request");
        samples.push_back(s);
    }
    { MsgEditRefused a{ 9, NetEditRefusal::Cost }, b; std::vector<uint8_t> s; check(RoundTrip(a, b, &s) && b.seq == 9 && b.why == NetEditRefusal::Cost, "edit refused"); samples.push_back(s); }
    { MsgInventoryDelta a{ "gravel", -0.375 }, b; std::vector<uint8_t> s; check(RoundTrip(a, b, &s) && b.item == "gravel" && b.amount == -0.375, "inventory delta"); samples.push_back(s); }
    { MsgInventoryDelta a{ "tool_pickaxe", 0.0, "h=flint;w=3", "h=flint;w=4" }, b; std::vector<uint8_t> s; check(RoundTrip(a, b, &s) && b.data == "h=flint;w=3" && b.newData == "h=flint;w=4", "inventory delta with data (#1446)"); samples.push_back(s); }
    {
        MsgPartRequest a, b; a.seq = 4; a.op = NetPartOp::Place; a.body = 2; a.plot = 0; a.anchor[0] = 12.5f; a.anchor[1] = 59991.123f; a.anchor[2] = -3.0f;
        a.part = { 1, -3, 7, 120, 5, 2 };
        std::vector<uint8_t> s;
        check(RoundTrip(a, b, &s) && b.seq == 4 && b.op == NetPartOp::Place && b.plot == 0 && b.anchor[1] == a.anchor[1] && b.part.type == 1 && b.part.x == -3 && b.part.z == 120 &&
              b.part.orient == 5 && b.part.material == 2, "part request (a new plot)");
        samples.push_back(s);
        MsgPartRequest c, d; c.seq = 5; c.op = NetPartOp::Remove; c.body = 2; c.plot = 3; c.partIndex = 17;
        check(RoundTrip(c, d, &s) && d.op == NetPartOp::Remove && d.plot == 3 && d.partIndex == 17, "part request (remove)");
        samples.push_back(s);
    }
    { MsgPartRefused a{ 6, NetPartRefusal::Blocked }, b; std::vector<uint8_t> s; check(RoundTrip(a, b, &s) && b.seq == 6 && b.why == NetPartRefusal::Blocked, "part refused"); samples.push_back(s); }
    {
        MsgPlotEdit a, b; a.session = 2; a.seq = 4; a.op = NetPartOp::NewPlot; a.body = 2; a.plot = 9; a.anchor[0] = 1.25f; a.anchor[1] = 60000.0625f; a.anchor[2] = 0.5f;
        std::vector<uint8_t> s;
        check(RoundTrip(a, b, &s) && b.session == 2 && b.op == NetPartOp::NewPlot && b.plot == 9 && b.anchor[1] == a.anchor[1], "plot edit (new plot)");
        samples.push_back(s);
        MsgPlotEdit c, d; c.session = 2; c.seq = 4; c.op = NetPartOp::Place; c.body = 2; c.plot = 9; c.part = { 9, 0, 1, 0, 3, 0 };
        check(RoundTrip(c, d, &s) && d.op == NetPartOp::Place && d.part.type == 9 && d.part.y == 1 && d.part.orient == 3, "plot edit (place)");
        samples.push_back(s);
        MsgPlotEdit e, g; e.session = 2; e.seq = 5; e.op = NetPartOp::Form; e.body = 2; e.plot = 9; e.partIndex = 40; e.formed = 1; // (#1429)
        check(RoundTrip(e, g, &s) && g.op == NetPartOp::Form && g.plot == 9 && g.partIndex == 40 && g.formed == 1, "plot edit (form)");
        samples.push_back(s);
        e.formed = 0;
        check(RoundTrip(e, g, &s) && g.op == NetPartOp::Form && g.formed == 0, "plot edit (unform)");
        samples.push_back(s);
        MsgPartRequest h, k; h.seq = 6; h.op = NetPartOp::Form; h.body = 2; h.plot = 9; h.partIndex = 40; h.formed = 1;
        check(RoundTrip(h, k, &s) && k.op == NetPartOp::Form && k.plot == 9 && k.partIndex == 40 && k.formed == 1, "part request (form)");
        samples.push_back(s);
        // (#2054) belt runs: an L-shaped run laid, then taken up
        MsgPartRequest bq, bk; bq.seq = 7; bq.op = NetPartOp::BeltAdd; bq.body = 2; bq.plot = 9; bq.belt.material = "basic"; bq.belt.points = { 6, 0, 4, 48, 0, 4, 48, 0, -20 };
        check(RoundTrip(bq, bk, &s) && bk.op == NetPartOp::BeltAdd && bk.belt.material == "basic" && bk.belt.points == bq.belt.points, "part request (belt add)");
        samples.push_back(s);
        MsgPlotEdit be, bg; be.session = 2; be.seq = 7; be.op = NetPartOp::BeltAdd; be.body = 2; be.plot = 9; be.belt = bq.belt; be.belt.id = 3;
        check(RoundTrip(be, bg, &s) && bg.op == NetPartOp::BeltAdd && bg.belt.id == 3 && bg.belt.points == bq.belt.points, "plot edit (belt add)");
        samples.push_back(s);
        be.op = NetPartOp::BeltRemove; be.belt = NetBelt{}; be.belt.id = 3;
        check(RoundTrip(be, bg, &s) && bg.op == NetPartOp::BeltRemove && bg.belt.id == 3, "plot edit (belt remove)");
        samples.push_back(s);
        bq.op = NetPartOp::BeltRemove; bq.belt = NetBelt{}; bq.belt.id = 3;
        check(RoundTrip(bq, bk, &s) && bk.op == NetPartOp::BeltRemove && bk.belt.id == 3, "part request (belt remove)");
        samples.push_back(s);
    }
    { MsgChat a{ 3, "hello, world" }, b; std::vector<uint8_t> s; check(RoundTrip(a, b, &s) && b.from == 3 && b.text == "hello, world", "chat"); samples.push_back(s); }
    { MsgTradeRequest a{ 7, 1, "egg", 2, 120 }, b; std::vector<uint8_t> s; check(RoundTrip(a, b, &s) && b.reqId == 7 && b.side == 1 && b.item == "egg" && b.qty == 2 && b.price == 120, "trade request"); samples.push_back(s); }
    { MsgBarterRequest a{ 9, 1, "egg", 3 }, b; std::vector<uint8_t> s; check(RoundTrip(a, b, &s) && b.item == "egg" && b.qty == 3, "barter request"); samples.push_back(s); }
    { MsgBarterResult a{ 9, true, "", 18 }, b; std::vector<uint8_t> s; check(RoundTrip(a, b, &s) && b.applied && b.copper == 18, "barter result"); samples.push_back(s); }
    { MsgWallet a{ 18, 400, 1500, 125, 70 }, b; std::vector<uint8_t> s; check(RoundTrip(a, b, &s) && b.copper == 18 && b.traderPurse == 1500 && b.receivePct == 70, "wallet"); samples.push_back(s); }
    { MsgCaravanState a; a.seq = 3; a.active = true; a.visitId = 2; a.visitEnd = 900.5; a.body = 42; a.stand = DVec3{ 1, 2, 3 }; a.goods = { { "stone", 17 }, { "egg", 5 } }; MsgCaravanState b; std::vector<uint8_t> s;
      check(RoundTrip(a, b, &s) && b.active && b.goods.size() == 2 && b.goods[0].item == "stone" && b.goods[0].stock == 17 && b.body == 42, "caravan state"); samples.push_back(s); }
    { MsgSettlerState a; a.seq = 4; a.settlers = { { NetId_Make(NetKind::Settler, 3), 42, DVec3{ 1, 2, 3 }, 0.5f, 1.5f, true } }; MsgSettlerState b; std::vector<uint8_t> s; // (#5576)
      check(RoundTrip(a, b, &s) && b.settlers.size() == 1 && b.settlers[0].waiting && b.settlers[0].body == 42, "settler state"); samples.push_back(s); }
    { MsgRecruit a{ NetId_Make(NetKind::Settler, 3) }, b; std::vector<uint8_t> s; check(RoundTrip(a, b, &s) && b.netId == a.netId, "recruit"); samples.push_back(s); }
    { MsgRecruitResult a{ kNetRecruitJoined, 42, DVec3{ 1, 2, 3 } }, b; std::vector<uint8_t> s; check(RoundTrip(a, b, &s) && b.body == 42, "recruit result"); samples.push_back(s); }
    { MsgTradeResult a{ 7, false, "price outside band" }, b; std::vector<uint8_t> s; check(RoundTrip(a, b, &s) && !b.applied && b.reason == "price outside band", "trade result"); samples.push_back(s); }
    { MsgForgeAction a; a.body = 1; a.plot = 2; a.part = 3; a.op = 1; a.stroke = 1; a.x = 5; a.y = 4; a.dx = 1; MsgForgeAction b; std::vector<uint8_t> s; check(RoundTrip(a, b, &s) && b.op == 1 && b.x == 5 && b.dx == 1, "forge action"); samples.push_back(s); } // (#1613)
    { MsgForgeState a; a.body = 1; a.plot = 2; a.part = 3; a.active = true; a.pattern = "pick_head"; a.h.assign(kNetForgeCells, 1); a.heat = 500; a.anvilCap = 118; MsgForgeState b; std::vector<uint8_t> s; check(RoundTrip(a, b, &s) && b.active && b.pattern == "pick_head" && b.heat == 500, "forge state"); samples.push_back(s); } // (#1613)
    {
        MsgSyncIndex a, b; a.snapshot = 7; a.page = 1; a.pages = 3; a.total = 600;
        a.entries = { { NetSyncKind::Region, 2, 0x123456789ABCull, 0xDEADBEEFCAFEull, 40000 }, { NetSyncKind::Plots, 2, 0, 42, 900 } };
        std::vector<uint8_t> s;
        check(RoundTrip(a, b, &s) && b.snapshot == 7 && b.page == 1 && b.pages == 3 && b.total == 600 && b.entries.size() == 2 && b.entries[0].key == a.entries[0].key &&
              b.entries[0].hash == a.entries[0].hash && b.entries[0].size == 40000 && b.entries[1].kind == NetSyncKind::Plots, "sync index");
        samples.push_back(s);
    }
    {
        MsgSyncWant a, b; a.snapshot = 7; a.total = 10; a.bits = { 0x05, 0x02 }; std::vector<uint8_t> s;
        check(RoundTrip(a, b, &s) && b.total == 10 && b.bits == a.bits, "sync want"); samples.push_back(s);
    }
    {
        MsgSyncData a, b; a.snapshot = 7; a.entry = 3; a.offset = 16384; a.size = 40000; a.bytes.assign(1000, 0xAB); std::vector<uint8_t> s;
        check(RoundTrip(a, b, &s) && b.entry == 3 && b.offset == 16384 && b.size == 40000 && b.bytes == a.bytes, "sync data"); samples.push_back(s);
    }
    { MsgResync a, b; std::vector<uint8_t> s; check(RoundTrip(a, b, &s), "resync"); samples.push_back(s); } // (#3699)
    { // (#3839) a lift with its moving plot
        MsgContraption a, b; a.body = 900; a.plot = 7; a.anchor = 2; a.state = 3; a.progress = 3599999; a.rate = -256000; a.vehicle = 12345;
        a.parts = { 1, 4, 700 }; a.blob = { 'p', 'l', 'o', 't' }; std::vector<uint8_t> s;
        check(RoundTrip(a, b, &s) && b.parts == a.parts && b.blob == a.blob && b.rate == a.rate && b.progress == a.progress && b.vehicle == a.vehicle, "contraption");
        samples.push_back(s);
    }
    { MsgSyncDone a{ 7, 12, 123456789 }, b; std::vector<uint8_t> s; check(RoundTrip(a, b, &s) && b.entries == 12 && b.bytes == 123456789, "sync done"); samples.push_back(s); }
    { MsgBakeWant a{ 0x0123456789abcdefull }, b; std::vector<uint8_t> s; check(RoundTrip(a, b, &s) && b.hash == a.hash, "bake want"); samples.push_back(s); }
    { // (#998) a piece of the bake; a piece past the file's end is malformed
        MsgBakeData a, b; a.hash = 77; a.offset = 65536; a.total = 100000; a.bytes.assign(30000, 0x5A); std::vector<uint8_t> s;
        check(RoundTrip(a, b, &s) && b.hash == 77 && b.offset == 65536 && b.total == 100000 && b.bytes == a.bytes, "bake data"); samples.push_back(s);
        MsgBakeData over = a; over.bytes.assign(40000, 1);
        check(!RoundTrip(over, b), "bake data past the file's end is refused");
    }
    { // #769: quantised states round-trip exactly; a snapshot with a full and a delta entry decodes to the same states
        MsgPlayerState ps; ps.session = 4; ps.tick = 900; ps.ackInput = 812; ps.body = 1; ps.local = { 12345.678, -60001.25, 7.5 };
        ps.vx = 3.21f; ps.vy = -0.5f; ps.vz = 6.0f; ps.yaw = 2.0f; ps.pitch = -0.3f; ps.flags = 1 | 32; ps.jetpackFuel = 0.5f; ps.action = 1; ps.actionPhase = 0.25f;
        const PlayerStateQ q0 = NetQuantize(ps);
        const PlayerStateQ q0b = NetQuantize(NetDequantize(q0, ps.tick));
        MsgPlayerState moved = NetDequantize(q0, ps.tick); moved.local.x += 0.2; moved.local.z -= 0.013; moved.ackInput += 2; moved.yaw += 0.1f;
        const PlayerStateQ q1 = NetQuantize(moved);
        MsgPlayerSnapshot a; a.seq = 50; a.tick = 902;
        a.entries.push_back({ q1, 0, {} });              // full
        a.entries.push_back({ q1, 47, q0 });             // against the state acknowledged in snapshot 47
        a.entries[1].s.session = 4;
        NetWriter w; NetWrite(w, a);
        NetReader r(w.bytes); r.u8();
        MsgPlayerSnapshot b;
        const bool ok = NetRead(r, b, [&](uint32_t s, uint32_t seq, PlayerStateQ& out) { if (s != 4 || seq != 47) return false; out = q0; return true; });
        size_t deltaBytes = 0; { NetWriter one; MsgPlayerSnapshot d = a; d.entries.erase(d.entries.begin()); NetWrite(one, d); deltaBytes = one.bytes.size(); }
        size_t fullBytes = 0; { NetWriter one; MsgPlayerSnapshot d = a; d.entries.pop_back(); NetWrite(one, d); fullBytes = one.bytes.size(); }
        check(q0b == q0 && ok && b.entries.size() == 2 && b.entries[0].s == q1 && b.entries[1].s == q1 && deltaBytes + 10 < fullBytes, "player snapshot (delta)");
        printf("bench: netproto: a walking player's state: %zu bytes full, %zu as a delta (in a snapshot message, header included)\n", fullBytes, deltaBytes);
        samples.push_back(w.bytes);
    }
    { // #334 animals
        MsgAnimals a; a.tick = 77;
        a.entries.push_back({ 0x2000000000000005ull, 3, 1, DVec3{ 100.25, -59980.5, 12.0 }, 1.25f, 2, 17.5f, 0.6f, 3 });
        a.removed = { 0x2000000000000009ull };
        MsgAnimals b; std::vector<uint8_t> s;
        check(RoundTrip(a, b, &s) && b.tick == 77 && b.entries.size() == 1 && b.entries[0].netId == a.entries[0].netId && b.entries[0].species == 3 &&
              fabs(b.entries[0].pos.y - a.entries[0].pos.y) < 0.001 && fabs(b.entries[0].health - 17.5f) < 0.06f && b.entries[0].flags == 3 && b.removed == a.removed, "animals");
        samples.push_back(s);
        MsgAnimalHit h{ 0x2000000000000005ull, 0, 3 }, hb; std::vector<uint8_t> s2; // (#1509) a heavy hit from behind
        check(RoundTrip(h, hb, &s2) && hb.netId == h.netId && hb.action == 0 && hb.flags == 3 && hb.item.empty() && hb.data.empty(), "animal hit (flags)"); samples.push_back(s2);
        MsgAnimalHit hr{ 0x2000000000000005ull, 0, 0, "weapon_sword", "r=2;a=add_heat:2000" }, hrb; // (#3472) the held copy's record
        check(RoundTrip(hr, hrb) && hrb.item == "weapon_sword" && hrb.data == "r=2;a=add_heat:2000", "animal hit (record)");
        MsgAnimalHit hx = hr, hxb; hx.data = "a b=c";
        check(!RoundTrip(hx, hxb), "animal hit: a malformed record is a malformed message (#3472)");
        MsgDamage dm{ 8.0f, 2, true, 1, DVec3{ 10.0, 60000.0, -3.0 }, 3.0f, 0x2000000000000005ull }, db; std::vector<uint8_t> s3;
        check(RoundTrip(dm, db, &s3) && db.amount == 8.0f && db.kind == 2 && db.hasSource && db.knockback == 3.0f && db.sourceId == dm.sourceId && fabs(db.local.y - 60000.0) < 0.001, "damage"); samples.push_back(s3);
        { // (#1343, #1364) creature shots and events
            MsgCreatureFx fa, fb; std::vector<uint8_t> sf;
            fa.shots.push_back({ 7u, 2ull, DVec3(1.5, 60000.25, -3.0), { 12.0f, 4.5f, -1.0f }, 2, 99ull });
            fa.ended = { 5u, 6u };
            fa.events.push_back({ 1234ull, 2, 9, 2ull, DVec3(0.5, 60001.0, 2.0) });
            check(RoundTrip(fa, fb, &sf) && fb.shots.size() == 1 && fb.shots[0].id == 7u && fb.shots[0].kind == 2 && fb.shots[0].vel.y == 4.5f && fb.shots[0].owner == 99ull &&
                  fabs(fb.shots[0].pos.y - 60000.25) < 0.001 && fb.ended == fa.ended && fb.events.size() == 1 && fb.events[0].netId == 1234ull && fb.events[0].kind == 2 && fb.events[0].species == 9, "creature fx");
            samples.push_back(sf);
            MsgCreatureFx pa, pb; // (#1222) a player's shot: any projectiles.txt row, but none past kNetShotKinds
            pa.shots.push_back({ 8u, 2ull, DVec3(0.0, 60000.0, 0.0), { 0.0f, 0.0f, 60.0f }, 9, 3ull });
            check(RoundTrip(pa, pb) && pb.shots.size() == 1 && pb.shots[0].kind == 9, "creature fx: a player's arrow");
            pa.shots[0].kind = kNetShotKinds;
            NetWriter bw; NetWrite(bw, pa);
            MsgCreatureFx bad; NetReader br(bw.bytes.data() + 1, bw.bytes.size() - 1);
            check(!NetRead(br, bad), "creature fx: a shot kind past the table is malformed");
        }
        { // (#1222) a throw or shot from a joined player
            MsgFire a{ 2ull, DVec3(1.25, 60001.5, -4.0), { 0.6f, 0.0f, 0.8f }, 0.75f, "weapon_spear", "r=2;a=add_heat:2000" }, b; std::vector<uint8_t> s;
            check(RoundTrip(a, b, &s) && b.body == 2ull && fabs(b.pos.y - 60001.5) < 0.001 && fabs(b.dir.x - 0.6f) < 1e-3f && fabs(b.dir.z - 0.8f) < 1e-3f &&
                  fabs(b.draw - 0.75f) < 0.005f && b.item == "weapon_spear" && b.data == "r=2;a=add_heat:2000", "fire");
            MsgFire nc = a, nb; nc.item.clear(); nc.data.clear();
            check(RoundTrip(nc, nb) && nb.item.empty() && nb.data.empty(), "fire: no record round-trips empty (#3472)");
            MsgFire bad = a, badb; bad.data = "a b=c";
            check(!RoundTrip(bad, badb), "fire: a malformed record is a malformed message (#3472)");
            samples.push_back(s);
            MsgFire z{ 2ull, DVec3(0.0, 60000.0, 0.0), { 0.0f, 0.0f, 0.0f }, 0.0f }, zb;
            check(!RoundTrip(z, zb), "fire: no aim is malformed");
        }
        MsgVitals va{ 72.5f, 40.25f, 99.0f, 0.0f, -3.5f, 1 | 8, 3 }, vb; std::vector<uint8_t> s4;
        check(RoundTrip(va, vb, &s4) && fabs(vb.health - 72.5f) < 0.006f && fabs(vb.food - 40.25f) < 0.006f && vb.temperature == -3.5f && vb.flags == 9 && vb.deaths == 3, "vitals"); samples.push_back(s4);
        MsgUseItem ua{ "berries" }, ub; std::vector<uint8_t> s5;
        check(RoundTrip(ua, ub, &s5) && ub.item == "berries", "use item"); samples.push_back(s5);
        MsgStudy uya{ 2, 7, { 1.5f, -60000.25f, 3.0f } }, uyb; std::vector<uint8_t> uys;
        check(RoundTrip(uya, uyb, &uys) && uyb.kind == 2 && uyb.id == 7 && uyb.at[1] == -60000.25f, "study (#5327)"); samples.push_back(uys);
        MsgRitualRequest rqa{ "purification" }, rqb; std::vector<uint8_t> rqs;
        check(RoundTrip(rqa, rqb, &rqs) && rqb.id == "purification", "ritual request (#5443)"); samples.push_back(rqs);
        MsgRitualResult rra{ true, "purification", "Purification complete" }, rrb; std::vector<uint8_t> rrs;
        check(RoundTrip(rra, rrb, &rrs) && rrb.done && rrb.id == "purification" && rrb.text == "Purification complete", "ritual result (#5443)"); samples.push_back(rrs);
        MsgGlyphCast gca, gcb; std::vector<uint8_t> gcs;
        gca.strokes = { { { 0, 0 }, { 255, 128 } }, { { 7, 9 } } };
        check(RoundTrip(gca, gcb, &gcs) && gcb.strokes == gca.strokes && gcb.picks.empty(), "glyph cast (#5443)"); samples.push_back(gcs);
        MsgRiftRequest rfa{ 7, NetRiftOp::Travel, 1234567890123ull, 1 }, rfb; std::vector<uint8_t> rfs;
        check(RoundTrip(rfa, rfb, &rfs) && rfb.reqId == 7 && rfb.op == NetRiftOp::Travel && rfb.body == 1234567890123ull && rfb.end == 1, "rift request (#3859)"); samples.push_back(rfs);
        MsgRiftResult rsa{ NetRiftCode::KeystoneDropped, 3, 7, 99, 1, NetPart{ 1, -3, 4, 120, 5, 2 } }, rsb; std::vector<uint8_t> rss;
        check(RoundTrip(rsa, rsb, &rss) && rsb.code == NetRiftCode::KeystoneDropped && rsb.session == 3 && rsb.reqId == 7 && rsb.body == 99 && rsb.end == 1 && rsb.part.x == -3 && rsb.part.z == 120 && rsb.part.material == 2, "rift result (#3859)"); samples.push_back(rss);
        MsgRiftState rta{ true, { { 99, 0, 12, true }, { 99, 1, 0, false } } }, rtb; std::vector<uint8_t> rts;
        check(RoundTrip(rta, rtb, &rts) && rtb.clear && rtb.ends.size() == 2 && rtb.ends[0].plot == 12 && rtb.ends[0].repaired && rtb.ends[1].end == 1 && !rtb.ends[1].repaired, "rift state (#3859)"); samples.push_back(rts);
        MsgRiftRequest rfbad{ 1, NetRiftOp::Complete, 1, 2 }, rfbadb;
        check(!RoundTrip(rfbad, rfbadb), "rift request: an end past 1 is malformed");
        MsgBedUse ba{ "terra", 7, { -3, 12, 40 } }, bb; std::vector<uint8_t> s6;
        check(RoundTrip(ba, bb, &s6) && bb.body == "terra" && bb.plot == 7 && bb.cell[0] == -3 && bb.cell[1] == 12 && bb.cell[2] == 40, "bed use"); samples.push_back(s6);
        MsgGraves ga, gb; ga.graves.push_back({ 7, "terra", DVec3{ 1.5, 60000.25, -3.0 }, "victim", "victim's grave 7", 2, 1795000000 }); std::vector<uint8_t> s7;
        check(RoundTrip(ga, gb, &s7) && gb.graves.size() == 1 && gb.graves[0].id == 7 && gb.graves[0].owner == "victim" && gb.graves[0].style == 2 && gb.graves[0].diedAt == 1795000000 && fabs(gb.graves[0].local.y - 60000.25) < 1e-6, "graves"); samples.push_back(s7);
        { // #865, #866: a dropped pile in the graves list; drops and creative items
            MsgGraves a, b; std::vector<uint8_t> s;
            MsgGraves::Entry e; e.id = 9; e.body = "terra"; e.dropped = true; e.items = { "stone", "oak_log" }; a.graves.push_back(e);
            check(RoundTrip(a, b, &s) && b.graves.size() == 1 && b.graves[0].dropped && b.graves[0].items.size() == 2 && b.graves[0].items[1] == "oak_log", "graves: a dropped pile"); samples.push_back(s);
            MsgDropItems da{ "stone", 250 }, db; std::vector<uint8_t> s2;
            check(RoundTrip(da, db, &s2) && db.item == "stone" && db.centi == 250, "drop items"); samples.push_back(s2);
            { MsgSetGem a{ "weapon_sword", "h=steel;g=wood;b=iron;w=3", "ruby" }, b; std::vector<uint8_t> s; // (#1219)
              check(RoundTrip(a, b, &s) && b.item == a.item && b.data == a.data && b.gem == "ruby", "set gem"); samples.push_back(s); }
            MsgCreativeGive ca{ "diamond", 64 }, cb; std::vector<uint8_t> s3;
            check(RoundTrip(ca, cb, &s3) && cb.item == "diamond" && cb.count == 64, "creative give"); samples.push_back(s3);
        }
        MsgQuestBook qa{ 3, "quest 2\nside_done e0f\nquest_count eat 1.00\n" }, qb; std::vector<uint8_t> s8;
        check(RoundTrip(qa, qb, &s8) && qb.team == 3 && qb.text == qa.text, "quest book"); samples.push_back(s8);
        { // #1886
            MsgTeamStore a{ 7, "section research\ndone smelting\nsection_end\n" }, b; std::vector<uint8_t> s;
            check(RoundTrip(a, b, &s) && b.team == 7 && b.text == a.text, "team store"); samples.push_back(s);
            MsgMapPin pa, pb; std::vector<uint8_t> s2;
            pa.add = false; pa.body = "terra"; pa.name = "Copper hill"; pa.dir[0] = 0.6f; pa.dir[1] = 0.0f; pa.dir[2] = -0.8f;
            check(RoundTrip(pa, pb, &s2) && !pb.add && pb.body == "terra" && pb.name == pa.name && pb.dir[0] == 0.6f && pb.dir[2] == -0.8f, "map pin");
            samples.push_back(s2);
            MsgResearchQueue ra{ 3, "steam_power" }, rb; std::vector<uint8_t> s3;
            check(RoundTrip(ra, rb, &s3) && rb.op == 3 && rb.node == "steam_power", "research queue"); samples.push_back(s3);
        }
        { // #604
            MsgTeamState a, b; std::vector<uint8_t> s;
            a.team = 3; a.name = "alice's_team"; a.invite = "bob's_team";
            a.members = { { "alice", true, true, true, 87.5f, 7, 0 }, { "carol", false, false, false, 0.0f, 0, 172800 } };
            a.claimBudget = 5; a.allies = { "dave's_team" }; // (#828)
            check(RoundTrip(a, b, &s) && b.team == 3 && b.name == a.name && b.invite == a.invite && b.members.size() == 2 && b.members[0].owner && b.members[0].you &&
                  b.members[0].online && fabsf(b.members[0].health - 87.5f) < 0.01f && b.members[1].name == "carol" && !b.members[1].online &&
                  b.members[0].session == 7 && b.members[1].lastSeen == 172800 && b.claimBudget == 5 && b.allies.size() == 1 && b.allies[0] == "dave's_team", "team state");
            samples.push_back(s);
        }
        MsgCraftRequest ca{ 12, "oak_planks", 5, true, true }, cb; std::vector<uint8_t> s9;
        check(RoundTrip(ca, cb, &s9) && cb.recipe == 12 && cb.output == "oak_planks" && cb.count == 5 && cb.useChests && cb.recursive, "craft request (recursive: #946)"); samples.push_back(s9);
        MsgAssembleRequest as{ "tool_pickaxe", "bronze_pick_head", "wood_handle", "leather_binding" }, asb; std::vector<uint8_t> sas;
        check(RoundTrip(as, asb, &sas) && asb.cls == as.cls && asb.head == as.head && asb.handle == as.handle && asb.binding == as.binding, "assemble request (#5589)"); samples.push_back(sas);
        MsgMachineAction ma{ 0x2000000000000003ull, 4, 17, 5, "", 0, 2, 1 }, mb; std::vector<uint8_t> s10;
        check(RoundTrip(ma, mb, &s10) && mb.body == ma.body && mb.plot == 4 && mb.part == 17 && mb.action == 5 && mb.slot == 2 && mb.which == 1, "machine action"); samples.push_back(s10);
        { // #862: into one chest slot
            MsgMachineAction a{ 7, 4, 17, 8, "stone", 12, 31, 0, "", 40 }, b; std::vector<uint8_t> s;
            check(RoundTrip(a, b, &s) && b.action == 8 && b.item == "stone" && b.count == 12 && b.slot == 31 && b.centi == 40, "machine action: into a slot"); samples.push_back(s);
        }
        { // (#1446 2b) a composed item into a chest slot carries its record
            MsgMachineAction a{ 7, 4, 17, 8, "tool_pickaxe", 1, 3, 0, "head=bronze;handle=wood;binding=leather;q=100;w=12" }, b; std::vector<uint8_t> s;
            check(RoundTrip(a, b, &s) && b.item == "tool_pickaxe" && b.data == a.data, "machine action: with data"); samples.push_back(s);
            MsgMachineAction bad = a, rb; bad.data = "head=bronze;=x;;";
            check(!RoundTrip(bad, rb), "machine action: a bad record is refused");
        }
        MsgMachineView va2, vb2; va2.body = 9; va2.plot = 2; va2.part = 3; va2.view.status = MachineStatus::Working; va2.view.progress = 40; va2.view.duration = 120;
        va2.view.runLine = "fill 3/8"; va2.view.inSlots = { { "iron_ore", 3 }, { "", 0 } }; va2.view.inCenti = { 25, 0 }; va2.view.outSlots = { { "iron_ingot", 2 } }; va2.view.hasFuelSlot = true; va2.view.fuelSlot = { "coal", 5 }; va2.view.hotOutputs = true; va2.view.canLight = true; va2.view.fire = kFireOut; va2.view.mode = 1; va2.view.pick = "lv_pack"; va2.view.depositLeft = 4321; va2.view.alt = "packed_coke"; va2.view.valid = true;
        std::vector<uint8_t> s11;
        check(RoundTrip(va2, vb2, &s11) && vb2.view.status == MachineStatus::Working && vb2.view.progress == 40 && vb2.view.inSlots.size() == 2 && vb2.view.inCenti.size() == 2 && vb2.view.inCenti[0] == 25 && vb2.view.inSlots[0].first == "iron_ore"
              && vb2.view.runLine == "fill 3/8" && vb2.view.outSlots[0].second == 2 && vb2.view.fuelSlot.first == "coal" && vb2.view.hotOutputs && vb2.view.canLight && vb2.view.fire == kFireOut && vb2.view.mode == 1 && vb2.view.pick == "lv_pack" && vb2.view.depositLeft == 4321 && vb2.view.alt == "packed_coke" && vb2.view.valid, "machine view"); samples.push_back(s11);
        { // (#1446 2b) a slot's record rides along, sparse
            MsgMachineView a = va2, b; a.view.inSlots = { { "iron_ore", 3 }, { "tool_pickaxe", 1 }, { "", 0 } }; a.view.inData = { "", "head=bronze;w=4", "" }; std::vector<uint8_t> s;
            check(RoundTrip(a, b, &s) && b.view.inData.size() == 3 && b.view.inData[0].empty() && b.view.inData[1] == "head=bronze;w=4" && b.view.inData[2].empty(), "machine view: slot data"); samples.push_back(s);
            MsgMachineView o = a, ob; o.view.outSlots = { { "", 0 }, { "weapon_sword", 1 } }; o.view.outData = { "", "h=steel;q=106" }; std::vector<uint8_t> so; // (#1446 2c)
            check(RoundTrip(o, ob, &so) && ob.view.outData.size() == 2 && ob.view.outData[0].empty() && ob.view.outData[1] == "h=steel;q=106" && ob.view.inData[1] == "head=bronze;w=4", "machine view: output data"); samples.push_back(so);
        }
        MsgMachineStates sa{ 9, 2, { 3, 5, 8 }, {}, { 3, 8 }, { 8 }, { 100, 50, 0 } }, sb; std::vector<uint8_t> s12;
        check(RoundTrip(sa, sb, &s12) && sb.working.size() == 3 && sb.working[2] == 8 && sb.stalled.size() == 2 && sb.unpowered.size() == 1 && sb.rates.size() == 3 && sb.rates[1] == 50 && sb.rates[2] == 0, "machine states"); samples.push_back(s12);
        { // (#1735) belts
            MsgBeltSnapshot ba, bb; ba.body = 9; ba.plot = 2; ba.snap.epoch = 7; ba.snap.step = 12345;
            ConduitRun run; run.id = 4; run.kind = ConduitKind::Belt; run.material = "basic"; run.size = kBeltWidth; run.points = { { 0, 8, 2 }, { 40, 8, 2 }, { 40, 8, -6 } };
            BeltLine l = Belt_MakeLine(run, 6);
            Belt_TryInsert(l, 3, 0); Belt_TryInsert(l, 5, 100); l.end = BeltEnd::Belt; l.outLine = 0; l.outPos = 16; l.asleep = true;
            ba.snap.runs = { run }; ba.snap.lines = { l }; ba.names = { { 3, "stone" }, { 5, "iron_ore" } };
            ConduitRun tr = run; tr.kind = ConduitKind::Tube; tr.material = "tube"; tr.size = 2; // (#3814)
            TubeLine tl = Tube_MakeLine(tr, 4);
            Tube_TryInsert(tl, { 3, 0, 1 }, 0); Tube_TryInsert(tl, { 5, 0, -1 }, 40);
            tl.end = TubeEnd::Out; tl.outs = { { 0, -1, 16 } }; tl.filter = { 3, 5 }; tl.rr = 7; tl.wait = 3; tl.asleep = true;
            ba.snap.tubeRuns = { tr }; ba.snap.tubes = { tl };
            std::vector<uint8_t> sb1;
            check(RoundTrip(ba, bb, &sb1) && bb.snap.epoch == 7 && bb.snap.step == 12345 && bb.snap.runs.size() == 1 && bb.snap.runs[0].points.size() == 3 && bb.snap.runs[0].points[2].z == -6
                  && bb.snap.lines.size() == 1 && Belt_Checksum(bb.snap.lines[0]) == Belt_Checksum(l) && bb.snap.lines[0].asleep && bb.snap.lines[0].outPos == 16 && bb.snap.lines[0].end == BeltEnd::Belt
                  && bb.names.size() == 2 && bb.names[1].second == "iron_ore"
                  && bb.snap.tubes.size() == 1 && bb.snap.tubeRuns.size() == 1 && bb.snap.tubeRuns[0].kind == ConduitKind::Tube && Tube_Checksum(bb.snap.tubes[0]) == Tube_Checksum(tl)
                  && bb.snap.tubes[0].asleep && bb.snap.tubes[0].filter == tl.filter && bb.snap.tubes[0].outs.size() == 1 && bb.snap.tubes[0].outs[0].pos == 16, "belt snapshot"); samples.push_back(sb1);
            MsgBeltSteps ta, tb; ta.body = 9; ta.plot = 2; ta.epoch = 7; ta.first = 12346; ta.checksum = 0xDEADBEEFu;
            BeltSyncStep e1; e1.wakes = { 0, 3 }; e1.loads = { { 1, 5 } }; e1.takes = { 2 };
            e1.tubeWakes = { 2 }; e1.tubeLoads = { { 0, 5, 12 }, { 1, 3, -1 } }; e1.tubeSinks = { 0, 4 }; e1.tubeCans = { 7 }; // (#3814)
            ta.steps = { e1, BeltSyncStep{} }; ta.names = { { 5, "iron_ore" } };
            std::vector<uint8_t> sb2;
            check(RoundTrip(ta, tb, &sb2) && tb.epoch == 7 && tb.first == 12346 && tb.steps.size() == 2 && tb.steps[0] == e1 && tb.steps[1] == BeltSyncStep{} && tb.checksum == 0xDEADBEEFu && tb.names.size() == 1, "belt steps"); samples.push_back(sb2);
            MsgBeltResync ra{ 9, 2 }, rb; std::vector<uint8_t> sb3;
            check(RoundTrip(ra, rb, &sb3) && rb.body == 9 && rb.plot == 2, "belt resync"); samples.push_back(sb3);
        }
        MsgPlantAction pa{ 2, 0x2000000000000003ull, 0x0102030405060708ull, 12.25f, 60001.5f, -3.75f, "grain_seeds" }, pb; std::vector<uint8_t> s13;
        check(RoundTrip(pa, pb, &s13) && pb.action == 2 && pb.body == pa.body && pb.plant == pa.plant && pb.x == 12.25f && pb.y == 60001.5f && pb.z == -3.75f && pb.seed == "grain_seeds", "plant action"); samples.push_back(s13);
        MsgPlants la{ 5, 3, { { 0xFFEEDDCCBBAA9988ull, 12345.25 }, { 7, 0.5 } } }, lb; std::vector<uint8_t> s14;
        check(RoundTrip(la, lb, &s14) && lb.body == 5 && lb.session == 3 && lb.removed.size() == 2 && lb.removed[0].first == 0xFFEEDDCCBBAA9988ull && lb.removed[0].second == 12345.25, "plants"); samples.push_back(s14);
        MsgClaims ka, kb; NetClaim kc; kc.id = 7; kc.team = 3; kc.teamName = "rangers"; kc.colour = 0x3C8CE0u; kc.body = 0x2000000000000001ull; kc.centre[0] = 1.5f; kc.centre[1] = 60000.25f; kc.radius = 400.0f; kc.flags = 2; ka.claims.push_back(kc); std::vector<uint8_t> s16;
        check(RoundTrip(ka, kb, &s16) && kb.claims.size() == 1 && kb.claims[0].teamName == "rangers" && kb.claims[0].colour == 0x3C8CE0u && kb.claims[0].body == kc.body && kb.claims[0].centre[1] == 60000.25f && kb.claims[0].radius == 400.0f && kb.claims[0].flags == 2, "claims"); samples.push_back(s16);
        MsgFarmFields fa, fb; fa.body = 5; fa.fields = { { 1.5f, 60000.25f, -2.0f, "grain", 0.5f }, { 2.0f, 60000.3f, -2.0f, "roots", 1.0f } }; std::vector<uint8_t> s15;
        check(RoundTrip(fa, fb, &s15) && fb.fields.size() == 2 && fb.fields[1].crop == "roots" && fb.fields[1].growth == 1.0f && fabsf(fb.fields[0].growth - 0.5f) < 1e-4f && fb.fields[0].y == 60000.25f, "farm fields"); samples.push_back(s15);
    }
    { MsgRoster a, b; a.players = { { 1, "alice", PlayerPublicId("uuid-alice") }, { 7, "bob", PlayerPublicId("uuid-bob") } }; std::vector<uint8_t> s; check(RoundTrip(a, b, &s) && b.players.size() == 2 && b.players[1].session == 7 && b.players[1].name == "bob" && b.players[0].publicId == PlayerPublicId("uuid-alice") && b.players[1].publicId == PlayerPublicId("uuid-bob"), "roster"); samples.push_back(s); }
    { MsgSkillState a{ "skill_xp mining 2478.5\nperk quick_pick 2\n" }, b; std::vector<uint8_t> s; check(RoundTrip(a, b, &s) && b.text == a.text, "skill state (#920)"); samples.push_back(s); }
    { MsgMagicState a{ "magic_sight 1 0 0 0\nmagic_pool 62.5 100\n" }, b; std::vector<uint8_t> s; check(RoundTrip(a, b, &s) && b.text == a.text, "magic state (#2400)"); samples.push_back(s); }
    { // (#2592) tome pages: the round trip, and the malformed cases (an empty or over-long page id, too many pages)
        MsgTomeUnlock a{ "first_sight" }, b; std::vector<uint8_t> s; check(RoundTrip(a, b, &s) && b.page == "first_sight", "tome unlock (#2592)"); samples.push_back(s);
        MsgResearchSpend ra{ "iron_ingot" }, rb; std::vector<uint8_t> rs; check(RoundTrip(ra, rb, &rs) && rb.item == "iron_ingot", "research spend (#5327)"); samples.push_back(rs);
        MsgResearchSpend re{ "" }, reo; check(!RoundTrip(re, reo), "research spend: an empty item is malformed");
        MsgTomeUnlock e{ "" }, eo; check(!RoundTrip(e, eo), "tome unlock: an empty page id is malformed");
        NetWriter lw; Id(lw, NetMsg::TomeUnlock); lw.str(std::string(kMaxTomePageId + 1, 'a'));
        NetReader lr(lw.bytes.data() + 1, lw.bytes.size() - 1); MsgTomeUnlock lo; check(!NetRead(lr, lo), "tome unlock: a page id over 32 characters is malformed");
        MsgTomePages pa{ 7, { "first_sight", "spellcraft", "bound_moments" } }, pb; std::vector<uint8_t> s2;
        check(RoundTrip(pa, pb, &s2) && pb.version == 7 && pb.pages == pa.pages, "tome pages (#2592)"); samples.push_back(s2);
        MsgTomePages ea{ 1, {} }, eb; check(RoundTrip(ea, eb) && eb.pages.empty() && eb.version == 1, "tome pages: an empty set");
        NetWriter cw; Id(cw, NetMsg::TomePages); cw.u32(1); cw.varu(kMaxTomePages + 1);
        NetReader cr(cw.bytes.data() + 1, cw.bytes.size() - 1); MsgTomePages co; check(!NetRead(cr, co), "tome pages: a count over the cap is malformed");
    }
    { // (#2595) focus edit: the round trip, and the malformed cases
        MsgFocusEdit a{ "wand", 7, 1, "g1/rt@1_4,to@8_4,bu@15_4/0.0-1,1.0-2" }, b; std::vector<uint8_t> s;
        check(RoundTrip(a, b, &s) && b.item == "wand" && b.book == 7 && b.slot == 1 && b.program == "g1/rt@1_4,to@8_4,bu@15_4/0.0-1,1.0-2", "focus edit");
        samples.push_back(s);
        MsgFocusEdit e{ "wand", 0, 0, "" }, eo; check(RoundTrip(e, eo) && eo.item == "wand" && eo.book == 0 && eo.slot == 0 && eo.program.empty(), "focus edit: an empty program is valid");
        NetWriter lw; Id(lw, NetMsg::FocusEdit); lw.str(std::string(kMaxFocusItemId + 1, 'a'));
        NetReader lr(lw.bytes.data() + 1, lw.bytes.size() - 1); MsgFocusEdit lo; check(!NetRead(lr, lo), "focus edit: an item over 32 characters is malformed");
        MsgFocusEdit sa{ "wand", 7, 6, "g1/rt@1_4,to@8_4,bu@15_4/0.0-1,1.0-2" }, sb; check(!RoundTrip(sa, sb), "focus edit: slot 6 is malformed");
        NetWriter lw2; Id(lw2, NetMsg::FocusEdit); lw2.str("wand"); lw2.u32(7); lw2.u8(1); lw2.str(std::string(401, 'a'));
        NetReader lr2(lw2.bytes.data() + 1, lw2.bytes.size() - 1); MsgFocusEdit lo2; check(!NetRead(lr2, lo2), "focus edit: a program over 400 characters is malformed");
        NetWriter lw3; Id(lw3, NetMsg::FocusEdit); lw3.str(std::string(33, 'a'));
        NetReader lr3(lw3.bytes.data() + 1, lw3.bytes.size() - 1); MsgFocusEdit lo3; check(!NetRead(lr3, lo3), "focus edit: an item over 32 characters is malformed");
        NetWriter lw4; Id(lw4, NetMsg::FocusEdit); lw4.str("wand"); lw4.u32(7); lw4.u8(1); lw4.str("G1/RT@1_4");
        NetReader lr4(lw4.bytes.data() + 1, lw4.bytes.size() - 1); MsgFocusEdit lo4; check(!NetRead(lr4, lo4), "focus edit: a program with an uppercase letter is malformed");
    }
    { // (#2920) the spell library messages
        MsgSpellLibraryEdit a{ 1, 0, "my burn", "g1/rt/" }, b; std::vector<uint8_t> s;
        check(RoundTrip(a, b, &s) && b.scope == 1 && b.op == 0 && b.name == "my burn" && b.program == "g1/rt/", "spell library edit");
        samples.push_back(s);
        MsgSpellLibraryEdit sc{ 2, 0, "x", "" }, o; check(!RoundTrip(sc, o), "spell library edit: scope 2 is malformed");
        MsgSpellLibraryEdit nn{ 0, 1, "", "" }; check(!RoundTrip(nn, o), "spell library edit: no name is malformed");
        MsgSpellLibraryEdit up{ 0, 0, "x", "G1" }; check(!RoundTrip(up, o), "spell library edit: a program with an uppercase letter is malformed");
        MsgSpellLibrary la{ "version 1\n" }, lb; std::vector<uint8_t> ls;
        check(RoundTrip(la, lb, &ls) && lb.text == "version 1\n", "spell library");
        samples.push_back(ls);
    }
    { // (#2595) focus slot: the round trip, and the malformed cases
        MsgFocusSlot a{ 7, 5, "g1/rt/" }, b; std::vector<uint8_t> s;
        check(RoundTrip(a, b, &s) && b.book == 7 && b.slot == 5 && b.program == "g1/rt/", "focus slot");
        samples.push_back(s);
        MsgFocusSlot e{ 0, 0, "" }, eo; check(!RoundTrip(e, eo), "focus slot: book 0 is malformed");
        MsgFocusSlot sa{ 7, 6, "g1/rt/" }, sb; check(!RoundTrip(sa, sb), "focus slot: slot 6 is malformed");
        NetWriter cw; Id(cw, NetMsg::FocusSlot); cw.u32(7); cw.u8(5); cw.str(std::string(401, 'a'));
        NetReader cr(cw.bytes.data() + 1, cw.bytes.size() - 1); MsgFocusSlot co; check(!NetRead(cr, co), "focus slot: a program over 400 characters is malformed");
    }
    { // (#2597) the cast messages: the round trips, their fixed sizes (spec 5.1: 17, 15 and 51 bytes after the id) and the malformed cases
        MsgCastRequest a{ 9, 7, 5, 0x1122334455667788ull }, b; std::vector<uint8_t> s;
        check(RoundTrip(a, b, &s) && b.seq == 9 && b.book == 7 && b.slot == 5 && b.hint == 0x1122334455667788ull && s.size() == 1 + 17, "cast request (#2597)");
        samples.push_back(s);
        MsgCastRequest bad{ 9, 7, 6, 0 }, bo; check(!RoundTrip(bad, bo), "cast request: slot 6 is malformed");
        MsgCastResult ra{ 9, (uint8_t)NetCastOutcome::Cast, 0, 120, 0, 1, 2, 500, kNetCastBacklash }, rb; std::vector<uint8_t> rs;
        check(RoundTrip(ra, rb, &rs) && rb.seq == 9 && rb.outcome == 1 && rb.reason == 0 && rb.spentTenths == 120 && rb.refundTenths == 0 && rb.pos == 1 &&
              rb.steps == 2 && rb.waitMs == 500 && rb.flags == kNetCastBacklash && rs.size() == 1 + 15, "cast result (#2597)");
        samples.push_back(rs);
        MsgCastResult ro{ 9, (uint8_t)NetCastOutcome::Count, 0, 0, 0, 0, 0, 0, 0 }, rob; check(!RoundTrip(ro, rob), "cast result: an unknown outcome is malformed");
        MsgCastResult rr{ 9, (uint8_t)NetCastOutcome::Refused, kNetCastReasons, 0, 0, 0, 0, 0, 0 }, rrb; check(!RoundTrip(rr, rrb), "cast result: an unknown reason is malformed");
        MsgCastResult rf{ 9, (uint8_t)NetCastOutcome::Cast, 0, 0, 0, 0, 0, 0, 4 }, rfb; check(!RoundTrip(rf, rfb), "cast result: an unknown flag is malformed");
        MsgSpellFx fa{ 77, kNetSpellFxLight, { 'l', 'i' }, 2ull, 1.25, 60001.5, -4.0, 0xABCDEFull, 60, 200 }, fb; std::vector<uint8_t> fs;
        check(RoundTrip(fa, fb, &fs) && fb.castId == 77 && fb.kind == kNetSpellFxLight && fb.code[0] == 'l' && fb.code[1] == 'i' && fb.body == 2ull && fb.x == 1.25 &&
              fb.y == 60001.5 && fb.z == -4.0 && fb.target == 0xABCDEFull && fb.a == 60 && fb.b == 200 && fs.size() == 1 + 51, "spell fx (#2597)");
        samples.push_back(fs);
        MsgSpellFx fk{ 78, kNetSpellFxBurst, { 'c', 'h' }, 2ull, 1.0, 2.0, 3.0, 0ull, 40, 0 }, fkb; // (#2808) a burst's ring: the same fields
        check(RoundTrip(fk, fkb) && fkb.kind == kNetSpellFxBurst && fkb.code[0] == 'c' && fkb.code[1] == 'h' && fkb.a == 40 && fkb.z == 3.0, "spell fx: kind 2, a burst");
        MsgSpellFx fu = fa, fub; fu.kind = 200; check(RoundTrip(fu, fub) && fub.kind == 200, "spell fx: an unknown kind still parses (the client ignores it)");
        MsgSpellFx fn = fa, fnb; fn.x = std::nan(""); check(!RoundTrip(fn, fnb), "spell fx: a position that is not a number is malformed");
        MsgSpellFx ff = fa, ffb; ff.y = 1e12; check(!RoundTrip(ff, ffb), "spell fx: a position far outside any body is malformed");
        // (#3945) a dungeon trap event: the fields round-trip; pos quantises to 1 mm, so within 0.001 m
        {
            MsgTrapFx fa{ 0, 77, 5, 12, { 0.5, 1.0, 0.5 }, 3.5, {}, {} }, fb; std::vector<uint8_t> fs;
            check(RoundTrip(fa, fb, &fs) && fb.kind == 0 && fb.body == 77 && fb.plot == 5 && fb.part == 12 &&
                  std::fabs(fb.at.x - 0.5) < 0.001 && std::fabs(fb.at.y - 1.0) < 0.001 && std::fabs(fb.at.z - 0.5) < 0.001 && fb.top == 3.5f, "trap fx (#3945)");
            samples.push_back(fs);
            MsgTrapFx bad{ 2, 77, 5, 12, {}, 0.0f, {}, {} }, bb;
            check(!RoundTrip(bad, bb), "trap fx: kind 2 is malformed (#3945)");
        }
    }
    { MsgSkillSpend a{ "quick_pick" }, b; std::vector<uint8_t> s; check(RoundTrip(a, b, &s) && b.perk == "quick_pick", "skill spend (#920)"); samples.push_back(s); }
    { MsgPickupRules a{ { { "stone", 200 }, { "dirt", 0 } } }, b; std::vector<uint8_t> s; check(RoundTrip(a, b, &s) && b.rules == a.rules, "pickup rules (#5637)"); samples.push_back(s);
      MsgPickupRules none, nb; check(RoundTrip(none, nb) && nb.rules.empty(), "pickup rules: an empty set clears (#5637)");
      MsgPickupRules big{ { { "stone", 2000000 } } }, bb; check(!RoundTrip(big, bb), "pickup rules: a count past a million is malformed (#5637)");
      MsgPickupRules full, fb; for (int i = 0; i < 100; ++i) full.rules.emplace_back(std::string(kNetPickupItemMax - 3, 'x') + std::to_string(100 + i), 1000000u);
      std::vector<uint8_t> fs; check(RoundTrip(full, fb, &fs) && fb.rules.size() == kNetPickupRulesMax && fs.size() <= 4096, "pickup rules: a full set fits a client message (#5637)"); }
    { MsgSkillSlot a{ "duellist", false }, b; std::vector<uint8_t> s; check(RoundTrip(a, b, &s) && b.perk == "duellist" && !b.slot, "skill slot (#3377)"); samples.push_back(s);
      MsgSkillSlot on{ "duellist", true }, onb; check(RoundTrip(on, onb) && onb.slot, "skill slot: slot on (#3377)");
      MsgSkillSlot none{ "", true }, nb; check(!RoundTrip(none, nb), "skill slot: an empty perk id is malformed (#3377)"); }
    { MsgGearBench a{ 2, "weapon_sword", "h=bronze;g=wood;b=bronze", "dmg_pct" }, b; std::vector<uint8_t> s; check(RoundTrip(a, b, &s) && b.op == 2 && b.item == "weapon_sword" && b.data == "h=bronze;g=wood;b=bronze" && b.affix == "dmg_pct", "gear bench (#3353)"); samples.push_back(s);
      MsgGearBench bad3{ 7, "weapon_sword", "h=bronze;g=wood;b=bronze", "dmg_pct" }, b3; check(!RoundTrip(bad3, b3), "gear bench: op 7 is malformed (#3353)");
      MsgGearBench tr{ 5, "weapon_sword", "h=bronze;g=wood;b=bronze;r=2;a=dmg_pct:100", "", "weapon_sword", "h=iron;g=wood;b=iron" }, trb; check(RoundTrip(tr, trb) && trb.op == 5 && trb.item == tr.item && trb.data == tr.data && trb.item2 == "weapon_sword" && trb.data2 == "h=iron;g=wood;b=iron" && trb.affix.empty(), "gear bench: op 5 transfer carries the target record (#3354)");
      MsgGearBench tre{ 5, "weapon_sword", "h=bronze;g=wood;b=bronze;r=2;a=dmg_pct:100", "", "", "h=iron;g=wood;b=iron" }, treb; check(!RoundTrip(tre, treb), "gear bench: op 5 with an empty target item is malformed (#3354)");
      MsgGearBench trb2{ 5, "weapon_sword", "h=bronze;g=wood;b=bronze;r=2;a=dmg_pct:100", "", "weapon_sword", "not a record" }, trbb; check(!RoundTrip(trb2, trbb), "gear bench: op 5 with a bad target record is malformed (#3354)");
      MsgGearBench plain4{ 4, "weapon_sword", "h=bronze;g=wood;b=bronze", "", "ignored", "ignored" }, p4; check(RoundTrip(plain4, p4) && p4.item2.empty() && p4.data2.empty(), "gear bench: ops 1-4 do not carry a target record (#3354)");
      MsgGearBench rr{ 3, "weapon_sword", "h=bronze;g=wood;b=bronze", "" }, rrb; check(RoundTrip(rr, rrb) && rrb.op == 3 && rrb.affix.empty(), "gear bench: op 3 reroll needs no affix (#3354)");
      MsgGearBench rs{ 4, "weapon_sword", "h=bronze;g=wood;b=bronze", "" }, rsb; check(RoundTrip(rs, rsb) && rsb.op == 4, "gear bench: op 4 raise needs no affix (#3354)");
      MsgGearBench rsEmpty{ 4, "", "h=bronze;g=wood;b=bronze", "" }, rse; check(!RoundTrip(rsEmpty, rse), "gear bench: op 4 with an empty item is malformed (#3354)");
      MsgGearBench sk{ 6, "weapon_sword", "h=bronze;g=wood;b=bronze", "" }, skb; check(RoundTrip(sk, skb) && skb.op == 6 && skb.affix.empty(), "gear bench: op 6 socket needs no affix (#3354)");
      MsgGearBench bad0{ 0, "weapon_sword", "h=bronze;g=wood;b=bronze", "dmg_pct" }, b0; check(!RoundTrip(bad0, b0), "gear bench: op 0 is malformed (#3353)");
      MsgGearBench empty{ 1, "", "h=bronze;g=wood;b=bronze", "" }, be; check(!RoundTrip(empty, be), "gear bench: an empty item is malformed (#3353)");
      MsgGearBench noaffix{ 2, "weapon_sword", "h=bronze;g=wood;b=bronze", "" }, ba; check(!RoundTrip(noaffix, ba), "gear bench: op 2 with an empty affix is malformed (#3353)"); }
    { MsgLoadout a{ 3, "stone_pickaxe", true, 2, 0xD04A2Fu }, b; std::vector<uint8_t> s; check(RoundTrip(a, b, &s) && b.session == 3 && b.held == "stone_pickaxe" && b.headlamp && b.suitTier == 2 && b.suitColor == 0xD04A2Fu, "loadout"); samples.push_back(s); }
    { // (#333) the fluid lockstep wire
        MsgFluidStamp a{ 4242, 0x1234567890abcdefull }, b; std::vector<uint8_t> s; check(RoundTrip(a, b, &s) && b.tick == 4242 && b.hash == 0x1234567890abcdefull, "fluid stamp"); samples.push_back(s);
        MsgFluidMismatch ma{ 4242, 0xfedcba9876543210ull }, mb; std::vector<uint8_t> ms; check(RoundTrip(ma, mb, &ms) && mb.tick == 4242 && mb.localHash == 0xfedcba9876543210ull, "fluid mismatch"); samples.push_back(ms);
        MsgFluidResyncWant wa{ 99 }, wb; std::vector<uint8_t> ws; check(RoundTrip(wa, wb, &ws) && wb.tick == 99, "fluid resync want"); samples.push_back(ws);
        MsgFluidState st{ 1234567890123ull, 4242, 64, 200, { 1, 2, 3, 4 } }, stb; std::vector<uint8_t> ss; check(RoundTrip(st, stb, &ss) && stb.body == 1234567890123ull && stb.tick == 4242 && stb.offset == 64 && stb.total == 200 && stb.bytes.size() == 4, "fluid state"); samples.push_back(ss);
        { MsgTreePlants ta{ true, { { 5, 77, 2, 12.5, true }, { 5, 78, 0, 3.0, false } } }, tb; std::vector<uint8_t> ts; check(RoundTrip(ta, tb, &ts) && tb.clear && tb.plants.size() == 2 && !tb.plants[1].added, "tree plants"); samples.push_back(ts); } // (#4325)
        MsgFluidAction ac{ 4242, 7, 2, { 9, 8, 7 } }, acb; std::vector<uint8_t> as; check(RoundTrip(ac, acb, &as) && acb.tick == 4242 && acb.seq == 7 && acb.kind == 2 && acb.payload.size() == 3, "fluid action"); samples.push_back(as);
    }
    // Every message cut short anywhere must not read as valid; garbage must never crash a reader.
    int truncValid = 0, truncTotal = 0;
    for (const auto& s : samples)
        for (size_t n = 0; n < s.size(); ++n) { ++truncTotal; if (ParseAny(std::vector<uint8_t>(s.begin(), s.begin() + n))) ++truncValid; }
    char what[96];
    snprintf(what, sizeof what, "a message cut short reads as valid (%d of %d cuts)", truncValid, truncTotal);
    check(truncValid == 0, what);
    std::mt19937 rng(1234);
    int fuzzValid = 0;
    for (int i = 0; i < 20000; ++i) {
        std::vector<uint8_t> b(rng() % 64);
        for (auto& x : b) x = (uint8_t)rng();
        if (!b.empty() && (i & 1)) b[0] = (uint8_t)(1 + rng() % ((uint8_t)NetMsg::Count - 1)); // half with a real id
        if (ParseAny(b)) ++fuzzValid;
        // and mutate a real message: a flipped byte must parse or fail cleanly
        std::vector<uint8_t> m = samples[i % samples.size()];
        m[rng() % m.size()] ^= (uint8_t)(1u << (rng() % 8));
        ParseAny(m);
    }
    printf("bench: netproto: %zu message kinds round-trip; %d truncations, %d read as valid; 20000 random buffers (%d happened to parse) and 20000 bit flips read without a crash: %s\n",
           samples.size(), truncTotal, truncValid, fuzzValid, ok ? "PASS" : "FAIL");
    return ok;
}

// (#349) whether a message parses with its reader - the server's guard counts the ones that don't
bool NetWellFormed(const std::vector<uint8_t>& bytes) { return ParseAny(bytes); }

// ---- #334 animals ----
void NetWrite(NetWriter& w, const MsgAnimals& m) {
    Id(w, NetMsg::Animals);
    w.u32(m.tick);
    const size_t n = std::min<size_t>(m.entries.size(), 256), k = std::min<size_t>(m.removed.size(), 256);
    w.varu(n);
    for (size_t i = 0; i < n; ++i) {
        const MsgAnimals::Entry& e = m.entries[i];
        w.varu(e.netId); w.u8(e.species); w.varu(e.body); w.pos(e.pos); w.angle(e.heading); w.u8(e.state);
        w.u16((uint16_t)std::clamp((int)std::lround(e.health * 10.0f), 0, 65535)); w.u8((uint8_t)std::clamp((int)std::lround(e.age * 255.0f), 0, 255)); w.u8(e.flags);
    }
    w.varu(k);
    for (size_t i = 0; i < k; ++i) w.varu(m.removed[i]);
}
bool NetRead(NetReader& r, MsgAnimals& m) {
    m.tick = r.u32();
    const uint64_t n = r.varu();
    if (n > 256) r.ok = false;
    m.entries.clear();
    for (uint64_t i = 0; i < n && r.ok; ++i) {
        MsgAnimals::Entry e;
        e.netId = r.varu(); e.species = r.u8(); e.body = r.varu(); e.pos = r.pos(); e.heading = r.angle(); e.state = r.u8();
        e.health = r.u16() / 10.0f; e.age = r.u8() / 255.0f; e.flags = r.u8();
        if (e.state > 5) r.ok = false;
        m.entries.push_back(e);
    }
    const uint64_t k = r.varu();
    if (k > 256) r.ok = false;
    m.removed.clear();
    for (uint64_t i = 0; i < k && r.ok; ++i) m.removed.push_back(r.varu());
    return Done(r);
}
void NetWrite(NetWriter& w, const MsgAnimalHit& m) { Id(w, NetMsg::AnimalHit); w.varu(m.netId); w.u8(m.action); w.u8(m.flags); w.str(m.item.substr(0, 64)); w.str(m.data.substr(0, 255)); } // (#1509) flags; (#3472) the held copy's record
bool NetRead(NetReader& r, MsgAnimalHit& m) { m.netId = r.varu(); m.action = r.u8(); m.flags = r.u8(); m.item = r.str(64); m.data = r.str(255); if (m.action > 2 || m.flags > 3 || !ItemData::Valid(m.data)) r.ok = false; return Done(r); } // (#1509); (#3472) a malformed record is a malformed message
// (#1343, #1364) Creature shots and events.
void NetWrite(NetWriter& w, const MsgCreatureFx& m) {
    Id(w, NetMsg::CreatureFx);
    const size_t ns = std::min<size_t>(m.shots.size(), 64), ne = std::min<size_t>(m.ended.size(), 64), nv = std::min<size_t>(m.events.size(), 64);
    w.varu(ns);
    for (size_t i = 0; i < ns; ++i) {
        const MsgCreatureFx::Shot& s = m.shots[i];
        w.u32(s.id); w.varu(s.body); w.pos(s.pos); w.f32(s.vel.x); w.f32(s.vel.y); w.f32(s.vel.z); w.u8(s.kind); w.varu(s.owner);
    }
    w.varu(ne);
    for (size_t i = 0; i < ne; ++i) w.u32(m.ended[i]);
    w.varu(nv);
    for (size_t i = 0; i < nv; ++i) {
        const MsgCreatureFx::Event& e = m.events[i];
        w.varu(e.netId); w.u8(e.kind); w.u8(e.species); w.varu(e.body); w.pos(e.pos);
    }
}
bool NetRead(NetReader& r, MsgCreatureFx& m) {
    m.shots.clear(); m.ended.clear(); m.events.clear();
    const uint64_t ns = r.varu();
    if (ns > 64) r.ok = false;
    for (uint64_t i = 0; i < ns && r.ok; ++i) {
        MsgCreatureFx::Shot s;
        s.id = r.u32(); s.body = r.varu(); s.pos = r.pos(); s.vel.x = r.f32(); s.vel.y = r.f32(); s.vel.z = r.f32(); s.kind = r.u8(); s.owner = r.varu();
        if (s.kind >= kNetShotKinds || !(std::fabs(s.vel.x) < 200.0f && std::fabs(s.vel.y) < 200.0f && std::fabs(s.vel.z) < 200.0f)) r.ok = false;
        m.shots.push_back(s);
    }
    const uint64_t ne = r.varu();
    if (ne > 64) r.ok = false;
    for (uint64_t i = 0; i < ne && r.ok; ++i) m.ended.push_back(r.u32());
    const uint64_t nv = r.varu();
    if (nv > 64) r.ok = false;
    for (uint64_t i = 0; i < nv && r.ok; ++i) {
        MsgCreatureFx::Event e;
        e.netId = r.varu(); e.kind = r.u8(); e.species = r.u8(); e.body = r.varu(); e.pos = r.pos();
        if (e.kind > 4) r.ok = false;
        m.events.push_back(e);
    }
    return Done(r);
}
void NetWrite(NetWriter& w, const MsgDamage& m) {
    Id(w, NetMsg::Damage);
    w.f32(m.amount); w.u8(m.kind); w.boolean(m.hasSource); w.varu(m.body); w.pos(m.local); w.f32(m.knockback); w.varu(m.sourceId);
    w.f32(m.dealt); w.u8(m.type); w.u8(m.extraType); w.f32(m.extraAmount); w.u8(m.outcome);
    w.f32(m.knockX); w.f32(m.knockY); w.f32(m.knockZ); w.u8(m.hitFx);
    w.u8(m.status); w.u8(m.shot); w.u8(m.stagger);
}
bool NetRead(NetReader& r, MsgDamage& m) {
    m.amount = r.f32(); m.kind = r.u8(); m.hasSource = r.boolean(); m.body = r.varu(); m.local = r.pos(); m.knockback = r.f32(); m.sourceId = r.varu();
    m.dealt = r.f32(); m.type = r.u8(); m.extraType = r.u8(); m.extraAmount = r.f32(); m.outcome = r.u8();
    m.knockX = r.f32(); m.knockY = r.f32(); m.knockZ = r.f32(); m.hitFx = r.u8();
    m.status = r.u8(); m.shot = r.u8(); m.stagger = r.u8();
    if (!(m.amount >= 0.0f && m.amount < 1000.0f) || !(m.knockback >= 0.0f && m.knockback < 100.0f)
        || !(m.dealt >= 0.0f && m.dealt < 1000.0f) || !(m.extraAmount >= 0.0f && m.extraAmount < 1000.0f)
        || m.type > 6 || m.extraType > 6 || m.outcome > 7
        || !(m.knockX > -100.0f && m.knockX < 100.0f) || !(m.knockY > -100.0f && m.knockY < 100.0f)
        || !(m.knockZ > -100.0f && m.knockZ < 100.0f) || m.hitFx > 4 || m.status > 5 || m.shot > 3 || m.stagger > 1) r.ok = false;
    return Done(r);
}
void NetWrite(NetWriter& w, const MsgHitResult& m) { // (#3391)
    Id(w, NetMsg::HitResult); w.varu(m.netId); w.varu(m.body); w.pos(m.pos); w.f32(m.dealt); w.f32(m.extraDealt);
    w.u8(m.type); w.u8(m.extraType); w.u8(m.source); w.u8(m.flags);
}
bool NetRead(NetReader& r, MsgHitResult& m) {
    m.netId = r.varu(); m.body = r.varu(); m.pos = r.pos(); m.dealt = r.f32(); m.extraDealt = r.f32();
    m.type = r.u8(); m.extraType = r.u8(); m.source = r.u8(); m.flags = r.u8();
    // (1e6: a crit on a heavy charged hit stays far under it; a NaN fails both)
    if (!(m.dealt >= 0.0f && m.dealt < 1e6f) || !(m.extraDealt >= 0.0f && m.extraDealt < 1e6f)
        || m.type > 6 || m.extraType > 6 || m.source > kNetHitSpell || m.flags > (kNetHitCrit | kNetHitResisted)) r.ok = false;
    return Done(r);
}
void NetWrite(NetWriter& w, const MsgTrapFx& m) {
    Id(w, NetMsg::TrapFx); w.u8(m.kind); w.varu(m.body); w.varu(m.plot); w.vari(m.part); w.pos(m.at); w.f32(m.top); w.pos(m.from); w.pos(m.to);
}
bool NetRead(NetReader& r, MsgTrapFx& m) {
    m.kind = r.u8(); m.body = r.varu(); m.plot = r.varu(); m.part = (int32_t)r.vari(); m.at = r.pos(); m.top = r.f32(); m.from = r.pos(); m.to = r.pos();
    if (m.kind > 1 || m.top < 0.0f || m.top > 4.0f) r.ok = false;
    return Done(r);
}
void NetWrite(NetWriter& w, const MsgBarterRequest& m) { Id(w, NetMsg::BarterRequest); w.u32(m.reqId); w.u8(m.side); w.str(m.item.substr(0, 64)); w.vari(m.qty); } // (#3781)
bool NetRead(NetReader& r, MsgBarterRequest& m) {
    m.reqId = r.u32(); m.side = r.u8(); m.item = r.str(64); m.qty = r.vari();
    return Done(r) && !m.item.empty() && m.side <= 1 && m.qty >= 1 && m.qty <= 1000000;
}
void NetWrite(NetWriter& w, const MsgBarterResult& m) { Id(w, NetMsg::BarterResult); w.u32(m.reqId); w.u8(m.applied ? 1 : 0); w.str(m.reason.substr(0, 64)); w.vari(m.copper); w.vari(m.filled); w.vari(m.purse); }
bool NetRead(NetReader& r, MsgBarterResult& m) { m.reqId = r.u32(); const uint64_t on = r.varu(); m.applied = on != 0; m.reason = r.str(64); m.copper = r.vari(); m.filled = r.vari(); m.purse = r.vari(); return Done(r) && on <= 1; }
void NetWrite(NetWriter& w, const MsgCaravanState& m) { // (#3781)
    Id(w, NetMsg::CaravanState); w.u32(m.seq); w.u8(m.active ? 1 : 0); w.u32(m.visitId); w.f64(m.visitEnd); w.varu(m.body); w.pos(m.stand);
    const size_t n = std::min(m.goods.size(), kNetCaravanGoodsMax);
    w.varu(n);
    for (size_t i = 0; i < n; ++i) { w.str(m.goods[i].item.substr(0, 64)); w.vari(m.goods[i].stock); }
}
bool NetRead(NetReader& r, MsgCaravanState& m) {
    m.goods.clear();
    m.seq = r.u32(); const uint8_t on = r.u8(); m.visitId = r.u32(); m.visitEnd = r.f64(); m.body = r.varu(); m.stand = r.pos();
    m.active = on == 1;
    const uint64_t n = r.varu();
    if (on > 1 || n > kNetCaravanGoodsMax || !std::isfinite(m.visitEnd) || m.visitEnd < 0.0 || m.visitEnd > 1e12 || (on == 1 && m.body == 0)) r.ok = false;
    for (uint64_t i = 0; i < n && r.ok; ++i) {
        NetCaravanGood g; g.item = r.str(64); g.stock = r.vari();
        if (g.item.empty() || g.stock < 0 || g.stock > 1000000) r.ok = false;
        m.goods.push_back(g);
    }
    return Done(r);
}
void NetWrite(NetWriter& w, const MsgForgeAction& m) {
    Id(w, NetMsg::ForgeAction); w.varu(m.body); w.u32(m.plot); w.vari(m.part); w.u8(m.op); w.u8(m.stroke);
    w.u8((uint8_t)m.x); w.u8((uint8_t)m.y); w.u8((uint8_t)m.dx); w.u8((uint8_t)m.dy);
}
bool NetRead(NetReader& r, MsgForgeAction& m) {
    m.body = r.varu(); m.plot = r.u32(); const int64_t part = r.vari(); m.op = r.u8(); m.stroke = r.u8();
    m.x = (int8_t)r.u8(); m.y = (int8_t)r.u8(); m.dx = (int8_t)r.u8(); m.dy = (int8_t)r.u8();
    if (part < 0 || part > 0x7fffffff) r.ok = false; m.part = (int32_t)part;
    if (m.op < 1 || m.op > 5) r.ok = false;
    if (m.op == 1 && (m.stroke > 4 || m.x < 0 || m.x >= 12 || m.y < 0 || m.y >= 8 || m.dx < -1 || m.dx > 1 || m.dy < -1 || m.dy > 1)) r.ok = false; // (forge.h's grid)
    return Done(r);
}
void NetWrite(NetWriter& w, const MsgForgeState& m) {
    Id(w, NetMsg::ForgeState); w.varu(m.body); w.u32(m.plot); w.vari(m.part);
    w.u8((uint8_t)((m.active ? 1 : 0) | (m.quick ? 2 : 0) | (m.finished ? 4 : 0)));
    if (!m.active) return;
    w.str(m.pattern.substr(0, 32));
    for (int i = 0; i < kNetForgeCells; ++i) w.u8(i < (int)m.h.size() ? m.h[i] : 0);
    w.varu(m.heat); w.varu(m.tick); w.varu(m.strokes); w.varu(m.waste); w.varu(m.reheats); w.varu(m.inputUnits); w.u8(m.anvilCap); w.u8(m.metalTier);
}
bool NetRead(NetReader& r, MsgForgeState& m) {
    m.body = r.varu(); m.plot = r.u32(); const int64_t part = r.vari(); const uint8_t flags = r.u8();
    if (part < 0 || part > 0x7fffffff || flags > 7) r.ok = false;
    m.part = (int32_t)part; m.active = (flags & 1) != 0; m.quick = (flags & 2) != 0; m.finished = (flags & 4) != 0;
    m.h.clear();
    if (m.active) {
        m.pattern = r.str(32);
        if (m.pattern.empty()) r.ok = false;
        for (int i = 0; i < kNetForgeCells; ++i) { const uint8_t v = r.u8(); if (v > 3) r.ok = false; m.h.push_back(v); }
        const uint64_t heat = r.varu(), tick = r.varu(), strokes = r.varu(), waste = r.varu(), reheats = r.varu(), units = r.varu();
        m.anvilCap = r.u8(); m.metalTier = r.u8();
        if (heat > 1000 || strokes > 100000 || waste > 1000 || reheats > 100000 || units > 1000 || tick > 0xFFFFFFFFull) r.ok = false;
        m.heat = (uint16_t)std::min<uint64_t>(heat, 1000); m.tick = (uint32_t)tick; m.strokes = (uint32_t)std::min<uint64_t>(strokes, 100000);
        m.waste = (uint32_t)std::min<uint64_t>(waste, 1000); m.reheats = (uint32_t)std::min<uint64_t>(reheats, 100000); m.inputUnits = (uint32_t)std::min<uint64_t>(units, 1000);
        if (m.anvilCap < 75 || m.anvilCap > 130 || m.metalTier > 8) r.ok = false;
    }
    return Done(r);
}
void NetWrite(NetWriter& w, const MsgSettlerState& m) { // (#5576)
    Id(w, NetMsg::SettlerState); w.u32(m.seq);
    const size_t n = std::min(m.settlers.size(), kNetSettlersMax);
    w.varu(n);
    for (size_t i = 0; i < n; ++i) {
        const NetSettler& s = m.settlers[i];
        w.varu(s.netId); w.varu(s.body); w.pos(s.pos); w.f32(s.heading); w.f32(s.moveSpeed); w.u8(s.waiting ? 1 : 0);
    }
}
bool NetRead(NetReader& r, MsgSettlerState& m) {
    m.settlers.clear();
    m.seq = r.u32();
    const uint64_t n = r.varu();
    if (n > kNetSettlersMax) r.ok = false;
    for (uint64_t i = 0; i < n && r.ok; ++i) {
        NetSettler s;
        s.netId = r.varu(); s.body = r.varu(); s.pos = r.pos(); s.heading = r.f32(); s.moveSpeed = r.f32();
        const uint8_t waiting = r.u8();
        s.waiting = waiting == 1;
        if (NetId_Kind(s.netId) != NetKind::Settler || s.body == 0 || waiting > 1 || !(std::fabs(s.heading) < 100.0f) || !(s.moveSpeed >= 0.0f && s.moveSpeed < 100.0f)) r.ok = false;
        m.settlers.push_back(s);
    }
    return Done(r);
}
void NetWrite(NetWriter& w, const MsgRecruit& m) { Id(w, NetMsg::Recruit); w.varu(m.netId); }
bool NetRead(NetReader& r, MsgRecruit& m) { m.netId = r.varu(); if (NetId_Kind(m.netId) != NetKind::Settler) r.ok = false; return Done(r); }
void NetWrite(NetWriter& w, const MsgRecruitResult& m) { Id(w, NetMsg::RecruitResult); w.u8(m.code); w.varu(m.body); w.pos(m.pos); }
bool NetRead(NetReader& r, MsgRecruitResult& m) {
    m.code = r.u8(); m.body = r.varu(); m.pos = r.pos();
    if (m.code < kNetRecruitJoined || m.code > kNetRecruitNoBase) r.ok = false;
    return Done(r);
}
void NetWrite(NetWriter& w, const MsgRockTugState& m) { // (#1279)
    Id(w, NetMsg::RockTugState); w.f64(m.worldTime);
    const size_t n = std::min(m.rocks.size(), kNetRockTugMax);
    w.varu(n);
    for (size_t i = 0; i < n; ++i) {
        const NetTugRock& k = m.rocks[i];
        w.varu(k.id); w.f64(k.pos.x); w.f64(k.pos.y); w.f64(k.pos.z); w.f32(k.vel.x); w.f32(k.vel.y); w.f32(k.vel.z); w.boolean(k.tethered);
    }
}
bool NetRead(NetReader& r, MsgRockTugState& m) {
    m.worldTime = r.f64();
    const uint64_t n = r.varu();
    if (!r.ok || n > kNetRockTugMax || !std::isfinite(m.worldTime)) return r.ok = false;
    m.rocks.assign((size_t)n, {});
    for (NetTugRock& k : m.rocks) {
        k.id = r.varu(); k.pos.x = r.f64(); k.pos.y = r.f64(); k.pos.z = r.f64();
        k.vel.x = r.f32(); k.vel.y = r.f32(); k.vel.z = r.f32(); k.tethered = r.u8() != 0;
        if (!k.id || !std::isfinite(k.pos.x + k.pos.y + k.pos.z) || !std::isfinite(k.vel.x + k.vel.y + k.vel.z)) r.ok = false;
    }
    return Done(r);
}

void NetWrite(NetWriter& w, const MsgFlareThrow& m) {
    Id(w, NetMsg::FlareThrow); w.u32(m.id); w.varu(m.body); w.pos(m.from); w.f32(m.vel.x); w.f32(m.vel.y); w.f32(m.vel.z);
}
bool NetRead(NetReader& r, MsgFlareThrow& m) {
    m.id = r.u32(); m.body = r.varu(); m.from = r.pos(); m.vel.x = r.f32(); m.vel.y = r.f32(); m.vel.z = r.f32();
    if (!(fabs(m.vel.x) < 200.0f && fabs(m.vel.y) < 200.0f && fabs(m.vel.z) < 200.0f)) r.ok = false;
    return Done(r);
}
// ---- #337 survival ----
void NetWrite(NetWriter& w, const MsgVitals& m) {
    Id(w, NetMsg::Vitals);
    auto q = [&](float v) { w.u16((uint16_t)std::clamp((int)std::lround(v * 100.0f), 0, 65535)); }; // 0..100 to 0.01
    q(m.health); q(m.food); q(m.oxygen); q(m.power); w.f32(m.temperature); w.u8(m.flags); w.u16(m.deaths);
}
bool NetRead(NetReader& r, MsgVitals& m) {
    m.health = r.u16() / 100.0f; m.food = r.u16() / 100.0f; m.oxygen = r.u16() / 100.0f; m.power = r.u16() / 100.0f;
    m.temperature = r.f32(); m.flags = r.u8(); m.deaths = r.u16();
    if (m.health > 100.01f || m.food > 100.01f || m.oxygen > 100.01f || m.power > 100.01f) r.ok = false;
    return Done(r);
}
void NetWrite(NetWriter& w, const MsgUseItem& m) { Id(w, NetMsg::UseItem); w.str(m.item.substr(0, 48)); }
bool NetRead(NetReader& r, MsgUseItem& m) { m.item = r.str(48); return Done(r) && !m.item.empty(); }
void NetWrite(NetWriter& w, const MsgRiftRequest& m) { Id(w, NetMsg::RiftRequest); w.u32(m.reqId); w.u8((uint8_t)m.op); w.varu(m.body); w.u8(m.end); }
bool NetRead(NetReader& r, MsgRiftRequest& m) {
    m.reqId = r.u32(); const uint8_t op = r.u8(); m.op = (NetRiftOp)op; m.body = r.varu(); m.end = r.u8();
    return Done(r) && op < (uint8_t)NetRiftOp::Count && m.end <= 1;
}
void NetWrite(NetWriter& w, const MsgRiftResult& m) { Id(w, NetMsg::RiftResult); w.u8((uint8_t)m.code); w.u32(m.session); w.u32(m.reqId); w.varu(m.body); w.u8(m.end); WritePart(w, m.part); }
bool NetRead(NetReader& r, MsgRiftResult& m) {
    const uint8_t code = r.u8(); m.code = (NetRiftCode)code; m.session = r.u32(); m.reqId = r.u32(); m.body = r.varu(); m.end = r.u8(); ReadPart(r, m.part);
    return Done(r) && code < (uint8_t)NetRiftCode::Count && m.end <= 1;
}
void NetWrite(NetWriter& w, const MsgRiftState& m) {
    Id(w, NetMsg::RiftState); w.boolean(m.clear);
    const size_t n = std::min(m.ends.size(), kNetRiftEndsMax);
    w.u8((uint8_t)n);
    for (size_t i = 0; i < n; ++i) { w.varu(m.ends[i].body); w.u8(m.ends[i].end); w.u32(m.ends[i].plot); w.boolean(m.ends[i].repaired); }
}
bool NetRead(NetReader& r, MsgRiftState& m) {
    m.ends.clear(); m.clear = r.boolean();
    const size_t n = r.u8();
    if (n > kNetRiftEndsMax) return false;
    for (size_t i = 0; i < n && r.ok; ++i) {
        NetRiftEnd e; e.body = r.varu(); e.end = r.u8(); e.plot = r.u32(); e.repaired = r.boolean();
        if (e.end > 1) r.ok = false;
        m.ends.push_back(e);
    }
    return Done(r);
}
void NetWrite(NetWriter& w, const MsgRitualRequest& m) { Id(w, NetMsg::RitualRequest); w.str(m.id.substr(0, 48)); }
bool NetRead(NetReader& r, MsgRitualRequest& m) { m.id = r.str(48); return Done(r) && !m.id.empty(); }
void NetWrite(NetWriter& w, const MsgRitualResult& m) { Id(w, NetMsg::RitualResult); w.u8(m.done ? 1 : 0); w.str(m.id.substr(0, 48)); w.str(m.text.substr(0, 96)); w.boolean(m.glyph); }
bool NetRead(NetReader& r, MsgRitualResult& m) { const uint8_t done = r.u8(); m.done = done != 0; m.id = r.str(48); m.text = r.str(96); m.glyph = r.boolean(); return Done(r) && done <= 1; }
void NetWrite(NetWriter& w, const MsgGlyphCast& m) {
    Id(w, NetMsg::GlyphCast);
    w.u8((uint8_t)m.strokes.size());
    for (const NetGlyphStroke& s : m.strokes) {
        w.u16((uint16_t)s.size());
        for (const auto& p : s) { w.u8(p[0]); w.u8(p[1]); }
    }
    w.u8((uint8_t)m.picks.size());
    for (uint8_t p : m.picks) w.u8(p);
}
bool NetRead(NetReader& r, MsgGlyphCast& m) {
    m.strokes.clear(); m.picks.clear();
    const size_t strokes = r.u8();
    if (strokes > kNetGlyphMaxStrokes) return false;
    size_t total = 0;
    for (size_t i = 0; i < strokes && r.ok; ++i) {
        const size_t n = r.u16();
        total += n;
        if (n == 0 || n > kNetGlyphMaxStrokePoints || total > kNetGlyphMaxPoints) return false;
        NetGlyphStroke s(n);
        for (auto& p : s) { p[0] = r.u8(); p[1] = r.u8(); }
        m.strokes.push_back(std::move(s));
    }
    const size_t picks = r.u8();
    if (picks > kNetGlyphMaxPicks) return false;
    for (size_t i = 0; i < picks; ++i) m.picks.push_back(r.u8());
    return Done(r) && m.strokes.empty() != m.picks.empty(); // a drawing or picks
}
void NetWrite(NetWriter& w, const MsgStudy& m) { Id(w, NetMsg::Study); w.u8(m.kind); w.u64(m.id); for (float v : m.at) w.f32(v); }
bool NetRead(NetReader& r, MsgStudy& m) {
    m.kind = r.u8(); m.id = r.u64();
    for (float& v : m.at) { v = r.f32(); if (!(std::fabs(v) < 1e7f)) r.ok = false; } // (NaN fails too)
    if (m.kind > 2) r.ok = false;
    return Done(r);
}
void NetWrite(NetWriter& w, const MsgBedUse& m) { Id(w, NetMsg::BedUse); w.str(m.body.substr(0, 64)); w.u32(m.plot); for (int i = 0; i < 3; ++i) w.vari(m.cell[i]); }
bool NetRead(NetReader& r, MsgBedUse& m) {
    m.body = r.str(64); m.plot = r.u32();
    for (int i = 0; i < 3; ++i) m.cell[i] = (int32_t)std::clamp<int64_t>(r.vari(), INT32_MIN, INT32_MAX);
    return Done(r) && !m.body.empty();
}
void NetWrite(NetWriter& w, const MsgGraves& m) {
    Id(w, NetMsg::Graves);
    const size_t n = std::min<size_t>(m.graves.size(), 256);
    w.varu(n);
    for (size_t i = 0; i < n; ++i) {
        const auto& g = m.graves[i];
        w.u32(g.id); w.str(g.body.substr(0, 64)); w.f64(g.local.x); w.f64(g.local.y); w.f64(g.local.z);
        w.str(g.owner.substr(0, 32)); w.str(g.name.substr(0, 64)); w.u8(g.style); w.vari(g.diedAt);
        const size_t k = std::min<size_t>(g.items.size(), 3); // (#865) a dropped pile and what it holds (its bundle's colours)
        w.boolean(g.dropped); w.u8((uint8_t)k);
        for (size_t j = 0; j < k; ++j) w.str(g.items[j].substr(0, 64));
    }
}
bool NetRead(NetReader& r, MsgGraves& m) {
    const uint64_t n = r.varu();
    if (n > 256) { r.ok = false; return false; }
    m.graves.clear();
    for (uint64_t i = 0; i < n && r.ok; ++i) {
        MsgGraves::Entry g;
        g.id = r.u32(); g.body = r.str(64); g.local.x = r.f64(); g.local.y = r.f64(); g.local.z = r.f64();
        g.owner = r.str(32); g.name = r.str(64); g.style = r.u8(); g.diedAt = r.vari();
        g.dropped = r.boolean();
        const uint8_t k = r.u8();
        if (k > 3) r.ok = false;
        for (uint8_t j = 0; j < k && r.ok; ++j) g.items.push_back(r.str(64));
        if (!(std::fabs(g.local.x) < 1e9 && std::fabs(g.local.y) < 1e9 && std::fabs(g.local.z) < 1e9) || g.style > 2) r.ok = false;
        m.graves.push_back(std::move(g));
    }
    return Done(r);
}
void NetWrite(NetWriter& w, const MsgQuestBook& m) { Id(w, NetMsg::QuestBook); w.u32(m.team); w.str(m.text.substr(0, 65536)); }
bool NetRead(NetReader& r, MsgQuestBook& m) { m.team = r.u32(); m.text = r.str(65536); return Done(r); }
// (#1886) A longer text is the sender's bug (the host drops the map section first): written cut, and then read as broken.
void NetWrite(NetWriter& w, const MsgTeamStore& m) { Id(w, NetMsg::TeamStore); w.u32(m.team); w.str(m.text.substr(0, MsgTeamStore::kMaxText)); }
bool NetRead(NetReader& r, MsgTeamStore& m) { m.team = r.u32(); m.text = r.str(MsgTeamStore::kMaxText); return Done(r); }
void NetWrite(NetWriter& w, const MsgMapPin& m) {
    Id(w, NetMsg::MapPin); w.boolean(m.add); w.str(m.body.substr(0, 64)); w.str(m.name.substr(0, MsgMapPin::kMaxName));
    w.f32(m.dir[0]); w.f32(m.dir[1]); w.f32(m.dir[2]);
}
bool NetRead(NetReader& r, MsgMapPin& m) {
    m.add = r.boolean(); m.body = r.str(64); m.name = r.str(MsgMapPin::kMaxName);
    m.dir[0] = r.f32(); m.dir[1] = r.f32(); m.dir[2] = r.f32();
    return Done(r);
}
void NetWrite(NetWriter& w, const MsgResearchQueue& m) { Id(w, NetMsg::ResearchQueue); w.u8(m.op); w.str(m.node.substr(0, 64)); }
bool NetRead(NetReader& r, MsgResearchQueue& m) { m.op = r.u8(); m.node = r.str(64); return Done(r); }
void NetWrite(NetWriter& w, const MsgAssembleRequest& m) { Id(w, NetMsg::AssembleRequest); w.str(m.cls.substr(0, 64)); w.str(m.head.substr(0, 64)); w.str(m.handle.substr(0, 64)); w.str(m.binding.substr(0, 64)); } // (#5589)
bool NetRead(NetReader& r, MsgAssembleRequest& m) { m.cls = r.str(64); m.head = r.str(64); m.handle = r.str(64); m.binding = r.str(64); return Done(r) && !m.cls.empty(); } // (empty parts: the server answers why)
void NetWrite(NetWriter& w, const MsgCraftRequest& m) { Id(w, NetMsg::CraftRequest); w.u32(m.recipe); w.str(m.output.substr(0, 64)); w.u8(m.count); w.boolean(m.useChests); w.boolean(m.recursive); }
bool NetRead(NetReader& r, MsgCraftRequest& m) { m.recipe = r.u32(); m.output = r.str(64); m.count = r.u8(); m.useChests = r.boolean(); m.recursive = r.boolean(); return Done(r) && !m.output.empty() && m.count >= 1 && m.count <= 64; }
// (#865, #866) drops and creative items
void NetWrite(NetWriter& w, const MsgDropItems& m) { Id(w, NetMsg::DropItems); w.str(m.item.substr(0, 64)); w.vari(m.centi); w.str(m.data.substr(0, 255)); }
bool NetRead(NetReader& r, MsgDropItems& m) { m.item = r.str(64); m.centi = r.vari(); m.data = r.str(255); return Done(r) && !m.item.empty() && m.centi > 0 && m.centi <= 100000000 && ItemData::Valid(m.data) && (m.data.empty() || m.centi == 100); }
void NetWrite(NetWriter& w, const MsgSetGem& m) { Id(w, NetMsg::SetGem); w.str(m.item.substr(0, 64)); w.str(m.data.substr(0, 255)); w.str(m.gem.substr(0, 64)); } // (#1219)
bool NetRead(NetReader& r, MsgSetGem& m) { m.item = r.str(64); m.data = r.str(255); m.gem = r.str(64); if (!ItemData::Valid(m.data)) r.ok = false; return Done(r); }
void NetWrite(NetWriter& w, const MsgCreativeGive& m) { Id(w, NetMsg::CreativeGive); w.str(m.item.substr(0, 64)); w.varu(m.count); }
bool NetRead(NetReader& r, MsgCreativeGive& m) { m.item = r.str(64); m.count = (uint32_t)std::min<uint64_t>(r.varu(), 1000000); return Done(r); }

// ---- Machines on the server (#332) ----
void NetWrite(NetWriter& w, const MsgMachineAction& m) {
    Id(w, NetMsg::MachineAction); w.varu(m.body); w.u32(m.plot); w.vari(m.part); w.u8(m.action); w.str(m.item.substr(0, 64)); w.u16(m.count); w.u8(m.slot); w.u8(m.which); w.str(m.data.substr(0, 255)); // (#1446 2b) data
    w.u8(m.centi); // (#1324)
}
bool NetRead(NetReader& r, MsgMachineAction& m) {
    m.body = r.varu(); m.plot = r.u32(); const int64_t part = r.vari(); m.action = r.u8(); m.item = r.str(64); m.count = r.u16(); m.slot = r.u8(); m.which = r.u8(); m.data = r.str(255); m.centi = r.u8();
    if (m.centi > 99) r.ok = false; // (#1324)
    if (!ItemData::Valid(m.data)) r.ok = false; // (#1446 2b)
    if (part < 0 || part > 1000000 || m.action < 1 || m.action > kNetMachineActionMax || m.which > 2) r.ok = false; // (#1365, #2326: machineact.h asserts the actions fit)
    m.part = (int32_t)part;
    return Done(r);
}
namespace {
    constexpr size_t kMaxViewSlots = 64; // a chest has 45; machines a handful
    void WriteSlots(NetWriter& w, const std::vector<std::pair<std::string, int>>& s) {
        const size_t n = std::min(s.size(), kMaxViewSlots);
        w.varu(n);
        for (size_t i = 0; i < n; ++i) { w.str(s[i].first.substr(0, 64)); w.vari(s[i].second); }
    }
    void ReadSlots(NetReader& r, std::vector<std::pair<std::string, int>>& s) {
        const uint64_t n = r.varu();
        if (n > kMaxViewSlots) { r.ok = false; return; }
        s.clear();
        for (uint64_t i = 0; i < n && r.ok; ++i) { std::string id = r.str(64); const int64_t c = r.vari(); if (c < 0 || c > 100000000) r.ok = false; s.push_back({ id, (int)c }); }
    }
}
void NetWrite(NetWriter& w, const MsgMachineView& m) {
    Id(w, NetMsg::MachineView); w.varu(m.body); w.u32(m.plot); w.vari(m.part);
    const MachineView& v = m.view;
    w.u8(v.status == MachineStatus::NoAnchor ? (uint8_t)MachineStatus::NoPower : (uint8_t)v.status); w.vari(v.progress); w.vari(v.duration); w.vari(v.energy); w.vari(v.energyMax);
    w.str(v.input.substr(0, 128)); w.str(v.output.substr(0, 128));
    WriteSlots(w, v.inSlots); WriteSlots(w, v.outSlots);
    w.boolean(v.hasFuelSlot); w.str(v.fuelSlot.first.substr(0, 64)); w.vari(v.fuelSlot.second);
    w.vari(v.water); w.vari(v.waterMax); w.vari(v.heat); w.vari(v.heatMax); w.boolean(v.hotOutputs); w.boolean(v.canLight); w.u8(v.fire); w.u8(v.mode); w.str(v.pick.substr(0, 64)); w.boolean(v.valid);
    { // (#1446 2b) the input slots' own records, sparse: how many, then slot and record each
        size_t n = 0; for (size_t i = 0; i < v.inData.size() && i < kMaxViewSlots; ++i) n += v.inData[i].empty() ? 0 : 1;
        w.varu(n);
        for (size_t i = 0; i < v.inData.size() && i < kMaxViewSlots; ++i) if (!v.inData[i].empty()) { w.varu(i); w.str(v.inData[i].substr(0, 255)); }
    }
    { // (#1446 2c) the output slots' records, the same way
        size_t n = 0; for (size_t i = 0; i < v.outData.size() && i < kMaxViewSlots; ++i) n += v.outData[i].empty() ? 0 : 1;
        w.varu(n);
        for (size_t i = 0; i < v.outData.size() && i < kMaxViewSlots; ++i) if (!v.outData[i].empty()) { w.varu(i); w.str(v.outData[i].substr(0, 255)); }
    }
    w.vari(v.depositLeft); // (#2071, protocol 63)
    w.str(v.alt.substr(0, 64)); // (#2072, protocol 73)
    w.str(v.runLine.substr(0, 128)); // (#1401, protocol 85)
    { // (#3906) the input slots' freshness, sparse: how many, then slot and fresh-ticks each
        size_t n = 0; for (size_t i = 0; i < v.inFresh.size() && i < kMaxViewSlots; ++i) n += v.inFresh[i] == -1 ? 0 : 1;
        w.varu(n);
        for (size_t i = 0; i < v.inFresh.size() && i < kMaxViewSlots; ++i) if (v.inFresh[i] != -1) { w.varu(i); w.vari(v.inFresh[i]); }
    }
    // (#3949) the shaft it runs on; rotStatus goes as 0 for "" else 1 + Rotation::Status
    uint8_t rs = 0;
    for (uint8_t i = 0; i <= (uint8_t)Rotation::Status::Jammed; ++i) if (std::strcmp(v.rotStatus, Rotation::StatusName((Rotation::Status)i)) == 0) rs = (uint8_t)(i + 1);
    w.boolean(v.rotation); w.f32(v.rpm); w.u8(rs); w.vari(v.speedPercent); w.vari(v.stressPercent);
    uint8_t jam = 0; // (#1311) Rotation::Jam
    for (uint8_t i = 1; i <= (uint8_t)Rotation::Jam::Direction; ++i) if (std::strcmp(v.rotJam, Rotation::JamName((Rotation::Jam)i)) == 0) jam = i;
    w.u8(jam); w.vari(v.capacity); w.vari(v.demand);
    uint8_t limit = 0; // (#5636) Rotation::Limited
    for (uint8_t i = 1; i < (uint8_t)Rotation::Limited::Count; ++i) if (std::strcmp(v.rotLimit, Rotation::LimitedName((Rotation::Limited)i)) == 0) limit = i;
    w.u8(limit);
    { // (#1324) the input slots' fractions (a chest's), sparse: how many, then slot and hundredths each
        size_t n = 0; for (size_t i = 0; i < v.inCenti.size() && i < kMaxViewSlots; ++i) n += v.inCenti[i] > 0 ? 1 : 0;
        w.varu(n);
        for (size_t i = 0; i < v.inCenti.size() && i < kMaxViewSlots; ++i) if (v.inCenti[i] > 0) { w.varu(i); w.u8((uint8_t)v.inCenti[i]); }
    }
}
bool NetRead(NetReader& r, MsgMachineView& m) {
    m.body = r.varu(); m.plot = r.u32(); const int64_t part = r.vari();
    MachineView& v = m.view;
    const uint8_t st = r.u8();
    if (st > (uint8_t)MachineStatus::TooClose || part < 0 || part > 1000000) r.ok = false;
    v.status = (MachineStatus)st; m.part = (int32_t)part;
    v.progress = (int)r.vari(); v.duration = (int)r.vari(); v.energy = (int)r.vari(); v.energyMax = (int)r.vari();
    v.input = r.str(128); v.output = r.str(128);
    ReadSlots(r, v.inSlots); ReadSlots(r, v.outSlots);
    v.hasFuelSlot = r.boolean(); v.fuelSlot.first = r.str(64); v.fuelSlot.second = (int)r.vari();
    v.water = (int)r.vari(); v.waterMax = (int)r.vari(); v.heat = (int)r.vari(); v.heatMax = (int)r.vari(); v.hotOutputs = r.boolean(); v.canLight = r.boolean(); v.fire = r.u8(); v.mode = r.u8(); v.pick = r.str(64); v.valid = r.boolean();
    { // (#1446 2b) the input slots' own records
        v.inData.assign(v.inSlots.size(), std::string());
        const uint64_t n = r.varu();
        if (n > kMaxViewSlots) r.ok = false;
        for (uint64_t k = 0; k < n && r.ok; ++k) { const uint64_t i = r.varu(); std::string d = r.str(255); if (i >= v.inData.size() || !ItemData::Valid(d)) { r.ok = false; break; } v.inData[(size_t)i] = std::move(d); }
    }
    { // (#1446 2c) the output slots' records
        v.outData.assign(v.outSlots.size(), std::string());
        const uint64_t n = r.varu();
        if (n > kMaxViewSlots) r.ok = false;
        for (uint64_t k = 0; k < n && r.ok; ++k) { const uint64_t i = r.varu(); std::string d = r.str(255); if (i >= v.outData.size() || !ItemData::Valid(d)) { r.ok = false; break; } v.outData[(size_t)i] = std::move(d); }
    }
    v.depositLeft = r.vari(); // (#2071)
    if (v.depositLeft < -1) r.ok = false;
    v.alt = r.str(64); // (#2072)
    v.runLine = r.str(128); // (#1401)
    { // (#3906) the input slots' freshness
        v.inFresh.assign(v.inSlots.size(), -1);
        const uint64_t n = r.varu();
        if (n > kMaxViewSlots) r.ok = false;
        for (uint64_t k = 0; k < n && r.ok; ++k) { const uint64_t i = r.varu(); const int64_t f = r.vari(); if (i >= v.inFresh.size() || f < -1) { r.ok = false; break; } v.inFresh[(size_t)i] = f; }
    }
    v.rotation = r.boolean(); v.rpm = r.f32(); // (#3949)
    const uint8_t rs = r.u8();
    const int64_t speed = r.vari(), stress = r.vari();
    if (rs > (uint8_t)Rotation::Status::Jammed + 1 || v.rpm < 0.0f || speed < 0 || speed > 100 || stress < 0 || stress > 9999) r.ok = false;
    const uint8_t jam = r.u8(); // (#1311)
    const int64_t capacity = r.vari(), demand = r.vari();
    if (jam > (uint8_t)Rotation::Jam::Direction || capacity < 0 || capacity > INT32_MAX || demand < 0 || demand > INT32_MAX) r.ok = false;
    v.rotStatus = rs && r.ok ? Rotation::StatusName((Rotation::Status)(rs - 1)) : "";
    v.speedPercent = (int)speed; v.stressPercent = (int)stress;
    v.rotJam = Rotation::JamName((Rotation::Jam)(r.ok ? jam : 0)); v.capacity = (int)capacity; v.demand = (int)demand;
    const uint8_t limit = r.u8(); // (#5636)
    if (limit >= (uint8_t)Rotation::Limited::Count) r.ok = false;
    v.rotLimit = Rotation::LimitedName((Rotation::Limited)(r.ok ? limit : 0));
    { // (#1324) the input slots' fractions
        v.inCenti.assign(v.inSlots.size(), 0);
        const uint64_t n = r.varu();
        if (n > kMaxViewSlots) r.ok = false;
        for (uint64_t k = 0; k < n && r.ok; ++k) { const uint64_t i = r.varu(); const uint8_t c = r.u8(); if (i >= v.inCenti.size() || c > 99) { r.ok = false; break; } v.inCenti[(size_t)i] = c; }
    }
    return Done(r);
}
void NetWrite(NetWriter& w, const MsgMachineStates& m) {
    Id(w, NetMsg::MachineStates); w.varu(m.body); w.u32(m.plot);
    const size_t n = std::min<size_t>(m.working.size(), 4096);
    w.varu(n);
    for (size_t i = 0; i < n; ++i) w.vari(m.working[i]);
    const size_t ns = std::min<size_t>(m.stalled.size(), 4096); // (#3914)
    w.varu(ns);
    for (size_t i = 0; i < ns; ++i) w.vari(m.stalled[i]);
    const size_t nu = std::min<size_t>(m.unpowered.size(), 4096); // (#3914)
    w.varu(nu);
    for (size_t i = 0; i < nu; ++i) w.vari(m.unpowered[i]);
    const size_t na = std::min<size_t>(m.anvils.size(), 256); // (#3913) at most 256 anvils of one plot
    w.varu(na);
    for (size_t i = 0; i < na; ++i) { w.vari(m.anvils[i].first); w.str(m.anvils[i].second.substr(0, 64)); }
    const size_t nr = std::min<size_t>(m.rates.size(), 4096); // (#4211) parallel to working
    w.varu(nr);
    for (size_t i = 0; i < nr; ++i) w.u8(m.rates[i]);
    w.u8(m.hasSpeeds ? 1 : 0); // (#1311)
    if (!m.hasSpeeds) return;
    const size_t nv = std::min<size_t>(m.speeds.size(), 4096);
    w.varu(nv);
    for (size_t i = 0; i < nv; ++i) { w.vari(m.speeds[i].first); w.vari(m.speeds[i].second); }
}
bool NetRead(NetReader& r, MsgMachineStates& m) {
    m.body = r.varu(); m.plot = r.u32();
    const uint64_t n = r.varu();
    if (n > 4096) { r.ok = false; return false; }
    m.working.clear();
    for (uint64_t i = 0; i < n && r.ok; ++i) { const int64_t p = r.vari(); if (p < 0 || p > 1000000) r.ok = false; m.working.push_back((int32_t)p); }
    m.stalled.clear(); // (#3914)
    const uint64_t ns = r.varu();
    if (ns > 4096) { r.ok = false; return false; }
    for (uint64_t i = 0; i < ns && r.ok; ++i) { const int64_t p = r.vari(); if (p < 0 || p > 1000000) { r.ok = false; break; } m.stalled.push_back((int32_t)p); }
    m.unpowered.clear(); // (#3914)
    const uint64_t nu = r.varu();
    if (nu > 4096) { r.ok = false; return false; }
    for (uint64_t i = 0; i < nu && r.ok; ++i) { const int64_t p = r.vari(); if (p < 0 || p > 1000000) { r.ok = false; break; } m.unpowered.push_back((int32_t)p); }
    m.anvils.clear(); // (#3913)
    const uint64_t na = r.varu();
    if (na > 256) { r.ok = false; return false; }
    for (uint64_t i = 0; i < na && r.ok; ++i) { const int64_t p = r.vari(); std::string n = r.str(64); if (p < 0 || p > 1000000) { r.ok = false; break; } m.anvils.push_back({ (int32_t)p, std::move(n) }); }
    m.rates.clear(); // (#4211)
    const uint64_t nr = r.varu();
    if (nr > 4096) { r.ok = false; return false; }
    for (uint64_t i = 0; i < nr && r.ok; ++i) m.rates.push_back(r.u8());
    m.speeds.clear(); // (#1311)
    const uint8_t hs = r.u8();
    if (hs > 1) r.ok = false;
    m.hasSpeeds = r.ok && hs == 1;
    const uint64_t nv = m.hasSpeeds ? r.varu() : 0;
    if (nv > 4096) { r.ok = false; return false; }
    for (uint64_t i = 0; i < nv && r.ok; ++i) {
        const int64_t p = r.vari(), v = r.vari();
        if (p < 0 || p > 1000000 || v < -1000000 || v > 1000000) { r.ok = false; break; }
        m.speeds.push_back({ (int32_t)p, (int32_t)v });
    }
    return Done(r);
}
// (#1735) Belts replayed on clients. Caps: lines per plot, points per run, items per line, steps per message, events per
// step, item names. A line's sink, tail position and packed cache aren't sent: the replica derives them (BeltReplica::reset).
namespace {
constexpr uint64_t kMaxBeltLines = 4096, kMaxBeltPoints = 256, kMaxBeltItems = 65536, kMaxBeltSteps = 256, kMaxBeltEvents = 4096, kMaxBeltNames = 4096;
constexpr int64_t kMaxBeltLength = int64_t(1) << 40, kMaxBeltItemId = 1000000;
void WriteBeltNames(NetWriter& w, const std::vector<std::pair<int32_t, std::string>>& names) {
    const size_t n = std::min<size_t>(names.size(), kMaxBeltNames);
    w.varu(n);
    for (size_t i = 0; i < n; ++i) { w.vari(names[i].first); w.str(names[i].second); }
}
void ReadBeltNames(NetReader& r, std::vector<std::pair<int32_t, std::string>>& names) {
    names.clear();
    const uint64_t n = r.varu();
    if (n > kMaxBeltNames) { r.ok = false; return; }
    for (uint64_t i = 0; i < n && r.ok; ++i) {
        const int64_t id = r.vari();
        std::string s = r.str(64);
        if (id < 0 || id > kMaxBeltItemId) { r.ok = false; return; }
        names.push_back({ (int32_t)id, std::move(s) });
    }
}
int ReadBeltIndex(NetReader& r, uint64_t lines) { const uint64_t i = r.varu(); if (i >= lines) { r.ok = false; return 0; } return (int)i; }
// (#3814) Tubes ride the belt messages. Caps: points and names as belts; lines, out links and packets are kTubeSync*
// (beltsync.h); filter ids per line, yes-answer ordinals per step.
constexpr uint64_t kMaxTubeOrdinal = 1u << 24;
constexpr int64_t kMaxTubeLength = int64_t(1) << 30, kMaxTubeSpeed = 1 << 20;
void WriteRun(NetWriter& w, const ConduitRun& run) {
    w.vari(run.id); w.u8((uint8_t)run.kind); w.str(run.material); w.varu((uint64_t)std::max(1, run.size));
    const size_t np = std::min<size_t>(run.points.size(), kMaxBeltPoints);
    w.varu(np);
    for (size_t p = 0; p < np; ++p) { w.vari(run.points[p].x); w.vari(run.points[p].y); w.vari(run.points[p].z); }
}
void ReadRun(NetReader& r, ConduitRun& run) {
    run.id = (int)r.vari(); const uint8_t kind = r.u8(); run.material = r.str(64); run.size = (int)r.varu();
    if (kind > (uint8_t)ConduitKind::Tube || run.size < 1 || run.size > 4) { r.ok = false; return; }
    run.kind = (ConduitKind)kind;
    const uint64_t np = r.varu();
    if (np > kMaxBeltPoints) { r.ok = false; return; }
    for (uint64_t p = 0; p < np && r.ok; ++p) { CInt3 c; c.x = (int)r.vari(); c.y = (int)r.vari(); c.z = (int)r.vari(); run.points.push_back(c); }
}
int64_t ReadRanged(NetReader& r, int64_t lo, int64_t hi) { const int64_t v = r.vari(); if (v < lo || v > hi) { r.ok = false; return lo; } return v; }
// The tube section as it is, caps unchecked (WriteTubes checks them).
void WriteTubeLines(NetWriter& w, const BeltSyncSnapshot& s) {
    const size_t n = std::min(s.tubes.size(), s.tubeRuns.size());
    w.varu(n);
    for (size_t i = 0; i < n; ++i) {
        const TubeLine& l = s.tubes[i];
        WriteRun(w, s.tubeRuns[i]);
        w.vari(l.id); w.vari(l.length); w.vari(l.speed); w.u8((uint8_t)l.end); w.vari(l.sink);
        w.vari(l.rr); w.vari(l.wait); w.boolean(l.asleep);
        const size_t nf = std::min<size_t>(l.filter.size(), kNetTubeFilterMax);
        w.varu(nf); for (size_t k = 0; k < nf; ++k) w.vari(l.filter[k]);
        w.varu(l.outs.size()); for (const TubeOut& out : l.outs) { w.vari(out.line); w.vari(out.pos); }
        w.varu(l.packets.size()); for (const TubePacket& p : l.packets) { w.vari(p.item); w.vari(p.gap); w.vari(p.dest); }
    }
}
// Over a cap or the size limit the whole section is left out (part of it would not replay).
void WriteTubes(NetWriter& w, const BeltSyncSnapshot& s) {
    if (TubeSync_Fits(s.runs, s.lines, s.tubeRuns, s.tubes)) WriteTubeLines(w, s);
    else w.varu(0);
}
void ReadTubes(NetReader& r, BeltSyncSnapshot& s) {
    s.tubeRuns.clear(); s.tubes.clear();
    const uint64_t n = r.varu();
    if (n > kTubeSyncMaxLines) { r.ok = false; return; }
    uint64_t packets = 0, outs = 0;
    for (uint64_t i = 0; i < n && r.ok; ++i) {
        ConduitRun run;
        ReadRun(r, run);
        if (run.kind != ConduitKind::Tube) r.ok = false;
        TubeLine l;
        l.id = (int)r.vari(); l.length = (int)ReadRanged(r, 0, kMaxTubeLength); l.speed = (int)ReadRanged(r, 0, kMaxTubeSpeed);
        const uint8_t end = r.u8(); l.sink = (int)ReadRanged(r, -1, kMaxBeltItemId);
        l.rr = (int)ReadRanged(r, 0, INT32_MAX / 2); l.wait = (int)ReadRanged(r, 0, kTubeRechooseTicks); l.asleep = r.boolean();
        if (end > (uint8_t)TubeEnd::Out) r.ok = false;
        l.end = (TubeEnd)end;
        const uint64_t nf = r.varu();
        if (nf > kNetTubeFilterMax) { r.ok = false; break; }
        for (uint64_t k = 0; k < nf && r.ok; ++k) l.filter.push_back((int)ReadRanged(r, -1, kMaxBeltItemId));
        const uint64_t no = r.varu();
        if (no > kTubeSyncMaxOuts || no > kTubeSyncMaxTotalOuts - outs) { r.ok = false; break; }
        outs += no;
        for (uint64_t k = 0; k < no && r.ok; ++k) {
            TubeOut out; out.line = (int)ReadRanged(r, 0, (int64_t)n - 1); out.pos = ReadRanged(r, 0, kMaxTubeLength);
            l.outs.push_back(out);
        }
        const uint64_t np = r.varu();
        if (np > kTubeSyncMaxPackets - packets) { r.ok = false; break; }
        packets += np;
        int64_t total = 0;
        for (uint64_t k = 0; k < np && r.ok; ++k) {
            TubePacket p;
            p.item = (int)ReadRanged(r, 0, kMaxBeltItemId); p.gap = ReadRanged(r, k > 0 ? kTubeGap : 0, l.length);
            p.dest = (int)ReadRanged(r, -1, kMaxBeltItemId);
            total += p.gap;
            if (total > l.length) r.ok = false; // every packet in the tube
            l.packets.push_back(p);
        }
        s.tubeRuns.push_back(std::move(run)); s.tubes.push_back(std::move(l));
    }
    for (const TubeLine& l : s.tubes) // an out joins another line short of its end
        for (const TubeOut& out : l.outs)
            if (r.ok && out.pos > s.tubes[(size_t)out.line].length) r.ok = false;
}
void WriteOrdinals(NetWriter& w, const std::vector<int>& v) {
    const size_t n = std::min<size_t>(v.size(), kMaxBeltEvents);
    w.varu(n); for (size_t k = 0; k < n; ++k) w.varu((uint64_t)std::max(0, v[k]));
}
void ReadOrdinals(NetReader& r, std::vector<int>& v) {
    const uint64_t n = r.varu();
    if (n > kMaxBeltEvents) { r.ok = false; return; }
    int64_t last = -1;
    for (uint64_t k = 0; k < n && r.ok; ++k) {
        const uint64_t o = r.varu();
        if (o >= kMaxTubeOrdinal || (int64_t)o <= last) { r.ok = false; return; } // rising
        last = (int64_t)o;
        v.push_back((int)o);
    }
}
} // namespace
void NetWrite(NetWriter& w, const MsgBeltSnapshot& m) {
    Id(w, NetMsg::BeltSnapshot); w.varu(m.body); w.u32(m.plot);
    const BeltSyncSnapshot& s = m.snap;
    w.u32(s.epoch); w.vari(s.step);
    const size_t n = std::min<size_t>({ s.lines.size(), s.runs.size(), (size_t)kMaxBeltLines });
    w.varu(n);
    for (size_t i = 0; i < n; ++i) {
        const ConduitRun& run = s.runs[i];
        const BeltLine& l = s.lines[i];
        WriteRun(w, run);
        w.vari(l.id); w.vari(l.length); w.vari(l.speed); w.u8((uint8_t)l.end);
        w.vari(l.outLine); w.vari(l.outPos); w.boolean(l.asleep);
        const size_t ni = std::min<size_t>(l.items.size(), kMaxBeltItems);
        w.varu(ni);
        for (size_t k = 0; k < ni; ++k) { w.vari(l.items[k].item); w.vari(l.items[k].gap); }
    }
    WriteTubes(w, s);
    WriteBeltNames(w, m.names);
}
bool NetRead(NetReader& r, MsgBeltSnapshot& m) {
    m.body = r.varu(); m.plot = r.u32();
    BeltSyncSnapshot& s = m.snap;
    s.epoch = r.u32(); s.step = r.vari();
    s.runs.clear(); s.lines.clear();
    const uint64_t n = r.varu();
    if (n > kMaxBeltLines || s.step < 0) { r.ok = false; return false; }
    for (uint64_t i = 0; i < n && r.ok; ++i) {
        ConduitRun run;
        ReadRun(r, run);
        if (!r.ok) break;
        BeltLine l;
        l.id = (int)r.vari(); l.length = r.vari(); l.speed = (int)r.vari(); const uint8_t end = r.u8();
        l.outLine = (int)r.vari(); l.outPos = r.vari(); l.asleep = r.boolean();
        if (l.length < 0 || l.length > kMaxBeltLength || l.speed < 0 || end > (uint8_t)BeltEnd::Belt) { r.ok = false; break; }
        l.end = (BeltEnd)end;
        if (l.end == BeltEnd::Belt && (l.outLine < 0 || (uint64_t)l.outLine >= n || l.outPos < 0)) { r.ok = false; break; }
        const uint64_t ni = r.varu();
        if (ni > kMaxBeltItems) { r.ok = false; break; }
        int64_t total = 0;
        for (uint64_t k = 0; k < ni && r.ok; ++k) {
            BeltItem it; const int64_t id = r.vari(); it.gap = r.vari();
            if (id < 0 || id > kMaxBeltItemId || it.gap < 0 || (k > 0 && it.gap < kBeltGap)) { r.ok = false; break; }
            it.item = (int)id; total += it.gap;
            if (total > l.length) { r.ok = false; break; } // every item on the belt
            l.items.push_back(it);
        }
        s.runs.push_back(std::move(run)); s.lines.push_back(std::move(l));
    }
    if (r.ok) ReadTubes(r, s);
    if (r.ok) ReadBeltNames(r, m.names);
    return Done(r);
}
void NetWrite(NetWriter& w, const MsgBeltSteps& m) {
    Id(w, NetMsg::BeltSteps); w.varu(m.body); w.u32(m.plot);
    w.u32(m.epoch); w.vari(m.first);
    const size_t n = std::min<size_t>(m.steps.size(), kMaxBeltSteps);
    w.varu(n);
    for (size_t i = 0; i < n; ++i) {
        const BeltSyncStep& s = m.steps[i];
        const size_t nw = std::min<size_t>(s.wakes.size(), kMaxBeltEvents), nl = std::min<size_t>(s.loads.size(), kMaxBeltEvents), nt = std::min<size_t>(s.takes.size(), kMaxBeltEvents);
        w.varu(nw); for (size_t k = 0; k < nw; ++k) w.varu((uint64_t)std::max(0, s.wakes[k]));
        w.varu(nl); for (size_t k = 0; k < nl; ++k) { w.varu((uint64_t)std::max(0, s.loads[k].first)); w.vari(s.loads[k].second); }
        w.varu(nt); for (size_t k = 0; k < nt; ++k) w.varu((uint64_t)std::max(0, s.takes[k]));
        const size_t tw = std::min<size_t>(s.tubeWakes.size(), kMaxBeltEvents), tl = std::min<size_t>(s.tubeLoads.size(), kMaxBeltEvents); // (#3814)
        w.varu(tw); for (size_t k = 0; k < tw; ++k) w.varu((uint64_t)std::max(0, s.tubeWakes[k]));
        w.varu(tl); for (size_t k = 0; k < tl; ++k) { w.varu((uint64_t)std::max(0, s.tubeLoads[k].line)); w.vari(s.tubeLoads[k].item); w.vari(s.tubeLoads[k].dest); }
        WriteOrdinals(w, s.tubeSinks); WriteOrdinals(w, s.tubeCans);
    }
    w.u32(m.checksum);
    WriteBeltNames(w, m.names);
}
bool NetRead(NetReader& r, MsgBeltSteps& m) {
    m.body = r.varu(); m.plot = r.u32();
    m.epoch = r.u32(); m.first = r.vari();
    m.steps.clear();
    const uint64_t n = r.varu();
    if (n > kMaxBeltSteps || m.first < 1) { r.ok = false; return false; }
    for (uint64_t i = 0; i < n && r.ok; ++i) {
        BeltSyncStep s;
        uint64_t c = r.varu(); if (c > kMaxBeltEvents) { r.ok = false; break; }
        for (uint64_t k = 0; k < c && r.ok; ++k) s.wakes.push_back(ReadBeltIndex(r, kMaxBeltLines));
        c = r.varu(); if (c > kMaxBeltEvents) { r.ok = false; break; }
        for (uint64_t k = 0; k < c && r.ok; ++k) {
            const int li = ReadBeltIndex(r, kMaxBeltLines); const int64_t id = r.vari();
            if (id < 0 || id > kMaxBeltItemId) { r.ok = false; break; }
            s.loads.push_back({ li, (int)id });
        }
        c = r.varu(); if (c > kMaxBeltEvents) { r.ok = false; break; }
        for (uint64_t k = 0; k < c && r.ok; ++k) s.takes.push_back(ReadBeltIndex(r, kMaxBeltLines));
        c = r.varu(); if (c > kMaxBeltEvents) { r.ok = false; break; } // (#3814)
        for (uint64_t k = 0; k < c && r.ok; ++k) s.tubeWakes.push_back(ReadBeltIndex(r, kTubeSyncMaxLines));
        c = r.varu(); if (c > kMaxBeltEvents) { r.ok = false; break; }
        for (uint64_t k = 0; k < c && r.ok; ++k) {
            TubeSyncLoad l;
            l.line = ReadBeltIndex(r, kTubeSyncMaxLines); l.item = (int)ReadRanged(r, 0, kMaxBeltItemId); l.dest = (int)ReadRanged(r, -1, kMaxBeltItemId);
            s.tubeLoads.push_back(l);
        }
        ReadOrdinals(r, s.tubeSinks); ReadOrdinals(r, s.tubeCans);
        m.steps.push_back(std::move(s));
    }
    m.checksum = r.u32();
    if (r.ok) ReadBeltNames(r, m.names);
    return Done(r);
}
void NetWrite(NetWriter& w, const MsgBeltResync& m) { Id(w, NetMsg::BeltResync); w.varu(m.body); w.u32(m.plot); }
bool NetRead(NetReader& r, MsgBeltResync& m) { m.body = r.varu(); m.plot = r.u32(); return Done(r); }

// ---- Plants and farming (#335) ----
void NetWrite(NetWriter& w, const MsgPlantAction& m) {
    Id(w, NetMsg::PlantAction); w.u8(m.action); w.varu(m.body); w.u64(m.plant); w.f32(m.x); w.f32(m.y); w.f32(m.z); w.str(m.seed.substr(0, 64));
}
bool NetRead(NetReader& r, MsgPlantAction& m) {
    m.action = r.u8(); m.body = r.varu(); m.plant = r.u64(); m.x = r.f32(); m.y = r.f32(); m.z = r.f32(); m.seed = r.str(64);
    if (m.action < 1 || m.action > 4 || !std::isfinite(m.x) || !std::isfinite(m.y) || !std::isfinite(m.z)) r.ok = false;
    return Done(r);
}
namespace { constexpr size_t kMaxPlantsPerMsg = 4096, kMaxFarmFields = 4096; }
void NetWrite(NetWriter& w, const MsgPlants& m) {
    Id(w, NetMsg::Plants); w.varu(m.body); w.u32(m.session);
    const size_t n = std::min(m.removed.size(), kMaxPlantsPerMsg);
    w.varu(n);
    for (size_t i = 0; i < n; ++i) { w.u64(m.removed[i].first); w.f64(m.removed[i].second); }
}
bool NetRead(NetReader& r, MsgPlants& m) {
    m.body = r.varu(); m.session = r.u32();
    const uint64_t n = r.varu();
    if (n > kMaxPlantsPerMsg) { r.ok = false; return false; }
    m.removed.clear();
    for (uint64_t i = 0; i < n && r.ok; ++i) { const uint64_t id = r.u64(); const double t = r.f64(); m.removed.push_back({ id, t }); }
    return Done(r);
}
void NetWrite(NetWriter& w, const MsgFarmFields& m) {
    Id(w, NetMsg::FarmFields); w.varu(m.body);
    const size_t n = std::min(m.fields.size(), kMaxFarmFields);
    w.varu(n);
    for (size_t i = 0; i < n; ++i) {
        const NetFarmField& f = m.fields[i];
        w.f32(f.x); w.f32(f.y); w.f32(f.z); w.str(f.crop.substr(0, 64)); w.u16((uint16_t)lroundf(std::clamp(f.growth, 0.0f, 1.0f) * 65535.0f));
    }
}
bool NetRead(NetReader& r, MsgFarmFields& m) {
    m.body = r.varu();
    const uint64_t n = r.varu();
    if (n > kMaxFarmFields) { r.ok = false; return false; }
    m.fields.clear();
    for (uint64_t i = 0; i < n && r.ok; ++i) {
        NetFarmField f; f.x = r.f32(); f.y = r.f32(); f.z = r.f32(); f.crop = r.str(64); f.growth = r.u16() / 65535.0f;
        if (!std::isfinite(f.x) || !std::isfinite(f.y) || !std::isfinite(f.z) || f.crop.empty()) r.ok = false;
        m.fields.push_back(std::move(f));
    }
    return Done(r);
}
namespace {
// Cut to at most maxBytes without splitting a UTF-8 character: if the first dropped byte is a
// continuation byte (0x80-0xBF), the cut fell inside a character, so back up to its lead byte.
std::string Utf8Cut(const std::string& s, size_t maxBytes) {
    if (s.size() <= maxBytes) return s;
    size_t n = maxBytes;
    while (n > 0 && ((unsigned char)s[n] & 0xC0) == 0x80) --n;
    return s.substr(0, n);
}
} // namespace
// ---- Teams (#604) ----
void NetWrite(NetWriter& w, const MsgTeamState& m) {
    Id(w, NetMsg::TeamState); w.u32((uint32_t)m.team); w.str(Utf8Cut(m.name, 40)); w.str(Utf8Cut(m.invite, 40));
    const size_t n = std::min<size_t>(m.members.size(), 16);
    w.u8((uint8_t)n);
    for (size_t i = 0; i < n; ++i) {
        const MsgTeamState::Member& x = m.members[i];
        w.str(Utf8Cut(x.name, 32)); w.u8((uint8_t)((x.online ? 1 : 0) | (x.owner ? 2 : 0) | (x.you ? 4 : 0))); w.f32(x.health);
        w.varu(x.session); w.varu(x.lastSeen); // (#828)
    }
    w.u8((uint8_t)std::clamp(m.claimBudget, 0, 255)); // (#828)
    const size_t a = std::min<size_t>(m.allies.size(), 16);
    w.u8((uint8_t)a);
    for (size_t i = 0; i < a; ++i) w.str(Utf8Cut(m.allies[i], 40));
}
bool NetRead(NetReader& r, MsgTeamState& m) {
    m.team = (int32_t)r.u32(); m.name = r.str(40); m.invite = r.str(40);
    const int n = r.u8();
    if (n > 16) return false;
    m.members.clear();
    for (int i = 0; i < n && r.ok; ++i) {
        MsgTeamState::Member x; x.name = r.str(32);
        const uint8_t f = r.u8(); x.online = f & 1; x.owner = f & 2; x.you = f & 4; x.health = r.f32();
        const uint64_t ses = r.varu(), seen = r.varu(); // (#828)
        if (ses > 0xFFFFFFFFull || seen > 0xFFFFFFFFull) r.ok = false;
        x.session = (uint32_t)ses; x.lastSeen = (uint32_t)seen;
        m.members.push_back(x);
    }
    m.claimBudget = r.u8();
    const int a = r.u8();
    if (a > 16) return false;
    m.allies.clear();
    for (int i = 0; i < a && r.ok; ++i) m.allies.push_back(r.str(40));
    return Done(r);
}

// (#1222) A throw or shot: f32 aim (a unit int16 is fine too, but this is a few bytes a second), the draw in 1/255ths.
void NetWrite(NetWriter& w, const MsgFire& m) {
    Id(w, NetMsg::Fire); w.varu(m.body); w.pos(m.pos); w.f32(m.dir.x); w.f32(m.dir.y); w.f32(m.dir.z);
    w.u8((uint8_t)std::lround(std::clamp(m.draw, 0.0f, 1.0f) * 255.0f));
    w.str(m.item.substr(0, 64)); w.str(m.data.substr(0, 255)); // (#3472) the copy fired as its record (as MsgGearBench)
}
bool NetRead(NetReader& r, MsgFire& m) {
    m.body = r.varu(); m.pos = r.pos(); m.dir.x = r.f32(); m.dir.y = r.f32(); m.dir.z = r.f32(); m.draw = r.u8() / 255.0f;
    m.item = r.str(64); m.data = r.str(255);
    if (!ItemData::Valid(m.data)) r.ok = false; // (#3472) a malformed record is a malformed message
    const float len2 = m.dir.x * m.dir.x + m.dir.y * m.dir.y + m.dir.z * m.dir.z;
    if (!(len2 > 0.81f && len2 < 1.21f)) r.ok = false; // (an aim is a unit vector; NaN fails too)
    return Done(r);
}

// ---- Land claims (#343) ----
namespace { constexpr size_t kMaxClaimsPerMsg = 4096; }
// (#920) the player's skills: the save's text lines (a few dozen at most)
void NetWrite(NetWriter& w, const MsgSkillState& m) { Id(w, NetMsg::SkillState); w.str(m.text.substr(0, 8192)); }
bool NetRead(NetReader& r, MsgSkillState& m) { m.text = r.str(8192); return Done(r); }
// (#2400) the player's magic state: the record's magic_ and potion lines (the studied map is the longest part)
void NetWrite(NetWriter& w, const MsgMagicState& m) { Id(w, NetMsg::MagicState); w.str(m.text.substr(0, 16384)); }
bool NetRead(NetReader& r, MsgMagicState& m) { m.text = r.str(16384); return Done(r); }
// (#2592) a tome page written by the client (the server checks cost and prerequisites), and the team's whole set back
void NetWrite(NetWriter& w, const MsgTomeUnlock& m) { Id(w, NetMsg::TomeUnlock); w.str(m.page.substr(0, kMaxTomePageId)); }
bool NetRead(NetReader& r, MsgTomeUnlock& m) { m.page = r.str(kMaxTomePageId); return Done(r) && !m.page.empty(); }
void NetWrite(NetWriter& w, const MsgResearchSpend& m) { Id(w, NetMsg::ResearchSpend); w.str(m.item.substr(0, 48)); }
bool NetRead(NetReader& r, MsgResearchSpend& m) { m.item = r.str(48); return Done(r) && !m.item.empty(); }
void NetWrite(NetWriter& w, const MsgTomePages& m) {
    Id(w, NetMsg::TomePages); w.u32(m.version);
    const size_t n = std::min(m.pages.size(), kMaxTomePages);
    w.varu(n);
    for (size_t i = 0; i < n; ++i) w.str(m.pages[i].substr(0, kMaxTomePageId));
}
bool NetRead(NetReader& r, MsgTomePages& m) {
    m.version = r.u32(); m.pages.clear();
    const uint64_t n = r.varu();
    if (n > kMaxTomePages) r.ok = false;
    for (uint64_t i = 0; i < n && r.ok; ++i) m.pages.push_back(r.str(kMaxTomePageId));
    return Done(r);
}
// (#2595) A program's characters (spellgraph.h's text): [a-z0-9:@_/,.-]. Anything else is malformed.
static bool FocusProgramChar(char c) { return (c >= 'a' && c <= 'z') || (c >= '0' && c <= '9') || c == ':' || c == '@' || c == '_' || c == '/' || c == ',' || c == '.' || c == '-'; }
// (#2920) the spell library
void NetWrite(NetWriter& w, const MsgSpellLibraryEdit& m) {
    Id(w, NetMsg::SpellLibraryEdit); w.u8(m.scope); w.u8(m.op); w.str(m.name.substr(0, kMaxSpellEntryName)); w.str(m.program.substr(0, kMaxFocusProgram));
}
bool NetRead(NetReader& r, MsgSpellLibraryEdit& m) {
    m.scope = r.u8(); m.op = r.u8();
    m.name = r.str(kMaxSpellEntryName);
    m.program = r.str(kMaxFocusProgram);
    if (!Done(r) || m.scope > 1 || m.op > 1 || m.name.empty() || m.name.size() > kMaxSpellEntryName || m.program.size() > kMaxFocusProgram) return false;
    return std::all_of(m.program.begin(), m.program.end(), FocusProgramChar);
}
void NetWrite(NetWriter& w, const MsgSpellLibrary& m) { Id(w, NetMsg::SpellLibrary); w.str(m.text.substr(0, kMaxSpellLibraryText)); }
bool NetRead(NetReader& r, MsgSpellLibrary& m) { m.text = r.str(kMaxSpellLibraryText); return Done(r) && m.text.size() <= kMaxSpellLibraryText; }
// (#2595) inscribe a spell program into a slot of a focus
void NetWrite(NetWriter& w, const MsgFocusEdit& m) {
    Id(w, NetMsg::FocusEdit); w.str(m.item.substr(0, kMaxFocusItemId)); w.varu(m.book); w.u8(m.slot); w.str(m.program.substr(0, kMaxFocusProgram));
}
bool NetRead(NetReader& r, MsgFocusEdit& m) {
    m.item = r.str(kMaxFocusItemId);
    if (!r.ok || m.item.empty() || m.item.size() > kMaxFocusItemId) return false;
    m.book = r.varu();
    if (!r.ok) return false;
    m.slot = r.u8();
    if (!r.ok || m.slot >= kFocusSlots) return false;
    m.program = r.str(kMaxFocusProgram);
    if (!r.ok) return false;
    if (m.program.size() > kMaxFocusProgram) return false;
    for (char c : m.program) {
        if (!FocusProgramChar(c)) return false;
    }
    return Done(r);
}
// (#2595) one slot of a focus book: the program, as the server keeps it
void NetWrite(NetWriter& w, const MsgFocusSlot& m) {
    Id(w, NetMsg::FocusSlot); w.varu(m.book); w.u8(m.slot); w.str(m.program.substr(0, kMaxFocusProgram));
}
bool NetRead(NetReader& r, MsgFocusSlot& m) {
    m.book = r.varu();
    if (!r.ok || m.book == 0) return false;
    m.slot = r.u8();
    if (!r.ok || m.slot >= kFocusSlots) return false;
    m.program = r.str(kMaxFocusProgram);
    if (!r.ok || m.program.size() > kMaxFocusProgram) return false;
    for (char c : m.program) {
        if (!FocusProgramChar(c)) return false;
    }
    return Done(r);
}
// (#2597; spec 5.1) The cast messages: fixed-width fields, 17, 15 and 51 bytes after the id.
void NetWrite(NetWriter& w, const MsgCastRequest& m) { Id(w, NetMsg::CastRequest); w.u32(m.seq); w.u32(m.book); w.u8(m.slot); w.u64(m.hint); }
bool NetRead(NetReader& r, MsgCastRequest& m) {
    m.seq = r.u32(); m.book = r.u32(); m.slot = r.u8(); m.hint = r.u64();
    return Done(r) && m.slot < kFocusSlots;
}
void NetWrite(NetWriter& w, const MsgCastResult& m) {
    Id(w, NetMsg::CastResult); w.u32(m.seq); w.u8(m.outcome); w.u8(m.reason); w.u16(m.spentTenths); w.u16(m.refundTenths);
    w.u8(m.pos); w.u8(m.steps); w.u16(m.waitMs); w.u8(m.flags);
}
bool NetRead(NetReader& r, MsgCastResult& m) {
    m.seq = r.u32(); m.outcome = r.u8(); m.reason = r.u8(); m.spentTenths = r.u16(); m.refundTenths = r.u16();
    m.pos = r.u8(); m.steps = r.u8(); m.waitMs = r.u16(); m.flags = r.u8();
    return Done(r) && m.outcome < (uint8_t)NetCastOutcome::Count && m.reason < kNetCastReasons && m.flags <= (kNetCastBacklash | kNetCastBurden);
}
void NetWrite(NetWriter& w, const MsgSpellFx& m) {
    Id(w, NetMsg::SpellFx); w.u32(m.castId); w.u8(m.kind); w.u8((uint8_t)m.code[0]); w.u8((uint8_t)m.code[1]); w.u64(m.body);
    w.f64(m.x); w.f64(m.y); w.f64(m.z); w.u64(m.target); w.u16(m.a); w.u16(m.b);
}
bool NetRead(NetReader& r, MsgSpellFx& m) {
    m.castId = r.u32(); m.kind = r.u8(); m.code[0] = (char)r.u8(); m.code[1] = (char)r.u8(); m.body = r.u64();
    m.x = r.f64(); m.y = r.f64(); m.z = r.f64(); m.target = r.u64(); m.a = r.u16(); m.b = r.u16();
    auto sane = [](double v) { return v == v && v > -1e9 && v < 1e9; }; // (a number, within any body)
    return Done(r) && sane(m.x) && sane(m.y) && sane(m.z);
}
void NetWrite(NetWriter& w, const MsgCaveGasBlast& m) { Id(w, NetMsg::CaveGasBlast); w.u32(m.id); w.varu(m.body); w.pos(m.local); w.f32(m.radius); } // (#3907)
bool NetRead(NetReader& r, MsgCaveGasBlast& m) {
    m.id = r.u32(); m.body = r.varu(); m.local = r.pos(); m.radius = r.f32();
    if (!(m.radius >= 0.0f && m.radius < 100.0f)) r.ok = false; // (a pocket radius in m; bigger is garbage)
    return Done(r);
}
void NetWrite(NetWriter& w, const MsgChargeFx& m) { Id(w, NetMsg::ChargeFx); w.u8(m.kind); w.varu(m.body); w.pos(m.local); w.f32(m.radius); w.u16(m.fuseTenths); } // (#4235)
bool NetRead(NetReader& r, MsgChargeFx& m) {
    m.kind = r.u8(); m.body = r.varu(); m.local = r.pos(); m.radius = r.f32(); m.fuseTenths = r.u16();
    if (!(m.radius >= 0.0f && m.radius < 100.0f)) r.ok = false; // (a blast radius in m; bigger is garbage)
    return Done(r);
}
void NetWrite(NetWriter& w, const MsgTradeRequest& m) { Id(w, NetMsg::TradeRequest); w.u32(m.reqId); w.u8(m.side); w.str(m.item.substr(0, 64)); w.vari(m.qty); w.vari(m.price); }
bool NetRead(NetReader& r, MsgTradeRequest& m) {
    m.reqId = r.u32(); m.side = r.u8(); m.item = r.str(64); m.qty = r.vari(); m.price = r.vari();
    return Done(r) && !m.item.empty() && m.side <= 1 && m.qty >= 1 && m.qty <= 1000000 && m.price >= 1 && m.price <= 1000000000;
}
void NetWrite(NetWriter& w, const MsgTradeResult& m) { Id(w, NetMsg::TradeResult); w.u32(m.reqId); w.u8(m.applied ? 1 : 0); w.str(m.reason.substr(0, 64)); w.vari(m.filled); w.vari(m.purse); }
bool NetRead(NetReader& r, MsgTradeResult& m) { m.reqId = r.u32(); const uint64_t on = r.varu(); m.applied = on != 0; m.reason = r.str(64); m.filled = r.vari(); m.purse = r.vari(); return Done(r) && on <= 1; }
void NetWrite(NetWriter& w, const MsgWallet& m) { Id(w, NetMsg::Wallet); w.vari(m.copper); w.vari(m.caravanPurse); w.vari(m.traderPurse); w.u16(m.payPct); w.u16(m.receivePct); } // (#5643)
bool NetRead(NetReader& r, MsgWallet& m) {
    m.copper = r.vari(); m.caravanPurse = r.vari(); m.traderPurse = r.vari(); m.payPct = r.u16(); m.receivePct = r.u16();
    return Done(r) && m.copper >= 0 && m.caravanPurse >= 0 && m.traderPurse >= 0 && m.payPct <= 150 && m.receivePct <= 90;
}
// (#333) the fluid lockstep wire
void NetWrite(NetWriter& w, const MsgFluidStamp& m) { Id(w, NetMsg::FluidStamp); w.u32(m.tick); w.u64(m.hash); }
bool NetRead(NetReader& r, MsgFluidStamp& m) { m.tick = r.u32(); m.hash = r.u64(); return Done(r); }
void NetWrite(NetWriter& w, const MsgFluidMismatch& m) { Id(w, NetMsg::FluidMismatch); w.u32(m.tick); w.u64(m.localHash); }
bool NetRead(NetReader& r, MsgFluidMismatch& m) { m.tick = r.u32(); m.localHash = r.u64(); return Done(r); }
void NetWrite(NetWriter& w, const MsgTreePlants& m) { // (#4325)
    Id(w, NetMsg::TreePlants); w.u8(m.clear ? 1 : 0);
    const size_t n = std::min(m.plants.size(), kNetTreePlantsMax);
    w.varu(n);
    for (size_t i = 0; i < n; ++i) { const NetTreePlant& p = m.plants[i]; w.varu(p.body); w.varu(p.id); w.vari(p.variant); w.f64(p.plantedAt); w.u8(p.added ? 1 : 0); }
}
bool NetRead(NetReader& r, MsgTreePlants& m) {
    m.plants.clear();
    const uint8_t c = r.u8(); if (c > 1) r.ok = false; m.clear = c == 1;
    const uint64_t n = r.varu();
    if (n > kNetTreePlantsMax) r.ok = false;
    for (uint64_t i = 0; i < n && r.ok; ++i) {
        NetTreePlant p; p.body = r.varu(); p.id = r.varu(); const int64_t v = r.vari(); p.plantedAt = r.f64(); const uint8_t a = r.u8();
        if (a > 1 || v < 0 || v > 1000000 || !std::isfinite(p.plantedAt)) r.ok = false;
        p.variant = (int32_t)v; p.added = a == 1; m.plants.push_back(p);
    }
    return Done(r);
}
void NetWrite(NetWriter& w, const MsgFluidResyncWant& m) { Id(w, NetMsg::FluidResyncWant); w.u32(m.tick); }
bool NetRead(NetReader& r, MsgFluidResyncWant& m) { m.tick = r.u32(); return Done(r); }
void NetWrite(NetWriter& w, const MsgFluidState& m) {
    Id(w, NetMsg::FluidState);
    w.varu(m.body); w.u32(m.tick); w.varu(m.offset); w.varu(m.total); w.blob(m.bytes.data(), m.bytes.size());
}
bool NetRead(NetReader& r, MsgFluidState& m) {
    m.body = r.varu(); m.tick = r.u32(); m.offset = r.varu(); m.total = r.varu();
    if (m.offset > m.total || m.total > kNetFluidStateTotalMax) r.ok = false; // (#333) an offset past the end, or a total over the 64 MiB cap, is malformed
    m.bytes = r.blob(kNetFluidStatePiece);
    if (m.offset <= m.total && m.bytes.size() > m.total - m.offset) r.ok = false; // (#333) subtraction form: offset + size can wrap when offset is near 2^64
    return Done(r);
}
void NetWrite(NetWriter& w, const MsgFluidAction& m) {
    Id(w, NetMsg::FluidAction);
    w.u32(m.tick); w.u32(m.seq); w.u8(m.kind); w.blob(m.payload.data(), m.payload.size());
}
bool NetRead(NetReader& r, MsgFluidAction& m) {
    m.tick = r.u32(); m.seq = r.u32(); m.kind = r.u8();
    m.payload = r.blob(kNetFluidActionPayloadMax);
    return Done(r); // an unknown kind is left to the receiver, like SpellFx
}
void NetWrite(NetWriter& w, const MsgSkillSpend& m) { Id(w, NetMsg::SkillSpend); w.str(m.perk.substr(0, 64)); }
bool NetRead(NetReader& r, MsgSkillSpend& m) { m.perk = r.str(64); return Done(r) && !m.perk.empty(); }
void NetWrite(NetWriter& w, const MsgSkillSlot& m) { Id(w, NetMsg::SkillSlot); w.str(m.perk.substr(0, 64)); w.varu(m.slot ? 1 : 0); } // (#3377)
bool NetRead(NetReader& r, MsgSkillSlot& m) { m.perk = r.str(64); const uint64_t on = r.varu(); m.slot = on != 0; return Done(r) && !m.perk.empty() && on <= 1; }
void NetWrite(NetWriter& w, const MsgGearBench& m) { Id(w, NetMsg::GearBench); w.varu(m.op); w.str(m.item.substr(0, 64)); w.str(m.data.substr(0, 255)); w.str(m.affix.substr(0, 24)); if (m.op == 5) { w.str(m.item2.substr(0, 64)); w.str(m.data2.substr(0, 255)); } } // (#3353; op 5 adds the target copy, #3354)
bool NetRead(NetReader& r, MsgGearBench& m) { const uint64_t op = r.varu(); m.item = r.str(64); m.data = r.str(255); m.affix = r.str(24); if (!ItemData::Valid(m.data)) r.ok = false; m.item2.clear(); m.data2.clear(); if (op == 5) { m.item2 = r.str(64); m.data2 = r.str(255); if (!ItemData::Valid(m.data2)) r.ok = false; } return Done(r) && (op >= 1 && op <= 6) && !m.item.empty() && (op != 2 || !m.affix.empty()) && (op != 5 || !m.item2.empty()) && ((m.op = (uint8_t)op), true); } // (#3353; ops 3 and 4, reroll and raise, need no affix: #3354; op 5, transfer, adds the target record; op 6 is the bench socket (#3354))
void NetWrite(NetWriter& w, const MsgArmourOp& m) { Id(w, NetMsg::ArmourOp); w.varu(m.op); w.varu(m.slot); if (m.op == 1) { w.str(m.item.substr(0, 64)); w.str(m.data.substr(0, 255)); } } // (#3345; op 2 carries only the slot)
bool NetRead(NetReader& r, MsgArmourOp& m) { const uint64_t op = r.varu(); const uint64_t slot = r.varu(); if (op == 1) { m.item = r.str(64); m.data = r.str(255); if (!ItemData::Valid(m.data)) r.ok = false; } return Done(r) && (op == 1 || op == 2) && (op == 1 ? !m.item.empty() : slot < (uint64_t)kNetArmourSlots) && ((m.op = (uint8_t)op, m.slot = (uint8_t)slot, true)); } // (#3345)
void NetWrite(NetWriter& w, const MsgArmourWorn& m) { Id(w, NetMsg::ArmourWorn); for (int i = 0; i < kNetArmourSlots; ++i) { w.str(m.item[i].substr(0, 64)); w.str(m.data[i].substr(0, 255)); } } // (#3345)
bool NetRead(NetReader& r, MsgArmourWorn& m) { for (int i = 0; i < kNetArmourSlots; ++i) { m.item[i] = r.str(64); m.data[i] = r.str(255); if (!m.item[i].empty() && !ItemData::Valid(m.data[i])) r.ok = false; } return Done(r); } // (#3345)

void NetWrite(NetWriter& w, const MsgInvLayout& m) { // (#6929) a whole cell layout, both ways; empty id = empty cell
    Id(w, NetMsg::InvLayout);
    w.varu(m.cells.size());
    for (const auto& c : m.cells) { w.str(c.id.substr(0, kNetInvItemMax)); w.vari(c.centi); w.str(c.data.substr(0, kNetInvDataMax)); }
}
bool NetRead(NetReader& r, MsgInvLayout& m) { // (#6929) exactly kNetInvCells; data cells (non-empty data) never stack, so centi is 100
    const uint64_t n = r.varu();
    if (n != (uint64_t)kNetInvCells) return r.ok = false;
    m.cells.clear();
    for (uint64_t i = 0; i < n && r.ok; ++i) {
        MsgInvLayout::Cell c; c.id = r.str(kNetInvItemMax); c.centi = r.vari(); c.data = r.str(kNetInvDataMax);
        if (c.id.empty() && c.centi != 0) r.ok = false;
        if (c.centi < 0 || c.centi > 1000000000000) r.ok = false; // centi is hundredths of a unit
        if (!c.data.empty() && c.centi != 100) r.ok = false;
        if (!c.id.empty() && c.centi == 0) r.ok = false;
        if (!c.id.empty() && !ItemData::Valid(c.data)) r.ok = false;
        m.cells.push_back(std::move(c));
    }
    return Done(r);
}

void NetWrite(NetWriter& w, const MsgPickupRules& m) { // (#5637) an id too long to read back is left out
    Id(w, NetMsg::PickupRules);
    std::vector<const std::pair<std::string, uint32_t>*> send;
    for (const auto& rule : m.rules)
        if (send.size() < kNetPickupRulesMax && !rule.first.empty() && rule.first.size() <= kNetPickupItemMax) send.push_back(&rule);
    w.varu(send.size());
    for (const auto* rule : send) { w.str(rule->first); w.varu(rule->second); }
}
bool NetRead(NetReader& r, MsgPickupRules& m) {
    const uint64_t n = r.varu();
    if (n > kNetPickupRulesMax) return r.ok = false;
    m.rules.clear();
    for (uint64_t i = 0; i < n && r.ok; ++i) {
        const std::string item = r.str(kNetPickupItemMax);
        const uint64_t keep = r.varu();
        if (item.empty() || keep > 1000000) r.ok = false;
        m.rules.emplace_back(item, (uint32_t)keep);
    }
    return Done(r);
}

void NetWrite(NetWriter& w, const MsgClaims& m) {
    Id(w, NetMsg::Claims);
    const size_t n = std::min(m.claims.size(), kMaxClaimsPerMsg);
    w.varu(n);
    for (size_t i = 0; i < n; ++i) {
        const NetClaim& c = m.claims[i];
        w.u32(c.id); w.vari(c.team); w.str(c.teamName.substr(0, 40)); w.u32(c.colour); w.varu(c.body);
        w.f32(c.centre[0]); w.f32(c.centre[1]); w.f32(c.centre[2]); w.f32(c.radius); w.u8(c.flags);
    }
}
bool NetRead(NetReader& r, MsgClaims& m) {
    const uint64_t n = r.varu();
    if (n > kMaxClaimsPerMsg) { r.ok = false; return false; }
    m.claims.clear();
    for (uint64_t i = 0; i < n && r.ok; ++i) {
        NetClaim c; c.id = r.u32(); c.team = (int32_t)r.vari(); c.teamName = r.str(40); c.colour = r.u32(); c.body = r.varu();
        c.centre[0] = r.f32(); c.centre[1] = r.f32(); c.centre[2] = r.f32(); c.radius = r.f32(); c.flags = r.u8();
        if (c.radius < 0.0f || c.radius > 100000.0f || c.flags > 3) r.ok = false;
        m.claims.push_back(std::move(c));
    }
    return Done(r);
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#869): every message round-trips; truncated or random bytes never parse as valid or crash ----
#include "unit_helpers.h"

// The whole --test-netproto self-test (every message kind, all truncations, 20000 random buffers and bit flips). It stays
// the one body of checks while the flag lives (step 4 of #868 moves the flag's users here and removes it).
TEST(NetProto, SelfTestEveryMessageRoundTrips) {
    testing::internal::CaptureStdout();
    const bool ok = NetProto_Test();
    const std::string out = testing::internal::GetCapturedStdout();
    EXPECT_TRUE(ok) << out;
}

TEST(NetProto, ContraptionRefusesWhatIsOutOfRange) { // (#3839)
    MsgContraption good, back;
    good.state = 1; good.progress = 2048; good.from = 1024; good.rate = 12750; good.parts = { 1, 2 }; good.blob = { 'x' };
    ASSERT_TRUE(RoundTrip(good, back));
    EXPECT_EQ(back.from, 1024u);
    for (int bad = 0; bad < 13; ++bad) {
        MsgContraption x = good;
        if (bad == 0) x.state = 0;
        if (bad == 1) x.state = 5;
        if (bad == 2) x.progress = 2049;
        if (bad == 3) x.state = 3, x.progress = kNetContraptionTurnMax;
        if (bad == 4) x.rate = kNetContraptionRateMax + 1;
        if (bad == 5) x.axis = 3;
        if (bad == 6) x.parts = { 2, 1 };
        if (bad == 7) x.parts.assign(kNetContraptionPartsMax + 1, 1);
        if (bad == 8) x.blob.assign(kNetContraptionBlobMax + 1, 0);
        if (bad == 9) x.blob.clear(); // parts without their plot
        if (bad == 10) x.from = 2049;
        if (bad == 11) x.state = 4, x.progress = (uint32_t)(-kNetContraptionReachMax - 1);
        if (bad == 12) x.state = 4, x.progress = (uint32_t)(kNetContraptionReachMax + 1);
        EXPECT_FALSE(RoundTrip(x, back)) << bad;
    }
    good.state = 4; good.progress = (uint32_t)-5120; // (#3839 d) a gantry's progress is signed
    ASSERT_TRUE(RoundTrip(good, back));
    EXPECT_EQ((int32_t)back.progress, -5120);
}

TEST(NetProto, LeyGridRoundTripAndPermilleCap) { // (#6727)
    MsgLeyGrid good, back;
    good.body = 42; good.permille = 1000; good.anchorCount = 7;
    ASSERT_TRUE(RoundTrip(good, back));
    EXPECT_EQ(back.body, 42u); EXPECT_EQ(back.permille, 1000u); EXPECT_EQ(back.anchorCount, 7u);
    MsgLeyGrid bad = good; bad.permille = 1001;
    EXPECT_FALSE(RoundTrip(bad, back));
    EXPECT_EQ(std::string(NetMsgName(NetMsg::LeyGrid)), "ley grid");
}

TEST(NetProto, InvLayoutRoundTrips) { // (#6929) 61 cells: a data cell (centi 100) and a plain stack (centi 250)
    MsgInvLayout a; a.cells.resize(kNetInvCells);
    a.cells[0] = { "sword", 100, "q=50" };
    a.cells[1] = { "stone", 250, "" };
    MsgInvLayout back; ASSERT_TRUE(RoundTrip(a, back));
    ASSERT_EQ(back.cells.size(), a.cells.size());
    for (size_t i = 0; i < a.cells.size(); ++i) {
        EXPECT_EQ(back.cells[i].id, a.cells[i].id) << i;
        EXPECT_EQ(back.cells[i].centi, a.cells[i].centi) << i;
        EXPECT_EQ(back.cells[i].data, a.cells[i].data) << i;
    }
    MsgInvLayout shortLayout; shortLayout.cells.resize(60); EXPECT_FALSE(RoundTrip(shortLayout, back));
    MsgInvLayout badData = a; badData.cells[0].centi = 200; EXPECT_FALSE(RoundTrip(badData, back));
}

TEST(NetProto, TeamStateCutKeepsUtf8) { // (#3105) a byte cut must not split a multi-byte character
    const std::string ya = "\xD0\xAF"; // Cyrillic Ya, 2 bytes
    MsgTeamState m, back;
    m.team = 3;
    m.name = std::string(39, 'a') + ya; // 41 bytes: the 40-byte cap would split Ya
    m.invite = std::string(39, 'b') + ya;
    m.members.push_back(MsgTeamState::Member{ std::string(31, 'c') + ya, true, false, false, 100.0f, 1, 0 }); // 33 bytes vs 32 cap
    m.allies = { std::string(39, 'd') + ya };
    ASSERT_TRUE(RoundTrip(m, back));
    EXPECT_EQ(back.name, std::string(39, 'a'));
    EXPECT_EQ(back.invite, std::string(39, 'b'));
    ASSERT_EQ(back.members.size(), (size_t)1);
    EXPECT_EQ(back.members[0].name, std::string(31, 'c'));
    ASSERT_EQ(back.allies.size(), (size_t)1);
    EXPECT_EQ(back.allies[0], std::string(39, 'd'));
}

TEST(NetProto, ProtocolTextAndRefusal) { // (#5619)
    const uint32_t a = (162u << 20) | 0x1a2b3u, b = (161u << 20) | 0x9f0e1u, c = (162u << 20) | 0x00007u;
    EXPECT_EQ(NetProtocolText(a), "162 (1a2b3)");
    EXPECT_EQ(NetProtocolText(c), "162 (00007)");
    EXPECT_EQ(NetProtocolText(157u), "157");
    EXPECT_EQ(NetProtocolRefusalText(a, b), "server 162 (1a2b3), client 161 (9f0e1): the client is older");
    EXPECT_EQ(NetProtocolRefusalText(b, a), "server 161 (9f0e1), client 162 (1a2b3): the server is older");
    EXPECT_EQ(NetProtocolRefusalText(a, c), "server 162 (1a2b3), client 162 (00007): different build");
    EXPECT_EQ(NetProtocolRefusalText(a, 157u), "server 162 (1a2b3), client 157: the client is older");
    EXPECT_GT(kNetProtocol >> 20, 164u); // the generated value continues the hand-numbered count
}

TEST(NetProto, ChatCutKeepsWholeCharacter) { // (#3105) a 2-byte Cyrillic character straddling byte 256 must be dropped whole, not split
    MsgChat a{ 7, std::string(255, 'a') + "\xD0\x9F" }, b;
    ASSERT_TRUE(RoundTrip(a, b));
    EXPECT_EQ(b.from, 7u);
    EXPECT_EQ(b.text.size(), size_t(255));
    EXPECT_EQ(b.text, std::string(255, 'a'));
    MsgChat c{ 7, std::string(254, 'a') + "\xD0\x9F" }, d; // fits exactly at 256 bytes: kept intact
    ASSERT_TRUE(RoundTrip(c, d));
    EXPECT_EQ(d.text.size(), size_t(256));
    EXPECT_EQ(d.text, c.text);
}

TEST(NetProto, SpellCarrierFxRange) {
    // (#3773) GUESS values (m): creature shots (kind 0..2) and players' shots (owner = the player's session) replicate
    // within 80 m; a spell carrier (a projectiles.txt row past the creature rows, owner 0) within 128 m.
    EXPECT_FLOAT_EQ(NetFxRangeM(0, 0), 80.0f);   // a creature's stone, owner 0
    EXPECT_FLOAT_EQ(NetFxRangeM(2, 0), 80.0f);   // a creature's dart: kind 0..2 stays 80 m even with owner 0
    EXPECT_FLOAT_EQ(NetFxRangeM(3, 7), 80.0f);   // a player's shot: kind > 2 but owner = the player's session
    EXPECT_FLOAT_EQ(NetFxRangeM(3, 0), 128.0f);  // a spell carrier: kind > 2 and owner 0
}

TEST(NetProto, GearBenchSocketOpRoundTrips) {
    MsgGearBench a{ 6, "weapon_sword", "h=bronze;g=wood;b=bronze", "" }, b;
    EXPECT_TRUE(RoundTrip(a, b));
    EXPECT_EQ(b.op, 6);
    EXPECT_EQ(b.item, "weapon_sword");
    EXPECT_TRUE(b.affix.empty());

    MsgGearBench seven{ 7, "weapon_sword", "h=bronze;g=wood;b=bronze", "" }, sevenOut;
    EXPECT_FALSE(RoundTrip(seven, sevenOut));
}

TEST(NetProto, TrapFxRoundTrips) {
    MsgTrapFx a{ 1, 9, 400, -1, { 0.5, 0.05, 0.5 }, 0.0f, { 1.5, 2.5, 0.5 }, { 6.0, 2.5, -0.5 } }, b;
    EXPECT_TRUE(RoundTrip(a, b));
    EXPECT_EQ(b.kind, 1); EXPECT_EQ(b.body, 9u); EXPECT_EQ(b.plot, 400u); EXPECT_EQ(b.part, -1);
    EXPECT_NEAR(b.from.x, 1.5, 0.001); EXPECT_NEAR(b.to.z, -0.5, 0.001);
    MsgTrapFx bad{ 2, 9, 400, -1, {}, 0.0f, {}, {} };
    EXPECT_FALSE(RoundTrip(bad, b));
}

TEST(NetProto, BarterRequestAndResultRoundTrip) { // (#3781)
    MsgBarterRequest a{ 9, 1, "egg", 3 }, b;
    EXPECT_TRUE(RoundTrip(a, b));
    EXPECT_EQ(b.reqId, 9u); EXPECT_EQ(b.side, 1); EXPECT_EQ(b.item, "egg"); EXPECT_EQ(b.qty, 3);
    MsgBarterResult ra{ 9, true, "", 18 }, rb;
    EXPECT_TRUE(RoundTrip(ra, rb));
    EXPECT_TRUE(rb.applied); EXPECT_EQ(rb.copper, 18);
    MsgBarterResult rr{ 9, false, "not enough copper", 0 }, rrb;
    EXPECT_TRUE(RoundTrip(rr, rrb));
    EXPECT_FALSE(rrb.applied); EXPECT_EQ(rrb.reason, "not enough copper");
    MsgBarterRequest out;
    MsgBarterRequest side2 = a; side2.side = 2; EXPECT_FALSE(RoundTrip(side2, out));
    MsgBarterRequest qty0 = a; qty0.qty = 0; EXPECT_FALSE(RoundTrip(qty0, out));
    MsgBarterRequest qtyBig = a; qtyBig.qty = 1000001; EXPECT_FALSE(RoundTrip(qtyBig, out));
    MsgBarterRequest noItem = a; noItem.item.clear(); EXPECT_FALSE(RoundTrip(noItem, out));
}

TEST(NetProto, CaravanStateRoundTrip) { // (#3781)
    MsgCaravanState a; a.seq = 7; a.active = true; a.visitId = 3; a.visitEnd = 1234.5; a.body = 9000000000ull; a.stand = DVec3{ 10.0, -2.5, 3.25 };
    a.goods = { { "stone", 17 }, { "egg", 0 } };
    MsgCaravanState b;
    EXPECT_TRUE(RoundTrip(a, b));
    EXPECT_EQ(b.seq, 7u); EXPECT_TRUE(b.active); EXPECT_EQ(b.visitId, 3u); EXPECT_DOUBLE_EQ(b.visitEnd, 1234.5); EXPECT_EQ(b.body, 9000000000ull);
    EXPECT_NEAR(b.stand.x, 10.0, 0.001); EXPECT_NEAR(b.stand.y, -2.5, 0.001); EXPECT_NEAR(b.stand.z, 3.25, 0.001);
    ASSERT_EQ(b.goods.size(), 2u); EXPECT_EQ(b.goods[0].item, "stone"); EXPECT_EQ(b.goods[0].stock, 17); EXPECT_EQ(b.goods[1].stock, 0);
    MsgCaravanState none, nb; EXPECT_TRUE(RoundTrip(none, nb)); EXPECT_FALSE(nb.active); EXPECT_TRUE(nb.goods.empty());
    // malformed
    MsgCaravanState out;
    MsgCaravanState noItem = a; noItem.goods[0].item.clear(); EXPECT_FALSE(RoundTrip(noItem, out));
    MsgCaravanState negStock = a; negStock.goods[1].stock = -1; EXPECT_FALSE(RoundTrip(negStock, out));
    MsgCaravanState bigStock = a; bigStock.goods[1].stock = 1000001; EXPECT_FALSE(RoundTrip(bigStock, out));
    MsgCaravanState noBody = a; noBody.body = 0; EXPECT_FALSE(RoundTrip(noBody, out));
    MsgCaravanState negEnd = a; negEnd.visitEnd = -5.0; EXPECT_FALSE(RoundTrip(negEnd, out));
    MsgCaravanState hugeEnd = a; hugeEnd.visitEnd = 1e13; EXPECT_FALSE(RoundTrip(hugeEnd, out));
    MsgCaravanState nan = a; nan.visitEnd = std::nan(""); EXPECT_FALSE(RoundTrip(nan, out));
    NetWriter w; NetWrite(w, a);
    for (size_t cut = 1; cut < w.bytes.size(); ++cut) { NetReader r(w.bytes.data() + 1, cut - 1); MsgCaravanState m; EXPECT_FALSE(NetRead(r, m)) << "cut " << cut; } // truncated
    { std::vector<uint8_t> g = w.bytes; g.push_back(0); NetReader r(g.data() + 1, g.size() - 1); MsgCaravanState m; EXPECT_FALSE(NetRead(r, m)); } // trailing bytes
    { NetWriter c; Id(c, NetMsg::CaravanState); c.u32(1); c.u8(2); c.u32(1); c.f64(1.0); c.varu(1); c.pos(DVec3{}); c.varu(0); NetReader r(c.bytes.data() + 1, c.bytes.size() - 1); MsgCaravanState m; EXPECT_FALSE(NetRead(r, m)); } // a bad flag
    { NetWriter c; Id(c, NetMsg::CaravanState); c.u32(1); c.u8(1); c.u32(1); c.f64(1.0); c.varu(1); c.pos(DVec3{}); c.varu(kNetCaravanGoodsMax + 1); NetReader r(c.bytes.data() + 1, c.bytes.size() - 1); MsgCaravanState m; EXPECT_FALSE(NetRead(r, m)); } // a count over the cap
}

TEST(NetProto, ForgeActionAndStateRoundTrip) { // (#1613 slice 4)
    MsgForgeAction a; a.body = 42; a.plot = 7; a.part = 3; a.op = 1; a.stroke = 1; a.x = 5; a.y = 4; a.dx = 1; a.dy = 0;
    MsgForgeAction b;
    EXPECT_TRUE(RoundTrip(a, b));
    EXPECT_EQ(b.body, 42u); EXPECT_EQ(b.plot, 7u); EXPECT_EQ(b.part, 3); EXPECT_EQ(b.op, 1); EXPECT_EQ(b.stroke, 1); EXPECT_EQ(b.x, 5); EXPECT_EQ(b.y, 4); EXPECT_EQ(b.dx, 1); EXPECT_EQ(b.dy, 0);
    MsgForgeAction fin; fin.body = 42; fin.plot = 7; fin.part = 3; fin.op = 2;
    EXPECT_TRUE(RoundTrip(fin, b)) << "a finish carries no stroke fields to check";
    const MsgForgeAction good = a;
    MsgForgeAction bad = good; bad.op = 0; EXPECT_FALSE(RoundTrip(bad, b)) << "op 0";
    bad = good; bad.op = 6; EXPECT_FALSE(RoundTrip(bad, b)) << "op 6";
    bad = good; bad.stroke = 5; EXPECT_FALSE(RoundTrip(bad, b)) << "stroke kind 5";
    bad = good; bad.x = 12; EXPECT_FALSE(RoundTrip(bad, b)) << "x off the grid";
    bad = good; bad.y = -1; EXPECT_FALSE(RoundTrip(bad, b)) << "y off the grid";
    bad = good; bad.y = 8; EXPECT_FALSE(RoundTrip(bad, b)) << "y off the grid";
    bad = good; bad.dx = 2; EXPECT_FALSE(RoundTrip(bad, b)) << "a step of 2";
    bad = good; bad.part = -1; EXPECT_FALSE(RoundTrip(bad, b)) << "no part";
    MsgForgeState s; s.body = 42; s.plot = 7; s.part = 3; s.active = true; s.quick = false; s.finished = true; s.pattern = "pick_head";
    s.h.assign(kNetForgeCells, 0); s.h[5 * 1 + 12 * 2] = 3; s.h[95] = 2; s.heat = 640; s.tick = 123; s.strokes = 9; s.waste = 2; s.reheats = 1; s.inputUnits = 36; s.anvilCap = 118; s.metalTier = 2;
    MsgForgeState t;
    EXPECT_TRUE(RoundTrip(s, t));
    EXPECT_TRUE(t.active); EXPECT_TRUE(t.finished); EXPECT_FALSE(t.quick); EXPECT_EQ(t.pattern, "pick_head"); EXPECT_EQ((int)t.h.size(), kNetForgeCells);
    EXPECT_EQ(t.h[29], 3); EXPECT_EQ(t.h[95], 2); EXPECT_EQ(t.heat, 640); EXPECT_EQ(t.tick, 123u); EXPECT_EQ(t.strokes, 9u); EXPECT_EQ(t.waste, 2u);
    EXPECT_EQ(t.reheats, 1u); EXPECT_EQ(t.inputUnits, 36u); EXPECT_EQ(t.anvilCap, 118); EXPECT_EQ(t.metalTier, 2);
    MsgForgeState none; none.body = 42; none.plot = 7; none.part = 3;
    EXPECT_TRUE(RoundTrip(none, t)); EXPECT_FALSE(t.active);
    MsgForgeState hot = s; hot.heat = 1001; EXPECT_FALSE(RoundTrip(hot, t)) << "heat over 1000";
    MsgForgeState tall = s; tall.h[10] = 4; EXPECT_FALSE(RoundTrip(tall, t)) << "a height of 4";
    MsgForgeState noPat = s; noPat.pattern.clear(); EXPECT_FALSE(RoundTrip(noPat, t)) << "no pattern";
    MsgForgeState cap = s; cap.anvilCap = 200; EXPECT_FALSE(RoundTrip(cap, t)) << "a cap over 130";
    NetWriter w; NetWrite(w, s); // every shorter payload decodes to a refusal, never a crash
    for (size_t cut = 0; cut + 1 < w.bytes.size(); ++cut) { NetReader rd(w.bytes.data() + 1, cut); MsgForgeState x; EXPECT_FALSE(NetRead(rd, x)) << "cut at " << cut; }
}
TEST(NetProto, FlareThrowRoundTrips) {
    MsgFlareThrow a{ 7, 42, { 1.0, 2.0, 3.0 }, { 0.0f, 12.0f, 0.0f } }, b;
    EXPECT_TRUE(RoundTrip(a, b));
    EXPECT_EQ(b.id, 7u); EXPECT_EQ(b.body, 42u);
    EXPECT_NEAR(b.from.x, 1.0, 1e-4); EXPECT_NEAR(b.from.y, 2.0, 1e-4); EXPECT_NEAR(b.from.z, 3.0, 1e-4);
    EXPECT_NEAR(b.vel.x, 0.0f, 1e-4); EXPECT_NEAR(b.vel.y, 12.0f, 1e-4); EXPECT_NEAR(b.vel.z, 0.0f, 1e-4);
    MsgFlareThrow bad{ 8, 42, {}, { 1e4f, 0.0f, 0.0f } };
    EXPECT_FALSE(RoundTrip(bad, b));
}

TEST(NetProto, DamageStatusRoundTrips) {
    MsgDamage a, b; // (#4021) field by field: order-safe beside later MsgDamage fields
    a.amount = 8.0f; a.kind = 2; a.hasSource = true; a.body = 1; a.local = DVec3{ 10.0, 60000.0, -3.0 }; a.knockback = 3.0f; a.sourceId = 0x2000000000000005ull;
    a.status = 4; // StatusKind::Poison
    EXPECT_TRUE(RoundTrip(a, b));
    EXPECT_EQ((int)b.status, 4);
    EXPECT_EQ(a.sourceId, b.sourceId);
    a.status = 5; // StatusKind::Shock: the largest valid byte
    EXPECT_TRUE(RoundTrip(a, b));
    EXPECT_EQ((int)b.status, 5);
    a.status = 6; // past Shock: malformed
    EXPECT_FALSE(RoundTrip(a, b));
    a.status = 0; // none: the common case
    EXPECT_TRUE(RoundTrip(a, b));
    EXPECT_EQ((int)b.status, 0);
}

TEST(NetProto, ArmourOpAndWornRoundTrip) {
    MsgArmourOp wear{ 1, 0, "armour_head", "h=bronze;g=wood;b=bronze" }, wearOut;
    EXPECT_TRUE(RoundTrip(wear, wearOut));
    EXPECT_EQ(wearOut.op, 1);
    EXPECT_EQ(wearOut.item, "armour_head");
    EXPECT_EQ(wearOut.data, "h=bronze;g=wood;b=bronze");

    MsgArmourOp off{ 2, 3 }, offOut;
    EXPECT_TRUE(RoundTrip(off, offOut));
    EXPECT_EQ(offOut.op, 2);
    EXPECT_EQ(offOut.slot, 3);

    MsgArmourOp past{ 2, 4 }, pastOut;
    EXPECT_FALSE(RoundTrip(past, pastOut));

    MsgArmourWorn set, setOut;
    set.item[1] = "armour_chest"; set.data[1] = "h=flint;g=oak;w=12";
    EXPECT_TRUE(RoundTrip(set, setOut));
    EXPECT_EQ(setOut.item[1], "armour_chest");
    EXPECT_EQ(setOut.data[1], "h=flint;g=oak;w=12");
    for (int i = 0; i < kNetArmourSlots; ++i) if (i != 1) EXPECT_TRUE(setOut.item[i].empty()) << "slot " << i;

    MsgArmourWorn bare, bareOut;
    EXPECT_TRUE(RoundTrip(bare, bareOut));
    for (int i = 0; i < kNetArmourSlots; ++i) EXPECT_TRUE(bareOut.item[i].empty()) << "slot " << i;
}

TEST(NetProto, CaveGasBlastRoundTrips) {
    MsgCaveGasBlast a{ 0xF0000003u, 1234567890123ull, DVec3{ -1234.567, 0.001, 98765.432 }, 5.0f }, b; // (#3907) pos() quantises to 1 mm
    EXPECT_TRUE(RoundTrip(a, b));
    EXPECT_EQ(b.id, 0xF0000003u); EXPECT_EQ(b.body, 1234567890123ull);
    EXPECT_NEAR(b.local.x, -1234.567, 0.0005 + 1e-9); EXPECT_NEAR(b.local.y, 0.001, 0.0005 + 1e-9); EXPECT_NEAR(b.local.z, 98765.432, 0.0005 + 1e-9);
    EXPECT_FLOAT_EQ(b.radius, 5.0f);
    MsgCaveGasBlast bad = a; bad.radius = 1000.0f; MsgCaveGasBlast badOut;
    EXPECT_FALSE(RoundTrip(bad, badOut)); // (a garbage radius is refused)
}

TEST(NetProto, ChargeFxRoundTrips) {
    MsgChargeFx a{ kChargeFxFuse, 1234567890123ull, DVec3{ -1234.567, 0.001, 98765.432 }, 6.0f, 40 }, b; // (#4235)
    EXPECT_TRUE(RoundTrip(a, b));
    EXPECT_EQ(b.kind, kChargeFxFuse); EXPECT_EQ(b.body, 1234567890123ull); EXPECT_EQ(b.fuseTenths, 40);
    EXPECT_NEAR(b.local.x, -1234.567, 0.0005 + 1e-9); EXPECT_NEAR(b.local.z, 98765.432, 0.0005 + 1e-9);
    EXPECT_FLOAT_EQ(b.radius, 6.0f);
    MsgChargeFx bad = a; bad.radius = 1000.0f; MsgChargeFx badOut;
    EXPECT_FALSE(RoundTrip(bad, badOut)); // (a garbage radius is refused)
}

TEST(NetProto, FluidMessagesRoundTrip) {
    MsgFluidStamp sa{ 4242, 0x1234567890abcdefull }, sb;
    EXPECT_TRUE(RoundTrip(sa, sb)); EXPECT_EQ(sb.tick, 4242u); EXPECT_EQ(sb.hash, 0x1234567890abcdefull);
    MsgFluidMismatch ma{ 4242, 0xfedcba9876543210ull }, mb;
    EXPECT_TRUE(RoundTrip(ma, mb)); EXPECT_EQ(mb.localHash, 0xfedcba9876543210ull);
    MsgFluidResyncWant wa{ 99 }, wb;
    EXPECT_TRUE(RoundTrip(wa, wb)); EXPECT_EQ(wb.tick, 99u);
    MsgFluidState st{ 1234567890123ull, 4242, 64, 200, { 1, 2, 3, 4 } }, stb;
    EXPECT_TRUE(RoundTrip(st, stb)); EXPECT_EQ(stb.body, 1234567890123ull); EXPECT_EQ(stb.total, 200u); ASSERT_EQ(stb.bytes.size(), 4u);
    MsgFluidState over = st; over.offset = 201; MsgFluidState ob;
    EXPECT_FALSE(RoundTrip(over, ob)); // an offset past the end is malformed
    MsgFluidAction ac{ 4242, 7, 2, { 9, 8, 7 } }, acb;
    EXPECT_TRUE(RoundTrip(ac, acb)); EXPECT_EQ(acb.kind, 2); ASSERT_EQ(acb.payload.size(), 3u);
    MsgFluidAction big{ 1, 1, 0, std::vector<uint8_t>(kNetFluidActionPayloadMax + 1, 5) }, bigb;
    EXPECT_FALSE(RoundTrip(big, bigb)); // a payload over the cap is malformed
    MsgTerrainEdit te; te.body = 1; te.center = { 10.0, 20.0, 30.0 }; te.radius = 1.0f; te.flags = 1; te.fluidTick = 4242; MsgTerrainEdit teb;
    EXPECT_TRUE(RoundTrip(te, teb)); EXPECT_EQ(teb.fluidTick, 4242u);
}

TEST(NetProto, FluidStateBoundsRejectedWithoutAlloc) {
    // (#333) offset + bytes.size() must not wrap: offset UINT64_MAX-1 with a 4-byte payload is malformed
    MsgFluidState wrap{ 1, 4242, ~0ull - 1, ~0ull, { 1, 2, 3, 4 } }, wb;
    EXPECT_FALSE(RoundTrip(wrap, wb));
    // an offset past total is malformed
    MsgFluidState over{ 1, 4242, 201, 200, { 1, 2, 3, 4 } }, ob;
    EXPECT_FALSE(RoundTrip(over, ob));
    // a total over the 64 MiB cap is malformed
    MsgFluidState huge{ 1, 4242, 0, 64ull * 1024 * 1024 + 1, { 1, 2, 3, 4 } }, hb;
    EXPECT_FALSE(RoundTrip(huge, hb));
}

TEST(NetProto, TradeRequestAndResultRoundTrip) {
    MsgTradeRequest a{ 7, 1, "egg", 2, 120 }, b; // (#4032) a client's buy command, field by field
    EXPECT_TRUE(RoundTrip(a, b));
    EXPECT_EQ(b.reqId, 7u); EXPECT_EQ(b.side, 1); EXPECT_EQ(b.item, "egg"); EXPECT_EQ(b.qty, 2); EXPECT_EQ(b.price, 120);
    MsgTradeResult ra{ 7, false, "price outside band" }, rb;
    EXPECT_TRUE(RoundTrip(ra, rb));
    EXPECT_EQ(rb.reqId, 7u); EXPECT_FALSE(rb.applied); EXPECT_EQ(rb.reason, "price outside band");
    MsgTradeResult ok{ 7, true, "" }, ob;
    EXPECT_TRUE(RoundTrip(ok, ob));
    EXPECT_TRUE(ob.applied); EXPECT_TRUE(ob.reason.empty());
    const MsgTradeRequest good = a; // one bad field at a time on an otherwise valid request
    MsgTradeRequest out;
    MsgTradeRequest side2 = good; side2.side = 2;
    EXPECT_FALSE(RoundTrip(side2, out));
    MsgTradeRequest qty0 = good; qty0.qty = 0;
    EXPECT_FALSE(RoundTrip(qty0, out));
    MsgTradeRequest qtyBig = good; qtyBig.qty = 1000001;
    EXPECT_FALSE(RoundTrip(qtyBig, out));
    MsgTradeRequest price0 = good; price0.price = 0;
    EXPECT_FALSE(RoundTrip(price0, out));
    MsgTradeRequest priceBig = good; priceBig.price = 1000000001;
    EXPECT_FALSE(RoundTrip(priceBig, out));
    MsgTradeRequest emptyItem = good; emptyItem.item.clear();
    EXPECT_FALSE(RoundTrip(emptyItem, out));
}

TEST(NetProto, MachineStatesAnvilsRoundTrip) {
    MsgMachineStates a{ 9, 2, { 3, 5 }, { { 7, "iron_bloom" }, { 11, "tool_pickaxe" } } }, b;
    EXPECT_TRUE(RoundTrip(a, b));
    ASSERT_EQ(b.working.size(), 2u);
    EXPECT_EQ(b.working[0], 3);
    EXPECT_EQ(b.working[1], 5);
    ASSERT_EQ(b.anvils.size(), 2u);
    EXPECT_EQ(b.anvils[0].first, 7);
    EXPECT_EQ(b.anvils[0].second, "iron_bloom");
    EXPECT_EQ(b.anvils[1].first, 11);
    EXPECT_EQ(b.anvils[1].second, "tool_pickaxe");

    MsgMachineStates bare{ 9, 2, {}, {} }, bb;
    EXPECT_TRUE(RoundTrip(bare, bb));
    EXPECT_TRUE(bb.working.empty());
    EXPECT_TRUE(bb.anvils.empty());
}

TEST(NetProto, MachineStatesStalledAndUnpoweredRoundTrip) {
    MsgMachineStates a{ 9, 2, { 3, 5 }, { { 7, "iron_bloom" } }, { 3, 8 }, { 8 } }, b; // body, plot, working, anvils, stalled, unpowered
    EXPECT_TRUE(RoundTrip(a, b));
    ASSERT_EQ(b.stalled.size(), 2u);
    EXPECT_EQ(b.stalled[0], 3);
    EXPECT_EQ(b.stalled[1], 8);
    ASSERT_EQ(b.unpowered.size(), 1u);
    EXPECT_EQ(b.unpowered[0], 8);

    MsgMachineStates bare{ 9, 2, {}, {}, {}, {} }, bb;
    EXPECT_TRUE(RoundTrip(bare, bb));
    EXPECT_TRUE(bb.stalled.empty());
    EXPECT_TRUE(bb.unpowered.empty());
}

TEST(NetProto, MachineStatesRatesRoundTrip) {
    MsgMachineStates a{ 9, 2, { 3, 5, 8 }, { { 7, "iron_bloom" } }, { 3, 8 }, { 8 }, { 100, 50, 0 } }, b; // working, anvils, stalled, unpowered, rates
    EXPECT_TRUE(RoundTrip(a, b));
    ASSERT_EQ(b.rates.size(), 3u);
    EXPECT_EQ(b.rates[0], 100); EXPECT_EQ(b.rates[1], 50); EXPECT_EQ(b.rates[2], 0);
    MsgMachineStates bare{ 9, 2, {}, {}, {}, {}, {} }, bb;
    EXPECT_TRUE(RoundTrip(bare, bb));
    EXPECT_TRUE(bb.rates.empty());
}

TEST(NetProto, MachineStatesSpeedsRoundTrip) { // (#1311)
    MsgMachineStates a{ 9, 2, { 3 } }, b;
    a.hasSpeeds = true; a.speeds = { { 4, 325 }, { 7, -160 } };
    EXPECT_TRUE(RoundTrip(a, b));
    EXPECT_TRUE(b.hasSpeeds);
    EXPECT_EQ(b.speeds, a.speeds);
    a.speeds.clear(); // everything stopped: an empty list that is still a list
    EXPECT_TRUE(RoundTrip(a, b));
    EXPECT_TRUE(b.hasSpeeds);
    EXPECT_TRUE(b.speeds.empty());
    a.hasSpeeds = false;
    EXPECT_TRUE(RoundTrip(a, b));
    EXPECT_FALSE(b.hasSpeeds);
}

TEST(NetProto, UnknownIdsAreRejected) {
    EXPECT_EQ(NetPeek({}), NetMsg::Count);
    EXPECT_EQ(NetPeek({ (uint8_t)NetMsg::Count }), NetMsg::Count);
    EXPECT_EQ(NetPeek({ 0xFF, 1, 2, 3 }), NetMsg::Count);
    EXPECT_FALSE(ParseAny({ 0xFF, 1, 2, 3 }));
}

TEST(NetProto, EveryIdAloneParsesWithoutACrash) {
    for (int id = 0; id < (int)NetMsg::Count; ++id) {
        std::vector<uint8_t> b{ (uint8_t)id };
        ParseAny(b); // an id with no body: must fail or pass cleanly, never read past the end
        b.resize(64, 0xFF);
        ParseAny(b);
    }
    SUCCEED();
}

// A player state holds its position to 1 mm anywhere within 100 km of a body's centre, whatever the sign (#769).
TEST(NetProto, PlayerStatePositionPrecisionEverywhere) {
    std::mt19937 rng(856);
    std::uniform_real_distribution<double> d(-100000.0, 100000.0);
    double worst = 0.0;
    for (int i = 0; i < 2000; ++i) {
        MsgPlayerState a; a.session = 1; a.tick = 100; a.body = 7; a.local = { d(rng), d(rng), d(rng) };
        MsgPlayerState b;
        ASSERT_TRUE(RoundTrip(a, b));
        worst = std::fmax(worst, std::fmax(std::fabs(b.local.x - a.local.x), std::fmax(std::fabs(b.local.y - a.local.y), std::fabs(b.local.z - a.local.z))));
    }
    EXPECT_LE(worst, 0.0005 + 1e-9);
}

// Quantising a dequantised state changes nothing (the server and client compare quantised states, #769).
TEST(NetProto, QuantizeIsIdempotent) {
    std::mt19937 rng(769);
    std::uniform_real_distribution<float> u(-1.0f, 1.0f);
    for (int i = 0; i < 1000; ++i) {
        MsgPlayerState s; s.session = 2; s.tick = 1000 + i; s.ackInput = 990 + i; s.body = 3;
        s.local = { 60000.0 * u(rng), 60000.0 * u(rng), 60000.0 * u(rng) };
        s.vx = 20.0f * u(rng); s.vy = 20.0f * u(rng); s.vz = 20.0f * u(rng);
        s.yaw = 3.0f * u(rng) + 3.0f; s.pitch = 1.5f * u(rng); s.flags = (uint8_t)(i & 63);
        s.jumpBuffer = 0.1f + 0.1f * u(rng); s.jetpackFuel = 0.5f + 0.5f * u(rng); s.action = (uint8_t)(i % 3); s.actionPhase = 0.5f + 0.5f * u(rng);
        const PlayerStateQ q = NetQuantize(s);
        ASSERT_TRUE(NetQuantize(NetDequantize(q, s.tick)) == q) << "state " << i;
    }
}

// Mutated real messages (one to eight flipped bits) parse or fail cleanly; a different seed from the self-test's.
TEST(NetProto, BitFlipsNeverCrash) {
    std::vector<std::vector<uint8_t>> samples;
    { MsgHello m{ kNetProtocol, "build", "name", "pw", "0f0f0f0f-1234-4abc-8def-0123456789ab" }; NetWriter w; NetWrite(w, m); samples.push_back(w.bytes); }
    { MsgChat m{ 3, "hello" }; NetWriter w; NetWrite(w, m); samples.push_back(w.bytes); }
    { MsgSyncData m; m.snapshot = 1; m.entry = 2; m.offset = 0; m.size = 300; m.bytes.assign(300, 7); NetWriter w; NetWrite(w, m); samples.push_back(w.bytes); }
    { MsgGraves m; m.graves.push_back({ 1, "terra", DVec3{ 1, 2, 3 }, "a", "b", 1, 5 }); NetWriter w; NetWrite(w, m); samples.push_back(w.bytes); }
    { MsgTeamState m; m.team = 1; m.name = "t"; m.members = { { "x", true, false, true, 50.0f } }; NetWriter w; NetWrite(w, m); samples.push_back(w.bytes); }
    std::mt19937 rng(20261118);
    for (int i = 0; i < 20000; ++i) {
        std::vector<uint8_t> m = samples[i % samples.size()];
        const int flips = 1 + (int)(rng() % 8);
        for (int k = 0; k < flips; ++k) m[rng() % m.size()] ^= (uint8_t)(1u << (rng() % 8));
        ParseAny(m);
    }
    SUCCEED();
}

// (#1365) The largest value each sender writes must read back: a read range left at an older maximum drops the message on
// the receiving side without a trace (a till's flag 16 on every client; a campfire's machine action 10 on the server).
// Widen a range here and in its NetRead together when a new flag, kind or action is added.
TEST(NetProto, ABeltRequestOutsideItsBoundsIsRefused) { // (#2054)
    MsgPartRequest q, back; q.seq = 1; q.op = NetPartOp::BeltAdd; q.body = 2; q.plot = 9; q.belt.material = "basic";
    q.belt.points = { 0, 0, 0, 8, 0, 0 };
    EXPECT_TRUE(RoundTrip(q, back)) << "two corners: the shortest run";
    q.belt.points = { 0, 0, 0 };
    EXPECT_FALSE(RoundTrip(q, back)) << "one corner is no run";
    q.belt.points.assign(kNetBeltPointsMax * 3, 0);
    EXPECT_TRUE(RoundTrip(q, back));
    q.belt.points = { 0, 0, 0, 9000000, 0, 0 };
    EXPECT_FALSE(RoundTrip(q, back)) << "a corner far off any plot";
    q.belt.points = { 0, 0, 0, 8, 0, 0 }; q.plot = 0;
    EXPECT_FALSE(RoundTrip(q, back)) << "a belt goes into a plot there is";
    q.plot = 9; q.op = NetPartOp::NewPlot;
    EXPECT_FALSE(RoundTrip(q, back)) << "NewPlot is the server's";
}

TEST(NetProto, ATubeFilterRoundTrips) { // (#1695)
    MsgPartRequest q, back; q.seq = 3; q.op = NetPartOp::TubeFilter; q.body = 2; q.plot = 9; q.belt.id = 4; q.belt.filter = { "stone", "sand" };
    ASSERT_TRUE(RoundTrip(q, back));
    EXPECT_EQ(back.op, NetPartOp::TubeFilter);
    EXPECT_EQ(back.belt.id, 4u);
    EXPECT_EQ(back.belt.filter, q.belt.filter);
    q.belt.filter.clear();
    ASSERT_TRUE(RoundTrip(q, back)) << "empty: any item";
    EXPECT_TRUE(back.belt.filter.empty());
    MsgPlotEdit e, g; e.session = 2; e.op = NetPartOp::TubeFilter; e.body = 2; e.plot = 9; e.belt.id = 4; e.belt.filter.assign(kNetTubeFilterMax, "stone");
    ASSERT_TRUE(RoundTrip(e, g));
    EXPECT_EQ(g.belt.filter, e.belt.filter);
}

// (#3814) Hostile tube data is refused: each case is a well formed message with one value out of bounds.
TEST(NetProto, BadTubeContentsAreRefused) {
    MsgBeltSnapshot good; good.body = 9; good.plot = 2; good.snap.epoch = 1;
    ConduitRun run; run.id = 4; run.kind = ConduitKind::Tube; run.material = "tube"; run.size = 2; run.points = { { 0, 8, 2 }, { 8, 8, 2 } };
    TubeLine l = Tube_MakeLine(run, 4); // length 64
    l.end = TubeEnd::Out; l.outs = { { 0, -1, 8 } };
    l.packets = { { 3, 10, 1 }, { 3, 20, 1 } };
    good.snap.tubeRuns = { run }; good.snap.tubes = { l };
    auto reads = [](const auto& m) {
        NetWriter w; NetWrite(w, m);
        NetReader r(w.bytes.data() + 1, w.bytes.size() - 1);
        std::decay_t<decltype(m)> out;
        return NetRead(r, out);
    };
    ASSERT_TRUE(reads(good));
    const std::vector<void (*)(MsgBeltSnapshot&)> breaks = {
        [](MsgBeltSnapshot& m) { m.snap.tubeRuns[0].kind = ConduitKind::Belt; },
        [](MsgBeltSnapshot& m) { m.snap.tubes[0].length = -1; },
        [](MsgBeltSnapshot& m) { m.snap.tubes[0].speed = -1; },
        [](MsgBeltSnapshot& m) { m.snap.tubes[0].end = (TubeEnd)3; },
        [](MsgBeltSnapshot& m) { m.snap.tubes[0].rr = -1; },
        [](MsgBeltSnapshot& m) { m.snap.tubes[0].wait = kTubeRechooseTicks + 1; },
        [](MsgBeltSnapshot& m) { m.snap.tubes[0].outs[0].line = 1; },
        [](MsgBeltSnapshot& m) { m.snap.tubes[0].outs[0].pos = 65; },
        [](MsgBeltSnapshot& m) { m.snap.tubes[0].packets[1].gap = kTubeGap - 1; },
        [](MsgBeltSnapshot& m) { m.snap.tubes[0].packets[1].gap = 60; }, // past the tube's start
        [](MsgBeltSnapshot& m) { m.snap.tubes[0].packets[0].item = -1; },
        [](MsgBeltSnapshot& m) { m.snap.tubes[0].packets[0].dest = -2; },
    };
    for (size_t i = 0; i < breaks.size(); ++i) {
        MsgBeltSnapshot bad = good;
        breaks[i](bad);
        EXPECT_FALSE(reads(bad)) << "snapshot case " << i;
    }
    MsgBeltSteps steps; steps.first = 1; steps.steps.resize(1);
    steps.steps[0].tubeSinks = { 1, 2 };
    ASSERT_TRUE(reads(steps));
    steps.steps[0].tubeSinks = { 2, 2 };
    EXPECT_FALSE(reads(steps)) << "ordinals rise";
    steps.steps[0].tubeSinks = {}; steps.steps[0].tubeWakes = { (int)kTubeSyncMaxLines };
    EXPECT_FALSE(reads(steps)) << "a line past the cap";
    steps.steps[0].tubeWakes = {}; steps.steps[0].tubeLoads = { { 0, -1, 0 } };
    EXPECT_FALSE(reads(steps)) << "an item below 0";
}

// (#3814) Over a tube cap: the writer leaves the tubes out, and a message that carries them anyway is refused.
TEST(NetProto, OverCapTubesAreLeftOutAndRefused) {
    ConduitRun run; run.id = 4; run.kind = ConduitKind::Tube; run.material = "tube"; run.size = 2; run.points = { { 0, 8, 2 }, { 8, 8, 2 } };
    const TubeLine plain = Tube_MakeLine(run, 4);
    // `lines` lines, the first `junctions` of them with `ways` outs
    auto make = [&](size_t lines, size_t junctions, size_t ways) {
        MsgBeltSnapshot m; m.body = 9; m.plot = 2; m.snap.epoch = 1;
        m.snap.tubeRuns.assign(lines, run); m.snap.tubes.assign(lines, plain);
        for (size_t i = 0; i < junctions; ++i) { m.snap.tubes[i].end = TubeEnd::Out; m.snap.tubes[i].outs.assign(ways, TubeOut{ 0, -1, 8 }); }
        return m;
    };
    auto read = [](const std::vector<uint8_t>& bytes, MsgBeltSnapshot& out) {
        NetReader r(bytes.data() + 1, bytes.size() - 1);
        return NetRead(r, out);
    };
    // The message with its tube section written unchecked: an empty one ends in two zero counts (tube lines, names).
    auto forced = [](const MsgBeltSnapshot& m) {
        MsgBeltSnapshot bare = m; bare.snap.tubes.clear(); bare.snap.tubeRuns.clear();
        NetWriter w; NetWrite(w, bare);
        w.bytes.resize(w.bytes.size() - 2);
        WriteTubeLines(w, m.snap);
        WriteBeltNames(w, m.names);
        return w.bytes;
    };
    const size_t perLine = (size_t)kTubeSyncMaxOuts, full = (size_t)kTubeSyncMaxTotalOuts / perLine;
    MsgBeltSnapshot got;
    ASSERT_TRUE(read(forced(make(full, full, perLine)), got)) << "at the caps";
    EXPECT_EQ(got.snap.tubes.size(), full);
    // one line long enough to hold `n` packets
    auto packed = [&](size_t n) {
        MsgBeltSnapshot m = make(1, 0, 0);
        m.snap.tubes[0].length = (int)(n * kTubeGap);
        m.snap.tubes[0].packets.assign(n, TubePacket{ 0, kTubeGap, -1 });
        return m;
    };
    ASSERT_TRUE(read(forced(packed((size_t)kTubeSyncMaxPackets)), got)) << "packets at the cap";
    EXPECT_EQ(got.snap.tubes[0].packets.size(), (size_t)kTubeSyncMaxPackets);
    const MsgBeltSnapshot over[] = { make(2, 1, perLine + 1), make(full + 1, full + 1, perLine), make((size_t)kTubeSyncMaxLines + 1, 0, 0),
                                     packed((size_t)kTubeSyncMaxPackets + 1) };
    for (size_t i = 0; i < std::size(over); ++i) {
        EXPECT_FALSE(read(forced(over[i]), got)) << "refused, case " << i;
        NetWriter w; NetWrite(w, over[i]);
        ASSERT_TRUE(read(w.bytes, got)) << "the writer's own, case " << i;
        EXPECT_TRUE(got.snap.tubes.empty()) << "case " << i;
    }
}

TEST(NetProto, ATubeSnapshotRoundTrips) { // (#1695) a tube run crosses the belt snapshot wire
    MsgBeltSnapshot a, b; a.body = 9; a.plot = 2; a.snap.epoch = 7; a.snap.step = 12345;
    ConduitRun run; run.id = 4; run.kind = ConduitKind::Tube; run.material = "tube"; run.size = 2;
    run.points = { { 0, 8, 2 }, { 40, 8, 2 } };
    BeltLine l = Belt_MakeLine(run, 8);
    Belt_TryInsert(l, 3, 0);
    a.snap.runs = { run }; a.snap.lines = { l }; a.names = { { 3, "stone" } };
    EXPECT_TRUE(RoundTrip(a, b)) << "the decoder's bound covers the Tube kind";
    ASSERT_EQ(b.snap.runs.size(), 1u);
    EXPECT_TRUE(b.snap.runs[0].kind == ConduitKind::Tube);
    EXPECT_EQ(b.snap.runs[0].material, "tube");
    EXPECT_EQ(b.snap.runs[0].size, 2);
    ASSERT_EQ(b.snap.lines.size(), 1u);
    EXPECT_EQ(Belt_Checksum(b.snap.lines[0]), Belt_Checksum(l));
    NetWriter w; Id(w, NetMsg::BeltSnapshot); w.varu(9); w.u32(2); w.u32(7); w.vari(12345); w.varu(1);
    w.vari(4); w.u8((uint8_t)ConduitKind::Tube + 1); w.str("tube"); w.varu(2);
    NetReader r(w.bytes.data() + 1, w.bytes.size() - 1);
    MsgBeltSnapshot bad;
    EXPECT_FALSE(NetRead(r, bad)) << "a kind byte above Tube is still refused";
}

// (#3405) Micro: bits of 1/16 cell, a request into a plot there is, a Stamp only as a request (the host expands it).
TEST(NetProto, MicroRoundTrip) {
    MsgPartRequest q, back; q.seq = 8; q.op = NetPartOp::Micro; q.body = 2; q.plot = 3;
    q.micro.mode = 0; q.micro.material = 7; q.micro.orient = 5; q.micro.x = -17; q.micro.y = 40; q.micro.z = 99999;
    q.micro.boxes = { { 0, 0, 0, 16, 16, 16 }, { 3, 255, 200, 1, 2, 64 } };
    EXPECT_TRUE(RoundTrip(q, back)) << "an Add request with two boxes";
    EXPECT_EQ(back.op, NetPartOp::Micro);
    EXPECT_EQ(back.plot, 3);
    EXPECT_EQ(back.micro.mode, 0);
    EXPECT_EQ(back.micro.material, 7);
    EXPECT_EQ(back.micro.orient, 5);
    EXPECT_EQ(back.micro.x, -17);
    EXPECT_EQ(back.micro.y, 40);
    EXPECT_EQ(back.micro.z, 99999);
    ASSERT_EQ(back.micro.boxes.size(), 2u);
    EXPECT_EQ(back.micro.boxes[0].ox, 0); EXPECT_EQ(back.micro.boxes[0].sx, 16);
    EXPECT_EQ(back.micro.boxes[1].oy, 255); EXPECT_EQ(back.micro.boxes[1].sz, 64);
    q.micro.mode = 2; q.micro.orient = (uint8_t)(0x80 | 3); q.micro.stamp = "sill"; // a Stamp: mirrored, the host expands it
    EXPECT_TRUE(RoundTrip(q, back)) << "a Stamp request";
    EXPECT_EQ(back.micro.mode, 2);
    EXPECT_EQ(back.micro.orient, (uint8_t)(0x80 | 3));
    EXPECT_EQ(back.micro.stamp, "sill");
    MsgPlotEdit e, eb; e.session = 2; e.seq = 8; e.op = NetPartOp::Micro; e.body = 2; e.plot = 9;
    e.micro.mode = 0; e.micro.material = 7; e.micro.orient = 5; e.micro.x = -17; e.micro.y = 40; e.micro.z = 99999;
    e.micro.boxes = { { 0, 0, 0, 16, 16, 16 }, { 3, 255, 200, 1, 2, 64 }, { 16, 16, 16, 8, 8, 8 } };
    EXPECT_TRUE(RoundTrip(e, eb)) << "the host's expanded boxes";
    EXPECT_EQ(eb.micro.boxes.size(), 3u);
    EXPECT_EQ(eb.micro.boxes[2].sx, 8);
    // Bad inputs never read as valid.
    MsgPlotEdit bad = e; bad.micro.mode = 2; bad.micro.stamp = "sill";
    EXPECT_FALSE(RoundTrip(bad, eb)) << "a Stamp is a request, not an edit";
    MsgPartRequest many; many.seq = 8; many.op = NetPartOp::Micro; many.body = 2; many.plot = 3;
    many.micro.mode = 0; many.micro.material = 7; many.micro.orient = 5; many.micro.x = -17; many.micro.y = 40; many.micro.z = 99999;
    many.micro.boxes.assign(kNetMicroBoxesMax + 1, NetMicroBox{}); // 65 boxes, written raw (a writer would clamp to 64)
    { // written raw: the reader's box count is what the message says, not what a writer would clamp to
        NetWriter w; Id(w, NetMsg::PartRequest); w.u32(many.seq); w.u8((uint8_t)many.op); w.varu(many.body); w.varu(many.plot);
        w.u8(many.micro.mode); w.u8(many.micro.material); w.u8(many.micro.orient); w.vari(many.micro.x); w.vari(many.micro.y); w.vari(many.micro.z);
        w.varu(many.micro.boxes.size());
        for (const NetMicroBox& b : many.micro.boxes) { w.u8(b.ox); w.u8(b.oy); w.u8(b.oz); w.u8(b.sx); w.u8(b.sy); w.u8(b.sz); }
        NetReader r(w.bytes.data() + 1, w.bytes.size() - 1);
        MsgPartRequest mb;
        EXPECT_FALSE(NetRead(r, mb)) << "more boxes than one message carries";
    }
    MsgPartRequest thin; thin.seq = 8; thin.op = NetPartOp::Micro; thin.body = 2; thin.plot = 3;
    thin.micro.mode = 0; thin.micro.material = 7; thin.micro.orient = 5; thin.micro.x = -17; thin.micro.y = 40; thin.micro.z = 99999;
    thin.micro.boxes = { { 0, 0, 0, 0, 16, 16 } };
    EXPECT_FALSE(RoundTrip(thin, back)) << "a box of no size at all";
}

// (#3405) The new op is its own branch: the parts around it still read as before.
TEST(NetProto, MicroOpsLeaveOthersAlone) {
    MsgPartRequest q, back; q.seq = 4; q.op = NetPartOp::Place; q.body = 2; q.plot = 0; q.anchor[0] = 12.5f; q.anchor[1] = 59991.123f; q.anchor[2] = -3.0f;
    q.part = { 1, -3, 7, 120, 5, 2 };
    EXPECT_TRUE(RoundTrip(q, back)) << "a Place request still reads";
    EXPECT_EQ(back.op, NetPartOp::Place);
    EXPECT_EQ(back.part.type, 1);
    EXPECT_EQ(back.part.x, -3);
    MsgPlotEdit e, eb; e.session = 2; e.seq = 4; e.op = NetPartOp::Remove; e.body = 2; e.plot = 9; e.partIndex = 17;
    EXPECT_TRUE(RoundTrip(e, eb)) << "a Remove edit still reads";
    EXPECT_EQ(eb.op, NetPartOp::Remove);
    EXPECT_EQ(eb.partIndex, 17);
}

TEST(NetProto, MachineActionHandInRoundTrips) { // (#3770) action 19 is kMachineActHandIn in machineact.h; this file does not include it
    MsgMachineAction handIn; handIn.body = 1; handIn.plot = 3; handIn.part = 2; handIn.action = 19; handIn.count = 0;
    MsgMachineAction back;
    EXPECT_TRUE(RoundTrip(handIn, back)) << "a milestone hand-in (action 19) reaches the server";
    EXPECT_EQ(back.action, 19);
    EXPECT_EQ(back.body, 1u);
    EXPECT_EQ(back.plot, 3u);
    EXPECT_EQ(back.part, 2);
    EXPECT_TRUE(back.item.empty());
}

TEST(NetProto, TheLargestValueEachSenderWritesReadsBack) {
    MsgTerrainEdit till; till.body = 1; till.center = { 10.0, 60000.0, -2.0 }; till.radius = 0.6f; till.flags = 16; till.session = 2; till.seq = 1;
    MsgTerrainEdit tillBack;
    EXPECT_TRUE(RoundTrip(till, tillBack)) << "a till (flag 16, #1085) reaches the clients";
    EXPECT_EQ(tillBack.flags, 16);
    MsgTerrainEdit all = till; all.flags = 1 | 2 | 4 | 8 | 16 | 32; all.hx = all.hy = all.hz = 0.5f; all.ax[0] = 1.0f; all.ay[1] = 1.0f;
    EXPECT_TRUE(RoundTrip(all, tillBack)) << "every edit flag at once";
    MsgTerrainEdit beyond = till; beyond.flags = 64;
    EXPECT_FALSE(RoundTrip(beyond, tillBack)) << "a flag nobody sends is still refused";
    MsgMachineAction fire; fire.body = 1; fire.plot = 3; fire.part = 0; fire.action = 10; fire.count = 1;
    MsgMachineAction fireBack;
    EXPECT_TRUE(RoundTrip(fire, fireBack)) << "a campfire's light / put out (action 10, #1103) reaches the server";
    EXPECT_EQ(fireBack.action, 10);
    MsgMachineAction pick = fire; pick.action = 16; pick.item = "basic_circuit"; pick.count = 0; // a recipe pick (16, #2326)
    EXPECT_TRUE(RoundTrip(pick, fireBack)) << "a recipe pick (action 16) reaches the server";
    EXPECT_EQ(fireBack.action, 16);
    MsgMachineAction phial = fire; phial.action = 17; phial.item = "phial_fire"; phial.count = 0; // a phial on a vessel (17, #1400)
    EXPECT_TRUE(RoundTrip(phial, fireBack)) << "a phial use (action 17) reaches the server";
    EXPECT_EQ(fireBack.action, 17);
    EXPECT_EQ(fireBack.item, "phial_fire");
    MsgMachineAction hatch = fire; hatch.action = 18; hatch.item.clear(); hatch.count = 0; // a station hatch swung (18, #1275)
    EXPECT_TRUE(RoundTrip(hatch, fireBack)) << "a hatch toggle (action 18) reaches the server";
    EXPECT_EQ(fireBack.action, 18);
    MsgMachineAction cache = fire; cache.action = 13; cache.count = 0;
    EXPECT_TRUE(RoundTrip(cache, fireBack)) << "a cache's open (13, #2150) reaches the server";
    MsgMachineAction alt = fire; alt.action = 14; alt.item = "packed_coke"; alt.count = 0;
    EXPECT_TRUE(RoundTrip(alt, fireBack)) << "choosing an alternate recipe (14, #2072) reaches the server";
    EXPECT_EQ(fireBack.item, "packed_coke");
    MsgMachineAction past = fire; past.action = kNetMachineActionMax + 1;
    EXPECT_FALSE(RoundTrip(past, fireBack));
    MsgGearBench big; big.op = 2; big.item = std::string(64, 'a'); big.data = "h=" + std::string(253, 'a'); big.affix = std::string(24, 'b'); // (#3353) item 64, data 255, affix 24
    MsgGearBench back;
    EXPECT_TRUE(RoundTrip(big, back)) << "the largest bench request (#3353) reaches the server";
    EXPECT_EQ(back.item.size(), 64u);
    EXPECT_EQ(back.data.size(), 255u);
    EXPECT_EQ(back.affix.size(), 24u);
    EXPECT_EQ(back.op, 2);
    big.op = 1; big.affix.clear();
    EXPECT_TRUE(RoundTrip(big, back)) << "a salvage needs no affix";
    big.op = 2;
    EXPECT_FALSE(RoundTrip(big, back)) << "an affix request names an affix";
    MsgEditRequest q; q.seq = 1; q.kind = NetEditKind::Till; q.body = 1; q.hit = q.center = { 10.0, 60000.0, -2.0 }; q.radius = 0.6f;
    MsgEditRequest qBack;
    EXPECT_TRUE(RoundTrip(q, qBack)) << "the till request (kind Till) reaches the server";
    MsgWelcome wel; wel.session = 1; wel.settings = { 3, false, false, 8 }; // (#3278) easy, the largest difficulty a host sends
    MsgWelcome welBack;
    EXPECT_TRUE(RoundTrip(wel, welBack)) << "a Welcome of an Easy world reaches the client";
    EXPECT_EQ(welBack.settings.difficulty, 3);
    wel.settings.difficulty = 4;
    EXPECT_FALSE(RoundTrip(wel, welBack)) << "a difficulty nobody sends is still refused";
    // (#3906) largest fresh values
    MsgInventoryDelta invBig{ "raw_meat", 1.0, "", "", std::numeric_limits<int64_t>::max() }, invBigBack;
    EXPECT_TRUE(RoundTrip(invBig, invBigBack)) << "inventory delta with max fresh round-trips";
    EXPECT_EQ(invBigBack.fresh, std::numeric_limits<int64_t>::max());
    MsgMachineView mvBig, mvBigBack;
    mvBig.body = 1; mvBig.plot = 0; mvBig.part = 0; mvBig.view.status = MachineStatus::Idle;
    mvBig.view.inSlots = { { "iron_ore", 3 } };
    mvBig.view.inFresh = { std::numeric_limits<int64_t>::max() };
    EXPECT_TRUE(RoundTrip(mvBig, mvBigBack)) << "machine view with max inFresh round-trips";
    EXPECT_EQ(mvBigBack.view.inFresh[0], std::numeric_limits<int64_t>::max());
    MsgTradeRequest tradeBig{ 0xFFFFFFFFu, 1, std::string(64, 'x'), 1000000, 1000000000 }, tradeBigBack; // (#4032) the largest a sender may write
    EXPECT_TRUE(RoundTrip(tradeBig, tradeBigBack)) << "the largest trade request reaches the host";
    EXPECT_EQ(tradeBigBack.reqId, 0xFFFFFFFFu); EXPECT_EQ(tradeBigBack.side, 1); EXPECT_EQ(tradeBigBack.item.size(), 64u);
    EXPECT_EQ(tradeBigBack.qty, 1000000); EXPECT_EQ(tradeBigBack.price, 1000000000);
}

TEST(NetProto, TerrainEditUnfillFlagRoundTrips) {
    MsgTerrainEdit u; u.body = 1; u.center = { 10.0, 60000.0, -2.0 }; u.radius = 3.0f; u.flags = 32; u.session = 2; u.seq = 1; // (#3010) the host's unfill (flag 32, #2789)
    MsgTerrainEdit uBack;
    EXPECT_TRUE(RoundTrip(u, uBack)) << "the host's unfill edit (flag 32) reaches the clients";
    EXPECT_EQ(uBack.flags, 32);
    MsgTerrainEdit beyond = u; beyond.flags = 64;
    EXPECT_FALSE(RoundTrip(beyond, uBack)) << "a flag nobody sends (64) is still refused";
}

TEST(NetProto, AboardStepRoundTrips) { // (#3701) a rider's step carries its seat pose in the fly pose fields
    MsgInputs a, b;
    a.steps = { { 8001, 0ull, 0ull, 0.0f, 0.0f, 1.0f }, { 8000, 0ull, 0ull, 0.0f, 0.0f, 1.0f } };
    a.steps[0].aboard = true; a.steps[0].flyBody = 0xABCDull; a.steps[0].flyLocal = { 60012.3456, -123.4567, 0.0005 };
    a.steps[0].fvx = 12.34f; a.steps[0].fvy = -0.5f; a.steps[0].fvz = 250.0f;
    EXPECT_TRUE(RoundTrip(a, b)) << "an aboard step reaches the host";
    ASSERT_EQ(b.steps.size(), 2u);
    EXPECT_TRUE(b.steps[0].aboard) << "the rider flag rides on its step";
    EXPECT_FALSE(b.steps[0].fly) << "a rider is not a flyer";
    EXPECT_FALSE(b.steps[1].aboard) << "the steps around it carry none";
    EXPECT_EQ(b.steps[0].flyBody, 0xABCDull);
    const double dp = std::fmax(std::fabs(b.steps[0].flyLocal.x - 60012.3456), std::fabs(b.steps[0].flyLocal.y + 123.4567));
    EXPECT_LE(dp, 0.0005 + 1e-9) << "the seat pose keeps its 1 mm";
    EXPECT_EQ(b.steps[1].flyBody, 0ull) << "a step without a pose carries none";
}

TEST(NetProto, FreshnessFieldsRoundTrip) { // (#3906)
    // MsgInventoryDelta with a positive fresh value
    MsgInventoryDelta a{ "raw_meat", 1.0, "", "", 144000 }, b;
    EXPECT_TRUE(RoundTrip(a, b)) << "inventory delta with fresh round-trips";
    EXPECT_EQ(b.item, "raw_meat");
    EXPECT_EQ(b.amount, 1.0);
    EXPECT_EQ(b.fresh, 144000);
    // MsgInventoryDelta with fresh = -1 (untracked)
    MsgInventoryDelta c{ "raw_meat", 1.0, "", "", -1 }, d;
    EXPECT_TRUE(RoundTrip(c, d)) << "fresh -1 round-trips";
    EXPECT_EQ(d.fresh, -1);
    // MsgInventoryDelta with fresh = -2 is refused
    MsgInventoryDelta e{ "raw_meat", 1.0, "", "", -2 }, f;
    EXPECT_FALSE(RoundTrip(e, f)) << "fresh -2 is refused";
    // MachineView with inFresh { 72000, -1, 48000 }
    MsgMachineView mv, mvr;
    mv.body = 1; mv.plot = 0; mv.part = 0; mv.view.status = MachineStatus::Idle;
    mv.view.inSlots = { { "iron_ore", 3 }, { "iron_ore", 2 }, { "iron_ore", 1 } };
    mv.view.inFresh = { 72000, -1, 48000 };
    EXPECT_TRUE(RoundTrip(mv, mvr)) << "machine view with inFresh round-trips";
    EXPECT_EQ(mvr.view.inFresh.size(), 3u);
    EXPECT_EQ(mvr.view.inFresh[0], 72000);
    EXPECT_EQ(mvr.view.inFresh[1], -1);
    EXPECT_EQ(mvr.view.inFresh[2], 48000);
    // MachineView with a slot index >= inSlots.size() is refused
    {
        MsgMachineView mv3, mvr3;
        mv3.body = 1; mv3.plot = 0; mv3.part = 0; mv3.view.status = MachineStatus::Idle;
        mv3.view.inSlots = { { "iron_ore", 3 }, { "iron_ore", 2 }, { "iron_ore", 1 } }; // size 3
        mv3.view.inFresh.resize(6, -1);
        mv3.view.inFresh[0] = 72000;
        mv3.view.inFresh[5] = 5000; // slot index 5, but inSlots.size() is 3
        mv3.view.inFresh[2] = 48000;
        EXPECT_FALSE(RoundTrip(mv3, mvr3)) << "inFresh slot index >= inSlots.size() is refused";
    }
}

TEST(NetProto, HitResultRoundTripsAndRefusesBadValues) { // (#3391)
    MsgHitResult a{ 7, 42, DVec3{ 10.0, 60000.0, -3.0 }, 13.5f, 2.25f, 2, 4, kNetHitShot, kNetHitCrit | kNetHitResisted }, b;
    ASSERT_TRUE(RoundTrip(a, b));
    EXPECT_EQ(b.netId, 7u); EXPECT_EQ(b.body, 42u);
    EXPECT_NEAR(b.pos.y, 60000.0, 0.01);
    EXPECT_FLOAT_EQ(b.dealt, 13.5f); EXPECT_FLOAT_EQ(b.extraDealt, 2.25f);
    EXPECT_EQ((int)b.type, 2); EXPECT_EQ((int)b.extraType, 4);
    EXPECT_EQ((int)b.source, (int)kNetHitShot); EXPECT_EQ((int)b.flags, 3);
    MsgHitResult zero, z2;
    ASSERT_TRUE(RoundTrip(zero, z2)) << "a hit with 0 dealt";
    EXPECT_FLOAT_EQ(z2.dealt, 0.0f);
    MsgHitResult bad = a; bad.dealt = -1.0f; EXPECT_FALSE(RoundTrip(bad, b));
    bad = a; bad.type = 7; EXPECT_FALSE(RoundTrip(bad, b));
    bad = a; bad.source = 3; EXPECT_FALSE(RoundTrip(bad, b));
    bad = a; bad.flags = 4; EXPECT_FALSE(RoundTrip(bad, b));
}

TEST(NetProto, MachineViewRotationRoundTrips) { // (#3949)
    MsgMachineView a, b;
    a.body = 1; a.plot = 0; a.part = 0;
    a.view.rotation = true; a.view.rpm = 37.5f; a.view.rotStatus = "Too slow"; a.view.speedPercent = 62; a.view.stressPercent = 160;
    EXPECT_TRUE(RoundTrip(a, b));
    EXPECT_TRUE(b.view.rotation);
    EXPECT_FLOAT_EQ(b.view.rpm, 37.5f);
    EXPECT_STREQ(b.view.rotStatus, "Too slow");
    EXPECT_EQ(b.view.speedPercent, 62);
    EXPECT_EQ(b.view.stressPercent, 160);

    MsgMachineView plain, plainBack; // a machine on no shaft
    plain.body = 1; plain.plot = 0; plain.part = 0;
    EXPECT_TRUE(RoundTrip(plain, plainBack));
    EXPECT_FALSE(plainBack.view.rotation);
    EXPECT_STREQ(plainBack.view.rotStatus, "");

    a.view.rotJam = "geared too far"; a.view.capacity = 256; a.view.demand = 384; // (#1311)
    EXPECT_TRUE(RoundTrip(a, b));
    EXPECT_STREQ(b.view.rotJam, "geared too far");
    EXPECT_EQ(b.view.capacity, 256);
    EXPECT_EQ(b.view.demand, 384);
    a.view.demand = -1;
    EXPECT_FALSE(RoundTrip(a, b)) << "a negative SU is refused";
    a.view.demand = 384;

    a.view.rotLimit = "steel gearbox"; // (#5966) the last of Rotation::Limited
    EXPECT_TRUE(RoundTrip(a, b));
    EXPECT_STREQ(b.view.rotLimit, "steel gearbox");
    a.view.rotLimit = "wooden cogwheel"; // (#5636)
    EXPECT_TRUE(RoundTrip(a, b));
    EXPECT_STREQ(b.view.rotLimit, "wooden cogwheel");
    a.view.rotLimit = "iron gearbox";
    EXPECT_TRUE(RoundTrip(a, b));
    EXPECT_STREQ(b.view.rotLimit, "iron gearbox");

    a.view.stressPercent = 10000;
    EXPECT_FALSE(RoundTrip(a, b)) << "stress above what Rotation::StressPercent returns is refused";
}

TEST(NetProto, NoAnchorSendsAsNoPower) { // (#3794) NoAnchor never goes on the wire
    MsgMachineView a, b;
    a.body = 9; a.plot = 2; a.part = 3; a.view.valid = true; a.view.status = MachineStatus::NoAnchor;
    EXPECT_TRUE(RoundTrip(a, b));
    EXPECT_EQ(b.view.status, MachineStatus::NoPower);
    a.view.status = MachineStatus::Working;
    EXPECT_TRUE(RoundTrip(a, b));
    EXPECT_EQ(b.view.status, MachineStatus::Working);
}

TEST(NetProto, DamageCarriesDealtTypeAndOutcome) {
    MsgDamage a{ 8.0f, 2, true, 1, DVec3{ 10.0, 60000.0, -3.0 }, 3.0f, 0x2000000000000005ull, 5.5f, 2, 4, 1.5f, 6 }, b;
    EXPECT_TRUE(RoundTrip(a, b));
    EXPECT_FLOAT_EQ(b.dealt, 5.5f);
    EXPECT_FLOAT_EQ(b.extraAmount, 1.5f);
    EXPECT_EQ((int)b.type, 2);
    EXPECT_EQ((int)b.extraType, 4);
    EXPECT_EQ((int)b.outcome, 6);

    MsgDamage d, d2;
    EXPECT_TRUE(RoundTrip(d, d2));
    EXPECT_FLOAT_EQ(d2.dealt, 0.0f);
    EXPECT_EQ((int)d2.type, 0);
    EXPECT_EQ((int)d2.outcome, 0);

    MsgDamage bad = a;
    bad.outcome = 8;
    MsgDamage x;
    EXPECT_FALSE(RoundTrip(bad, x));

    MsgDamage bad2 = a;
    bad2.type = 7;
    EXPECT_FALSE(RoundTrip(bad2, x));
}

TEST(NetProto, DamageKnockAndHitFxRoundTrip) { // (#3907)
    // MsgDamage with a post-block shove and a blocked hit
    MsgDamage a, b;
    a.amount = 8.0f; a.kind = 2; a.hasSource = true; a.body = 1; a.local = DVec3{ 10, 60000, -3 };
    a.knockback = 3.0f; a.sourceId = 5; a.knockX = -2.5f; a.knockY = 0.0f; a.knockZ = 7.25f; a.hitFx = 2;
    EXPECT_TRUE(RoundTrip(a, b)) << "damage with a knock and a hit kind round-trips";
    EXPECT_FLOAT_EQ(b.knockX, -2.5f);
    EXPECT_FLOAT_EQ(b.knockY, 0.0f);
    EXPECT_FLOAT_EQ(b.knockZ, 7.25f);
    EXPECT_EQ(b.hitFx, 2);
    // MsgDamage with the defaults: no knock, no new feel
    MsgDamage c, d;
    c.amount = 4.0f;
    EXPECT_TRUE(RoundTrip(c, d)) << "a plain damage still round-trips";
    EXPECT_EQ(d.hitFx, 0);
    EXPECT_FLOAT_EQ(d.knockX, 0.0f);
    EXPECT_FLOAT_EQ(d.knockY, 0.0f);
    EXPECT_FLOAT_EQ(d.knockZ, 0.0f);
    // Refused: a shove past 100 m/s, and an unknown hit kind
    MsgDamage e, f;
    e.amount = 4.0f; e.knockX = 150.0f;
    EXPECT_FALSE(RoundTrip(e, f)) << "a 150 m/s shove is refused";
    MsgDamage g, h;
    g.amount = 4.0f; g.hitFx = 5;
    EXPECT_FALSE(RoundTrip(g, h)) << "hit kind 5 is refused";
}

TEST(NetProto, DamageStaggerRoundTrip) { // (#5840)
    MsgDamage a, b;
    a.amount = 6.0f; a.hitFx = 1; a.stagger = 1;
    EXPECT_TRUE(RoundTrip(a, b));
    EXPECT_EQ((int)b.stagger, 1);
    MsgDamage c, d;
    c.amount = 4.0f;
    EXPECT_TRUE(RoundTrip(c, d));
    EXPECT_EQ((int)d.stagger, 0);
    a.stagger = 2; // no such value
    EXPECT_FALSE(RoundTrip(a, b));
}

TEST(NetProto, DamageShotAndMissRoundTrip) { // (#3907)
    MsgDamage a, b;
    a.amount = 6.0f; a.hitFx = 1; a.shot = 3; // a dart
    EXPECT_TRUE(RoundTrip(a, b));
    EXPECT_EQ((int)b.shot, 3);
    MsgDamage miss, m2;
    miss.hitFx = 4; miss.sourceId = 5;
    EXPECT_TRUE(RoundTrip(miss, m2));
    EXPECT_EQ((int)m2.hitFx, 4);
    EXPECT_EQ((int)m2.shot, 0);
    a.shot = 4; // no such shot
    EXPECT_FALSE(RoundTrip(a, b));
}

// ---- Fuzz (#3526): a message of a few hundred bytes never makes a reader throw or ask for 16 MB at once ----
#include "fuzz_util.h"
namespace {
std::string FuzzHex(const std::vector<uint8_t>& b) {
    std::string s; char h[4];
    for (size_t i = 0; i < b.size() && i < 96; ++i) { snprintf(h, sizeof h, "%02x", b[i]); s += h; }
    return b.size() > 96 ? s + "..." : s;
}
}
TEST(FuzzNet, JunkBodiesForEveryIdStayBounded) {
    static const uint8_t edge[] = { 0x00, 0x01, 0x02, 0x7F, 0x80, 0xFF };
    const int iters = Fuzz::Iterations(40000);
    const uint32_t seed = Fuzz::Seed(3526);
    int failures = 0;
    for (int iter = 0; iter < iters && failures < 5; ++iter) {
        std::mt19937 rng = Fuzz::RngFor(seed, iter);
        std::vector<uint8_t> b(1 + rng() % 600);
        for (uint8_t& x : b) x = (rng() & 1) ? edge[rng() % 6] : (uint8_t)(rng() & 255);
        if (rng() & 1) b = Fuzz::MutateBytes(b, rng);
        if (b.empty()) b.push_back(0);
        b[0] = (uint8_t)(1 + iter % ((int)NetMsg::Count - 1));
        const std::string why = Fuzz::Guarded((size_t)16 << 20, [&] { ParseAny(b); });
        if (!why.empty()) { ++failures; ADD_FAILURE() << "iter " << iter << " seed " << seed << " " << NetMsgName((NetMsg)b[0]) << ": " << why << "\nbytes: " << FuzzHex(b); }
    }
}
TEST(FuzzNet, MutatedRealMessagesStayBounded) {
    std::vector<std::vector<uint8_t>> samples;
    { MsgHello m{ kNetProtocol, "build", "name", "pw", "0f0f0f0f-1234-4abc-8def-0123456789ab" }; NetWriter w; NetWrite(w, m); samples.push_back(w.bytes); }
    { MsgChat m{ 3, "hello" }; NetWriter w; NetWrite(w, m); samples.push_back(w.bytes); }
    { MsgSyncData m; m.snapshot = 1; m.entry = 2; m.offset = 0; m.size = 300; m.bytes.assign(300, 7); NetWriter w; NetWrite(w, m); samples.push_back(w.bytes); }
    { MsgGraves m; m.graves.push_back({ 1, "terra", DVec3{ 1, 2, 3 }, "a", "b", 1, 5 }); NetWriter w; NetWrite(w, m); samples.push_back(w.bytes); }
    { MsgTeamState m; m.team = 1; m.name = "t"; m.members = { { "x", true, false, true, 50.0f } }; NetWriter w; NetWrite(w, m); samples.push_back(w.bytes); }
    { MsgSettlerState m; m.seq = 2; m.settlers = { { NetId_Make(NetKind::Settler, 3), 42, DVec3{ 1, 2, 3 }, 0.5f, 1.5f, true } }; NetWriter w; NetWrite(w, m); samples.push_back(w.bytes); } // (#5576)
    { NetWriter w; NetWrite(w, MsgRecruit{ NetId_Make(NetKind::Settler, 3) }); samples.push_back(w.bytes); }
    { NetWriter w; NetWrite(w, MsgRecruitResult{ kNetRecruitNoBase, 42, DVec3{ 1, 2, 3 } }); samples.push_back(w.bytes); }
    { MsgRockTugState m; m.worldTime = 12.5; m.rocks = { { 9000000000ull, DVec3{ 4.0e6, 1.0, -2.0 }, { 1.0f, 0.0f, 2.0f }, true } }; NetWriter w; NetWrite(w, m); samples.push_back(w.bytes); } // (#1279)
    { MsgCaravanState m; m.seq = 2; m.active = true; m.visitId = 1; m.visitEnd = 500.0; m.body = 42; m.stand = DVec3{ 1, 2, 3 }; m.goods = { { "stone", 17 }, { "egg", 5 } }; NetWriter w; NetWrite(w, m); samples.push_back(w.bytes); } // (#3781)
    const int iters = Fuzz::Iterations(20000);
    const uint32_t seed = Fuzz::Seed(3527);
    int failures = 0;
    for (int iter = 0; iter < iters && failures < 5; ++iter) {
        std::mt19937 rng = Fuzz::RngFor(seed, iter);
        const std::vector<uint8_t> m = Fuzz::MutateBytes(samples[iter % samples.size()], rng);
        if (m.empty()) continue;
        const std::string why = Fuzz::Guarded((size_t)16 << 20, [&] { ParseAny(m); });
        if (!why.empty()) { ++failures; ADD_FAILURE() << "iter " << iter << " seed " << seed << " " << NetMsgName(NetPeek(m)) << ": " << why << "\nbytes: " << FuzzHex(m); }
    }
}
TEST(TreePlants, NetMessageRoundTrips) { // (#4325)
    MsgTreePlants a{ true, { { 9000000000ull, 77, 2, 12.5, true }, { 4, 1ull << 40, 0, -3.25, false } } }, b;
    EXPECT_TRUE(RoundTrip(a, b));
    EXPECT_TRUE(b.clear); ASSERT_EQ(b.plants.size(), 2u);
    EXPECT_EQ(b.plants[0].body, 9000000000ull); EXPECT_EQ(b.plants[0].id, 77u); EXPECT_EQ(b.plants[0].variant, 2); EXPECT_EQ(b.plants[0].plantedAt, 12.5); EXPECT_TRUE(b.plants[0].added);
    EXPECT_EQ(b.plants[1].id, 1ull << 40); EXPECT_FALSE(b.plants[1].added);
    MsgTreePlants e{ false, {} }, eb; EXPECT_TRUE(RoundTrip(e, eb)); EXPECT_TRUE(eb.plants.empty());
}
TEST(TreePlants, NetMessageRejectsMalformed) { // (#4325)
    MsgTreePlants a{ true, { { 5, 77, 2, 12.5, true }, { 5, 78, 1, 1.0, true } } };
    NetWriter w; NetWrite(w, a);
    for (size_t cut = 1; cut < w.bytes.size(); ++cut) { // every cut short, after the id byte, is refused
        NetReader r(w.bytes.data() + 1, cut - 1); MsgTreePlants m;
        EXPECT_FALSE(NetRead(r, m)) << "cut at " << cut;
    }
    { NetWriter c; Id(c, NetMsg::TreePlants); c.u8(0); c.varu(kNetTreePlantsMax + 1); NetReader r(c.bytes.data() + 1, c.bytes.size() - 1); MsgTreePlants m; EXPECT_FALSE(NetRead(r, m)); } // a count over the cap
    { NetWriter c; Id(c, NetMsg::TreePlants); c.u8(2); c.varu(0); NetReader r(c.bytes.data() + 1, c.bytes.size() - 1); MsgTreePlants m; EXPECT_FALSE(NetRead(r, m)); } // a bad flag
    { NetWriter c; Id(c, NetMsg::TreePlants); c.u8(0); c.varu(1); c.varu(1); c.varu(1); c.vari(-1); c.f64(0.0); c.u8(1); NetReader r(c.bytes.data() + 1, c.bytes.size() - 1); MsgTreePlants m; EXPECT_FALSE(NetRead(r, m)); } // a negative variant
    { std::vector<uint8_t> g = w.bytes; g.push_back(0); NetReader r(g.data() + 1, g.size() - 1); MsgTreePlants m; EXPECT_FALSE(NetRead(r, m)); } // trailing bytes
}

TEST(VoiceChatMsg, RoundTripsAndRejectsMalformed) { // (#3134)
    MsgVoiceChat a{ 3, 4000000000u, kNetVoiceStart, std::vector<uint8_t>(kNetVoiceOpusMax, 7) }, b;
    ASSERT_TRUE(RoundTrip(a, b));
    EXPECT_EQ(b.from, 3u); EXPECT_EQ(b.seq, 4000000000u); EXPECT_EQ(b.talk, kNetVoiceStart); EXPECT_EQ(b.opus, a.opus);
    NetWriter w; NetWrite(w, a); EXPECT_TRUE(NetWellFormed(w.bytes));
    w.bytes.pop_back(); EXPECT_FALSE(NetWellFormed(w.bytes)) << "cut short";
    MsgVoiceChat big = a; big.opus.push_back(7); EXPECT_FALSE(RoundTrip(big, b)) << "over the size limit";
    MsgVoiceChat empty = a; empty.opus.clear(); EXPECT_FALSE(RoundTrip(empty, b));
    MsgVoiceChat talk = a; talk.talk = 3; EXPECT_FALSE(RoundTrip(talk, b));
}
TEST(NetProto, SettlerMessagesRoundTripAndRefuseGarbage) { // (#5576)
    const uint64_t id = NetId_Make(NetKind::Settler, 5);
    MsgSettlerState a; a.seq = 9; a.settlers = { { id, 42, DVec3{ 1.0, -2.5, 60000.25 }, 1.5f, 1.25f, true }, { id + 1, 42, DVec3{}, -3.0f, 0.0f, false } };
    MsgSettlerState b; std::vector<uint8_t> bytes;
    ASSERT_TRUE(RoundTrip(a, b, &bytes));
    ASSERT_EQ(b.settlers.size(), 2u);
    EXPECT_EQ(b.seq, 9u);
    EXPECT_EQ(b.settlers[0].netId, id);
    EXPECT_EQ(b.settlers[0].body, 42u);
    EXPECT_NEAR(b.settlers[0].pos.z, 60000.25, 0.002);
    EXPECT_FLOAT_EQ(b.settlers[0].moveSpeed, 1.25f);
    EXPECT_TRUE(b.settlers[0].waiting);
    EXPECT_FALSE(b.settlers[1].waiting);
    MsgSettlerState none, nb; EXPECT_TRUE(RoundTrip(none, nb)); EXPECT_TRUE(nb.settlers.empty());
    MsgSettlerState out;
    MsgSettlerState bad = a; bad.settlers[0].netId = NetId_Make(NetKind::Animal, 5); EXPECT_FALSE(RoundTrip(bad, out));
    bad = a; bad.settlers[0].body = 0; EXPECT_FALSE(RoundTrip(bad, out));
    bad = a; bad.settlers[0].heading = std::nanf(""); EXPECT_FALSE(RoundTrip(bad, out));
    bad = a; bad.settlers[0].moveSpeed = -1.0f; EXPECT_FALSE(RoundTrip(bad, out));
    { NetWriter w; Id(w, NetMsg::SettlerState); w.u32(1); w.varu(kNetSettlersMax + 1); NetReader r(w.bytes.data() + 1, w.bytes.size() - 1); EXPECT_FALSE(NetRead(r, out)); } // a count over the cap
    for (size_t cut = 1; cut < bytes.size(); ++cut) { NetReader r(bytes.data() + 1, cut - 1); EXPECT_FALSE(NetRead(r, out)) << "cut " << cut; }
    { std::vector<uint8_t> g = bytes; g.push_back(0); NetReader r(g.data() + 1, g.size() - 1); EXPECT_FALSE(NetRead(r, out)); } // trailing bytes

    MsgRecruit q{ id }, qb; std::vector<uint8_t> qs; EXPECT_TRUE(RoundTrip(q, qb, &qs)); EXPECT_EQ(qb.netId, id);
    MsgRecruit none2; EXPECT_FALSE(RoundTrip(none2, qb));
    for (size_t cut = 1; cut < qs.size(); ++cut) { NetReader r(qs.data() + 1, cut - 1); EXPECT_FALSE(NetRead(r, qb)) << "cut " << cut; }

    MsgRecruitResult c{ kNetRecruitNoBase, 42, DVec3{ 1.0, 2.0, 3.0 } }, cb; std::vector<uint8_t> cs;
    EXPECT_TRUE(RoundTrip(c, cb, &cs)); EXPECT_EQ(cb.code, kNetRecruitNoBase); EXPECT_EQ(cb.body, 42u);
    c.code = 0; EXPECT_FALSE(RoundTrip(c, cb));
    c.code = 4; EXPECT_FALSE(RoundTrip(c, cb));
    for (size_t cut = 1; cut < cs.size(); ++cut) { NetReader r(cs.data() + 1, cut - 1); EXPECT_FALSE(NetRead(r, cb)) << "cut " << cut; }
}
#ifdef RAYLIBGAME_GNS // (publicid.cpp: no id without it)
TEST(NetProto, RosterPublicId) {
    const std::string uuid1 = "11111111-2222-3333-4444-555555555555";
    const std::string uuid2 = "aaaaaaaa-bbbb-cccc-dddd-eeeeeeeeeeee";
    const std::string id1 = PlayerPublicId(uuid1);
    EXPECT_EQ(id1, PlayerPublicId(uuid1));
    EXPECT_NE(id1, PlayerPublicId(uuid2));
    EXPECT_EQ(id1.size(), 32u);
    EXPECT_NE(id1, uuid1);
    for (char c : id1) EXPECT_TRUE((c >= '0' && c <= '9') || (c >= 'a' && c <= 'f')) << c;
    EXPECT_TRUE(PlayerPublicId("").empty());
    MsgRoster a, b; a.players = { RosterEntryFor(1, "alice", uuid1) }; std::vector<uint8_t> bytes;
    ASSERT_TRUE(RoundTrip(a, b, &bytes));
    EXPECT_EQ(b.players[0].session, 1u);
    EXPECT_EQ(b.players[0].name, "alice");
    EXPECT_EQ(b.players[0].publicId, PlayerPublicId(uuid1));
    EXPECT_NE(b.players[0].publicId, uuid1);
    const std::string wire((const char*)bytes.data(), bytes.size());
    EXPECT_EQ(wire.find(uuid1), std::string::npos);
    { NetWriter w; Id(w, NetMsg::Roster); w.varu(1); w.varu(1); w.str("alice"); w.str(std::string(33, 'a')); NetReader r(w.bytes.data() + 1, w.bytes.size() - 1); MsgRoster out; EXPECT_FALSE(NetRead(r, out)); }
}
#endif

#endif
