// Placeholder humanoid settlers (#3776 slice 2 part 1): the definitions of settlerbody.h.
#include "settlerbody.h"
#include "settlersched.h" // (#5270) SettlerSched_Forget
#include "net.h" // (#310) gNetRole: a client receives its settlers by replication (part 3)
#include "scene.h"    // Scene::objects: which bodies are in this scene
#include "worldtypes.h" // Planetoid: the body each settler stands on
#include <algorithm>
#include <cmath>    // cosf, sinf: the heading to facing
#include <cstring>
#include <vector>

std::vector<Settler>& Settlers() { static std::vector<Settler> v; return v; }

// Jitter RNG: the Rand01 construction of src/space/animals.cpp:335, fixed seed so the spawn order is reproducible
// (part 2 moves it to the host's world RNG).
static uint32_t sRng = 0x5EED;
static float Rand() { sRng = sRng * 1664525u + 1013904223u; return (sRng >> 8) * (1.0f / 16777216.0f); }

int Settler_Spawn(const std::string& bodyName, const SettlerGoals& goals) {
    if (gNetRole == NetRole::Client) return 0; // a client receives settlers by replication (part 3)
    // Where they land: beds first, then the kitchen furniture, then the workshops.
    std::vector<Vector3> pts;
    for (const Vector3& p : goals.bed) pts.push_back(p);
    for (const Vector3& p : goals.table) pts.push_back(p);
    for (const Vector3& p : goals.work) pts.push_back(p);
    if (pts.empty()) return 0;
    const int room = kSettlerCap - (int)Settlers().size();
    const int n = std::min((int)pts.size(), room);
    if (n <= 0) return 0;
    for (int i = 0; i < n; ++i) {
        const Vector3& p = pts[i];
        // One draw per axis, mapped to [-1,1] and scaled by spread / sqrt(3): the offset length stays <= kSettlerSpawnSpread.
        const float sx = (Rand() * 2.0f - 1.0f) * (kSettlerSpawnSpread / 1.7320508f);
        const float sy = (Rand() * 2.0f - 1.0f) * (kSettlerSpawnSpread / 1.7320508f);
        const float sz = (Rand() * 2.0f - 1.0f) * (kSettlerSpawnSpread / 1.7320508f);
        Settler s;
        s.netId = NetId_Allocate(NetKind::Settler);
        s.body = bodyName;
        s.pos = DVec3(p.x + sx, p.y + sy, p.z + sz);
        Settlers().push_back(s);
    }
    return n;
}

uint64_t Settler_SpawnAt(const std::string& bodyName, DVec3 pos, bool waiting) {
    if (gNetRole == NetRole::Client || (int)Settlers().size() >= kSettlerCap) return 0;
    Settler s;
    s.netId = NetId_Allocate(NetKind::Settler);
    s.body = bodyName;
    s.pos = pos;
    s.waiting = waiting;
    Settlers().push_back(s);
    return s.netId;
}

bool Settler_Remove(uint64_t netId) {
    std::vector<Settler>& all = Settlers();
    const auto it = std::find_if(all.begin(), all.end(), [&](const Settler& s) { return s.netId == netId; });
    if (it == all.end()) return false;
    SettlerSched_Forget(netId); // before the erase: the planner's owner is an index into this list
    all.erase(it);
    return true;
}

static_assert(kNetSettlersMax == (size_t)kSettlerCap, "the settler list on the wire holds every settler");
static uint32_t sMirrorSeq = 0; // (#5576) the newest SettlerState applied
constexpr double kMirrorSnapM = 5.0; // a jump this long (a recruit moved to the base) is not walked

void Settlers_ResetMirror() { sMirrorSeq = 0; Settlers().clear(); }

bool Settlers_ApplyMirror(const MsgSettlerState& m, double now) {
    if (m.seq <= sMirrorSeq) return false;
    sMirrorSeq = m.seq;
    std::vector<Settler> next;
    for (const NetSettler& n : m.settlers) {
        const Planetoid* body = Planetoid::findNet(n.body);
        if (!body) continue; // not built yet: the host's repeat brings it again
        Settler s;
        const auto old = std::find_if(Settlers().begin(), Settlers().end(), [&](const Settler& o) { return o.netId == n.netId; });
        const bool known = old != Settlers().end() && old->body == body->name && (old->pos - n.pos).length() < kMirrorSnapM;
        if (known) s = *old;
        else { s.netId = n.netId; s.body = body->name; s.pos = n.pos; s.heading = n.heading; }
        s.netPos = n.pos.toFloat(); s.netHeading = n.heading; s.netSeen = now;
        s.moveSpeed = n.moveSpeed; s.waiting = n.waiting;
        next.push_back(s);
    }
    Settlers().swap(next);
    return true;
}

void Settlers_ClientStep(float dt, double now) {
    std::vector<Settler>& all = Settlers();
    // (netSeen < 0: not from the host's list, left alone)
    all.erase(std::remove_if(all.begin(), all.end(), [&](const Settler& s) { return s.netSeen >= 0.0 && now - s.netSeen > kSettlerNetTimeout; }), all.end());
    const float k = 1.0f - expf(-dt / 0.1f); // lists come 10 a second
    for (Settler& s : all) {
        if (s.netSeen < 0.0) continue;
        s.pos += (DVec3(s.netPos) - s.pos) * (double)k;
        s.heading += remainderf(s.netHeading - s.heading, 2.0f * PI) * k;
    }
}

SettlerArrival& Settlers_Arrival() { static SettlerArrival a; return a; }

// "settler <netId> <waiting> <x> <y> <z> <heading> <body name to end of line>"; the schedule state is not saved.
void Settlers_Save(FILE* f) {
    for (const Settler& s : Settlers())
        fprintf(f, "settler %llu %d %.17g %.17g %.17g %.9g %s\n", (unsigned long long)s.netId, s.waiting ? 1 : 0, s.pos.x, s.pos.y, s.pos.z, s.heading, s.body.c_str());
    fprintf(f, "settler_arrival %.17g %d\n", Settlers_Arrival().nextTime, Settlers_Arrival().survivorPlaced ? 1 : 0);
}

// A malformed line is consumed and adds nothing.
bool Settlers_LoadLine(FILE* f, const char* tok) {
    const bool arrival = strcmp(tok, "settler_arrival") == 0;
    if (!arrival && strcmp(tok, "settler") != 0) return false;
    std::string rest; // the whole line: the body name may hold spaces
    for (int c; (c = fgetc(f)) != EOF && c != '\n';) rest += (char)c;
    if (!rest.empty() && rest.back() == '\r') rest.pop_back();
    if (arrival) {
        double next = 0.0; int placed = 0;
        if (sscanf(rest.c_str(), " %lf %d", &next, &placed) == 2 && std::isfinite(next)) Settlers_Arrival() = { next, placed != 0 };
        return true;
    }
    unsigned long long netId = 0; int waiting = 0, nameAt = -1;
    Settler s;
    if (sscanf(rest.c_str(), " %llu %d %lf %lf %lf %f %n", &netId, &waiting, &s.pos.x, &s.pos.y, &s.pos.z, &s.heading, &nameAt) != 6 || nameAt < 0) return true;
    s.body = rest.c_str() + nameAt;
    if (s.body.empty() || NetId_Kind(netId) != NetKind::Settler || (int)Settlers().size() >= kSettlerCap) return true;
    if (!std::isfinite(s.pos.x) || !std::isfinite(s.pos.y) || !std::isfinite(s.pos.z) || !std::isfinite(s.heading)) return true;
    for (const Settler& o : Settlers()) if (o.netId == netId) return true;
    s.netId = netId;
    s.waiting = waiting != 0;
    NetId_Note(netId);
    Settlers().push_back(s);
    return true;
}

// (#3776 slice 2 part 1) One settler as an avatar state, drawn through the avatar rig like a humanoid creature
// (HumanoidOf, src/space/animals.cpp:3347). worldPos absolute, up/facing world unit vectors.
AvatarState Settler_AvatarOf(const Settler& s, DVec3 worldPos, Vector3 up, Vector3 facing) {
    AvatarState av;
    // Keyed like a humanoid creature's (animals.cpp:3349): the 0x40000000 bit separates it from player sessions.
    av.session = 0x40000000u | (uint32_t)(s.netId & 0x3FFFFFFFu);
    av.position = worldPos; // absolute world (body->toWorldD of s.pos), as AvatarState.position
    av.up = up; av.facing = facing;
    av.velocity = Vector3Scale(facing, s.moveSpeed); // the rig blends idle->walk by this; kSettlerWalkSpeed (1.5 m/s) is a full walk
    // Model stays "" (the default "avatar:player" rig), posture Stand, grounded true: the placeholder until #3167.
    return av;
}

// (#3776 slice 2 part 1) Append one avatar state per settler whose body is in world. Append semantics: `out` is never
// cleared, the caller owns it.
void Settler_SubmitArt(Scene& world, std::vector<AvatarState>& out) {
    for (const Settler& s : Settlers()) {
        // The BodyNamed construction of animals.cpp:345-348; no header declares it, so the loop is inlined here.
        Planetoid* body = nullptr;
        for (auto& o : world.objects) if (auto* p = dynamic_cast<Planetoid*>(o.get()); p && p->name == s.body) { body = p; break; }
        if (!body) continue; // a settler whose body is not in this scene is not drawn.
        const Vector3 upLocal = Vector3Normalize(s.pos.toFloat()); // radial up on a spherical planet, as animals.cpp:3317
        // Tangent frame, the same construction as TangentFrame (animals.cpp:337-343, not header-declared, so duplicated).
        Vector3 east, north;
        const Vector3 c = Vector3CrossProduct({ 0, 1, 0 }, upLocal);
        if (Vector3Length(c) < 1e-3f) { east = { 1, 0, 0 }; north = Vector3Normalize(Vector3CrossProduct(upLocal, east)); }
        else { east = Vector3Normalize(c); north = Vector3CrossProduct(upLocal, east); }
        const Vector3 fLocal = Vector3Add(Vector3Scale(east, cosf(s.heading)), Vector3Scale(north, sinf(s.heading))); // heading to body-local facing, as animals.cpp:3320
        out.push_back(Settler_AvatarOf(s, body->toWorldD(s.pos), body->dirToWorld(upLocal), body->dirToWorld(fLocal)));
    }
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "unit_helpers.h" // UnitTest::FieldOnlyScene: a Scene for functions that read only its plain fields
#include <raymath.h>
#include <set>

TEST(SettlerBody, CapAndNetIds) {
    Settlers().clear();
    SettlerGoals g;
    for (int i = 0; i < 20; ++i) g.bed.push_back({ (float)(i * 4), 0, 0 });
    EXPECT_EQ(Settler_Spawn("b", g), 12);
    EXPECT_EQ(Settlers().size(), 12u);
    std::set<uint64_t> ids;
    for (const Settler& s : Settlers()) {
        EXPECT_EQ(NetId_Kind(s.netId), NetKind::Settler);
        ids.insert(s.netId);
    }
    EXPECT_EQ(ids.size(), 12u);
    EXPECT_EQ(Settler_Spawn("b", g), 0); // cap reached
    const NetRole role = gNetRole;
    gNetRole = NetRole::Client;
    EXPECT_EQ(Settler_Spawn("b", g), 0); // a client never spawns its own
    gNetRole = role;
}

TEST(SettlerBody, SpawnNearGoals) {
    Settlers().clear();
    SettlerGoals g;
    g.bed = { { 10.0f, 0.0f, 0.0f }, { 20.0f, 0.0f, 0.0f }, { 30.0f, 0.0f, 0.0f } };
    EXPECT_EQ(Settler_Spawn("b", g), 3);
    ASSERT_EQ(Settlers().size(), 3u);
    for (const Settler& s : Settlers()) {
        float best = 1e30f;
        for (const Vector3& b : g.bed) best = std::min(best, Vector3Distance(s.pos.toFloat(), b));
        EXPECT_LE(best, kSettlerSpawnSpread + 1e-3f);
    }
}

TEST(SettlerBody, AvatarOfCarriesNetIdAndSpeed) {
    Settler s;
    s.netId = NetId_Make(NetKind::Settler, 42);
    s.moveSpeed = kSettlerWalkSpeed;
    const AvatarState av = Settler_AvatarOf(s, DVec3{ 100.0, 200.0, 300.0 }, Vector3{ 0, 1, 0 }, Vector3{ 0, 0, 1 });
    EXPECT_EQ(av.session, 0x40000000u | 42u);
    EXPECT_DOUBLE_EQ(av.position.x, 100.0);
    EXPECT_DOUBLE_EQ(av.position.z, 300.0);
    EXPECT_FLOAT_EQ(av.facing.z, 1.0f);
    EXPECT_FLOAT_EQ(Vector3Length(av.velocity), kSettlerWalkSpeed); // the walk clip blends at the settler's speed
    EXPECT_FLOAT_EQ(Vector3DotProduct(av.velocity, Vector3{ 0, 0, 1 }), kSettlerWalkSpeed);
    EXPECT_EQ(av.model, std::string("")); // the default avatar:player rig until #3167
    EXPECT_TRUE(av.grounded);
}

TEST(SettlerBody, SubmitArtWithNoSettlersAppendsNothing) {
    Settlers().clear();
    std::vector<AvatarState> out;
    out.push_back(AvatarState{}); // a sentinel: SubmitArt appends, it does not clear
    Settler_SubmitArt(UnitTest::FieldOnlyScene(), out);
    EXPECT_EQ(out.size(), 1u);
}

TEST(SettlerBody, AClientMirrorsEasesAndExpiresTheList) { // (#5576)
    Settlers_ResetMirror();
    Planetoid* body = new Planetoid("mirror5576", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 7u, 100.0f);
    body->netId = 557600;
    const uint64_t a = NetId_Make(NetKind::Settler, 1), b = NetId_Make(NetKind::Settler, 2);
    MsgSettlerState m;
    m.seq = 2;
    m.settlers = { { a, body->netId, DVec3{ 0.0, 100.0, 0.0 }, 0.0f, 0.0f, true }, { b, 999999, DVec3{}, 0.0f, 0.0f, false } };
    ASSERT_TRUE(Settlers_ApplyMirror(m, 10.0));
    ASSERT_EQ(Settlers().size(), 1u); // a settler on a body this client doesn't have is left out
    EXPECT_EQ(Settlers()[0].body, "mirror5576");
    EXPECT_TRUE(Settlers()[0].waiting);
    m.seq = 1; m.settlers.clear();
    EXPECT_FALSE(Settlers_ApplyMirror(m, 10.0)); // late
    EXPECT_EQ(Settlers().size(), 1u);
    m.seq = 3; m.settlers = { { a, body->netId, DVec3{ 1.0, 100.0, 0.0 }, 1.0f, 1.5f, false } };
    ASSERT_TRUE(Settlers_ApplyMirror(m, 11.0));
    EXPECT_DOUBLE_EQ(Settlers()[0].pos.x, 0.0); // walked there, not jumped
    Settlers_ClientStep(0.05f, 11.0);
    EXPECT_GT(Settlers()[0].pos.x, 0.0);
    EXPECT_LT(Settlers()[0].pos.x, 1.0);
    m.seq = 4; m.settlers[0].pos = DVec3{ 50.0, 100.0, 0.0 };
    ASSERT_TRUE(Settlers_ApplyMirror(m, 12.0));
    EXPECT_DOUBLE_EQ(Settlers()[0].pos.x, 50.0); // too far to walk
    Settlers_ClientStep(0.05f, 12.0 + kSettlerNetTimeout + 1.0);
    EXPECT_TRUE(Settlers().empty());
    Settlers_ResetMirror();
    delete body;
}

TEST(SettlerBody, ClientMirrorIsSubmittedForDrawing) {
    Settlers_ResetMirror();
    Scene& world = UnitTest::FieldOnlyScene();
    world.objects.clear();
    auto* body = new Planetoid("mirrorart", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 7u, 100.0f);
    body->netId = 557601;
    world.objects.push_back(std::unique_ptr<Object>(body));
    const uint64_t id = NetId_Make(NetKind::Settler, 5);
    MsgSettlerState m;
    m.seq = 1;
    m.settlers = { { id, body->netId, DVec3{ 0.0, 100.0, 0.0 }, 0.0f, 0.0f, false } };
    ASSERT_TRUE(Settlers_ApplyMirror(m, 10.0));
    std::vector<AvatarState> out;
    Settler_SubmitArt(world, out);
    ASSERT_EQ(out.size(), 1u);
    EXPECT_EQ(out[0].session, 0x40000000u | (id & 0x3FFFFFFFu));
    m.seq = 2; m.settlers.clear(); // the host repeats an empty list: nothing is drawn
    ASSERT_TRUE(Settlers_ApplyMirror(m, 11.0));
    out.clear();
    Settler_SubmitArt(world, out);
    EXPECT_TRUE(out.empty());
    world.objects.clear();
    Settlers_ResetMirror();
}

TEST(SettlerBody, SpawnAtAndRemove) {
    Settlers().clear();
    const uint64_t a = Settler_SpawnAt("b", DVec3{ 1.0, 2.0, 3.0 }, true);
    const uint64_t b = Settler_SpawnAt("b", DVec3{ 4.0, 5.0, 6.0 }, false);
    ASSERT_NE(a, 0u);
    EXPECT_GT(b, a);
    EXPECT_TRUE(Settlers()[0].waiting);
    EXPECT_FALSE(Settler_Remove(b + 1));
    EXPECT_TRUE(Settler_Remove(a));
    ASSERT_EQ(Settlers().size(), 1u);
    EXPECT_EQ(Settlers()[0].netId, b);
    while ((int)Settlers().size() < kSettlerCap) ASSERT_NE(Settler_SpawnAt("b", DVec3{}, false), 0u);
    EXPECT_EQ(Settler_SpawnAt("b", DVec3{}, false), 0u); // cap reached
    Settlers().clear();
    const NetRole role = gNetRole;
    gNetRole = NetRole::Client;
    EXPECT_EQ(Settler_SpawnAt("b", DVec3{}, false), 0u);
    gNetRole = role;
}

#endif // RAYLIBGAME_UNIT_TESTS
