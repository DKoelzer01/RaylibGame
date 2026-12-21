#include "projectiles.h"

#include "animals.h"     // gAnimalTargets (remote players), gAnimalsReplicated, Animals_SegmentHit
#include "artdraw.h"     // (#2620) the arrow model
#include "artregistry.h"
#include "fluid.h"       // Fluid::GravityScale: the body's pull over Terra's
#include "instancebatch.h"
#include "locallights.h"
#include "melee.h"       // Melee_SegmentDistance
#include "player.h"
#include "plots.h"
#include "scene.h"
#include "spellfx.h"     // (#2770) bolt trails
#include "survival.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"

#include <raymath.h>
#include <rlgl.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <sstream>
#include <vector>

namespace {
// (#2770) A bolt's recent positions (body-local) and their clock times, newest first: its trail (spellfx.txt).
constexpr int kTrailSamples = 16;
struct Proj {
    ProjSpawn s;
    double born = 0.0;
    DVec3 trail[kTrailSamples];
    double trailT[kTrailSamples] = {};
    int trailN = 0;
    std::vector<uint64_t> passed;   // (#2899, #3558) net ids of creatures it flew through (a listener said Continue): not hit twice; a net id survives a kill shifting the list
};
std::vector<Proj> shots;
std::map<uint8_t, std::function<ProjNext(const ProjHit&)>> listeners;
double gClock = 0.0;     // s of steps (the lifetime runs on it)
uint32_t nextId = 1;
int gEvents[(int)ProjEvent::Expire + 1] = {};

std::string Trim(const std::string& s) {
    const size_t a = s.find_first_not_of(" \t\r\n"), b = s.find_last_not_of(" \t\r\n");
    return a == std::string::npos ? std::string() : s.substr(a, b - a + 1);
}

// The creature shots' rows, used when the file is missing (and the first three rows' required names).
const char* kBuiltIn[] = {
    "stone | 1 | 0 | 0 | 6 | 16 | blunt | 0 | 2 | - | 0 | stone | 120,115,105",
    "spear | 1 | 0 | 0 | 6 | 16 | pierce | 0 | 2 | - | 0 | spear | 120,90,60",
    "dart | 1 | 0 | 0 | 6 | 22 | pierce | 0 | 2 | - | 0 | dart | 255,120,80",
};

std::vector<ProjKindSpec>& Kinds() {
    static std::vector<ProjKindSpec> all;
    static bool loaded = false;
    if (loaded) return all;
    loaded = true;
    std::ifstream f("resources/data/projectiles.txt");
    std::string line;
    while (f && std::getline(f, line)) {
        const std::string t = Trim(line);
        if (t.empty() || t[0] == '#') continue;
        ProjKindSpec k; std::string err;
        if (!Proj_ParseKind(t, k, &err)) { fprintf(stderr, "projectiles.txt: %s\n", err.c_str()); continue; }
        all.push_back(k);
    }
    // The creature shots' ids go over the network as 0, 1, 2: those rows must come first, in that order.
    for (int i = 0; i < 3; ++i) {
        ProjKindSpec b; Proj_ParseKind(kBuiltIn[i], b);
        if ((int)all.size() <= i || all[i].id != b.id) {
            fprintf(stderr, "projectiles.txt: row %d must be '%s' (the creature shots come first); using the built-in row\n", i + 1, b.id.c_str());
            all.insert(all.begin() + i, b);
        }
    }
    return all;
}

// A shot's deterministic roll in [0, 1) (its id: the same on every run, and on a server and its clients).
float Roll(uint32_t id) {
    uint32_t x = id * 2654435761u;
    x ^= x >> 15; x *= 2246822519u; x ^= x >> 13;
    return (float)(x & 0xFFFFFF) / (float)0x1000000;
}

ProjNext Tell(const Proj& p, ProjEvent what, const DVec3& pos, const DVec3& from, const DVec3& rest, uint32_t session = 0, int creature = -1, Vector3 normal = Vector3{}) {
    if (p.s.authoritative) ++gEvents[(int)what];
    auto it = listeners.find(p.s.listener);
    if (it == listeners.end() || !it->second) return ProjNext::Stop;
    ProjHit h;
    h.id = p.s.id; h.what = what; h.body = p.s.body; h.pos = pos; h.from = from; h.rest = rest; h.vel = p.s.vel; h.kind = p.s.kind;
    h.owner = p.s.owner; h.damage = p.s.damage; h.session = session; h.creature = creature; h.pierceLeft = p.s.pierce; h.bouncesLeft = p.s.bounces; h.tag = p.s.tag; h.authoritative = p.s.authoritative;
    h.item = p.s.item; h.itemData = p.s.itemData; h.normal = normal;
    h.addedAmount = p.s.addedAmount; h.addedType = p.s.addedType;
    h.critChance = p.s.critChance; h.critBonus = p.s.critBonus;
    h.recoverBonus = p.s.recoverBonus;
    h.launcher = p.s.launcher;
    return it->second(h);
}
}

bool Proj_ParseKind(const std::string& line, ProjKindSpec& out, std::string* error) {
    auto fail = [&](const std::string& why) { if (error) *error = why + ": '" + line + "'"; return false; };
    std::vector<std::string> f;
    std::stringstream ss(line);
    std::string cell;
    while (std::getline(ss, cell, '|')) f.push_back(Trim(cell));
    if (f.size() != 13) return fail("13 columns expected");
    ProjKindSpec k;
    k.id = f[0];
    if (k.id.empty()) return fail("no id");
    char* end = nullptr;
    auto num = [&](const std::string& s, float& v) { v = strtof(s.c_str(), &end); return end && end != s.c_str() && *end == 0; };
    if (!num(f[1], k.gravity) || !num(f[2], k.drag) || !num(f[3], k.radius) || !num(f[4], k.life) || !num(f[5], k.speed) ||
        !num(f[7], k.damage) || !num(f[8], k.knockback) || !num(f[10], k.breakChance)) return fail("a number column is not a number");
    bool typed = false;
    for (int t = 0; t < (int)DamageType::Count; ++t)
        if (f[6] == DamageType_Name((DamageType)t)) { k.type = (DamageType)t; typed = true; }
    if (!typed) return fail("unknown damage type '" + f[6] + "'");
    k.recover = f[9] == "-" ? std::string() : f[9];
    if (f[11] == "stone") k.look = ProjLook::Stone;
    else if (f[11] == "spear") k.look = ProjLook::Spear;
    else if (f[11] == "dart") k.look = ProjLook::Dart;
    else if (f[11] == "arrow") k.look = ProjLook::Arrow;
    else if (f[11] == "bolt") k.look = ProjLook::Bolt;
    else return fail("unknown look '" + f[11] + "'");
    int r = 0, g = 0, b = 0;
    if (sscanf(f[12].c_str(), "%d,%d,%d", &r, &g, &b) != 3) return fail("colour is r,g,b");
    k.color = Color{ (unsigned char)std::clamp(r, 0, 255), (unsigned char)std::clamp(g, 0, 255), (unsigned char)std::clamp(b, 0, 255), 255 };
    k.breakChance = std::clamp(k.breakChance, 0.0f, 1.0f);
    out = k;
    return true;
}

const ProjKindSpec& Proj_Kind(ProjKind k) {
    const std::vector<ProjKindSpec>& all = Kinds();
    const size_t i = (size_t)k;
    return i < all.size() ? all[i] : all[0];
}

bool Proj_KindNamed(const std::string& id, ProjKind& out) {
    const std::vector<ProjKindSpec>& all = Kinds();
    for (size_t i = 0; i < all.size(); ++i) if (all[i].id == id) { out = (ProjKind)i; return true; }
    return false;
}

int Proj_KindCount() { return (int)Kinds().size(); }

bool Proj_Integrate(DVec3& pos, Vector3& vel, Vector3 up, float g, float dt, const std::function<bool(const DVec3&, const DVec3&)>& solid, DVec3* prev, float drag) {
    if (dt <= 0.0f) return false;
    const float travel = Vector3Length(vel) * dt;
    const int n = std::clamp((int)std::ceil(travel / kProjSubstep), 1, kProjMaxSubsteps);
    const float h = dt / (float)n;
    const float keep = std::max(0.0f, 1.0f - drag * h);
    for (int i = 0; i < n; ++i) {
        const DVec3 a = pos;
        vel = Vector3Add(vel, Vector3Scale(up, -g * h));
        if (drag > 0.0f) vel = Vector3Scale(vel, keep);
        pos = pos + Vector3Scale(vel, h);
        if (solid(a, pos)) { if (prev) *prev = a; return true; }
    }
    if (prev) *prev = pos;
    return false;
}

// (#2918) The points of a flight, one every stepS seconds, from pos/vel, for the aim preview. g: gravity in m/s^2 along -up (up = the body-local position normalised, as Projectiles_Step), drag as ProjKindSpec::drag. Stops after lifeS seconds, at maxPoints, or on the first solid hit (the last free point is then the final entry and *hit is set). Returns the points written to out (out[0] is the start).
int Proj_PreviewPath(DVec3 pos, Vector3 vel, float g, float drag, float lifeS, float stepS, const std::function<bool(const DVec3&, const DVec3&)>& solid, DVec3* out, int maxPoints, bool* hit) {
    if (maxPoints <= 0 || stepS <= 0.0f || !out) return 0;
    out[0] = pos;
    int n = 1;
    bool hitSolid = false;
    for (float t = 0.0f; t < lifeS && n < maxPoints; t += stepS) {
        const Vector3 up = Vector3Normalize(pos.toFloat());
        DVec3 prev = pos;
        if (Proj_Integrate(pos, vel, up, g, stepS, solid, &prev, drag)) {
            out[n++] = prev;
            hitSolid = true;
            break;
        }
        out[n++] = pos;
    }
    if (hit) *hit = hitSolid;
    return n;
}
// (#2918) The flight a shot would fly, for the aim preview: its row's gravity, drag and life, the ground and the parts (not creatures). out/maxPoints/hit as Proj_PreviewPath; 0 when the shot's body is unknown.
int Proj_PreviewShot(const ProjSpawn& s, DVec3* out, int maxPoints, bool* hit) {
    Planetoid* body = Planetoid::findNet(s.body);
    if (!body) return 0;
    const ProjKindSpec& spec = Proj_Kind(s.kind);
    const float g = 9.81f * Fluid::GravityScale(*body) * spec.gravity * s.gravityScale;
    auto solid = [&](const DVec3& a, const DVec3& b) {
        if (body->densityAt(b.toFloat()) >= ISO_LEVEL) return true;
        const Vector3 af = a.toFloat(), bf = b.toFloat();
        const Vector3 seg = Vector3Subtract(bf, af);
        const float len = Vector3Length(seg);
        if (body->plots && len > 1e-5f) {
            const Vector3 dir = Vector3Scale(seg, 1.0f / len);
            for (auto& pl : body->plots->plots) {
                Int3 c, fn; float d;
                if (pl->raycast(af, dir, len + spec.radius, c, fn, d)) return true;
            }
        }
        return false;
    };
    return Proj_PreviewPath(s.pos, s.vel, g, spec.drag, spec.life, 0.05f, solid, out, maxPoints, hit);
}

// (#2786) The velocity reflected off a surface with unit normal n (unchanged when it already moves away from it).
Vector3 Proj_Reflect(Vector3 vel, Vector3 n) {
    float d = Vector3DotProduct(vel, n);
    if (d >= 0) return vel;
    return Vector3Subtract(vel, Vector3Scale(n, 2 * d));
}

// (#2786) A density field's outward unit normal at `at` (central differences, step h m; density >= the iso level is solid,
// so the normal is minus the gradient); `fallback` when the gradient is under 1e-6.
Vector3 Proj_DensityNormal(const std::function<float(Vector3)>& density, Vector3 at, float h, Vector3 fallback) {
    Vector3 g;
    g.x = density(Vector3Add(at, Vector3Scale(Vector3{h, 0, 0}, 1.0f))) - density(Vector3Subtract(at, Vector3Scale(Vector3{h, 0, 0}, 1.0f)));
    g.y = density(Vector3Add(at, Vector3Scale(Vector3{0, h, 0}, 1.0f))) - density(Vector3Subtract(at, Vector3Scale(Vector3{0, h, 0}, 1.0f)));
    g.z = density(Vector3Add(at, Vector3Scale(Vector3{0, 0, h}, 1.0f))) - density(Vector3Subtract(at, Vector3Scale(Vector3{0, 0, h}, 1.0f)));
    float len = Vector3Length(g);
    if (len < 1e-6f) return fallback;
    return Vector3Normalize(Vector3Negate(g));
}

uint32_t Projectiles_Spawn(const ProjSpawn& s) {
    Proj p;
    p.s = s;
    if (!p.s.id) p.s.id = nextId++;
    p.born = gClock;
    if (Proj_Kind(p.s.kind).look == ProjLook::Bolt) { p.trail[0] = p.s.pos; p.trailT[0] = gClock; p.trailN = 1; } // (#2770)
    shots.push_back(p);
    return p.s.id;
}

void Projectiles_End(uint32_t id) {
    for (size_t k = 0; k < shots.size(); ++k)
        if (shots[k].s.id == id) { shots[k] = shots.back(); shots.pop_back(); return; }
}

void Projectiles_SetListener(uint8_t listener, std::function<ProjNext(const ProjHit&)> fn) { listeners[listener] = std::move(fn); }
void Projectiles_Reset() { shots.clear(); }
int Projectiles_Count() { return (int)shots.size(); }
bool Projectiles_Where(uint32_t id, DVec3& pos) {
    for (const Proj& p : shots) if (p.s.id == id) { pos = p.s.pos; return true; }
    return false;
}
uint64_t Projectiles_BodyOf(uint32_t id, Vector3* vel) {
    for (const Proj& p : shots) if (p.s.id == id) { if (vel) *vel = p.s.vel; return p.s.body; }
    return 0;
}
bool Projectiles_Steer(uint32_t id, Vector3 vel) {
    for (Proj& p : shots) {
        if (p.s.id != id) continue;
        p.s.vel = vel;
        if (p.s.authoritative) Animals_FxShot(p.s.id, p.s.body, p.s.pos, p.s.vel, p.s.kind, p.s.owner);
        return true;
    }
    return false;
}
int Projectiles_Events(ProjEvent what) { return gEvents[(int)what]; }

bool Proj_Breaks(uint32_t id, ProjKind kind, float recoverBonus) { return Roll(id) < std::max(0.0f, Proj_Kind(kind).breakChance - recoverBonus); }

void Projectiles_Step(Scene& world, float dt) {
    (void)world;
    if (dt <= 0.0f) return;
    gClock += dt;
    if (shots.empty()) return;
    Planetoid* here = player.nearest;
    const DVec3 feet = here ? here->toLocalD(player.position) : DVec3{};
    const bool localVulnerable = here && !survival.dead && !player.flyMode && !gAnimalsReplicated;
    for (size_t k = 0; k < shots.size();) {
        Proj& p = shots[k];
        Planetoid* body = Planetoid::findNet(p.s.body);
        const ProjKindSpec& spec = Proj_Kind(p.s.kind);
        bool gone = !body;
        // (#3557) Weaker pull -> longer life: stretched by the same gravity factor as below, never shrunk.
        const float gScale = body ? Fluid::GravityScale(*body) * spec.gravity * p.s.gravityScale : 0.0f;
        const float life = spec.life * std::max(1.0f, 1.0f / std::max(gScale, 0.05f));
        if (!gone && gClock - p.born > life) { Tell(p, ProjEvent::Expire, p.s.pos, p.s.pos, p.s.pos); gone = true; }
        if (!gone) {
            const Vector3 up = Vector3Normalize(p.s.pos.toFloat());
            const float g = 9.81f * Fluid::GravityScale(*body) * spec.gravity * p.s.gravityScale;
            DVec3 hitPos;
            Vector3 hitNormal{};
            ProjEvent what = ProjEvent::Terrain;
            uint32_t session = 0;
            int creature = -1;
            uint64_t creatureNet = 0;   // (#3558) the hit creature's net id, read at detection: the listener may kill it before the push below
            // Each sub-step: the ground, the parts, then (on the owning side) what it may hit: the players (the local one
            // from the feet up, the remote ones as the animals see them) or the creatures.
            auto solid = [&](const DVec3& a, const DVec3& b) {
                if (body->densityAt(b.toFloat()) >= ISO_LEVEL) { what = ProjEvent::Terrain; hitPos = b; hitNormal = Proj_DensityNormal([&](Vector3 q) { return body->densityAt(q); }, b.toFloat(), 0.25f, Vector3Normalize(b.toFloat())); return true; }
                const Vector3 af = a.toFloat(), bf = b.toFloat();
                const Vector3 seg = Vector3Subtract(bf, af);
                const float len = Vector3Length(seg);
                if (body->plots && len > 1e-5f) {
                    const Vector3 dir = Vector3Scale(seg, 1.0f / len);
                    for (auto& pl : body->plots->plots) {
                        Int3 c, fn; float d;
                        if (pl->raycast(af, dir, len + spec.radius, c, fn, d)) { what = ProjEvent::Part; hitPos = a + Vector3Scale(dir, std::max(0.0f, d - spec.radius)); hitNormal = Vector3Normalize(Vector3Add(Vector3Add(Vector3Scale(pl->east, (float)fn.x), Vector3Scale(pl->up, (float)fn.y)), Vector3Scale(pl->north, (float)fn.z))); return true; }
                    }
                }
                if (!p.s.authoritative) return false;
                if (p.s.targets & kProjHitsPlayers) {
                    const float reach = kProjPlayerRadius + spec.radius;
                    if (localVulnerable && here == body && p.s.skipSession != 0) {
                        const Vector3 f = feet.toFloat(), pu = Vector3Normalize(f);
                        if (Melee_SegmentDistance(af, bf, f, Vector3Add(f, Vector3Scale(pu, kProjPlayerHeight))) < reach) {
                            what = ProjEvent::Player; session = 0; hitPos = b; return true;
                        }
                    }
                    for (const AnimalTarget& t : gAnimalTargets) {
                        if (t.body != p.s.body || !t.vulnerable || t.session == p.s.skipSession) continue;
                        const Vector3 tu = Vector3Normalize(t.local);
                        if (Melee_SegmentDistance(af, bf, t.local, Vector3Add(t.local, Vector3Scale(tu, kProjPlayerHeight))) >= reach) continue;
                        what = ProjEvent::Player; session = t.session; hitPos = b; return true;
                    }
                }
                if (p.s.targets & kProjHitsCreatures) {
                    Vector3 at;
                    const int i = Animals_SegmentHit(body->name, af, bf, spec.radius, &at);
                    if (i >= 0) {
                        const uint64_t nid = Animals_NetId(i);   // (#3558) read now: the listener may kill it before the push below
                        if (nid == 0 || std::find(p.passed.begin(), p.passed.end(), nid) == p.passed.end()) { what = ProjEvent::Creature; creature = i; creatureNet = nid; hitPos = DVec3(at); return true; }
                    }
                }
                return false;
            };
            DVec3 prev;
            if (Proj_Integrate(p.s.pos, p.s.vel, up, g, dt, solid, &prev, spec.drag)) {
                // Where it came from: 2 m back along its flight (the shield and parry checks face it).
                const DVec3 from = hitPos - DVec3(Vector3Scale(Vector3Normalize(p.s.vel), 2.0f));
                const bool hard = what == ProjEvent::Terrain || what == ProjEvent::Part; // the end of it, unless it bounces
                const ProjNext next = Tell(p, what, hitPos, from, prev, session, creature, hard ? hitNormal : Vector3{});
                if (hard && next == ProjNext::Bounce && p.s.bounces > 0) {
                    // (#2786) off the surface: back to the last free point, a hair out along the normal, the velocity mirrored
                    p.s.pos = prev + DVec3(Vector3Scale(hitNormal, 0.02f));
                    p.s.vel = Proj_Reflect(p.s.vel, hitNormal);
                    --p.s.bounces;
                    if (p.s.authoritative) Animals_FxShot(p.s.id, p.s.body, p.s.pos, p.s.vel, p.s.kind, p.s.owner); // a host's clients fly on from here
                } else if (hard || next != ProjNext::Continue) gone = true;
                else if (what == ProjEvent::Creature) { if (creatureNet != 0) p.passed.push_back(creatureNet); if (p.s.pierce > 0) --p.s.pierce; }   // (#2899, #3558)
            }
            if (!gone && spec.look == ProjLook::Bolt) { // (#2770) the trail's history: shift in the newest
                for (int i = std::min(p.trailN, kTrailSamples - 1); i > 0; --i) { p.trail[i] = p.trail[i - 1]; p.trailT[i] = p.trailT[i - 1]; }
                p.trail[0] = p.s.pos;
                p.trailT[0] = gClock;
                p.trailN = std::min(p.trailN + 1, kTrailSamples);
            }
        }
        if (gone) { shots[k] = shots.back(); shots.pop_back(); }
        else ++k;
    }
}

namespace {
// A shot's frame under its body (localModel: double translation), or false past 120 m or within 1.5 m of the eye (the
// player's own shot starts 0.5 m out and filled the view for a frame, #1221 captures; the hands show it leaving).
bool ShotFrame(const Scene& world, const Proj& p, Matrix& m) {
    Planetoid* body = Planetoid::findNet(p.s.body);
    if (!body) return false;
    // Under the body's localModel (double translation): a float toWorld 60 km out steps ~4 mm and jitters (#271/#284).
    m = body->localModel(p.s.pos, world.renderOrigin);
    const float dist = Vector3Distance({ m.m12, m.m13, m.m14 }, world.camera.position);
    return dist <= 120.0f && dist >= 1.5f;
}
}

static int gArrowArtDrawn = 0;
int Projectiles_ArtDrawn() { return gArrowArtDrawn; }

void Projectiles_SubmitArt(Scene& world) {
    int& n = gArrowArtDrawn;
    n = 0;
    const art::ModelEntry* entry = nullptr;
    const auto model = art::ArtModelFor("proj:arrow", &entry);
    if (!model) return;
    for (const Proj& p : shots) {
        if (Proj_Kind(p.s.kind).look != ProjLook::Arrow || Vector3LengthSqr(p.s.vel) < 1e-6f) continue;
        Matrix m;
        if (!ShotFrame(world, p, m)) continue;
        // The model's +y along the flight (body-local, as the frame's axes are); x and z any pair square to it.
        const Vector3 y = Vector3Normalize(p.s.vel);
        const Vector3 x = Vector3Normalize(Vector3CrossProduct(y, fabsf(y.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        const Vector3 z = Vector3CrossProduct(x, y);
        const Matrix turn = { x.x, y.x, z.x, 0, x.y, y.y, z.y, 0, x.z, y.z, z.z, 0, 0, 0, 0, 1 };
        ArtDraw_Submit(model, MatrixMultiply(MatrixMultiply(entry->placement(), turn), m));
        ++n;
    }
}

// (#2770) Art's bolt core (assets/models/fx/bolt_core.glb, #2814): loaded on the first bolt drawn (GL: main thread);
// nullptr while missing (the core is then a sphere). Kept for the program's life.
static const Model* BoltCore() {
    static Model core{};
    static bool tried = false;
    if (!tried) {
        tried = true;
        const char* path = "assets/models/fx/bolt_core.glb";
        if (FileExists(path)) core = LoadModel(path);
    }
    return core.meshCount > 0 && core.materialCount > 0 ? &core : nullptr;
}

static int gTrailsDrawn = 0;
int Projectiles_TrailsDrawn() { return gTrailsDrawn; }

// (#2770) A bolt's trail: a ribbon through its recent positions, facing the camera, `width` at the shot narrowing to
// nothing `life` s back, the row's colour added at `alpha` fading the same way (spellfx.txt). Under the shot's frame `m`
// (localModel: the offsets from the shot are small floats), inside the additive pass.
static void DrawTrail(const Scene& world, const Proj& p, const ProjKindSpec& spec, const Matrix& m) {
    const SpellTrail* t = SpellFx_TrailFor(spec.id);
    if (!t || p.trailN < 2) return;
    const Vector3 cam = Vector3Transform(world.camera.position, MatrixInvert(m)); // the eye in the shot's frame
    Vector3 pt[kTrailSamples];
    float u[kTrailSamples];
    int n = 0;
    for (int i = 0; i < p.trailN; ++i) {
        const float age = (float)(gClock - p.trailT[i]);
        pt[n] = (p.trail[i] - p.s.pos).toFloat();
        u[n] = std::min(age / t->life, 1.0f);
        ++n;
        if (age >= t->life) break; // the tail: past its life it has narrowed to nothing
    }
    if (n < 2) return;
    rlPushMatrix();
    rlMultMatrixf(MatrixToFloat(m));
    rlDisableBackfaceCulling();
    rlBegin(RL_TRIANGLES);
    Vector3 side[kTrailSamples];
    for (int i = 0; i < n; ++i) {
        const Vector3 along = Vector3Subtract(pt[i == 0 ? 0 : i - 1], pt[i == 0 ? 1 : i]); // toward the shot
        Vector3 s = Vector3CrossProduct(along, Vector3Subtract(cam, pt[i]));
        const float len = Vector3Length(s);
        s = len > 1e-6f ? Vector3Scale(s, 0.5f * t->width * (1.0f - u[i]) / len) : Vector3{ 0, 0, 0 };
        side[i] = s;
    }
    for (int i = 0; i + 1 < n; ++i) {
        const unsigned char a0 = (unsigned char)(255.0f * t->alpha * (1.0f - u[i])), a1 = (unsigned char)(255.0f * t->alpha * (1.0f - u[i + 1]));
        const Vector3 l0 = Vector3Add(pt[i], side[i]), r0 = Vector3Subtract(pt[i], side[i]);
        const Vector3 l1 = Vector3Add(pt[i + 1], side[i + 1]), r1 = Vector3Subtract(pt[i + 1], side[i + 1]);
        auto v = [&](Vector3 q, unsigned char a) { rlColor4ub(spec.color.r, spec.color.g, spec.color.b, a); rlVertex3f(q.x, q.y, q.z); };
        v(l0, a0); v(r0, a0); v(r1, a1);
        v(l0, a0); v(r1, a1); v(l1, a1);
    }
    rlEnd();
    rlDrawRenderBatchActive(); // (before culling is back on: the batch draws at the flush)
    rlEnableBackfaceCulling();
    rlPopMatrix();
    ++gTrailsDrawn;
}

void Projectiles_Draw(Scene& world) {
    gTrailsDrawn = 0;
    const bool arrowArt = art::ArtModelFor("proj:arrow") != nullptr; // (#2620) those drew in Projectiles_SubmitArt
    bool bolts = false;
    for (const Proj& p : shots) {
        const ProjKindSpec& spec = Proj_Kind(p.s.kind);
        if (spec.look == ProjLook::Arrow && arrowArt) continue;
        Matrix m;
        if (!ShotFrame(world, p, m)) continue;
        const Vector3 d = Vector3Normalize(p.s.vel); // body-local, as the model's axes are
        rlPushMatrix();
        rlMultMatrixf(MatrixToFloat(m));
        switch (spec.look) {
            case ProjLook::Dart: // (#1228) a glowing bolt along its flight
                for (int s = 0; s < 3; ++s) IB_Cube(Vector3Scale(d, -0.12f * s), { 0.05f, 0.05f, 0.05f }, s == 0 ? spec.color : Color{ 160, 160, 170, 255 });
                break;
            case ProjLook::Spear:
                for (int s = -2; s <= 2; ++s) IB_Cube(Vector3Scale(d, 0.3f * s), { 0.05f, 0.05f, 0.05f }, s == 2 ? Color{ 90, 90, 95, 255 } : spec.color);
                break;
            case ProjLook::Stone: IB_Cube({ 0, 0, 0 }, { 0.16f, 0.14f, 0.16f }, spec.color); break;
            case ProjLook::Arrow: // (#2620) no model: a thin shaft along its flight, the grey point leading
                for (int s = -3; s <= 3; ++s) IB_Cube(Vector3Scale(d, 0.1f * s), { 0.025f, 0.025f, 0.025f }, s == 3 ? Color{ 90, 92, 98, 255 } : spec.color);
                break;
            case ProjLook::Bolt: bolts = true; break; // drawn below, after the lit cubes
        }
        rlPopMatrix();
    }
    if (!bolts) return;
    // (#2711) Bolts glow: an unlit core (the default shader: no shading, the row's colour toward white) and an additive halo
    // with a short tail, no depth write so the halo does not cut the core or each other.
    rlDrawRenderBatchActive();
    rlDisableDepthMask();
    for (int pass = 0; pass < 2; ++pass) {
        if (pass == 1) BeginBlendMode(BLEND_ADDITIVE);
        for (const Proj& p : shots) {
            const ProjKindSpec& spec = Proj_Kind(p.s.kind);
            if (spec.look != ProjLook::Bolt) continue;
            Matrix m;
            if (!ShotFrame(world, p, m)) continue;
            const Vector3 d = Vector3LengthSqr(p.s.vel) > 1e-6f ? Vector3Normalize(p.s.vel) : Vector3{ 0, 0, 0 };
            if (pass == 1) DrawTrail(world, p, spec, m);
            rlPushMatrix();
            rlMultMatrixf(MatrixToFloat(m));
            if (pass == 0 && BoltCore() && Vector3LengthSqr(d) > 0.0f) {
                // (#2770) Art's spindle (+Y, 1 m long, 0.25 m wide), 0.36 m x 0.14 m along the flight, unlit in the row's colour.
                const Vector3 x = Vector3Normalize(Vector3CrossProduct(d, fabsf(d.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
                const Vector3 z = Vector3CrossProduct(x, d);
                const Matrix turn = { x.x, d.x, z.x, 0, x.y, d.y, z.y, 0, x.z, d.z, z.z, 0, 0, 0, 0, 1 };
                const Model& core = *BoltCore();
                core.materials[0].maps[MATERIAL_MAP_DIFFUSE].color = ColorLerp(spec.color, WHITE, 0.6f);
                DrawMesh(core.meshes[0], core.materials[0], MatrixMultiply(MatrixScale(0.56f, 0.36f, 0.56f), turn));
            } else if (pass == 0) DrawSphereEx({ 0, 0, 0 }, 0.07f, 6, 8, ColorLerp(spec.color, WHITE, 0.6f));
            else for (int s = 0; s < 4; ++s) DrawSphereEx(Vector3Scale(d, -0.14f * s), 0.16f - 0.03f * s, 6, 8, ColorAlpha(spec.color, 0.35f - 0.07f * s));
            rlPopMatrix();
        }
        rlDrawRenderBatchActive();
    }
    EndBlendMode();
    rlEnableDepthMask();
}

void Projectiles_AddLights(Scene& world) {
    for (const Proj& p : shots) {
        const ProjKindSpec& spec = Proj_Kind(p.s.kind);
        if (spec.look != ProjLook::Bolt) continue;
        Matrix m;
        if (!ShotFrame(world, p, m)) continue;
        LocalLight L;
        L.position = { m.m12, m.m13, m.m14 }; // render space
        L.range = 6.0f;
        L.color = { spec.color.r / 255.0f, spec.color.g / 255.0f, spec.color.b / 255.0f };
        L.color = { L.color.x * L.color.x, L.color.y * L.color.y, L.color.z * L.color.z }; // linear (gamma 2)
        L.intensity = 1.4f;
        world.localLights.push_back(L);
    }
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#1221): the step does not tunnel, and it is the same every time ----
#include <gtest/gtest.h>

namespace {
    // A 0.3 m wall across +x at x = 10.1 .. 10.4 (a shot along +x from 0).
    bool Wall(const DVec3&, const DVec3& b) { return b.x >= 10.1 && b.x <= 10.4; }
}

TEST(Projectiles, AFastShotDoesNotTunnelThroughAThinWall) {
    // 30 m/s at 60 Hz moves 0.5 m a step: whole steps sample x = 10.0 and 10.5 and miss the wall. Sub-steps of 0.25 m see it.
    DVec3 pos{ 0, 0, 0 };
    Vector3 vel{ 30.0f, 0, 0 };
    bool hit = false;
    for (int i = 0; i < 60 && !hit; ++i) hit = Proj_Integrate(pos, vel, { 0, 1, 0 }, 0.0f, 1.0f / 60.0f, Wall);
    EXPECT_TRUE(hit);
    EXPECT_GE(pos.x, 10.1);
    EXPECT_LE(pos.x, 10.4);
}

TEST(Projectiles, TheArcFollowsGravityAndIsTheSameEveryRun) {
    auto fly = [] {
        DVec3 pos{ 0, 0, 0 };
        Vector3 vel{ 10.0f, 10.0f, 0 };
        for (int i = 0; i < 120; ++i) Proj_Integrate(pos, vel, { 0, 1, 0 }, 9.81f, 1.0f / 60.0f, [](const DVec3&, const DVec3&) { return false; });
        return pos;
    };
    const DVec3 a = fly(), b = fly();
    EXPECT_EQ(a.x, b.x); EXPECT_EQ(a.y, b.y); EXPECT_EQ(a.z, b.z);
    // 2 s: x = 20 m; y = 10*2 - 9.81*4/2 = 0.38 m (semi-implicit Euler lands a little lower).
    EXPECT_NEAR(a.x, 20.0, 1e-3);
    EXPECT_NEAR(a.y, 0.38, 0.25);
}

TEST(Projectiles, DragShortensTheFlight) {
    auto range = [](float drag) {
        DVec3 pos{ 0, 0, 0 };
        Vector3 vel{ 40.0f, 0, 0 };
        for (int i = 0; i < 60; ++i) Proj_Integrate(pos, vel, { 0, 1, 0 }, 0.0f, 1.0f / 60.0f, [](const DVec3&, const DVec3&) { return false; }, nullptr, drag);
        return pos.x;
    };
    EXPECT_NEAR(range(0.0f), 40.0, 1e-3);
    // 1 s at 0.1/s: v(t) = 40 e^-0.1t, so ~38.06 m.
    EXPECT_NEAR(range(0.1f), 38.06, 0.1);
}

TEST(Projectiles, AClientCopyKeepsTheServersIdAndEndsWhenTold) {
    Projectiles_Reset();
    ProjSpawn s; s.id = 4242; s.authoritative = false;
    EXPECT_EQ(Projectiles_Spawn(s), 4242u) << "a client flies the server's shot under the server's id";
    ProjSpawn mine;
    EXPECT_NE(Projectiles_Spawn(mine), 0u);
    EXPECT_EQ(Projectiles_Count(), 2);
    Projectiles_End(4242);
    EXPECT_EQ(Projectiles_Count(), 1);
    Projectiles_End(4242); // (already gone: nothing)
    EXPECT_EQ(Projectiles_Count(), 1);
    Projectiles_Reset();
    EXPECT_EQ(Projectiles_Count(), 0);
}

TEST(Projectiles, SubStepsAreCapped) {
    DVec3 pos{ 0, 0, 0 };
    Vector3 vel{ 1000.0f, 0, 0 };
    int calls = 0;
    Proj_Integrate(pos, vel, { 0, 1, 0 }, 0.0f, 1.0f / 60.0f, [&](const DVec3&, const DVec3&) { ++calls; return false; });
    EXPECT_EQ(calls, kProjMaxSubsteps);
}

TEST(Projectiles, KindsComeFromTheDataFileWithTheCreatureShotsFirst) {
    EXPECT_EQ(Proj_Kind(ProjKind::Stone).id, "stone");
    EXPECT_EQ(Proj_Kind(ProjKind::Spear).id, "spear");
    EXPECT_EQ(Proj_Kind(ProjKind::Dart).id, "dart");
    ProjKind k;
    ASSERT_TRUE(Proj_KindNamed("thrown_spear", k));
    EXPECT_EQ(Proj_Kind(k).type, DamageType::Pierce);
    EXPECT_EQ(Proj_Kind(k).recover, "self");
    ASSERT_TRUE(Proj_KindNamed("thrown_stone", k));
    EXPECT_EQ(Proj_Kind(k).recover, "throwing_stone");
    EXPECT_FALSE(Proj_KindNamed("no_such_kind", k));
}

TEST(Projectiles, ThrownSpearsAndArrowsLiveThirtySeconds) {
    for (const char* id : { "thrown_spear", "arrow_flint", "arrow_bronze", "arrow_iron" }) {
        ProjKind k;
        ASSERT_TRUE(Proj_KindNamed(id, k)) << id;
        EXPECT_FLOAT_EQ(Proj_Kind(k).life, 30.0f) << id;
        EXPECT_EQ(Proj_Kind(k).recover, "self") << id;
    }
}

TEST(Projectiles, SpellBoltRowsHaveTheBoltLook) { // (#2711)
    ProjKind k;
    for (const char* id : { "spell_bolt", "spell_bolt_fire", "spell_bolt_frost", "spell_bolt_life", "spell_bolt_storm", "spell_bolt_shard", "spell_bolt_rot" }) {
        ASSERT_TRUE(Proj_KindNamed(id, k)) << id;
        EXPECT_EQ(Proj_Kind(k).look, ProjLook::Bolt) << id;
        EXPECT_EQ(Proj_Kind(k).type, DamageType::Energy) << id;
    }
    EXPECT_LT(Proj_KindCount(), 256) << "a kind goes over the network as a uint8_t";
    EXPECT_EQ(ProjSpawn{}.skipSession, 0xFFFFFFFFu) << "by default a shot skips no player";
}

TEST(Projectiles, ParseKindRejectsBadRows) {
    ProjKindSpec k; std::string err;
    EXPECT_TRUE(Proj_ParseKind("arrow | 1 | 0.02 | 0.03 | 10 | 50 | pierce | 9 | 1 | arrow | 0.25 | dart | 200,180,140", k, &err)) << err;
    EXPECT_FLOAT_EQ(k.breakChance, 0.25f);
    EXPECT_EQ(k.look, ProjLook::Dart);
    EXPECT_FALSE(Proj_ParseKind("arrow | 1 | 0.02", k, &err));
    EXPECT_FALSE(Proj_ParseKind("arrow | 1 | 0.02 | 0.03 | 10 | 50 | sharp | 9 | 1 | arrow | 0.25 | dart | 200,180,140", k, &err));
    EXPECT_FALSE(Proj_ParseKind("arrow | x | 0.02 | 0.03 | 10 | 50 | pierce | 9 | 1 | arrow | 0.25 | dart | 200,180,140", k, &err));
}

TEST(Projectiles, TheBreakRollIsDeterministicAndNearItsChance) {
    ProjKind k;
    ASSERT_TRUE(Proj_KindNamed("thrown_stone", k));
    int broke = 0;
    for (uint32_t id = 1; id <= 2000; ++id) { if (Proj_Breaks(id, k)) ++broke; EXPECT_EQ(Proj_Breaks(id, k), Proj_Breaks(id, k)); }
    EXPECT_NEAR(broke / 2000.0, Proj_Kind(k).breakChance, 0.04);
}

TEST(Projectiles, RecoverBonusLowersBreaks) { // (#3433)
    ProjKind k;
    ASSERT_TRUE(Proj_KindNamed("thrown_stone", k));
    int broke0 = 0, broke1 = 0;
    for (uint32_t id = 1; id <= 2000; ++id) { if (Proj_Breaks(id, k)) ++broke0; if (Proj_Breaks(id, k, 1.0f)) ++broke1; }
    EXPECT_GT(broke0, 0);
    EXPECT_EQ(broke1, 0);
}

TEST(Projectiles, ReflectOffAFloorAndAWall) {
    Vector3 r1 = Proj_Reflect(Vector3{3, -4, 0}, Vector3{0, 1, 0});
    EXPECT_NEAR(r1.x, 3.0f, 1e-5); EXPECT_NEAR(r1.y, 4.0f, 1e-5); EXPECT_NEAR(r1.z, 0.0f, 1e-5);
    Vector3 r2 = Proj_Reflect(Vector3{-5, 0, 1}, Vector3{1, 0, 0});
    EXPECT_NEAR(r2.x, 5.0f, 1e-5); EXPECT_NEAR(r2.y, 0.0f, 1e-5); EXPECT_NEAR(r2.z, 1.0f, 1e-5);
    Vector3 r3 = Proj_Reflect(Vector3{0, 2, 0}, Vector3{0, 1, 0});
    EXPECT_NEAR(r3.x, 0.0f, 1e-5); EXPECT_NEAR(r3.y, 2.0f, 1e-5); EXPECT_NEAR(r3.z, 0.0f, 1e-5);
    // speed kept (length equal within 1e-5)
    EXPECT_NEAR(Vector3Length(r1), 5.0f, 1e-5);
    EXPECT_NEAR(Vector3Length(r2), std::sqrt(26.0f), 1e-5);
    EXPECT_NEAR(Vector3Length(r3), 2.0f, 1e-5);
}

TEST(Projectiles, DensityNormalPointsOutOfTheSolid) {
    // a ground plane density `[](Vector3 p){ return -p.y; }` (solid below y=0) at {1,0,2}, h 0.25 -> normal {0,1,0} (1e-5)
    Vector3 n1 = Proj_DensityNormal([](Vector3 p) { return -p.y; }, Vector3{1, 0, 2}, 0.25f, Vector3{0, 0, -1});
    EXPECT_NEAR(n1.x, 0.0f, 1e-5); EXPECT_NEAR(n1.y, 1.0f, 1e-5); EXPECT_NEAR(n1.z, 0.0f, 1e-5);
    // a solid ball `[](Vector3 p){ return 5.0f - Vector3Length(p); }` at {0,0,5} -> {0,0,1} (1e-3)
    Vector3 n2 = Proj_DensityNormal([](Vector3 p) { return 5.0f - Vector3Length(p); }, Vector3{0, 0, 5}, 0.25f, Vector3{0, 0, -1});
    EXPECT_NEAR(n2.x, 0.0f, 1e-3); EXPECT_NEAR(n2.y, 0.0f, 1e-3); EXPECT_NEAR(n2.z, 1.0f, 1e-3);
    // a constant field returns the fallback {0,0,-1} exactly
    Vector3 n3 = Proj_DensityNormal([](Vector3 p) { return 1.0f; }, Vector3{0, 0, 0}, 0.25f, Vector3{0, 0, -1});
    EXPECT_NEAR(n3.x, 0.0f, 1e-5); EXPECT_NEAR(n3.y, 0.0f, 1e-5); EXPECT_NEAR(n3.z, -1.0f, 1e-5);
}

TEST(Projectiles, PreviewPathStraightLine) {
    DVec3 pos{ 0, 1000, 0 };
    Vector3 vel{ 10.0f, 0.0f, 0.0f };
    DVec3 out[64];
    bool hit = true;
    int n = Proj_PreviewPath(pos, vel, 0.0f, 0.0f, 1.0f, 0.1f, [](const DVec3&, const DVec3&) { return false; }, out, 64, &hit);
    EXPECT_EQ(n, 11);
    EXPECT_NEAR(out[10].x, 10.0, 0.01);
    EXPECT_FALSE(hit);
}

TEST(Projectiles, PreviewPathDropsUnderGravity) {
    DVec3 pos{ 0, 1000, 0 };
    Vector3 vel{ 10.0f, 0.0f, 0.0f };
    DVec3 out[64];
    bool hit = true;
    int n = Proj_PreviewPath(pos, vel, 9.81f, 0.0f, 1.0f, 0.1f, [](const DVec3&, const DVec3&) { return false; }, out, 64, &hit);
    EXPECT_EQ(n, 11);
    double drop = out[0].y - out[10].y;
    EXPECT_NEAR(drop, 4.905, 0.05 * 4.905);
}

TEST(Projectiles, PreviewPathStopsAtSolid) {
    DVec3 pos{ 0, 1000, 0 };
    Vector3 vel{ 10.0f, 0.0f, 0.0f };
    DVec3 out[64];
    bool hit = true;
    int n = Proj_PreviewPath(pos, vel, 0.0f, 0.0f, 1.0f, 0.1f, [](const DVec3&, const DVec3& b) { return b.x > 5.0; }, out, 64, &hit);
    EXPECT_TRUE(hit);
    EXPECT_LT(n, 11);
    EXPECT_GE(out[n - 1].x, 4.5 - 1e-3);
    EXPECT_LE(out[n - 1].x, 5.0 + 1e-3);
}

TEST(Projectiles, PreviewPathHonoursMaxPoints) {
    DVec3 pos{ 0, 1000, 0 };
    Vector3 vel{ 10.0f, 0.0f, 0.0f };
    DVec3 out[64];
    bool hit = true;
    int n = Proj_PreviewPath(pos, vel, 0.0f, 0.0f, 1.0f, 0.1f, [](const DVec3&, const DVec3&) { return false; }, out, 3, &hit);
    EXPECT_EQ(n, 3);
}

TEST(Projectiles, PreviewPathRejectsBadInput) {
    DVec3 pos{ 0, 1000, 0 };
    Vector3 vel{ 10.0f, 0.0f, 0.0f };
    DVec3 out[64];
    bool hit = true;
    EXPECT_EQ(Proj_PreviewPath(pos, vel, 0.0f, 0.0f, 1.0f, 0.0f, [](const DVec3&, const DVec3&) { return false; }, out, 64, &hit), 0);
    EXPECT_EQ(Proj_PreviewPath(pos, vel, 0.0f, 0.0f, 1.0f, 0.1f, [](const DVec3&, const DVec3&) { return false; }, nullptr, 64, &hit), 0);
}
TEST(Projectiles, PreviewShotUnknownBodyIsEmpty) {
    ProjSpawn s;
    s.body = 0xDEADBEEFull;
    DVec3 out[8];
    EXPECT_EQ(Proj_PreviewShot(s, out, 8), 0);
}
#include <memory>
#include "unit_helpers.h"

TEST(Projectiles, AnExpiredShotCarriesItsPositionAndLifeScalesWithGravity) { // (#3557)
    ProjKind k;
    ASSERT_TRUE(Proj_KindNamed("thrown_stone", k));
    ASSERT_FLOAT_EQ(Proj_Kind(k).life, 8.0f) << "projectiles.txt: thrown_stone's life (s)";
    ProjHit got; bool seen = false;
    Projectiles_SetListener(9, [&](const ProjHit& h) { got = h; seen = true; return ProjNext::Stop; });
    Projectiles_Reset();
    // 1 g: the body is its own home planet (FluidGravityScale: home == &b -> exactly 1).
    auto body = std::make_unique<Planetoid>("unit-expire-1g", DVec3{0, 0, 0}, Vector3{0, 0, 0}, 1.0f, 42u, 1000.0f);
    body->kind = BodyKind::Planet; body->netId = 0x3557A1;
    ProjSpawn s; s.body = body->netId; s.kind = k; s.pos = {0, 4000, 0}; s.vel = {10, 0, 0}; s.targets = 0; s.listener = 9;
    Projectiles_Spawn(s);
    EXPECT_EQ(Projectiles_Count(), 1);
    for (int i = 0; i < 7; ++i) Projectiles_Step(UnitTest::FieldOnlyScene(), 1.0f); // 7 s of an 8 s life
    EXPECT_EQ(Projectiles_Count(), 1); EXPECT_FALSE(seen);
    for (int i = 0; i < 2; ++i) Projectiles_Step(UnitTest::FieldOnlyScene(), 1.0f);
    EXPECT_EQ(Projectiles_Count(), 0) << "expired by 9 s";
    ASSERT_TRUE(seen);
    EXPECT_EQ(got.what, ProjEvent::Expire);
    EXPECT_EQ(got.rest.x, got.pos.x); EXPECT_EQ(got.rest.y, got.pos.y); EXPECT_EQ(got.rest.z, got.pos.z);
    EXPECT_GT(got.pos.y, 3000.0) << "expired in flight, far above the 1 km body";
    body.reset(); // unregisters before the next phase: it must not be picked as the home planet
    // 1/4 g: home at 8, body at 2 -> FluidGravityScale 0.25 -> life x4 = 32 s: still flying at 9 s.
    auto home = std::make_unique<Planetoid>("unit-expire-home", DVec3{0, 0, 0}, Vector3{0, 0, 0}, 1.0f, 42u, 1000.0f);
    home->kind = BodyKind::Planet; home->netId = 0x3557B1; home->surfaceGravity = 8.0f;
    auto low = std::make_unique<Planetoid>("unit-expire-low", DVec3{0, 0, 0}, Vector3{0, 0, 0}, 1.0f, 42u, 1000.0f);
    low->netId = 0x3557B2; low->surfaceGravity = 2.0f;
    ProjSpawn t; t.body = low->netId; t.kind = k; t.pos = {0, 4000, 0}; t.vel = {10, 0, 0}; t.targets = 0; t.listener = 9;
    Projectiles_Spawn(t);
    seen = false;
    for (int i = 0; i < 9; ++i) Projectiles_Step(UnitTest::FieldOnlyScene(), 1.0f);
    EXPECT_EQ(Projectiles_Count(), 1) << "0.25 g outlives the 8 s row life (32 s scaled)";
    EXPECT_FALSE(seen);
    Projectiles_SetListener(9, nullptr);
    Projectiles_Reset();
}
#endif
