#include "spellfx.h"
#include "spellsounds.h"

#include "locallights.h"
#include "magicsight.h"
#include "menus.h"
#include "particles.h"
#include "player.h"
#include "playersession.h"
#include "scene.h"
#include "spellcarriers.h"
#include "spellhost.h"
#include "spellicons.h"
#include "spellworld.h"
#include "voxel.h"
#include "worldtypes.h"

#include <raymath.h>
#include <rlgl.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <sstream>
#include <vector>

namespace {
// (#2770) A ground mark row: a soft disc of `radius` m in `colour`, lasting `life` s (fading over its last third); `alpha`
// its strength at the centre, `glow` 0..1 the share drawn unlit (frost and crystal catch the eye at night, a scorch not).
struct MarkDef { Color colour = { 40, 34, 30, 255 }; float radius = 1.0f, life = 20.0f, alpha = 0.8f, glow = 0.0f; };
struct Table {
    std::map<std::string, std::vector<ParticleBurst>> bursts;
    std::map<std::string, MarkDef> marks;
    std::map<std::string, SpellTrail> trails; // by projectiles.txt row id, or "default"
};
Table table;
bool loaded = false; // (tried: the first Deliver loads the file, once)

// (#2770) GUESS budgets: a volley of casts stays under the particle pool and the decal list.
constexpr int kSpellParticlesPerFrame = 300; // spell particles emitted per frame, all codes together
constexpr size_t kMaxMarks = 32;             // marks alive; the oldest goes first
int particlesThisFrame = 0;

struct Mark { const Planetoid* body; Vector3 local, up; MarkDef def; float age; };
std::vector<Mark> marks;
Texture2D markSprite = {};

struct FxLight { const Planetoid* body; Vector3 local; float range, life, age; Vector3 color; };
std::vector<FxLight> lights;
constexpr float kLightIntensity = 1.5f; // a campfire is 1.3 at 10 m (ambience.cpp)
constexpr float kLightFade = 1.0f;      // s: the last second fades out
constexpr size_t kMaxLights = 48;       // the oldest goes first (the light tiles keep the nearest 128 of all lights)

struct FxRing { const Planetoid* body; Vector3 local; float radius, age; uint32_t colour; }; // (#2808) radius in m
std::vector<FxRing> rings;
constexpr size_t kMaxRings = 64;        // the oldest goes first (a ring lives under half a second)
int ringsMade = 0;

// (#2770) The local caster's wind-up ring: set each frame by SpellFx_WindUp, taken by the next draw.
bool windSet = false;
float windFraction = 0.0f;
std::vector<std::string> windGlyphs;
float windSpin = 0.0f;   // rad: the ring turns slowly (game time)
float flashAge = -1.0f;  // s since the cast flash started; < 0: none
int glyphsDrawn = 0, flashesMade = 0;

std::string Trim(const std::string& s) {
    const size_t a = s.find_first_not_of(" \t\r\n");
    if (a == std::string::npos) return "";
    return s.substr(a, s.find_last_not_of(" \t\r\n") - a + 1);
}
bool KindOf(const std::string& n, ParticleKind& k) {
    static const char* names[] = { "smoke", "fire", "dust", "debris", "spark", "splash", "firefly" };
    for (int i = 0; i < (int)ParticleKind::Count; ++i) if (n == names[i]) { k = (ParticleKind)i; return true; }
    return false;
}
Vector3 Linear(uint32_t rgb) { // 0xRRGGBB (display) -> linear 0..1, as LocalLight wants
    auto c = [](uint32_t v) { const float s = (float)v / 255.0f; return s * s; }; // (gamma 2, close enough for a glow)
    return { c((rgb >> 16) & 255), c((rgb >> 8) & 255), c(rgb & 255) };
}
}

bool SpellFx_LoadText(const std::string& text, std::string& error) {
    Table out;
    std::istringstream in(text);
    int lineNo = 0;
    auto fail = [&](const std::string& why) { error = "spellfx.txt line " + std::to_string(lineNo) + ": " + why; return false; };
    auto hexColour = [](std::istringstream& fs) {
        std::string hex; fs >> hex;
        const uint32_t v = (uint32_t)strtoul(hex.c_str(), nullptr, 16);
        return Color{ (unsigned char)(v >> 16), (unsigned char)(v >> 8), (unsigned char)v, 255 };
    };
    for (std::string line; std::getline(in, line);) {
        ++lineNo;
        line = Trim(line);
        if (line.empty() || line[0] == '#') continue;
        std::vector<std::string> f;
        { std::istringstream fs(line); for (std::string s; std::getline(fs, s, '|');) f.push_back(Trim(s)); }
        if (f[0].rfind("trail ", 0) == 0) {
            const std::string id = Trim(f[0].substr(6));
            if (id.empty() || id.find_first_of(" \t") != std::string::npos) return fail("a trail names one projectile row (or default)");
            if (out.trails.count(id)) return fail("a second trail for '" + id + "'");
            SpellTrail t;
            for (size_t i = 1; i < f.size(); ++i) {
                std::istringstream fs(f[i]);
                std::string key; fs >> key;
                float v = 0.0f;
                if (!(fs >> v) || v < 0.0f) return fail("'" + key + "' needs a number >= 0");
                if (key == "life") t.life = std::clamp(v, 0.02f, kSpellTrailMaxLife);
                else if (key == "width") t.width = std::clamp(v, 0.01f, 1.0f);
                else if (key == "alpha") t.alpha = std::min(v, 1.0f);
                else return fail("unknown trail field '" + key + "'");
            }
            out.trails[id] = t;
            continue;
        }
        const bool isMark = f[0].rfind("mark ", 0) == 0;
        if (!isMark && (f.size() < 2 || f[0].rfind("burst ", 0) != 0)) return fail("not a burst, mark or trail line");
        const std::string code = Trim(f[0].substr(isMark ? 5 : 6));
        if (code.size() != 2 || code[0] < 'a' || code[0] > 'z' || code[1] < 'a' || code[1] > 'z') return fail("a code is 2 lower-case letters");
        if (isMark) {
            if (out.marks.count(code)) return fail("a second mark for '" + code + "'");
            MarkDef m;
            for (size_t i = 1; i < f.size(); ++i) {
                std::istringstream fs(f[i]);
                std::string key; fs >> key;
                if (key == "colour") { m.colour = hexColour(fs); continue; }
                float v = 0.0f;
                if (!(fs >> v) || v < 0.0f) return fail("'" + key + "' needs a number >= 0");
                if (key == "radius") m.radius = std::clamp(v, 0.05f, 8.0f);
                else if (key == "life") m.life = std::clamp(v, 0.1f, 600.0f);
                else if (key == "alpha") m.alpha = std::min(v, 1.0f);
                else if (key == "glow") m.glow = std::min(v, 1.0f);
                else return fail("unknown mark field '" + key + "'");
            }
            out.marks[code] = m;
            continue;
        }
        ParticleBurst b;
        if (!KindOf(f[1], b.kind)) return fail("unknown particle kind '" + f[1] + "'");
        for (size_t i = 2; i < f.size(); ++i) {
            std::istringstream fs(f[i]);
            std::string key; fs >> key;
            if (key == "colour") { b.color = hexColour(fs); continue; }
            if (key == "sprite") { // (#2770) a cell of Art's spell atlas
                static const char* cells[kSpriteCells] = { "spark", "puff", "ring", "rune" };
                std::string n; fs >> n;
                b.sprite = -1;
                for (int k = 0; k < kSpriteCells; ++k) if (n == cells[k]) b.sprite = k;
                if (b.sprite < 0) return fail("unknown sprite '" + n + "' (spark puff ring rune)");
                continue;
            }
            float v = 0.0f;
            if (!(fs >> v) || v < 0.0f) return fail("'" + key + "' needs a number >= 0");
            if (key == "count") b.count = std::clamp((int)v, 1, 200);
            else if (key == "size") b.size = v;
            else if (key == "life") b.life = v;
            else if (key == "speed") b.speed = v;
            else if (key == "spread") b.spread = std::min(v, 1.0f);
            else return fail("unknown field '" + key + "'");
        }
        out.bursts[code].push_back(b);
    }
    table = std::move(out);
    loaded = true; // (a table given in text is not replaced by the file on the first Deliver)
    return true;
}

bool SpellFx_Load(const char* path) {
    loaded = true;
    std::ifstream f(path);
    if (!f) { printf("spellfx: cannot read %s\n", path); return false; }
    std::stringstream ss; ss << f.rdbuf();
    std::string error;
    if (!SpellFx_LoadText(ss.str(), error)) { printf("spellfx: %s\n", error.c_str()); return false; }
    return true;
}

int SpellFx_BurstCount(const std::string& code) {
    const auto it = table.bursts.find(code);
    return it == table.bursts.end() ? 0 : (int)it->second.size();
}
int SpellFx_BurstSprite(const std::string& code, int line) {
    const auto it = table.bursts.find(code);
    return it == table.bursts.end() || line < 0 || line >= (int)it->second.size() ? -1 : it->second[line].sprite;
}
bool SpellFx_HasMark(const std::string& code) { return table.marks.count(code) > 0; }
const SpellTrail* SpellFx_TrailFor(const std::string& projId) {
    if (!loaded) SpellFx_Load();
    auto it = table.trails.find(projId);
    if (it == table.trails.end()) it = table.trails.find("default");
    return it == table.trails.end() ? nullptr : &it->second;
}
std::vector<std::string> SpellFx_Codes() {
    if (!loaded) SpellFx_Load();
    std::vector<std::string> codes;
    for (const auto& [code, b] : table.bursts) codes.push_back(code);
    for (const auto& [code, m] : table.marks) if (!table.bursts.count(code)) codes.push_back(code);
    std::sort(codes.begin(), codes.end());
    return codes;
}

namespace {
// The ground on the body's radius through `dir` near radius `r`: the first solid sample walking down from 1.5 m above to
// 2.5 m below, 5 cm apart, then bisected to ~1 mm (false: none, or it starts in rock). Main thread (densityAt).
bool SurfaceAt(const Planetoid& body, Vector3 dir, float r, Vector3& ground) {
    auto solid = [&](float h) { return body.densityAt(Vector3Scale(dir, r + h)) >= ISO_LEVEL; };
    if (solid(1.5f)) return false;
    for (float h = 1.45f; h >= -2.5f; h -= 0.05f) {
        if (!solid(h)) continue;
        float lo = h, hi = h + 0.05f; // solid, air
        for (int i = 0; i < 6; ++i) { const float m = 0.5f * (lo + hi); (solid(m) ? lo : hi) = m; }
        ground = Vector3Scale(dir, r + hi);
        return true;
    }
    return false;
}
// A mark's place: the ground below `local` and its slope there (the normal across four probes half a radius out), so the
// disc lies on a hillside instead of cutting into it. Lifted 6 cm off the ground along that normal (it writes no depth;
// the lift keeps the ground's bumps from poking through).
bool PlaceMark(const Planetoid& body, Vector3 local, float radius, Vector3& at, Vector3& normal) {
    const float r = Vector3Length(local);
    if (r < 1.0f) return false;
    const Vector3 up = Vector3Scale(local, 1.0f / r);
    Vector3 g;
    if (!SurfaceAt(body, up, r, g)) return false;
    const Vector3 ref = fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 };
    const Vector3 t = Vector3Normalize(Vector3CrossProduct(up, ref)), b = Vector3CrossProduct(up, t);
    const float h = 0.5f * radius;
    Vector3 p[4];
    const Vector3 off[4] = { Vector3Scale(t, h), Vector3Scale(t, -h), Vector3Scale(b, h), Vector3Scale(b, -h) };
    normal = up;
    bool all = true;
    for (int i = 0; i < 4 && all; ++i) {
        const Vector3 q = Vector3Add(g, off[i]);
        const float qr = Vector3Length(q);
        all = SurfaceAt(body, Vector3Scale(q, 1.0f / qr), qr, p[i]);
    }
    if (all) {
        Vector3 n = Vector3CrossProduct(Vector3Subtract(p[0], p[1]), Vector3Subtract(p[2], p[3]));
        if (Vector3DotProduct(n, up) < 0.0f) n = Vector3Negate(n);
        if (Vector3Length(n) > 1e-6f) normal = Vector3Normalize(n);
    }
    at = Vector3Add(g, Vector3Scale(normal, 0.06f));
    return true;
}
}

bool SpellFx_Deliver(const std::string& code, const Planetoid& body, Vector3 local) {
    SpellSounds_Impact(code, body, local); // (#5254) heard wherever the effect is shown (host and joined clients)
    if (!loaded) SpellFx_Load();
    const auto it = table.bursts.find(code);
    const auto mk = table.marks.find(code);
    if (it == table.bursts.end() && mk == table.marks.end()) return false;
    if (it != table.bursts.end())
        for (ParticleBurst b : it->second) {
            b.count = std::min(b.count, kSpellParticlesPerFrame - particlesThisFrame);
            if (b.count <= 0) break;
            particlesThisFrame += b.count;
            Particles_Emit(body, local, b);
        }
    Vector3 ground, up;
    if (mk != table.marks.end() && PlaceMark(body, local, mk->second.radius, ground, up)) {
        if (marks.size() >= kMaxMarks) marks.erase(marks.begin());
        marks.push_back({ &body, ground, up, mk->second, 0.0f });
    }
    return true;
}

void SpellFx_Light(const Planetoid* body, Vector3 local, int radiusDm, int tenths, uint32_t colour) {
    if (radiusDm <= 0 || tenths <= 0) return;
    if (lights.size() >= kMaxLights) lights.erase(lights.begin());
    lights.push_back({ body, local, radiusDm * 0.1f, tenths * 0.1f, 0.0f, Linear(colour) });
}

void SpellFx_Update(float dt) {
    for (FxLight& l : lights) l.age += dt;
    lights.erase(std::remove_if(lights.begin(), lights.end(), [](const FxLight& l) { return l.age >= l.life; }), lights.end());
    for (Mark& m : marks) m.age += dt;
    marks.erase(std::remove_if(marks.begin(), marks.end(), [](const Mark& m) { return m.age >= m.def.life; }), marks.end());
    particlesThisFrame = 0;
    for (FxRing& g : rings) g.age += dt;
    rings.erase(std::remove_if(rings.begin(), rings.end(), [](const FxRing& g) { return g.age >= kSpellRingLifeS; }), rings.end());
    windSpin = fmodf(windSpin + 0.6f * dt, 2.0f * PI); // GUESS: 0.6 rad/s
    if (flashAge >= 0.0f && (flashAge += dt) >= kSpellFlashS) flashAge = -1.0f;
}

int marksDrawn = 0;
int SpellFx_MarksDrawn() { return marksDrawn; }

static void DrawMarks(Scene& world) {
    marksDrawn = 0;
    if (marks.empty()) return;
    if (markSprite.id == 0) {
        // Art's blot (resources/textures/fx/spell_mark.png, #2814: white, straight alpha); while it is missing, a soft disc
        // full in the middle half, falling off to the rim.
        const char* art = "resources/textures/fx/spell_mark.png";
        const bool fromArt = FileExists(art);
        Image img = fromArt ? LoadImage(art) : GenImageGradientRadial(64, 64, 0.5f, WHITE, BLANK);
        markSprite = LoadTextureFromImage(img);
        UnloadImage(img);
        SetTextureFilter(markSprite, fromArt ? TEXTURE_FILTER_POINT : TEXTURE_FILTER_BILINEAR); // (Art's crisp steps, #2550)
    }
    const Vector3 sun = Vector3Normalize(world.sunDirection);
    // Two passes: the lit share alpha-blended (darkens a scorch), then the glow share added.
    for (int pass = 0; pass < 2; ++pass) {
        rlDrawRenderBatchActive();
        rlDisableDepthMask();
        rlDisableBackfaceCulling();
        if (pass == 1) BeginBlendMode(BLEND_ADDITIVE);
        rlSetTexture(markSprite.id);
        rlBegin(RL_QUADS);
        for (const Mark& m : marks) {
            if (!m.body) continue;
            const float share = pass == 0 ? 1.0f - m.def.glow : m.def.glow;
            if (share <= 0.0f) continue;
            const float fade = std::clamp((m.def.life - m.age) / (m.def.life / 3.0f), 0.0f, 1.0f);
            const float a = m.def.alpha * fade * share;
            // The centre in render space through double (exact at 60 km), the corners as small float offsets on it.
            const Vector3 at = (m.body->toWorldD(DVec3(m.local)) - world.renderOrigin).toFloat();
            const Vector3 upW = m.body->dirToWorld(m.up);
            if (!world.inView(at, m.def.radius * 2.0f)) continue;
            // The disc's axes body-local (so a mark keeps its turn as the body spins), turned by an angle from its place (Art's
            // blot is not round: marks side by side should not all face one way), then into world space.
            const Vector3 ref = fabsf(m.up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 };
            const Vector3 t0 = Vector3Normalize(Vector3CrossProduct(m.up, ref)), b0 = Vector3CrossProduct(m.up, t0);
            const float turn = fmodf(fabsf(m.local.x * 12.9898f + m.local.y * 4.1414f + m.local.z * 78.233f), 2.0f * PI);
            const Vector3 tL = Vector3Add(Vector3Scale(t0, cosf(turn)), Vector3Scale(b0, sinf(turn)));
            const Vector3 bL = Vector3CrossProduct(m.up, tL);
            const Vector3 t = Vector3Scale(m.body->dirToWorld(tL), m.def.radius);
            const Vector3 b = Vector3Scale(m.body->dirToWorld(bL), m.def.radius);
            const float light = pass == 1 ? 1.0f : std::clamp(Vector3DotProduct(upW, sun) * 2.5f + 0.35f, 0.12f, 1.0f);
            const Color c = m.def.colour;
            rlColor4ub((unsigned char)(c.r * light), (unsigned char)(c.g * light), (unsigned char)(c.b * light), (unsigned char)std::clamp(a * 255.0f, 0.0f, 255.0f));
            const Vector3 q = at;
            ++marksDrawn;
            rlTexCoord2f(0, 0); rlVertex3f(q.x - t.x - b.x, q.y - t.y - b.y, q.z - t.z - b.z);
            rlTexCoord2f(0, 1); rlVertex3f(q.x - t.x + b.x, q.y - t.y + b.y, q.z - t.z + b.z);
            rlTexCoord2f(1, 1); rlVertex3f(q.x + t.x + b.x, q.y + t.y + b.y, q.z + t.z + b.z);
            rlTexCoord2f(1, 0); rlVertex3f(q.x + t.x - b.x, q.y + t.y - b.y, q.z + t.z - b.z);
        }
        rlEnd();
        rlSetTexture(0);
        rlDrawRenderBatchActive();
        if (pass == 1) EndBlendMode();
        rlEnableBackfaceCulling();
        rlEnableDepthMask();
    }
}

int SpellFx_MarkCount() { return (int)marks.size(); }

void SpellFx_AddLights(Scene& world) {
    for (const FxLight& l : lights) {
        if (!l.body) continue;
        LocalLight L;
        L.position = l.body->toWorld(l.local); // render space
        L.range = l.range;
        L.color = l.color;
        L.intensity = kLightIntensity * std::clamp((l.life - l.age) / kLightFade, 0.0f, 1.0f);
        world.localLights.push_back(L);
    }
}

int SpellFx_LightCount() { return (int)lights.size(); }
void SpellFx_Clear() { lights.clear(); marks.clear(); rings.clear(); particlesThisFrame = 0; windSet = false; flashAge = -1.0f; } // (marks and rings hold their body too)

// ---- (#2808) The ring of a burst (SpellFx kind 2) ----

void SpellFx_Ring(const Planetoid* body, Vector3 local, int radiusDm, uint32_t colour) {
    if (radiusDm <= 0) return;
    if (rings.size() >= kMaxRings) rings.erase(rings.begin());
    rings.push_back({ body, local, radiusDm * 0.1f, 0.0f, colour });
    ++ringsMade;
}

float SpellFx_RingRadius(float age, float radiusM) { return radiusM * std::clamp(age / kSpellRingGrowS, 0.0f, 1.0f); }
float SpellFx_RingAlpha(float age) { return std::clamp((kSpellRingLifeS - age) / (kSpellRingLifeS - kSpellRingGrowS), 0.0f, 1.0f); }

// (#2770) Art's burst shell (assets/models/fx/burst_shell.glb, #2814): loaded on the first ring drawn (GL: main thread);
// nullptr while missing (the ring alone). Kept for the program's life.
static const Model* BurstShell() {
    static Model shell{};
    static bool tried = false;
    if (!tried) {
        tried = true;
        const char* path = "assets/models/fx/burst_shell.glb";
        if (FileExists(path)) shell = LoadModel(path);
    }
    return shell.meshCount > 0 && shell.materialCount > 0 ? &shell : nullptr;
}

static void DrawRings(Scene& world) {
    if (rings.empty()) return;
    constexpr int kSegments = 48;
    constexpr float kBand = 0.18f;        // m: the ring's width
    constexpr float kLift = 0.15f;        // m above its point, clear of the ground it lies on
    rlDrawRenderBatchActive();
    rlDisableDepthMask();
    rlDisableBackfaceCulling();
    BeginBlendMode(BLEND_ADDITIVE);
    for (const FxRing& g : rings) {
        if (!g.body) continue;
        const float len = Vector3Length(g.local);
        if (len < 1e-3f) continue;
        // Sizes in metres under the body's localModel, as the shots are drawn (projectiles.cpp, ShotFrame). The ground plane at the point, body-local: up is away from the body's centre.
        const Vector3 up = Vector3Scale(g.local, 1.0f / len);
        const Vector3 ref = fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 };
        const Vector3 ax = Vector3Normalize(Vector3CrossProduct(up, ref));
        const Vector3 az = Vector3CrossProduct(up, ax);
        const float outer = SpellFx_RingRadius(g.age, g.radius);
        const float inner = std::max(0.0f, outer - kBand);
        const float lift = kLift;
        const unsigned char a = (unsigned char)(200.0f * SpellFx_RingAlpha(g.age));
        const unsigned char cr = (unsigned char)(g.colour >> 16), cg = (unsigned char)(g.colour >> 8), cb = (unsigned char)g.colour;
        rlPushMatrix();
        rlMultMatrixf(MatrixToFloat(g.body->localModel(DVec3(g.local), world.renderOrigin)));   // the point is the origin
        rlBegin(RL_TRIANGLES);
        rlColor4ub(cr, cg, cb, a);
        auto at = [&](float r, int s) {
            const float t = 2.0f * PI * (float)s / (float)kSegments;
            const Vector3 p = Vector3Add(Vector3Add(Vector3Scale(ax, cosf(t) * r), Vector3Scale(az, sinf(t) * r)), Vector3Scale(up, lift));
            rlVertex3f(p.x, p.y, p.z);
        };
        for (int s = 0; s < kSegments; ++s) {
            at(inner, s); at(outer, s); at(outer, s + 1);
            at(inner, s); at(outer, s + 1); at(inner, s + 1);
        }
        rlEnd();
        if (const Model* shell = BurstShell()) {
            // (#2770) Art's shell (#2814, an icosahedron of radius 1 m): a faint dome swelling with the ring (its lower half
            // is under the ground). GUESS: 0.7 of the ring's radius, 0.3 of its strength (a tenth did not show by day).
            rlDrawRenderBatchActive();
            shell->materials[0].maps[MATERIAL_MAP_DIFFUSE].color = { cr, cg, cb, (unsigned char)(a * 0.3f) };
            const float r = 0.7f * outer;
            DrawMesh(shell->meshes[0], shell->materials[0], MatrixMultiply(MatrixScale(r, r, r), MatrixTranslate(up.x * lift, up.y * lift, up.z * lift)));
        }
        rlPopMatrix();
    }
    rlDrawRenderBatchActive();
    EndBlendMode();
    rlEnableBackfaceCulling();
    rlEnableDepthMask();
}

int SpellFx_RingCount() { return (int)rings.size(); }
int SpellFx_RingsMade() { return ringsMade; }

// ---- (#2770) The wind-up ring and the cast flash ----

void SpellFx_WindUp(float fraction, const std::vector<std::string>& glyphs) {
    windSet = true;
    windFraction = std::clamp(fraction, 0.0f, 1.0f);
    windGlyphs = glyphs;
}
void SpellFx_CastFlash() { flashAge = 0.0f; ++flashesMade; }
float SpellFx_GlyphAlpha(int i, int n, float fraction) { return n <= 0 ? 0.0f : std::clamp(fraction * n - i, 0.0f, 1.0f); }
int SpellFx_GlyphsDrawn() { return glyphsDrawn; }
int SpellFx_FlashesMade() { return flashesMade; }
bool SpellFx_Flashing() { return flashAge >= 0.0f; }

// The ring hangs in front of the camera (render space near the origin, so floats are exact enough): 0.7 m ahead, round the
// tip of the focus in the viewmodel (low right). GUESS sizes: rim kSpellWindUpRim, glyph circle 0.085 m, glyphs 0.04 m.
Vector3 SpellFx_WindUpCentre(const Camera3D& cam) {
    const Vector3 f = Vector3Normalize(Vector3Subtract(cam.target, cam.position));
    const Vector3 r = Vector3Normalize(Vector3CrossProduct(f, cam.up));
    const Vector3 u = Vector3CrossProduct(r, f);
    return Vector3Add(cam.position, Vector3Add(Vector3Scale(f, 0.7f), Vector3Add(Vector3Scale(r, 0.25f), Vector3Scale(u, -0.09f))));
}

static void DrawWindUp(Scene& world) {
    glyphsDrawn = 0;
    const bool winding = windSet;
    windSet = false;
    const bool flash = flashAge >= 0.0f;
    if (!winding && !flash) return;
    const float t = flash ? flashAge / kSpellFlashS : 0.0f;
    const float fill = flash ? 1.0f : windFraction;
    const float swell = 1.0f + 0.8f * t, fade = 1.0f - t;
    const Camera3D& cam = world.camera;
    const Vector3 f = Vector3Normalize(Vector3Subtract(cam.target, cam.position));
    const Vector3 r = Vector3Normalize(Vector3CrossProduct(f, cam.up));
    const Vector3 u = Vector3CrossProduct(r, f);
    const Vector3 c = SpellFx_WindUpCentre(cam);
    const Color tint = { 200, 170, 255, 255 }; // GUESS: the pool bar's violet
    auto onRing = [&](float ang, float rad) {   // angle 0 at the top, clockwise as seen
        return Vector3Add(c, Vector3Add(Vector3Scale(u, cosf(ang) * rad), Vector3Scale(r, sinf(ang) * rad)));
    };
    rlDrawRenderBatchActive();
    rlDisableDepthTest(); // (held before the eye: a wall closer than 0.7 m must not cut it)
    rlDisableDepthMask();
    rlDisableBackfaceCulling();
    BeginBlendMode(BLEND_ADDITIVE);
    // The rim, drawn round from the top as the wind-up fills.
    constexpr int kSegments = 48;
    const float rimIn = (kSpellWindUpRim - 0.005f) * swell, rimOut = kSpellWindUpRim * swell;
    const int segs = (int)std::ceil(kSegments * fill);
    rlBegin(RL_TRIANGLES);
    rlColor4ub(tint.r, tint.g, tint.b, (unsigned char)(180.0f * fade));
    for (int s = 0; s < segs; ++s) {
        const float a0 = 2.0f * PI * fill * s / segs, a1 = 2.0f * PI * fill * (s + 1) / segs;
        const Vector3 p0 = onRing(a0, rimIn), p1 = onRing(a0, rimOut), p2 = onRing(a1, rimOut), p3 = onRing(a1, rimIn);
        rlVertex3f(p0.x, p0.y, p0.z); rlVertex3f(p1.x, p1.y, p1.z); rlVertex3f(p2.x, p2.y, p2.z);
        rlVertex3f(p0.x, p0.y, p0.z); rlVertex3f(p2.x, p2.y, p2.z); rlVertex3f(p3.x, p3.y, p3.z);
    }
    rlEnd();
    // The glyphs: 8 round the ring, the spell's tokens in turn, each lit as the fill passes it, upright along the radius.
    const Texture2D atlas = SpellIcons_Texture();
    if (atlas.id != 0) {
        constexpr int kGlyphs = 8;
        const float half = 0.02f * swell, rad = 0.085f * swell;
        rlSetTexture(atlas.id);
        rlBegin(RL_QUADS);
        for (int i = 0; i < kGlyphs; ++i) {
            const float a = flash ? fade : SpellFx_GlyphAlpha(i, kGlyphs, fill) * fade;
            if (a <= 0.0f) continue;
            const std::string& key = windGlyphs.empty() ? std::string("fallback") : windGlyphs[i % windGlyphs.size()];
            float uv0[2], uv1[2];
            SpellIcons_UV(key, uv0, uv1);
            const float ang = 2.0f * PI * (i + 0.5f) / kGlyphs + windSpin;
            const Vector3 at = onRing(ang, rad);
            const Vector3 up = Vector3Scale(Vector3Normalize(Vector3Subtract(at, c)), half); // the glyph's top points out
            const Vector3 side = Vector3Scale(Vector3Normalize(Vector3CrossProduct(f, up)), half);
            rlColor4ub(tint.r, tint.g, tint.b, (unsigned char)(230.0f * a));
            const Vector3 q0 = Vector3Subtract(Vector3Add(at, up), side), q1 = Vector3Subtract(Vector3Subtract(at, up), side);
            const Vector3 q2 = Vector3Add(Vector3Subtract(at, up), side), q3 = Vector3Add(Vector3Add(at, up), side);
            rlTexCoord2f(uv0[0], uv0[1]); rlVertex3f(q0.x, q0.y, q0.z);
            rlTexCoord2f(uv0[0], uv1[1]); rlVertex3f(q1.x, q1.y, q1.z);
            rlTexCoord2f(uv1[0], uv1[1]); rlVertex3f(q2.x, q2.y, q2.z);
            rlTexCoord2f(uv1[0], uv0[1]); rlVertex3f(q3.x, q3.y, q3.z);
            ++glyphsDrawn;
        }
        rlEnd();
        rlSetTexture(0);
    }
    rlDrawRenderBatchActive();
    EndBlendMode();
    rlEnableBackfaceCulling();
    rlEnableDepthMask();
    rlEnableDepthTest();
}

int SpellFx_AimDots(const DVec3* pts, int n, float spacingM, DVec3* out, int maxOut) {
    if (!pts || !out || n < 2 || spacingM <= 0.0f || maxOut <= 0) return 0;
    int count = 0;
    double next = 0.0;   // path distance of the next dot
    double walked = 0.0; // path length up to the start of the current segment
    for (int i = 1; i < n && count < maxOut; ++i) {
        const double dx = pts[i].x - pts[i - 1].x, dy = pts[i].y - pts[i - 1].y, dz = pts[i].z - pts[i - 1].z;
        const double len = std::sqrt(dx * dx + dy * dy + dz * dz);
        if (len <= 0.0) continue;
        while (count < maxOut && next <= walked + len + 1e-9) {
            const double t = std::clamp((next - walked) / len, 0.0, 1.0);
            out[count++] = DVec3(pts[i - 1].x + dx * t, pts[i - 1].y + dy * t, pts[i - 1].z + dz * t);
            next += spacingM;
        }
        walked += len;
    }
    return count;
}

// (#2918) The aim preview: a dotted arc along the first bolt of the held focus's selected spell, from the eye to where it lands (a
// bigger dot there). Off unless Settings > Gameplay > Spell aim preview. Additive quads facing the camera, hidden behind terrain.
static void DrawAimPreview(Scene& world) {
    // Dot half-sizes as angles (radians): a dot's size grows with its distance, so near and far dots look alike (a fixed 0.06 m
    // dot 2 m out was a large square, 30 m out a hairline; capture 2026-12-04). GUESS values, tuned on 960x540 captures.
    constexpr float kSpacingM = 1.5f, kDotHalfRad = 0.003f, kHitHalfRad = 0.008f;
    constexpr float kNearM = 3.0f; // dots nearer the camera are skipped: they sit on the crosshair
    constexpr Color kTint = { 200, 170, 255, 170 };                           // the wind-up's violet
    if (!settings.aimPreview) return;
    Player& pl = LocalSession().player;
    if (!pl.nearest) return;
    const std::string program = SpellHost_ProgramOf(&world, kSpellLocalCaster, MagicSight_CastSlot());
    if (program.empty()) return;
    SpellCtx ctx;
    if (!SpellWorld_AimCtx(world, kSpellLocalCaster, ctx)) return;
    DVec3 pts[128];
    bool hit = false;
    const int n = SpellCarriers_PreviewArc(program, ctx, pts, 128, &hit);
    if (n < 2) return;
    DVec3 dots[64];
    const int nd = SpellFx_AimDots(pts, n, kSpacingM, dots, 64);
    if (nd <= 0) return;
    const Camera3D& cam = world.camera;
    const Vector3 f = Vector3Normalize(Vector3Subtract(cam.target, cam.position));
    const Vector3 r = Vector3Normalize(Vector3CrossProduct(f, cam.up));
    const Vector3 u = Vector3CrossProduct(r, f);
    rlDrawRenderBatchActive();
    rlDisableDepthMask(); // the depth test stays on: terrain in front hides the arc
    rlDisableBackfaceCulling();
    BeginBlendMode(BLEND_ADDITIVE);
    rlSetTexture(0);
    rlBegin(RL_QUADS);
    rlColor4ub(kTint.r, kTint.g, kTint.b, kTint.a);
    for (int i = 0; i < nd; ++i) {
        // Through double: exact 60 km out, the corners as small float offsets on the centre (as DrawMarks).
        const Vector3 at = (pl.nearest->toWorldD(dots[i]) - world.renderOrigin).toFloat();
        const float dist = Vector3Distance(at, cam.position);
        if (dist < kNearM) continue;
        const float h = dist * ((hit && i == nd - 1) ? kHitHalfRad : kDotHalfRad);
        const Vector3 a = Vector3Scale(r, h), b = Vector3Scale(u, h);
        rlVertex3f(at.x - a.x - b.x, at.y - a.y - b.y, at.z - a.z - b.z);
        rlVertex3f(at.x + a.x - b.x, at.y + a.y - b.y, at.z + a.z - b.z);
        rlVertex3f(at.x + a.x + b.x, at.y + a.y + b.y, at.z + a.z + b.z);
        rlVertex3f(at.x - a.x + b.x, at.y - a.y + b.y, at.z - a.z + b.z);
    }
    rlEnd();
    rlDrawRenderBatchActive();
    EndBlendMode();
    rlEnableBackfaceCulling();
    rlEnableDepthMask();
}

// Called once from onDraw3DLate (main.cpp): after the glass, before the particles over the marks.
void SpellFx_Draw3D(Scene& world) {
    DrawMarks(world);
    DrawRings(world);
    DrawWindUp(world);
    DrawAimPreview(world);
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
TEST(SpellFx, AimDotsSpaceThePathEvenly) {
    DVec3 out[10];
    const DVec3 line[] = { DVec3(0, 0, 0), DVec3(10, 0, 0) };
    ASSERT_EQ(SpellFx_AimDots(line, 2, 2.5f, out, 10), 5);
    for (int i = 0; i < 5; ++i) { EXPECT_NEAR(out[i].x, 2.5 * i, 1e-9); EXPECT_NEAR(out[i].y, 0.0, 1e-9); }
    const DVec3 bent[] = { DVec3(0, 0, 0), DVec3(3, 0, 0), DVec3(3, 4, 0) };
    ASSERT_EQ(SpellFx_AimDots(bent, 3, 2.0f, out, 10), 4);
    EXPECT_NEAR(out[1].x, 2.0, 1e-9); EXPECT_NEAR(out[1].y, 0.0, 1e-9);
    EXPECT_NEAR(out[2].x, 3.0, 1e-9); EXPECT_NEAR(out[2].y, 1.0, 1e-9);
    EXPECT_NEAR(out[3].x, 3.0, 1e-9); EXPECT_NEAR(out[3].y, 3.0, 1e-9);
    EXPECT_EQ(SpellFx_AimDots(line, 1, 2.5f, out, 10), 0);
    EXPECT_EQ(SpellFx_AimDots(line, 2, 0.0f, out, 10), 0);
    EXPECT_EQ(SpellFx_AimDots(line, 2, 2.5f, out, 2), 2);
}
TEST(SpellFx, LoadsTheBurstTableAndRejectsBadLines) {
    std::string err;
    ASSERT_TRUE(SpellFx_LoadText("# c\nburst bu | fire | colour ffb040 | count 24 | size 0.25\nburst bu | smoke | count 8\nburst ch | spark\n", err)) << err;
    EXPECT_EQ(SpellFx_BurstCount("bu"), 2);
    EXPECT_EQ(SpellFx_BurstCount("ch"), 1);
    EXPECT_EQ(SpellFx_BurstCount("zz"), 0);
    EXPECT_FALSE(SpellFx_LoadText("burst bu | lava\n", err));
    EXPECT_FALSE(SpellFx_LoadText("burst BUR | fire\n", err));
    EXPECT_FALSE(SpellFx_LoadText("burst bu | fire | glow 3\n", err));
    EXPECT_EQ(SpellFx_BurstCount("bu"), 2) << "a failed load keeps the table";
    // (#2770) sprite: a cell of Art's atlas by name; none is the round sprite
    ASSERT_TRUE(SpellFx_LoadText("burst bu | fire | sprite rune\nburst bu | smoke\nburst ch | spark | sprite spark\n", err)) << err;
    EXPECT_EQ(SpellFx_BurstSprite("bu", 0), kSpriteRune);
    EXPECT_EQ(SpellFx_BurstSprite("bu", 1), -1);
    EXPECT_EQ(SpellFx_BurstSprite("ch", 0), kSpriteSpark);
    EXPECT_FALSE(SpellFx_LoadText("burst bu | fire | sprite star\n", err));
    EXPECT_TRUE(SpellFx_Load()) << "resources/data/spellfx.txt (tests run from the repo root)";
    for (const char* c : { "bu", "ch", "he", "li" }) EXPECT_GT(SpellFx_BurstCount(c), 0) << c;
}
TEST(SpellFx, LoadsMarksAndListsEveryCode) {
    std::string err;
    ASSERT_TRUE(SpellFx_LoadText("burst bu | fire\nmark bu | colour 201810 | radius 1.2 | life 30 | glow 0\nmark fr | colour cfe8ff | alpha 0.6\n", err)) << err;
    EXPECT_TRUE(SpellFx_HasMark("bu"));
    EXPECT_TRUE(SpellFx_HasMark("fr"));
    EXPECT_EQ(SpellFx_BurstCount("fr"), 0) << "a mark alone is a row";
    EXPECT_EQ(SpellFx_Codes(), (std::vector<std::string>{ "bu", "fr" }));
    EXPECT_FALSE(SpellFx_LoadText("mark bu | radius 1\nmark bu | radius 2\n", err)) << "one mark per code";
    EXPECT_FALSE(SpellFx_LoadText("mark bu | size 1\n", err));
    EXPECT_FALSE(SpellFx_LoadText("mark bu | life -1\n", err));
    EXPECT_FALSE(SpellFx_LoadText("decal bu | radius 1\n", err));
    EXPECT_TRUE(SpellFx_HasMark("fr")) << "a failed load keeps the table";
    EXPECT_TRUE(SpellFx_Load());
    for (const char* c : { "bu", "ch" }) EXPECT_TRUE(SpellFx_HasMark(c)) << c;
}
TEST(SpellFx, TrailsByRowElseTheDefault) { // (#2770)
    std::string err;
    ASSERT_TRUE(SpellFx_LoadText("trail default | life 0.1 | width 0.2 | alpha 0.4\ntrail spell_bolt_fire | life 9 | width 0.3\n", err)) << err;
    const SpellTrail* d = SpellFx_TrailFor("spell_bolt");
    ASSERT_NE(d, nullptr);
    EXPECT_FLOAT_EQ(d->width, 0.2f);
    const SpellTrail* f = SpellFx_TrailFor("spell_bolt_fire");
    ASSERT_NE(f, nullptr);
    EXPECT_FLOAT_EQ(f->width, 0.3f);
    EXPECT_FLOAT_EQ(f->life, kSpellTrailMaxLife) << "a trail cannot outlast the history a shot keeps";
    EXPECT_FLOAT_EQ(f->alpha, SpellTrail{}.alpha) << "unset fields keep their defaults";
    EXPECT_FALSE(SpellFx_LoadText("trail default | glow 1\n", err));
    EXPECT_FALSE(SpellFx_LoadText("trail a b | life 1\n", err));
    EXPECT_FALSE(SpellFx_LoadText("trail x\ntrail x\n", err));
    ASSERT_TRUE(SpellFx_LoadText("burst bu | fire\n", err)) << err;
    EXPECT_EQ(SpellFx_TrailFor("spell_bolt"), nullptr) << "no default row: no trail";
    EXPECT_TRUE(SpellFx_Load());
    for (const char* id : { "spell_bolt", "spell_bolt_fire", "spell_bolt_rot" }) EXPECT_NE(SpellFx_TrailFor(id), nullptr) << id;
}
TEST(SpellFx, LightsLastTheirTimeAndFade) {
    SpellFx_Clear();
    const Planetoid* none = nullptr; // (no body: kept and aged, never drawn)
    SpellFx_Light(none, { 0, 0, 0 }, 80, 20, 0xFFAA33); // 8 m for 2 s
    SpellFx_Light(none, { 0, 0, 0 }, 0, 20, 0xFFFFFF);  // no radius: none
    EXPECT_EQ(SpellFx_LightCount(), 1);
    SpellFx_Update(1.9f);
    EXPECT_EQ(SpellFx_LightCount(), 1);
    SpellFx_Update(0.2f);
    EXPECT_EQ(SpellFx_LightCount(), 0);
    for (int i = 0; i < 60; ++i) SpellFx_Light(none, { 0, 0, 0 }, 10, 10, 0xFFFFFF);
    EXPECT_EQ(SpellFx_LightCount(), 48) << "capped, the oldest dropped";
    SpellFx_Clear();
}
TEST(SpellFx, BurstRingsGrowFadeAndEnd) { // (#2808)
    EXPECT_FLOAT_EQ(SpellFx_RingRadius(0.0f, 4.0f), 0.0f);
    EXPECT_NEAR(SpellFx_RingRadius(0.15f, 4.0f), 2.0f, 1e-4f) << "half way at half the growing time";
    EXPECT_FLOAT_EQ(SpellFx_RingRadius(kSpellRingGrowS, 4.0f), 4.0f);
    EXPECT_FLOAT_EQ(SpellFx_RingRadius(1.0f, 4.0f), 4.0f) << "never past the burst's radius";
    EXPECT_FLOAT_EQ(SpellFx_RingAlpha(0.1f), 1.0f);
    EXPECT_NEAR(SpellFx_RingAlpha((kSpellRingGrowS + kSpellRingLifeS) * 0.5f), 0.5f, 1e-4f);
    EXPECT_FLOAT_EQ(SpellFx_RingAlpha(kSpellRingLifeS), 0.0f);

    SpellFx_Clear();
    const Planetoid* none = nullptr; // (no body: kept and aged, never drawn)
    const int made = SpellFx_RingsMade();
    SpellFx_Ring(none, { 0, 0, 0 }, 40, 0x9AD8FF);
    SpellFx_Ring(none, { 0, 0, 0 }, 0, 0xFFFFFF); // no radius: none
    EXPECT_EQ(SpellFx_RingCount(), 1);
    EXPECT_EQ(SpellFx_RingsMade() - made, 1);
    SpellFx_Update(kSpellRingLifeS - 0.05f);
    EXPECT_EQ(SpellFx_RingCount(), 1);
    SpellFx_Update(0.1f);
    EXPECT_EQ(SpellFx_RingCount(), 0) << "gone at the end of its life";
    for (int i = 0; i < 80; ++i) SpellFx_Ring(none, { 0, 0, 0 }, 40, 0xFFFFFF);
    EXPECT_EQ(SpellFx_RingCount(), 64) << "capped, the oldest dropped";
    SpellFx_Clear();
    EXPECT_EQ(SpellFx_RingCount(), 0);
}
TEST(SpellFx, WindUpGlyphsLightInTurnAndTheFlashEnds) { // (#2770)
    EXPECT_FLOAT_EQ(SpellFx_GlyphAlpha(0, 8, 0.0f), 0.0f);
    EXPECT_NEAR(SpellFx_GlyphAlpha(0, 8, 1.0f / 16.0f), 0.5f, 1e-5f) << "the first glyph half lit half way through its eighth";
    EXPECT_FLOAT_EQ(SpellFx_GlyphAlpha(0, 8, 0.125f), 1.0f);
    EXPECT_FLOAT_EQ(SpellFx_GlyphAlpha(1, 8, 0.125f), 0.0f) << "the next one starts where the first is full";
    EXPECT_NEAR(SpellFx_GlyphAlpha(7, 8, 0.99f), 0.92f, 1e-4f);
    EXPECT_FLOAT_EQ(SpellFx_GlyphAlpha(7, 8, 1.0f), 1.0f) << "all lit when the wind-up is full";
    EXPECT_FLOAT_EQ(SpellFx_GlyphAlpha(0, 0, 1.0f), 0.0f);

    SpellFx_Clear();
    const int made = SpellFx_FlashesMade();
    SpellFx_CastFlash();
    EXPECT_EQ(SpellFx_FlashesMade() - made, 1);
    EXPECT_TRUE(SpellFx_Flashing());
    SpellFx_Update(kSpellFlashS - 0.05f);
    EXPECT_TRUE(SpellFx_Flashing());
    SpellFx_Update(0.1f);
    EXPECT_FALSE(SpellFx_Flashing()) << "over after kSpellFlashS";
    SpellFx_CastFlash();
    SpellFx_Clear();
    EXPECT_FALSE(SpellFx_Flashing()) << "a world change ends it";
}
#endif
