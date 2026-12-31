#pragma once
#include <cstdint>
#include <raylib.h>

class Scene;

// (#5000) GPU particle FX as splats, first slice: sparks only. Off unless RAYLIBGAME_SPLAT_FX=1; needs GL 4.3. Sparks then
// skip the CPU pool: a ring of kSplatFxCapacity in one SSBO, moved by resources/compute/splat_fx.comp and drawn as small
// additive camera-facing splats (splat_fx.vs, splat.fs) into the HDR target, depth-tested, no depth write. Cosmetic and
// client-only: not in shadows or collision (they die under their burst's height, as the CPU sparks do).

constexpr int kSplatFxCapacity = 4096; // the newest wins when full; small for the budget tier
constexpr int kSplatFxBodies = 8;      // bodies with live sparks at once (uBody[] in splat_fx.vs); more go to the CPU pool

struct SplatSpark { // std430, 48 bytes (splat_fx.comp and splat_fx.vs)
    float px = 0, py = 0, pz = 0, age = 0;  // body-local position; s
    float vx = 0, vy = 0, vz = 0, life = 0; // body-local velocity; s
    float size = 0, groundR = 0;            // m; dies below this distance from the body centre
    uint32_t color = 0, body = 0;           // r,g,b,a (r in the low byte); slot from SplatFx_BodySlot
};

bool SplatFx_Enabled();
// The slot for `bodyId`'s sparks, or -1: flag off, GPU setup failed, or all slots taken. -1: use the CPU pool.
int SplatFx_BodySlot(uint64_t bodyId);
void SplatFx_Push(const SplatSpark& s); // queued until the next draw; s.body from SplatFx_BodySlot
void SplatFx_Update(float dt);          // main thread, each frame (no GL)
bool SplatFx_Init();                    // GL thread; false when off or unavailable (then every spark stays on the CPU)
// Inside BeginMode3D: uploads, updates and draws. gravity (fraction of the body's surface gravity) and drag (1/s).
void SplatFx_Draw(Scene& world, float gravity, float drag);
void SplatFx_Clear();
void SplatFx_Unload();
int SplatFx_Pending();  // tests: sparks queued, not yet uploaded
bool SplatFx_Active();  // tests: any spark may still be alive
int SplatFx_LastDrawn(); // tests: instances drawn by the last Draw (0: nothing alive)
