#include "ship.h"
#include "playerinput.h"
#include "world.h"

#include <rlgl.h>
#include <algorithm>
#include <cmath>

Ship ship;

// (#1856 M22) The rotation taking unit `from` to unit `to`. raymath's is all zeros for opposite vectors (a target dead
// behind): the autopilot never turned and the orientation decayed. Then it is a half turn about `axis` (the ship's up).
Quaternion TurnBetween(Vector3 from, Vector3 to, Vector3 axis) {
    if (Vector3DotProduct(from, to) < -0.9999f) return QuaternionFromAxisAngle(axis, PI);
    return QuaternionFromVector3ToVector3(from, to);
}

Vector3 Ship::renderPos(const Scene& world) const { return (position - world.renderOrigin).toFloat(); }

void Ship::parkNear(Scene& world, Vector3 point, Vector3 surfaceUp) {
    // Drop onto the terrain below `point` so the hull rests on the surface.
    Vector3 rest = Vector3Add(point, Vector3Scale(surfaceUp, hullRadius));
    TerrainHit hit;
    if (RaycastTerrain(world, Ray{ Vector3Add(point, Vector3Scale(surfaceUp, 30.0f)), Vector3Negate(surfaceUp) }, 60.0f, hit))
        rest = Vector3Add(hit.point, Vector3Scale(hit.normal, hullRadius));
    position = world.renderOrigin + rest;
    orientation = QuaternionFromVector3ToVector3({ 0, 1, 0 }, surfaceUp);
    Planetoid* body = NearestPlanetoid(world, rest);
    velocity = body ? body->surfaceVelocity(rest) : Vector3{ 0, 0, 0 }; // at rest on the (maybe spinning) surface
    spawned = true;
}

bool Ship::playerInRange(const Scene& world, Vector3 playerRender, float range) const {
    return spawned && Vector3Distance(playerRender, renderPos(world)) < range;
}

void Ship::update(Scene& world, const PlayerInput& in, float dt) {
    thrusting = in.down(Act::Forward); // (draw: the engine glow)
    engineLevel = 0.0f; // (#5257) set below when it thrusts; parked and returning early: off
    if (!spawned) return;
    PROFILE_FUNCTION();
    dt = std::min(dt, 0.1f);

    // Parked on a body: ride its spin (position and orientation), skip flight physics.
    if (anchorBody) {
        if ((position - anchorEndPos).length() > 1e-6 || Planetoid::find(anchorId) != anchorBody) {
            anchorBody = nullptr; // moved by something else (parkNear, a load) or the body is gone
        } else if (!piloted || energy <= 0.0f || // no energy, no takeoff: stay anchored
                   !(autopilot || (in.down(Act::Forward) || in.down(Act::Back) || in.down(Act::Left) || in.down(Act::Right) || in.down(Act::Jump) || in.down(Act::Down)))) {
            position = anchorBody->toWorldD(anchorLocal);
            const Quaternion now = anchorBody->rotationQuat();
            orientation = QuaternionNormalize(QuaternionMultiply(QuaternionMultiply(now, QuaternionInvert(anchorRotPrev)), orientation));
            anchorRotPrev = now;
            anchorEndPos = position;
            velocity = anchorBody->surfaceVelocity(renderPos(world)); // world-space motion (handed to a disembarking player)
            return;
        } else {
            // Taking off from a spinning body: start with the surface's own motion.
            velocity = anchorBody->surfaceVelocity(renderPos(world));
            anchorBody = nullptr;
        }
    }
    Vector3 accel = { 0, 0, 0 };
    bool braking = false;

    if (piloted && in.enabled) {
        const Vector2 m = in.look;
        Quaternion q = orientation;
        q = QuaternionMultiply(q, QuaternionFromAxisAngle({ 0, 1, 0 }, -m.x * mouseSensitivity));
        q = QuaternionMultiply(q, QuaternionFromAxisAngle({ 1, 0, 0 }, m.y * mouseSensitivity));
        float roll = 0.0f;
        if (in.down(Act::RollLeft)) roll -= turnRate * dt;
        if (in.down(Act::RollRight)) roll += turnRate * dt;
        q = QuaternionMultiply(q, QuaternionFromAxisAngle({ 0, 0, 1 }, roll));
        orientation = QuaternionNormalize(q);

        Vector3 dir = { 0, 0, 0 };
        if (in.down(Act::Forward)) dir = Vector3Add(dir, forward());
        if (in.down(Act::Back)) dir = Vector3Subtract(dir, forward());
        if (in.down(Act::Right)) dir = Vector3Subtract(dir, right());
        if (in.down(Act::Left)) dir = Vector3Add(dir, right());
        if (in.down(Act::Jump)) dir = Vector3Add(dir, up());
        if (in.down(Act::Down)) dir = Vector3Subtract(dir, up());
        braking = in.down(Act::Brake);
        if (Vector3Length(dir) > 0.0f && energy > 0.0f) {
            const float boost = in.down(Act::Sprint) ? boostMultiplier : 1.0f;
            accel = Vector3Scale(Vector3Normalize(dir), thrust * boost);
            energy = std::max(0.0f, energy - energyPerThrustSec * boost * dt * 0.5f);
        }
    }
    if (autopilot && piloted) {
        // Test/assist: turn toward the target and fly there, braking on approach.
        const Vector3 to = Vector3Subtract((autopilotTarget - world.renderOrigin).toFloat(), renderPos(world));
        const float dist = Vector3Length(to);
        Vector3 want = Vector3Scale(to, 1.0f / std::max(dist, 1e-3f));
        // Terrain in the way (the straight line can run through the body it is parked on): climb away
        // from that body's centre until the line is clear (it used to ram the ground, energy to 0).
        TerrainHit block;
        if (RaycastTerrain(world, Ray{ renderPos(world), want }, std::min(dist, 300.0f), block) && block.planetoid) {
            const Vector3 away = Vector3Normalize(Vector3Subtract(renderPos(world), block.planetoid->position));
            want = Vector3Normalize(Vector3Add(Vector3Scale(away, 1.0f), Vector3Scale(want, 0.35f)));
        }
        orientation = QuaternionNormalize(QuaternionSlerp(orientation, QuaternionMultiply(TurnBetween(forward(), want, up()), orientation), std::min(1.0f, 2.0f * dt)));
        const float speed = Vector3Length(velocity);
        const float stopDist = speed * speed / (2.0f * thrust) + 25.0f;
        // Same energy rule as manual flight: no energy, no thrust.
        if (dist > stopDist && Vector3DotProduct(forward(), want) > 0.95f) {
            if (energy > 0.0f) {
                accel = Vector3Scale(forward(), thrust * boostMultiplier);
                energy = std::max(0.0f, energy - energyPerThrustSec * boostMultiplier * dt * 0.5f);
            }
        } else braking = true;
    }

    const float push = Vector3Length(accel);
    if (push > 0.0f) engineLevel = push > thrust * 1.5f ? 1.0f : 0.6f; // GUESS: cruise below boost

    Vector3 p = renderPos(world);

    // Gravity from every body. While piloted with energy, flight assist hovers against it (paying
    // energy as thrust would); otherwise the ship falls, lands and parks.
    const Vector3 g = GravityAt(world, p);
    const float gl = Vector3Length(g);
    hovering = piloted && energy > 0.0f && gl > 0.0f;
    if (hovering) energy = std::max(0.0f, energy - energyPerThrustSec * (gl / thrust) * dt * 0.5f);
    else velocity = Vector3Add(velocity, Vector3Scale(g, dt));

    velocity = Vector3Add(velocity, Vector3Scale(accel, dt));
    // Flight assist: gentle damping always, strong when braking or parked. Near a body's surface it
    // damps toward that surface's motion (so parking/landing on a spinning body settles onto it at
    // any frame rate); elsewhere toward rest.
    Vector3 refVel = { 0, 0, 0 };
    bool touching = false;
    if (Planetoid* body = NearestPlanetoid(world, p)) {
        float dist; Vector3 n;
        if (TerrainSurfaceDistance(*body, p, dist, n) && dist < hullRadius + 6.0f) {
            refVel = body->surfaceVelocity(p);
            touching = dist < 1.7f; // the hull samples collide below 1.2 m
        }
    }
    // Unpiloted: no damping off the ground (it falls or drifts freely, as in vacuum); strong once it
    // touches down, so it settles onto the surface and parks.
    const float damp = braking ? 2.5f : piloted ? dampingPerSec * (Vector3Length(accel) > 0 ? 0.2f : 1.0f) : touching ? 4.0f : 0.0f;
    velocity = Vector3Add(refVel, Vector3Scale(Vector3Subtract(velocity, refVel), std::max(0.0f, 1.0f - damp * dt)));

    // Move in substeps of at most ~1 m (less than the 1.2 m hull clearance) so a fast ship can't
    // tunnel through a small asteroid between frames; each substep pushes the hull samples out of
    // the density field.
    const int moveSteps = std::clamp((int)ceilf(Vector3Length(velocity) * dt / 1.0f), 1, 256);
    const float h = dt / (float)moveSteps;
    for (int step = 0; step < moveSteps; ++step) {
        p = Vector3Add(p, Vector3Scale(velocity, h));
        Planetoid* body = NearestPlanetoid(world, p);
        if (!body) continue;
        const Vector3 samples[3] = { p, Vector3Add(p, Vector3Scale(forward(), 2.2f)), Vector3Subtract(p, Vector3Scale(forward(), 2.2f)) };
        for (int iter = 0; iter < 3; ++iter) {
            for (const Vector3& s0 : samples) {
                const Vector3 s = Vector3Add(s0, Vector3Subtract(p, samples[0]));
                float dist; Vector3 n;
                if (!TerrainSurfaceDistance(*body, s, dist, n) || dist >= 1.2f) continue;
                p = Vector3Add(p, Vector3Scale(n, std::min(1.2f - dist, 2.0f)));
                // Relative to the (moving) surface: a spinning planet's ground moves at up to 105 m/s,
                // which must not read as an impact or be scrubbed off by the scrape friction.
                const Vector3 sv = body->surfaceVelocity(s);
                Vector3 rel = Vector3Subtract(velocity, sv);
                const float vn = Vector3DotProduct(rel, n);
                if (vn < 0.0f) {
                    lastImpact = std::max(lastImpact, -vn);
                    rel = Vector3Subtract(rel, Vector3Scale(n, 1.2f * vn)); // small bounce
                    rel = Vector3Scale(rel, 0.7f);                           // scrape friction
                    velocity = Vector3Add(sv, rel);
                }
            }
        }
        // Tree trunks: vertical capsules; the hull is ~1.6 m wide around them.
        if (body->trees) {
            static thread_local std::vector<Trunk>* nearP = nullptr; if (!nearP) nearP = new std::vector<Trunk>(); auto& near = *nearP; // (#1133, #485: MinGW frees thread_local storage before running its destructor at thread exit: never destroyed)
            near.clear();
            const Vector3 lp = body->toLocal(p);
            body->trees->trunksNear(lp, 6.0f, near);
            for (const Trunk& t : near) {
                const Vector3 d = Vector3Subtract(lp, t.base);
                const float along = Vector3DotProduct(d, t.up);
                if (along < -2.0f || along > t.height + 1.0f) continue;
                const Vector3 side = Vector3Subtract(d, Vector3Scale(t.up, along));
                const float dist = Vector3Length(side), minDist = t.radius + 1.6f;
                if (dist >= minDist || dist < 1e-4f) continue;
                const Vector3 n = body->dirToWorld(Vector3Scale(side, 1.0f / dist));
                p = Vector3Add(p, Vector3Scale(n, minDist - dist));
                const Vector3 sv = body->surfaceVelocity(p);
                Vector3 rel = Vector3Subtract(velocity, sv);
                const float vn = Vector3DotProduct(rel, n);
                if (vn < 0.0f) {
                    lastImpact = std::max(lastImpact, -vn);
                    rel = Vector3Scale(Vector3Subtract(rel, Vector3Scale(n, 1.2f * vn)), 0.7f);
                    velocity = Vector3Add(sv, rel);
                }
            }
        }
    }
    position = world.renderOrigin + p;

    // Come to rest on the ground (parked, or landed with no thrust) -> anchor to that body so it
    // carries us with its spin; thrusting releases it.
    // "At rest" is measured relative to the surface, so it also works on a spinning body.
    if (Vector3Length(accel) == 0.0f) {
        if (Planetoid* body = NearestPlanetoid(world, p)) {
            float dist; Vector3 n;
            const Vector3 surfaceVel = body->surfaceVelocity(p);
            if (Vector3Distance(velocity, surfaceVel) < 0.5f && TerrainSurfaceDistance(*body, p, dist, n) && dist < hullRadius + 1.0f) {
                anchorBody = body;
                anchorId = body->id;
                anchorLocal = body->toLocalD(position);
                anchorRotPrev = body->rotationQuat();
                anchorEndPos = position;
                velocity = surfaceVel; // moving with the surface, as the anchored path reports it
            }
        }
    }
}

void Ship::applyChaseCamera(Scene& world) const {
    const Vector3 p = renderPos(world);
    world.camera.position = Vector3Add(Vector3Subtract(p, Vector3Scale(forward(), 14.0f)), Vector3Scale(up(), 4.5f));
    world.camera.target = Vector3Add(p, Vector3Scale(forward(), 8.0f));
    world.camera.up = up();
}

void Ship::draw(const Scene& world) const {
    if (!spawned) return;
    const Vector3 p = renderPos(world);
    const Matrix rot = QuaternionToMatrix(orientation);
    rlPushMatrix();
    rlTranslatef(p.x, p.y, p.z);
    rlMultMatrixf(MatrixToFloat(rot));
    // Simple kit-bashed hull (local +Z is forward, +Y up).
    DrawCube({ 0, 0, 0 }, 2.4f, 1.2f, 5.0f, { 150, 155, 165, 255 });
    DrawCubeWires({ 0, 0, 0 }, 2.4f, 1.2f, 5.0f, { 60, 60, 70, 255 });
    DrawCube({ 0, 0.75f, 1.0f }, 1.4f, 0.7f, 1.8f, { 90, 170, 230, 255 });       // canopy
    DrawCube({ 0, -0.1f, -0.6f }, 6.5f, 0.18f, 1.8f, { 110, 115, 125, 255 });    // wings
    DrawCubeWires({ 0, -0.1f, -0.6f }, 6.5f, 0.18f, 1.8f, { 50, 50, 60, 255 });
    const bool firing = piloted && (thrusting || autopilot);
    const Color glow = firing ? Color{ 255, 170, 60, 255 } : Color{ 120, 80, 50, 255 };
    DrawCube({ -0.8f, 0, -2.7f }, 0.7f, 0.7f, 0.5f, glow);                      // engines
    DrawCube({ 0.8f, 0, -2.7f }, 0.7f, 0.7f, 0.5f, glow);
    DrawCube({ -0.9f, -0.9f, 1.4f }, 0.15f, 0.8f, 0.15f, DARKGRAY);              // landing legs
    DrawCube({ 0.9f, -0.9f, 1.4f }, 0.15f, 0.8f, 0.15f, DARKGRAY);
    DrawCube({ 0, -0.9f, -1.8f }, 0.15f, 0.8f, 0.15f, DARKGRAY);
    rlPopMatrix();
    // Life-support field hint when the player is outside.
    if (!piloted) DrawSphereWires(p, lifeSupportRadius, 6, 12, Fade(SKYBLUE, 0.15f));
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
// (#1856 M22) A target dead behind: a real half turn (unit length), not raymath's all-zero quaternion.
TEST(Ship, TurnsTowardATargetDeadBehind) {
    const Vector3 fwd{ 0, 0, 1 }, back{ 0, 0, -1 }, up{ 0, 1, 0 };
    const Quaternion q = TurnBetween(fwd, back, up);
    EXPECT_NEAR(sqrtf(q.x * q.x + q.y * q.y + q.z * q.z + q.w * q.w), 1.0f, 1e-5f);
    const Vector3 r = Vector3RotateByQuaternion(fwd, q);
    EXPECT_NEAR(r.z, -1.0f, 1e-4f);
    const Vector3 u = Vector3RotateByQuaternion(up, q);
    EXPECT_NEAR(u.y, 1.0f, 1e-4f); // about the up axis: up stays up
    const Vector3 side = Vector3RotateByQuaternion(fwd, TurnBetween(fwd, { 1, 0, 0 }, up)); // an ordinary turn as before
    EXPECT_NEAR(side.x, 1.0f, 1e-4f);
}
#endif
