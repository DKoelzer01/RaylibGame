#pragma once
#include "netproto.h"
#include <memory>
#include <vector>

class Object;
class Planetoid;
class Scene;

// (#1279 part 4) The rock tug machine (PartType::RockTug). It tethers the nearest Belt asteroid within
// BeltCapture::kRange of the tug at BeltCapture::kMaxRelSpeed or less (velocity match, captured), and
// kTetherSeconds later anchors it on a circular orbit (CaptureAnchor). A tethered rock with no tug in range
// (it drifted off, or the tug was removed) is released to its analytic orbit; an anchored one stays.
// A Belt asteroid: any orbiting asteroid body (a promoted ring rock too: a captured one is not demoted),
// not a vehicle or station, and not the body the tug stands on.
// Main thread (it moves world bodies, which the factory's sim thread cannot). Only the authority (offline
// or host) runs the tugs; a joined client mirrors the host's held rocks (MsgRockTugState).
namespace RockTug {
constexpr double kTetherSeconds = 10.0; // GUESS: tethered this long before the tug anchors it
using Objects = std::vector<std::unique_ptr<Object>>; // Scene::objects
struct Tug { const Planetoid* base; DVec3 pos; };      // a placed tug: the body it stands on, its world position
void StepTugs(Objects& objects, const std::vector<Tug>& tugs); // release, then every tug acts once
void Step(Objects& objects);            // StepTugs for the tugs on the bodies' plots
void Update(Scene& world);              // once a frame: authority, Step every half second of world time; client, the mirror

MsgRockTugState State(const Objects& objects); // the held rocks, now (those with a NetId)
void SetMirror(const MsgRockTugState& m);      // client: the host's held rocks, applied by the next Update
// Client: the held rocks take the message's state, every other held rock is released. `promote` builds the body of a
// rock not in `objects` (a ring rock still an instance here), or returns null.
using Promote = Planetoid* (*)(Scene* world, uint64_t netId);
void Apply(Objects& objects, const MsgRockTugState& m, Scene* world, Promote promote);
}
