#pragma once

class Scene;

// (#1279 part 4) The rock tug machine (PartType::RockTug). It tethers the nearest Belt asteroid within
// BeltCapture::kRange of the tug at BeltCapture::kMaxRelSpeed or less (velocity match, captured), and
// kTetherSeconds later anchors it on a circular orbit (CaptureAnchor). Main thread: it moves world bodies,
// which the factory's sim thread cannot. A Belt asteroid: an orbiting asteroid body, not a ring rock,
// vehicle or station, and not the body the tug stands on.
namespace RockTug {
constexpr double kTetherSeconds = 10.0; // GUESS: tethered this long before the tug anchors it
void Step(Scene& world);                // every tug acts once
void Update(Scene& world);              // once a frame: Step every half second of world time
}
