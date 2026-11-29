# Write a unit test: the ship turns toward a target dead behind

`src/space/ship.cpp` has `Quaternion TurnBetween(Vector3 from, Vector3 to, Vector3 axis)`: the rotation taking unit
`from` to unit `to`; when they are opposite it is a half turn about `axis` (raymath's `QuaternionFromVector3ToVector3`
returns an all-zero quaternion for opposite vectors, which broke the autopilot).

**Write the GoogleTest `TEST(Ship, TurnsTowardATargetDeadBehind)`** at the end of `src/space/ship.cpp`, inside a new
`#ifdef RAYLIBGAME_UNIT_TESTS` block that includes `<gtest/gtest.h>`. With forward (0,0,1), back (0,0,-1) and up (0,1,0):
`TurnBetween(forward, back, up)` has unit length, rotates forward onto back, and leaves up pointing up (it turns about
up); and an ordinary turn (forward to (1,0,0)) still rotates forward onto (1,0,0). Use `Vector3RotateByQuaternion` and
tolerances (`EXPECT_NEAR`). Don't change any code outside the test.
