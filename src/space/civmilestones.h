#pragma once

// (#3782) Evaluates the civ milestone lines the world state can decide (room-role, settlers-housed).
// Host only, called from ResearchGate_Update's throttle.

// Run the civ milestone evaluation (throttled to 0.5 s intervals).
void CivMilestones_Update(double nowSeconds);
void CivMilestones_Reset(); // clears the throttle state (tests, a new world)
