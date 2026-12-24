#pragma once
// Per-stage delta-v (#1012 slice 1): the rocket equation, pure. A stage burns its own fuel with its
// own engines; the stack arithmetic assumes the stages above a stage have dropped away when it burns
// (KSP's per-stage readout). No game state here: numbers in, m/s out.
#include <vector>

inline constexpr double kDeltaVG0 = 9.80665; // m/s^2, the same kG0 rocket.cpp burns fuel with

// One stage's inputs: its own dry mass (kg), the fuel it burns (kg), its thrust-weighted engine Isp
// (s; 0 when the stage has no engine).
struct StageSpec { float dryMass = 0, fuel = 0, isp = 0; };

// Delta-v of one stage carrying exactly dryMassKg + fuelKg: isp * g0 * ln((dry + fuel) / dry).
// 0 when dry <= 0, fuel <= 0 or isp <= 0.
float StageDeltaV(float dryMassKg, float fuelKg, float ispS);

// Per-stage delta-v of a stack, bottom stage first: stage i burns while stages i..last are attached,
// so dv[i] = isp * g0 * ln(M_i / (M_i - fuel_i)) with M_i the summed (dry + fuel) of stages i..last.
// A stage without isp gives 0. Empty in, empty out.
std::vector<float> StageDeltaVs(const std::vector<StageSpec>& bottomUp);

// One part of a plot's stack. stackPos is the part's cell along the stack axis (origin.y).
// engine marks a stage boundary: every engine part starts a new stage.
struct StagePart { float stackPos = 0, dryMass = 0, tankFuel = 0, isp = 0, thrust = 0; bool engine = false; };

// Group parts into stages: sorted by stackPos, each engine part starts a new stage and belongs to it;
// parts below the first engine join the first stage; no engine -> one stage. Each StageSpec sums the
// stage's dryMass and tankFuel (capacities) and carries the thrust-weighted isp
// (sum(isp * thrust) / sum(thrust); 0 without engines). SplitStages reports capacities; the caller
// scales the fuels to the loaded fuel.
std::vector<StageSpec> SplitStages(const std::vector<StagePart>& parts);
