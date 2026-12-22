#ifndef MACHINESOUNDS_H
#define MACHINESOUNDS_H

// Machine sounds (#1243, audio plan #1003 step 7): a hum per machine type and tier (fire, steam, LV, MV, HV, EV) while it
// works, quieter while an electric machine idles; state cues as one-shots (stalled: a falling tone then a click every few
// seconds; a batch done: a soft chime); and the factory bed: the nearest kIndividual machines play on their own, the rest
// of the working ones within range merge into one bed whose loudness grows with their count only slowly, so a big
// factory stays tame (user decision, with the Machines slider). Everything on the Machines bus. Audio v2 only.
// (#5253) The lines (conveyors, pipes, powered cables) are merged to one source per plot and kind, at its nearest point,
// and only the nearest kMachineLineVoices of those sound.

#include "plots.h"

#include <string>
#include <vector>

class Scene;

constexpr int kMachineIndividual = 8;    // machines heard one by one (the nearest)

constexpr int kMachineLineVoices = 4;    // (#5253) line loops heard at once (the nearest)

enum class MachineLine : uint8_t { Belt, Pipe, Cable, Count };
const char* MachineSound_LineLoop(MachineLine line);
// The line a part belongs to (Conveyor, Cable, Pipe, Outlet), or Count. Thin belts are runs, not parts.
MachineLine MachineSound_LineOf(PartType t);
// Whether a plot's lines of that kind sound: a belt run carries moving items (conveyor parts also run while any machine
// on the plot works), water was pumped, or an electric machine works there.
bool MachineSound_LineActive(MachineLine line, bool beltMoving, bool anyWorking, bool waterFlowing, bool electricWorking);
// Whether a hum is an electric one (LV to EV): its machine powers the cable buzz.
bool MachineSound_IsElectric(const char* hum);
// A multiblock controller hums as the machine its structure runs (multiblocks.txt "machine"); nullptr for none (a tank).
const char* MachineSound_MultiblockHum(const std::string& machine);
// The single-block machine of that name, or PartType::Count.
PartType MachineSound_MultiblockType(const std::string& machine);

// The hum a machine type makes ("hum_lv", ...), or nullptr (chests, parts that make no sound of their own).
const char* MachineSound_Hum(PartType t);
// (#1269) Mechanical power: shafts, cogs, gearboxes and cranks (a plot's sound as one clatter at their middle), and the
// loops' pitch from the network's speed (made at 64 RPM; 0.5x..2x).
bool MachineSound_IsTransmission(PartType t);
float MachineSound_RpmPitch(float rpm);
// (#1356) A machine's hum follows its work rate (0..1, Factory::WorkRate): pitch 0.85..1.0 and the working
// volume 0.4..0.8 fall with it; full speed plays as before (volume 0.8, pitch as made).
float MachineSound_RatePitch(float rate);
float MachineSound_WorkVolume(float rate);
// Whether it hums softly when idle (powered electric machines do; fires and steam engines are silent).
bool MachineSound_IdleHums(PartType t);

// 0 idle, 1 working, 2 stalled (no power, output full, no fuel, no water).
enum class MachineCue : uint8_t { None, Stall, Done };
MachineCue MachineSound_Cue(int was, int now);   // a change of state -> the cue to play
// The factory bed's volume for `count` working machines beyond the individual ones: grows like a log, at most 1.
float MachineSound_BedVolume(int count);

// Pure selection: which machines (by index into `distances`, sorted nearest first) get their own voice: the nearest `max`
// of those that make a sound (`audible`).
void MachineSound_Pick(const std::vector<float>& distances, const std::vector<bool>& audible, int max, std::vector<int>& out);

void MachineSounds_Update(Scene& world, float dt);   // once a frame
void MachineSounds_Reset();                          // a new or unloaded world

#endif
