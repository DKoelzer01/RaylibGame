#ifndef AUDIOSYNTH_LINES_H
#define AUDIOSYNTH_LINES_H

#include <string>
#include <vector>

// (#5253) Procedural loops for the magic machines ("hum_mana", a soft shimmer) and the factory's lines: "loop_belt"
// (conveyor rollers), "loop_pipe" (water running in a pipe), "loop_cable" (a powered cable's buzz). Seamless, mono,
// 44.1 kHz. False: not one of these.
bool AudioSynth_MachineLine(const std::string& name, unsigned seed, std::vector<float>& out);

#endif
