#ifndef AUDIOSYNTH_SPACE_H
#define AUDIOSYNTH_SPACE_H

// (#5257) Procedural one-shots for rockets and stations ("space_*"), reached through AudioSynth_Machine. A file of the same
// name in resources/audio replaces one. Mono float PCM at 44.1 kHz. False: no such sound. When to play them: spacesounds.h.

#include <string>
#include <vector>

bool AudioSynth_Space(const std::string& name, unsigned seed, std::vector<float>& out);

#endif
