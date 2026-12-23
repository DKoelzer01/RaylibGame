#ifndef REMOTEACTIONS_H
#define REMOTEACTIONS_H

#include <cstdint>
#include <vector>
#include "avatar.h"

// (#3916) Our own hands, as the input packets carry them: a move of the swing counter starts a swing that runs 0..1 over
// swingTime, then idle. kind: 1 dig or strike, 2 chop, 0 not sent (a shot is no swing).
struct HandSwing { int seen = -1; int action = 0; float phase = 0.0f; };
void HandSwing_Step(HandSwing& h, int swings, float swingTime, int kind, float dt);

void RemoteActionSounds_Update(const std::vector<AvatarState>& others, double now);
void RemoteActionSounds_SetCueSink(void (*fn)(uint32_t session, int sfx, float volume, float pitch, DVec3 at));

#endif
