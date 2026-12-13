#ifndef REMOTEACTIONS_H
#define REMOTEACTIONS_H

#include <cstdint>
#include <vector>
#include "avatar.h"

void RemoteActionSounds_Update(const std::vector<AvatarState>& others, double now);
void RemoteActionSounds_SetCueSink(void (*fn)(uint32_t session, int sfx, float volume, float pitch, DVec3 at));

#endif
