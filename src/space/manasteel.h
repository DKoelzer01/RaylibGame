#pragma once
// (#4308) mana_steel pockets under mana nodes, as PlanetField's default ore hook (see manasteel.cpp). Registered at
// start-up (a static in manasteel.cpp); calling it again is harmless.
void ManaSteel_Register();
