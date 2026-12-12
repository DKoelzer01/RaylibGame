#pragma once
#include <cstdlib>
#include <cstring>

// (#3715) A planted fault: RAYLIBGAME_PLANT names the faults planted on purpose (substring match), e.g.
// RAYLIBGAME_PLANT=combat-damage-half. One getenv branch at a cold call site, never a hot loop; false
// when the variable is unset or empty. tools/ci/planted_failures.sh runs each guarded scenario with and
// without its fault. Compiled in every build, not only debug: the check must work against any build.
inline bool PlantedFault(const char* name) {
    const char* e = std::getenv("RAYLIBGAME_PLANT");
    if (!e || !e[0] || !name || !name[0]) return false;
    return std::strstr(e, name) != nullptr;
}
