#ifndef STACK_SPHERE_TOOL_H
#define STACK_SPHERE_TOOL_H

// (#2516 planet gate 1) stacksim --sphere [--radius 10000] [--cells 80] [--window]: see SphereMain.
//   --window: what a window over a corner costs (sphere_window.h), on 10 m nodes
#include <cstring>
#include "sphere_window.h"

namespace stack {

inline int SphereMain(int argc, char** argv) {
    int64_t radius = 10000; int cells = 80; bool window = false;
    for (int k = 0; k < argc; ++k) {
        const std::string a = argv[k];
        auto next = [&] { return k + 1 < argc ? argv[++k] : (char*)""; };
        if (a == "--radius") radius = atoll(next());
        else if (a == "--cells") cells = atoi(next());
        else if (a == "--window") window = true;
        else { printf("stacksim --sphere: unknown argument %s\n", a.c_str()); return 2; }
    }
    if (cells < 4 || cells % 2 || radius < 1000) { printf("stacksim --sphere: cells must be even and 4 or more, radius 1000 m or more\n"); return 2; }
    if (window) return WindowCost(radius, (int)std::lround(1.5707963 * radius / 20) * 2, 560, 12, 7) ? 0 : 1;
    return 0;
}

} // namespace stack

#endif // STACK_SPHERE_TOOL_H
