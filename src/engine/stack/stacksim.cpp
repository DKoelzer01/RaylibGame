#ifdef STACKSIM
// (#2516 new stack) The stack alone on the command line (CMake target stacksim; no engine, game, raylib or gtest).
//   stacksim [--km 20] [--world-km 0] [--seed 42] [--threads 6] [--list demo|thin|skeleton|s100|s50] [--out stack-out]
//            [--only <layer>] [--fresh] [--no-order] [--no-pictures]
#include <cstdlib>
#include <cstring>
#include "tool.h"

int main(int argc, char** argv) {
    using namespace stack;
    ToolOptions o;
    for (int k = 1; k < argc; ++k) {
        const std::string a = argv[k];
        auto next = [&]() -> const char* { return k + 1 < argc ? argv[++k] : ""; };
        if (a == "--km") o.km = atoll(next());
        else if (a == "--world-km") o.worldKm = atoll(next());
        else if (a == "--seed") o.seed = (uint64_t)atoll(next());
        else if (a == "--threads") o.threads = atoi(next());
        else if (a == "--list") o.list = next();
        else if (a == "--out") o.dir = next();
        else if (a == "--only") o.only = next();
        else if (a == "--fresh") o.fresh = true;
        else if (a == "--no-order") o.order = false;
        else if (a == "--no-pictures") o.pictures = false;
        else { printf("stacksim: unknown argument %s\n", a.c_str()); return 2; }
    }
    const std::vector<Layer> list = ToolList(o.list);
    Result r;
    if (!RunTool(list, o, r)) return 1;
    if (o.order) {
        std::string report;
        const std::string diff = OrderDiff(list, ToolConfig(o), &report);
        printf("stack: order test %s %s\n%s", diff.empty() ? "PASSED" : "FAILED", diff.c_str(), report.c_str());
        if (!diff.empty()) return 1;
    }
    return 0;
}
#endif
