#ifndef FLUID_RENDER_H
#define FLUID_RENDER_H

// The render-side half of Fluid (#4907): the sim (fluid.h) stays free of Shader / rlgl so a headless build can drop this file.
#include <raylib.h>

namespace Fluid {
    // water.fs: the fluid kinds' colours (uniform arrays fluidColors / fluidGlows), with the shader bound. The chunks
    // draw every fluid surface (waterfield.h); a vertex carries its kind.
    void BindKindUniforms(const Shader& shader);
}

#endif
