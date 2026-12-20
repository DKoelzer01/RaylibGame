#include "fluid_render.h"
#include "fluid.h"
#include <rlgl.h>
#include <algorithm>

void Fluid::BindKindUniforms(const Shader& shader) {
    // water.fs: per fluid kind (a chunk vertex's second texcoord) its colour (sRGB) + opacity, and glow (lava).
    float col[8 * 4] = {}, glow[8] = {};
    for (int k = 0; k < Fluid::KindCount() && k < 8; ++k) {
        const Fluid::Kind& kd = Fluid::KindInfo(k);
        col[k * 4 + 0] = kd.color.r / 255.0f; col[k * 4 + 1] = kd.color.g / 255.0f; col[k * 4 + 2] = kd.color.b / 255.0f;
        col[k * 4 + 3] = k == 0 ? 0.0f : std::max(kd.opacity, 0.01f); // water keeps its own look (a = 0)
        glow[k] = kd.glow;
    }
    // Locations looked up once per shader program (a hot reload makes a new id).
    static unsigned cachedId = 0; static int colLoc = -1, glowLoc = -1;
    if (shader.id != cachedId) { cachedId = shader.id; colLoc = GetShaderLocation(shader, "fluidColors"); glowLoc = GetShaderLocation(shader, "fluidGlows"); }
    if (colLoc >= 0) rlSetUniform(colLoc, col, RL_SHADER_UNIFORM_VEC4, 8);
    if (glowLoc >= 0) rlSetUniform(glowLoc, glow, RL_SHADER_UNIFORM_FLOAT, 8);
    // The debug view (#695): RAYLIBGAME_FLUID_DEBUG=1, or toggled in game (Fluid::SetDebugView).
    static int dbgLoc = -1; static unsigned dbgId = 0;
    if (shader.id != dbgId) { dbgId = shader.id; dbgLoc = GetShaderLocation(shader, "fluidDebug"); }
    const int dbg = DebugView() ? 1 : 0;
    if (dbgLoc >= 0) rlSetUniform(dbgLoc, &dbg, RL_SHADER_UNIFORM_INT, 1);
}
