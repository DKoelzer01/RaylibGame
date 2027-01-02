#include "skyhalf.h"
#include "envflag.h"
#include "gpumem.h"
#include <rlgl.h>
#include <raymath.h>

extern "C" {
    typedef void (*PfnSkyGetIntegerv)(unsigned int, int*);
    extern PfnSkyGetIntegerv glad_glGetIntegerv;
}

namespace {
    unsigned gFbo = 0, gTex = 0;
    int gW = 0, gH = 0;

    // Leaves framebuffer 0 bound (rlgl's attach and completeness calls do): the caller rebinds.
    bool EnsureTarget(int w, int h) {
        if (gFbo && w == gW && h == gH) return true;
        SkyHalf_Unload();
        GpuMemTag gm_("sky"); // VRAM accounting (#302)
        gFbo = rlLoadFramebuffer();
        if (!gFbo) return false;
        gTex = rlLoadTexture(nullptr, w, h, RL_PIXELFORMAT_UNCOMPRESSED_R16G16B16A16, 1); // half float: no banding at dusk
        if (gTex) {
            rlTextureParameters(gTex, RL_TEXTURE_MIN_FILTER, RL_TEXTURE_FILTER_LINEAR);
            rlTextureParameters(gTex, RL_TEXTURE_MAG_FILTER, RL_TEXTURE_FILTER_LINEAR);
            rlTextureParameters(gTex, RL_TEXTURE_WRAP_S, RL_TEXTURE_WRAP_CLAMP);
            rlTextureParameters(gTex, RL_TEXTURE_WRAP_T, RL_TEXTURE_WRAP_CLAMP);
            rlFramebufferAttach(gFbo, gTex, RL_ATTACHMENT_COLOR_CHANNEL0, RL_ATTACHMENT_TEXTURE2D, 0);
        }
        if (!gTex || !rlFramebufferComplete(gFbo)) { SkyHalf_Unload(); return false; }
        gW = w;
        gH = h;
        return true;
    }
}

bool SkyHalf_On() {
    static const bool on = EnvFlag("RAYLIBGAME_SKY_HALF");
    return on;
}

bool SkyHalf_Draw(Model& dome, const Shader& upsample, Vector3 sunDir, Vector3 camPos, Vector3 planetCentre, float planetRadius) {
    if (!upsample.id || !glad_glGetIntegerv) return false;
    int prevFbo = 0, vp[4] = { 0, 0, 0, 0 };
    glad_glGetIntegerv(0x8CA6, &prevFbo); // GL_DRAW_FRAMEBUFFER_BINDING
    glad_glGetIntegerv(0x0BA2, vp);       // GL_VIEWPORT (the scene target's size, so the render scale is followed)
    if (vp[2] < 2 || vp[3] < 2) return false;
    rlDrawRenderBatchActive();
    const bool ok = EnsureTarget((vp[2] + 1) / 2, (vp[3] + 1) / 2);
    const Shader atmosphere = dome.materials[0].shader;
    const int locPart = GetShaderLocation(atmosphere, "skyPart");
    auto part = [&](int p) { SetShaderValue(atmosphere, locPart, &p, SHADER_UNIFORM_INT); };
    if (ok) { // half resolution: everything but the sun disc, premultiplied, over the whole target (no clear needed)
        rlEnableFramebuffer(gFbo);
        rlViewport(0, 0, gW, gH);
        rlDisableColorBlend();
        part(1);
        DrawModel(dome, Vector3{ 0, 0, 0 }, 1.0f, WHITE);
        rlEnableColorBlend();
    }
    rlEnableFramebuffer((unsigned)prevFbo);
    rlViewport(vp[0], vp[1], vp[2], vp[3]);
    if (!ok) return false;

    // Upsample over the stars, leaving out the disc's pixels.
    const Texture2D albedo = dome.materials[0].maps[MATERIAL_MAP_ALBEDO].texture;
    dome.materials[0].maps[MATERIAL_MAP_ALBEDO].texture = Texture2D{ gTex, gW, gH, 1, PIXELFORMAT_UNCOMPRESSED_R16G16B16A16 };
    dome.materials[0].shader = upsample;
    const float rect[4] = { (float)vp[0], (float)vp[1], 1.0f / (float)vp[2], 1.0f / (float)vp[3] };
    SetShaderValue(upsample, GetShaderLocation(upsample, "viewRect"), rect, SHADER_UNIFORM_VEC4);
    const float halfSize[2] = { (float)gW, (float)gH };
    SetShaderValue(upsample, GetShaderLocation(upsample, "halfSize"), halfSize, SHADER_UNIFORM_VEC2);
    {   // (#4884) the silhouette gate for the upsample's brighter-neighbour rule: x = 0 disables it
        // (camera inside the planet, or no atmosphere), so the rule only fires next to the rim.
        const Vector3 toCentre = Vector3Subtract(planetCentre, camPos);
        const float dist = Vector3Length(toCentre);
        Vector3 rimDir = { 0, 0, 0 };
        float rimPR[2] = { 0, 0 };
        if (planetRadius > 0.0f && dist > planetRadius) {
            rimDir = Vector3Scale(toCentre, 1.0f / dist);
            rimPR[0] = planetRadius;
            rimPR[1] = dist;
        }
        SetShaderValue(upsample, GetShaderLocation(upsample, "rimDir"), &rimDir, SHADER_UNIFORM_VEC3);
        SetShaderValue(upsample, GetShaderLocation(upsample, "rimPR"), rimPR, SHADER_UNIFORM_VEC2);
    }
    SetShaderValue(upsample, GetShaderLocation(upsample, "sunDir"), &sunDir, SHADER_UNIFORM_VEC3);
    rlSetBlendMode(RL_BLEND_ALPHA_PREMULTIPLY);
    DrawModel(dome, Vector3{ 0, 0, 0 }, 1.0f, WHITE);
    rlSetBlendMode(RL_BLEND_ALPHA);
    dome.materials[0].maps[MATERIAL_MAP_ALBEDO].texture = albedo;
    dome.materials[0].shader = atmosphere;

    // Full resolution: the disc's pixels only, exactly as the plain dome shades them.
    part(2);
    DrawModel(dome, Vector3{ 0, 0, 0 }, 1.0f, WHITE);
    part(0);
    return true;
}

void SkyHalf_Unload() {
    if (gFbo) rlUnloadFramebuffer(gFbo); // does not delete a colour texture
    if (gTex) rlUnloadTexture(gTex);
    gFbo = gTex = 0;
    gW = gH = 0;
}
