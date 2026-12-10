// (#3342) Picture checks without a baseline: views shared by render/picture-sanity (noon) and
// render/picture-sanity-night. Limits: non-finite must be 0; the others are GUESS values = the number
// measured on the runner plus a margin (negative: report only).
#pragma once
#include "scenario.h"
#include "world.h"
#include <raymath.h>
#include <cmath>
#include <algorithm>
#include <string>
#include <functional>
#include <memory>

// Shared state for the view lambdas: namespace level so every lambda reads st/Pt without a capture.
namespace picture_views {
struct State {
    Vector3 home{}, ax{}, ay{}, up{}, sea{}, at{}, out{};
    float r0 = 0.0f;
    bool shore = false, mouth = false;
};
inline State st;
inline Vector3 Pt(float x, float y, float h) {
    return Vector3Scale(Vector3Normalize(Vector3Add(Vector3Add(Vector3Scale(st.home, st.r0),
                                                              Vector3Scale(st.ax, x)),
                                                   Vector3Scale(st.ay, y))), st.r0 + h);
}
}

// Per-view limits (negative fields: report only). The cave limits are used when `cave` is true.
inline void PictureViews(ScenarioDef& s, bool cave, const PictureLimits& surfaceLim, const PictureLimits& waterLim,
                         const PictureLimits& caveLim = PictureLimits{}) {
    using namespace picture_views;

    s.step("settle", 60.0, [](ScenarioCtx& c) {
        c.waitingFor("2 s of play and an idle world");
        return c.T >= 2.0 && WorldIdle();
    });

    s.step("locate", 1.0, [cave](ScenarioCtx& c) {
        st.home = c.field->findSpawnDir(c.body->seed);
        st.ax = Vector3Normalize(Vector3CrossProduct(st.home, { 0, 1, 0 }));
        st.ay = Vector3CrossProduct(st.ax, st.home);
        const float R = c.field->radius;
        st.r0 = R + c.field->elevation(st.home);

        float best = 1e30f;
        for (int k = 0; k < 16; ++k) {
            const float a = 6.2831853f * k / 16.0f;
            const Vector3 dirT = Vector3Add(Vector3Scale(st.ax, cosf(a)), Vector3Scale(st.ay, sinf(a)));
            Vector3 prev = st.home;
            for (float d = 10.0f; d < 4000.0f && d < best; d += 10.0f) {
                const Vector3 dd = Vector3Normalize(Vector3Add(Vector3Scale(st.home, R), Vector3Scale(dirT, d)));
                if (c.field->elevation(dd) < -0.5f) {
                    best = d;
                    st.shore = true;
                    st.up = prev;
                    st.sea = dd;
                    break;
                }
                prev = dd;
            }
        }
        if (!c.check("a sea shore within 4 km of the start", st.shore)) c.fail("no shore");

        if (cave) {
            st.mouth = c.field->nearestCaveMouth(st.home, 4000.0f, st.at, st.out, 0);
            if (!c.check("a hillside cave mouth within 4 km", st.mouth)) c.fail("no cave mouth");
        }
        return true;
    });

    auto AddView = [&s](const std::string& name, const PictureLimits& lim, std::function<void(ScenarioCtx&)> cam) {
        auto idleAt = std::make_shared<double>(-1.0);
        s.step(name + ": settle", 60.0, [cam, idleAt](ScenarioCtx& c) {
            cam(c);
            c.waitingFor("the view's terrain built (an idle world), then 2 s");
            if (*idleAt < 0 && c.t > 1.0 && WorldIdle()) *idleAt = c.t;
            return *idleAt >= 0 && c.t > *idleAt + 2.0;
        });
        s.step(name + ": picture", 30.0, [cam, name, lim](ScenarioCtx& c) {
            cam(c);
            return c.pictureCheck(name, lim);
        });
    };

    AddView("surface", surfaceLim, [](ScenarioCtx& c) {
        c.camera(Pt(0, 0, 1.7f), Pt(80, 0, 1.7f), st.home);
    });

    AddView("water", waterLim, [](ScenarioCtx& c) {
        const float R = c.field->radius;
        const Vector3 up = Vector3Normalize(st.up);
        const float e = std::max(0.0f, c.field->elevation(up));
        const Vector3 eye = Vector3Scale(up, R + e + 1.7f);
        const Vector3 outT = Vector3Normalize(Vector3Subtract(st.sea, up));
        const Vector3 target = Vector3Scale(Vector3Normalize(Vector3Add(Vector3Scale(up, R), Vector3Scale(outT, 600.0f))), R);
        c.camera(eye, target, up);
    });

    if (cave) {
        AddView("cave", caveLim, [](ScenarioCtx& c) {
            // Outside the mouth, looking in: an eye 8 m inside the cave (the first version) is in the dark or in rock, a black frame.
            const Vector3 up = Vector3Normalize(st.at);
            const Vector3 eye = Vector3Add(Vector3Add(st.at, Vector3Scale(st.out, 12.0f)), Vector3Scale(up, 2.0f));
            c.camera(eye, st.at, up);
        });
    }
}
