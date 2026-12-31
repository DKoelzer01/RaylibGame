// audio/occlusion-open-vs-cave (#1020): a sound behind rock is quieter and duller than the same sound at the same distance
// in the open. The player stands on the planet; both sources are 10 m from the ear, 45 degrees to the north: one up in the
// air, one down in the ground. With no audio device (the headless build) the game's own ray (Audio_OcclusionBlocked on a
// snapshot of the world) and mapping (Audio_OcclusionFor) filter white noise through the voices' one-pole low-pass. With a
// device and Steam Audio's library, the live voices are probed too (Audio_DebugVoiceLR times the voice's volume), with
// Steam Audio's own occlusion bypassed (Audio_DebugOwnOcclusion) so that ours runs.
#include "scenario.h"
#include "audio.h"
#include "audioscene.h"
#include "audiospatial.h"
#include "player.h"
#include "steamaudio.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <string>

namespace {
constexpr float kRange = 10.0f;     // m from the ear
constexpr double kSettle = 0.6;     // s of wall time before the window: the fade-in
constexpr double kWindow = 1.0;     // s of wall time the RMS covers
constexpr const char* kName[2] = { "open", "behind rock" };

struct St {
    int k = 0;                      // 0 open, 1 behind rock
    double t0 = -1.0, tReset = -1.0;
    bool init = false;
    int em = -1;
    float level[2] = { 0, 0 };
} S;

// The ear and the two sources, global, at this instant.
void Places(ScenarioCtx& c, DVec3& ear, DVec3 (&src)[2]) {
    const Vector3 feet = c.body->toLocalD(player.position).toFloat();
    const Vector3 up = Vector3Normalize(feet);
    const Vector3 pole = { 0, 1, 0 };
    const Vector3 north = Vector3Normalize(Vector3Subtract(pole, Vector3Scale(up, Vector3DotProduct(pole, up))));
    const Vector3 e = Vector3Add(feet, Vector3Scale(up, player.eyeHeight));
    ear = c.body->toWorldD(DVec3(e));
    for (int i = 0; i < 2; ++i) {
        const Vector3 d = Vector3Normalize(Vector3Add(north, Vector3Scale(up, i == 0 ? 1.0f : -1.0f)));
        src[i] = c.body->toWorldD(DVec3(Vector3Add(e, Vector3Scale(d, kRange))));
    }
}

// White noise through a voice's low-pass and volume: its RMS, and the RMS of its sample-to-sample steps over that
// (how bright it is: lower is duller).
void Render(float gain, float cutoffHz, float& rms, float& bright) {
    const float a = AudioOnePoleAlpha(cutoffHz, 44100.0f);
    uint32_t rng = 0x9e3779b9u;
    float lp = 0.0f, prev = 0.0f;
    double e = 0.0, de = 0.0;
    constexpr int n = 44100;
    for (int i = 0; i < n; ++i) {
        rng ^= rng << 13; rng ^= rng >> 17; rng ^= rng << 5;
        lp += a * (((rng & 0xffff) / 32768.0f - 1.0f) * 0.3f - lp);
        const float y = lp * gain;
        e += y * y;
        de += (y - prev) * (y - prev);
        prev = y;
    }
    rms = (float)sqrt(e / n);
    bright = (float)sqrt(de / std::max(e, 1e-12));
}

void Offline(ScenarioCtx& c) {
    DVec3 ear, src[2];
    Places(c, ear, src);
    const auto scene = AudioScene_Snapshot(c.world, ear);
    AudioListener l;
    l.pos = ear;
    float rms[2], bright[2];
    for (int i = 0; i < 2; ++i) {
        const bool blocked = Audio_OcclusionBlocked(*scene, scene->origin, ear, src[i]);
        c.check(std::string(kName[i]) + (i ? ": the ray is blocked" : ": the ray is free"), blocked == (i == 1));
        const AudioSpatial sp = Audio_Spatialize(l, src[i], {});
        const AudioOcclusion occ = Audio_OcclusionFor(blocked ? 1.0f : 0.0f);
        Render(sp.gain * occ.gain, std::min(sp.cutoffHz, occ.cutoffHz), rms[i], bright[i]);
        c.metric(std::string(kName[i]) + ": RMS", rms[i], "");
        c.metric(std::string(kName[i]) + ": brightness", bright[i], "");
    }
    c.lt("behind rock is quieter (RMS against open)", rms[1] / std::max(1e-9f, rms[0]), 0.5);
    c.lt("behind rock is duller (brightness against open)", bright[1] / std::max(1e-9f, bright[0]), 0.7);
}

void Finish() {
    if (S.em >= 0) Audio_EmitterDestroy(S.em);
    Audio_DebugLR(false);
    Audio_DebugOwnOcclusion(false);
}
}

SCENARIO("audio/occlusion-open-vs-cave") {
    s.tags = { "audio", "planet" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 300.0;
    s.record = false;
    s.env = { { "RAYLIBGAME_AUDIO_V2", "1" } };
    s.lod = 1.5;

    s.step("settle", 150.0, [](ScenarioCtx& c) {
        const bool idle = WorldIdle();
        c.waitingFor(std::string("2 s of play, an idle world (") + (idle ? "yes" : "no") + ") and the player on the ground (" + (player.grounded ? "yes" : "no") + ")");
        static bool stood = false;
        if (idle && !stood) { stood = true; player.flyMode = false; player.spawnOn(c.world, *c.body, c.spawnDirWorld()); }
        return stood && c.t >= 3.0 && player.grounded;
    });

    s.step("open against behind rock", 60.0, [](ScenarioCtx& c) {
        if (!S.init) {
            S.init = true;
            Offline(c);
            Audio_DebugLR(true);
            Audio_DebugOwnOcclusion(true);
            const int snd = Audio_Sound("test_noise");
            if (snd >= 0 && SteamAudio::Active()) S.em = Audio_EmitterCreate(snd, AudioBus::Effects, AudioPriority::Normal, {}, true);
            if (S.em < 0) { c.note("no live voices (no audio device or no steam audio): the offline render above is the test"); Finish(); return true; }
        }
        DVec3 ear, src[2];
        Places(c, ear, src);
        if (S.t0 < 0.0) { // a new case: a fresh voice, set once
            S.t0 = GetTime(); // wall-clock: the audio device mixes in wall time
            S.tReset = -1.0;
            Audio_EmitterSetPosition(S.em, src[S.k]);
            Audio_EmitterSetPlaying(S.em, true);
        }
        const double el = GetTime() - S.t0; // wall-clock: the audio device mixes in wall time
        const int v = Audio_DebugEmitterVoice(S.em);
        float l = 0.0f, r = 0.0f;
        if (S.tReset < 0.0) {
            if (el >= kSettle) { Audio_DebugVoiceLR(v, &l, &r, true); S.tReset = el; } // (zero the sums)
            return false;
        }
        if (el < S.tReset + kWindow) return false;
        const bool have = Audio_DebugVoiceLR(v, &l, &r, true);
        if (c.check(std::string(kName[S.k]) + ": the live voice rendered", have)) {
            S.level[S.k] = sqrtf(0.5f * (l * l + r * r)) * Audio_DebugVoiceGain(v);
            c.metric(std::string(kName[S.k]) + ": live level (RMS x volume)", S.level[S.k], "");
        }
        if (S.k == 0) { Audio_EmitterSetPlaying(S.em, false); S.k = 1; S.t0 = -1.0; return false; }
        c.lt("live: behind rock is quieter (level against open)", S.level[1] / std::max(1e-9f, S.level[0]), 0.5);
        Finish();
        return true;
    });
}
