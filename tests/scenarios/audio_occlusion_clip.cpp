// LOCAL ONLY (test/audio-clips-*, never PR'd). Listening clip for #1020: cues open then behind the ground, through the
// offline v2 mixer, whose ApplyVoice casts the game's own ray on the game's own snapshot. Written to $RG_CLIPS.
#include "scenario.h"
#include "audio.h"
#include "audioscene.h"
#include "audiospatial.h"
#include "player.h"
#include "profiler.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <functional>
#include <memory>
#include <string>
#include <vector>

void Audio_OfflineBegin();
void Audio_OfflineEnd();
int Audio_OfflineBlock(std::vector<float>& out, int frames, bool* offCentre);

namespace {
bool Settled(ScenarioCtx& c) {
    static bool stood = false;
    const bool idle = WorldIdle();
    c.waitingFor("2 s of play, an idle world and the player on the ground");
    if ((idle || c.t > 60.0) && !stood) { stood = true; player.flyMode = false; player.spawnOn(c.world, *c.body, c.spawnDirWorld()); }
    return stood && c.t >= 3.0 && player.grounded;
}

// The ear, up and north, global / body-oriented.
void Ear(ScenarioCtx& c, DVec3& ear, Vector3& up, Vector3& north) {
    const Vector3 feet = c.body->toLocalD(player.position).toFloat();
    up = Vector3Normalize(feet);
    const Vector3 pole = { 0, 1, 0 };
    north = Vector3Normalize(Vector3Subtract(pole, Vector3Scale(up, Vector3DotProduct(pole, up))));
    ear = c.body->toWorldD(DVec3(Vector3Add(feet, Vector3Scale(up, player.eyeHeight))));
}

// A body-local direction as a global one.
Vector3 Dir(ScenarioCtx& c, const DVec3& at, Vector3 d) {
    return Vector3Normalize((c.body->toWorldD(c.body->toLocalD(at) + DVec3(d)) - at).toFloat());
}

// ---- the clip ----

constexpr int kRate = 44100, kBlock = 441;
constexpr float kRange = 5.0f; // m from the ear, 45 degrees up (open) or down into the ground (occluded)

struct Cue {
    std::string name;
    std::function<void(const DVec3&)> start; // at the source
    double hold = 0.0;                       // loops: s
    std::shared_ptr<int> emitter;
};

Cue Shot(const char* name) {
    return { name, [name](const DVec3& p) { Audio_PlaySoundAt(Audio_Sound(name), p, AudioBus::Effects, AudioPriority::Normal); } };
}
Cue Loop(const char* name, double hold) {
    auto e = std::make_shared<int>(-1);
    return { name, [name, e](const DVec3& p) {
        *e = Audio_EmitterCreate(Audio_Sound(name), AudioBus::Effects, AudioPriority::Normal, {}, true);
        Audio_EmitterSetPosition(*e, p);
        Audio_EmitterSetPlaying(*e, true);
    }, hold, e };
}

std::vector<float> RenderCue(const Cue& q, const DVec3& src, bool& offCentre) {
    std::vector<float> out;
    q.start(src);
    bool stopped = q.hold <= 0.0;
    for (int b = 0; b < 1500; ++b) {
        if (!stopped && (double)b * kBlock / kRate >= q.hold) { Audio_EmitterSetPlaying(*q.emitter, false); stopped = true; }
        const int active = Audio_OfflineBlock(out, kBlock, &offCentre);
        if (stopped && active == 0 && b > 2) break;
    }
    if (q.emitter) Audio_EmitterDestroy(*q.emitter);
    while (!out.empty() && std::fabs(out.back()) < 1e-5f) out.pop_back();
    return out;
}

float Db(double x) { return (float)(20.0 * std::log10(std::max(x, 1e-6))); }

struct Level { float peak = 0.0f; double rms = 0.0, bright = 0.0; };
Level Measure(const std::vector<float>& a) {
    Level l;
    double e = 0.0, de = 0.0;
    float prev = 0.0f;
    for (float s : a) { l.peak = std::max(l.peak, std::fabs(s)); e += (double)s * s; de += (double)(s - prev) * (s - prev); prev = s; }
    l.rms = a.empty() ? 0.0 : std::sqrt(e / a.size());
    l.bright = std::sqrt(de / std::max(e, 1e-12));
    return l;
}

bool Wav(const std::string& path, const std::vector<float>& a) {
    FILE* f = fopen(path.c_str(), "wb");
    if (!f) return false;
    auto u32 = [&](uint32_t v) { fwrite(&v, 4, 1, f); };
    auto u16 = [&](uint16_t v) { fwrite(&v, 2, 1, f); };
    const uint32_t bytes = (uint32_t)a.size() * 2;
    fwrite("RIFF", 1, 4, f); u32(36 + bytes); fwrite("WAVEfmt ", 1, 8, f);
    u32(16); u16(1); u16(1); u32(kRate); u32(kRate * 2); u16(2); u16(16);
    fwrite("data", 1, 4, f); u32(bytes);
    for (float s : a) u16((uint16_t)(int16_t)std::lround(std::clamp(s, -1.0f, 1.0f) * 32767.0f));
    fclose(f);
    return true;
}

bool ClipStep(ScenarioCtx& c) {
    const char* dir = getenv("RG_CLIPS");
    if (!c.check("RG_CLIPS is set", dir != nullptr)) return true;
    DVec3 ear;
    Vector3 up, north;
    Ear(c, ear, up, north);
    DVec3 src[2];
    for (int i = 0; i < 2; ++i) {
        const Vector3 d = Vector3Normalize(Vector3Add(north, Vector3Scale(up, i == 0 ? 1.0f : -1.0f)));
        src[i] = ear + DVec3(Vector3Scale(Dir(c, ear, d), kRange));
    }
    const auto scene = AudioScene_Snapshot(c.world, ear);
    for (int i = 0; i < 2; ++i)
        c.check(i ? "behind the ground: the ray is blocked" : "open: the ray is free", Audio_OcclusionBlocked(*scene, scene->origin, ear, src[i]) == (i == 1));

    Audio_OfflineBegin();
    Audio_SetMasterVolume(1.0f);
    Audio_SetListener(ear, Dir(c, ear, north), Dir(c, ear, up));
    Audio_SetWorld(c.world);

    std::vector<Cue> cues = { Shot("dig"), Shot("build"), Shot("pickup"), Shot("drip"), Loop("hum", 2.5), Loop("test_noise", 2.0) };
    std::vector<std::vector<float>> part[2];
    bool offCentre = false;
    float top = 0.0f;
    for (const Cue& q : cues)
        for (int i = 0; i < 2; ++i) {
            part[i].push_back(RenderCue(q, src[i], offCentre));
            top = std::max(top, Measure(part[i].back()).peak);
        }
    Audio_OfflineEnd();
    if (!c.check("something rendered", top > 0.0f)) return true;
    // One gain for the whole clip (loudest peak to -3 dBFS), so open against occluded stays as the game mixes it.
    const float gain = 0.708f / top;

    std::vector<float> clip(kRate / 2, 0.0f);
    std::string text = "time s | cue | open/occluded | peak dBFS | RMS dBFS | brightness (step RMS / RMS) | flags\n";
    for (size_t k = 0; k < cues.size(); ++k) {
        double rms[2];
        for (int i = 0; i < 2; ++i) {
            std::vector<float> a = part[i][k];
            for (float& s : a) s *= gain;
            const Level l = Measure(a);
            rms[i] = l.rms;
            const char* flags = l.peak < 0.01f ? "SILENT" : l.peak >= 0.999f ? "CLIPS" : "";
            c.check(cues[k].name + (i ? " occluded" : " open") + ": not silent, not clipping", !flags[0]);
            char line[300];
            snprintf(line, sizeof line, "%.2f | %s | %s | %.1f | %.1f | %.3f | %s\n", (double)clip.size() / kRate, cues[k].name.c_str(),
                     i ? "occluded" : "open", Db(l.peak), Db(l.rms), l.bright, flags);
            text += line;
            printf("CUE %s", line);
            clip.insert(clip.end(), a.begin(), a.end());
            clip.insert(clip.end(), (size_t)((i ? 1.4 : 0.6) * kRate), 0.0f);
        }
        c.lt(cues[k].name + ": occluded RMS against open", rms[1] / std::max(1e-9, rms[0]), 0.9);
    }
    char tail[400];
    snprintf(tail, sizeof tail, "clip %.1f s, peak %.1f dBFS. Each cue plays open, then behind the ground, both %.0f m away. "
             "One gain of %+.1f dB over the game's mix at master volume 1.0 is applied to the whole clip%s\n",
             (double)clip.size() / kRate, Db(Measure(clip).peak), kRange, Db(gain), offCentre ? " (OFF-CENTRE VOICE: left channel only)" : "");
    text += tail;
    printf("CLIP %s", tail);
    std::filesystem::create_directories(dir);
    c.check("wav written", Wav(std::string(dir) + "/occlusion.wav", clip));
    FILE* f = fopen((std::string(dir) + "/occlusion.txt").c_str(), "w");
    if (c.check("txt written", f != nullptr)) { fputs(text.c_str(), f); fclose(f); }
    return true;
}
}

SCENARIO("audio/occlusion-clip") {
    s.tags = { "audio", "planet" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.timeout = 300.0;
    s.record = false;
    s.env = { { "RAYLIBGAME_AUDIO_V2", "1" } };
    s.lod = 1.5;
    s.step("settle", 150.0, Settled);
    s.step("render", 60.0, ClipStep);
}
