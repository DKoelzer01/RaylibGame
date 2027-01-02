#include "audio.h"

#include "audiohrtf.h"
#include "audioraybudget.h"
#include "headless.h"
#include "utils/logger.h"
#include "profiler.h"
#include "steamaudio.h"
#include "audioscene.h"
#include "audiosynth_lines.h"
#include "audiosynth.h"
#include "audiosynth_spells.h"
#include "audiopcmsource.h"
#include "playercues.h"
#include "creaturecues.h"
#include "subtitles.h"
#include "world.h"
#include "uicues.h"

#include <raylib.h>
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <functional>
#include <memory>
#include <random>
#include <string>
#include <utility>
#include <vector>

namespace {
    constexpr int kRate = 44100;
    bool ready = false;
    bool captionOnly = false;
    float masterVolume = 0.35f;

    // ---- The old engine: one Sound per effect (a replay restarts it) ----
    Sound sounds[(int)Sfx::Count] = {};

    // ---- v2 (#1238, #1239) ----
    // Every sound is mono float PCM at 44.1 kHz (or a Music stream for long files). Every voice is its own AudioStream
    // whose callback (on miniaudio's thread) reads the sound it was given, loops it or ends it, and runs the one-pole
    // low-pass; raylib applies its volume, pan and pitch. (A static raylib Sound can neither loop nor be filtered.)
    struct SoundDef {
        std::string name;
        std::vector<float> pcm;
        bool stream = false;        // a Music (long beds, music pieces)
        Music music{};
        float seconds = 0.0f;
        bool fromFile = false, missing = false;
        int musicVoice = -1;        // the voice playing the stream (one at a time)
        // Numbered variants (name_1, name_2, ...): one-shots pick one per play so repeats do not sound identical.
        std::vector<std::vector<float>> variants;
        std::vector<float> variantSeconds;
        int lastVariant = -1;
        uint32_t variantRand = 0x9E3779B9u; // own xorshift32 state, reseeded if it reaches 0
    };
    std::vector<SoundDef> table;    // index = sound id; the Sfx first

    struct VoiceDsp {               // shared with the audio thread
        const float* data = nullptr;    // written only while the stream is stopped (raylib's lock orders it)
        uint32_t len = 0;
        bool loop = false;
        uint32_t cursor = 0;            // audio thread
        float lp = 0.0f, lpR = 0.0f;    // audio thread
        std::atomic<float> alpha{ 1.0f };
        std::atomic<bool> done{ false };
        AudioPcmRing* ring = nullptr;    // (#3206) play the ring, not data
        std::atomic<bool> ringEnded{ false };    // (#3206) no more samples, ends when drained
        // Steam Audio (#1292): stereo streams; effects on 256-frame blocks, handed out through the FIFO.
        SteamAudio::VoiceFx* fx = nullptr;
        AudioBlockFifo fifo;
        static_assert(AudioPcmRing::kUnderrunBlock == AudioBlockFifo::kBlock, "one underrun per rendered block");
        float block[AudioBlockFifo::kBlock], left[AudioBlockFifo::kBlock], right[AudioBlockFifo::kBlock];
        std::atomic<float> dir[3] = { 0.0f, 0.0f, -1.0f };
        std::atomic<float> blend{ 0.0f };
        std::atomic<float> pan{ 0.5f };        // own panner: 1 = left, 0 = right, 0.5 = centre
        std::atomic<float> hrtfWeight{ 0.0f }; // 0 = own panner only, 1 = HRTF only, between = crossfade
        float dryL[AudioBlockFifo::kBlock], dryR[AudioBlockFifo::kBlock]; // audio thread: own-panner version
        std::atomic<float> air[3] = { 1.0f, 1.0f, 1.0f };
        std::atomic<float> send{ 0.0f };    // (#1294) how much of the dry sound goes to the reverb
        uint64_t sendCursor = 0;            // audio thread: where its next block lands in the send ring
        // (#1724) Test hook (Audio_DebugLR): the energy of the left and right output, summed by the audio thread.
        std::atomic<float> dbgL{ 0.0f }, dbgR{ 0.0f };
        std::atomic<uint32_t> dbgN{ 0 };
        std::atomic<bool> dbgClear{ false };
    };
    VoiceDsp dsp[AudioMixer::kVoices];
    AudioStream voiceStream[AudioMixer::kVoices] = {};
    std::shared_ptr<const AudioScene> worldScene; // (#1293) the ground and parts around the listener (Audio_SetWorld)
    AudioAnchor worldAnchor;            // (#1020) the snapshot's origin on its body: the ground turns under a global point
    constexpr double kOcclusionPeriod = 0.25;   // s between a voice's rays,
    constexpr double kOcclusionOverdue = 1.0;   // s a due refresh waits before it goes ahead of new sounds
    constexpr double kOcclusionMove = 2.0;      // or after the source or the listener moved this far (m, on the ground)
    constexpr float kOcclusionGlide = 10.0f;    // 1/s: no click when a wall gets in the way
    // (#1020) Our own occlusion, when Steam Audio does not simulate: this frame's rays.
    AudioRayBudget occlusionBudget([] { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); });
    HrtfPick hrtfPick;             // only the nearest positional voices get HRTF; the rest use our own panner
    double lastPickTime = 0.0;     // last UpdateVoices time the pick was fed (0: first update)
    static_assert(SteamAudio::kMaxVoices == AudioMixer::kVoices, "one Steam Audio source per voice");
    bool steam = false;                 // Steam Audio loaded: every voice is stereo and goes through its effects
    std::atomic<bool> debugLR{ false }; // (#1724) the voices sum their output energy (Audio_DebugLR)
    // (#1294) The reverb: the voices' sends summed in a ring, a stream of its own running Steam Audio's reverb on them.
    bool reverbLive = false;
    AudioSendRing sendRing;
    AudioStream reverbStream = {};
    AudioBlockFifo reverbFifo;
    float reverbBlock[AudioBlockFifo::kBlock], reverbL[AudioBlockFifo::kBlock], reverbR[AudioBlockFifo::kBlock];
    void ReverbCallback(void* out, unsigned int frames) {
        float* o = (float*)out;
        unsigned int done = 0;
        while (done < frames) {
            if (reverbFifo.available() == 0) {
                sendRing.read(reverbBlock, AudioBlockFifo::kBlock);
                SteamAudio::ReverbProcess(reverbBlock, reverbL, reverbR);
                reverbFifo.fill(reverbL, reverbR);
            }
            done += (unsigned int)reverbFifo.pop(o + 2 * done, (int)(frames - done));
        }
    }
    constexpr float kAirScale = 8.0f;   // air absorption x8: game-scale dulling with distance (guess, tune by ear)

    enum class VKind : uint8_t { None, Pcm, Stream };
    struct VoiceState {
        VKind kind = VKind::None;
        int sound = -1;
        int emitter = -1;               // the emitter it plays for, -1 a one-shot
        bool positional = false;
        DVec3 pos{};
        AudioAnchor anchor{};           // (#1724) pos on its body: resolved each update, so it turns with the ground
        AudioAttenuation att{};
        int srcSlot = -1; // (#3206) PcmSource slot whose ring this voice plays, -1 otherwise
        float gain = -1.0f, pan = -1.0f, alpha = -1.0f, pitch = -1.0f; // last values handed to raylib
        float openGain = 0.0f; // (#1020) the gain before occlusion
        // (#1020) Our own occlusion: the last ray's answer (occTime < 0: none yet), where it was cast from and to.
        double occTime = -1.0, occGlideTime = 0.0;
        float occTarget = 0.0f, occ = 0.0f;
        bool occGuessed = false;        // no ray yet: occ holds a guess, and the first ray's answer is faded to
        AudioAnchor occSource{}, occListener{};
    };
    VoiceState vs[AudioMixer::kVoices];

    // (#3206) Generated PCM sources: fixed pool, the handle is the slot index; no allocation on the audio path.
    struct PcmSource { bool used = false; AudioPcmRing ring; int voice = -1; };
    PcmSource pcmSources[AudioMixer::kVoices];

    AudioMixer mixer;
    AudioEmitters emitters;
    AudioListener listener;
    AudioAnchor emAnchor[AudioEmitters::kMax] = {};   // (#1724) where each emitter set by a global position is, on its body
    bool emFramed[AudioEmitters::kMax] = {};
    FramePos emFrame[AudioEmitters::kMax] = {};
    std::vector<AudioEmitters::Action> actions;

    void FillVoice(VoiceDsp& d, float* out, unsigned int frames) {
        const float a = d.alpha.load(std::memory_order_relaxed);
        for (unsigned int i = 0; i < frames; ++i) {
            float x = 0.0f;
            if (d.ring) {
                float s = 0.0f;
                // Narrow race, accepted: ringEnded is read before the Pop, so if the last push with endOfStream lands
                // between the two and the ring still falls short, one underrun is counted for an ended stream.
                d.ring->Pop(&s, 1, !d.ringEnded.load(std::memory_order_acquire));
                x = s;
                if (d.ringEnded.load(std::memory_order_acquire) && d.ring->Available() == 0)
                    d.done.store(true, std::memory_order_relaxed);
            } else {
                if (d.cursor >= d.len && d.loop && d.len) d.cursor = 0;
                if (d.cursor < d.len) x = d.data[d.cursor++];
                else d.done.store(true, std::memory_order_relaxed);
            }
            d.lp += a * (x - d.lp);
            out[i] = d.lp;
        }
    }
    // Steam Audio: one block of the sound, through the voice's effects (HRTF and air absorption; bypassed for a
    // non-positional sound), then the listener's muffle, into the FIFO.
    void RenderBlock(VoiceDsp& d) {
        constexpr int n = AudioBlockFifo::kBlock;
        if (d.ring) {
            d.ring->Pop(d.block, n, !d.ringEnded.load(std::memory_order_acquire)); // same endOfStream race as FillVoice
            if (d.ringEnded.load(std::memory_order_acquire) && d.ring->Available() == 0)
                d.done.store(true, std::memory_order_relaxed);
        } else {
            for (int i = 0; i < n; ++i) {
                float x = 0.0f;
                if (d.cursor >= d.len && d.loop && d.len) d.cursor = 0;
                if (d.cursor < d.len) x = d.data[d.cursor++];
                else d.done.store(true, std::memory_order_relaxed);
                d.block[i] = x;
            }
        }
        if (reverbLive) { // (#1294) the dry sound into the reverb's send ring
            const float s = d.send.load(std::memory_order_relaxed);
            if (s > 0.0f) sendRing.add(d.sendCursor, d.block, n, s);
        }
        const float blend = d.blend.load(std::memory_order_relaxed);
        const float w = d.hrtfWeight.load(std::memory_order_relaxed);
        if (d.fx) {
            // The direct effect (air absorption, occlusion) always runs first; its mono output stays in d.left as scratch.
            SteamAudio::Params p;
            for (int k = 0; k < 3; ++k) { p.dir[k] = d.dir[k].load(std::memory_order_relaxed); p.air[k] = d.air[k].load(std::memory_order_relaxed); }
            p.spatialBlend = blend;
            SteamAudio::ProcessDirect(d.fx, d.block, d.left, p);
            if (w > 0.0f && blend > 0.0f) {
                // The own-panner version reads the direct output, so build it before ProcessBinaural overwrites d.left.
                float gl, gr;
                HrtfPanGainsUnity(d.pan.load(std::memory_order_relaxed), gl, gr);
                for (int i = 0; i < n; ++i) { d.dryL[i] = d.left[i] * gl; d.dryR[i] = d.left[i] * gr; }
                SteamAudio::ProcessBinaural(d.fx, d.left, d.left, d.right, p);
                if (w < 1.0f) // crossfaded against the HRTF by the pick's weight
                    for (int i = 0; i < n; ++i) { d.left[i] = w * d.left[i] + (1.0f - w) * d.dryL[i]; d.right[i] = w * d.right[i] + (1.0f - w) * d.dryR[i]; }
            } else if (blend > 0.0f) { // positional but outside the HRTF pick: own panner on the direct output, no HRTF
                float gl, gr;
                HrtfPanGainsUnity(d.pan.load(std::memory_order_relaxed), gl, gr);
                for (int i = 0; i < n; ++i) { d.dryL[i] = d.left[i] * gl; d.dryR[i] = d.left[i] * gr; }
                memcpy(d.left, d.dryL, sizeof d.left);
                memcpy(d.right, d.dryR, sizeof d.right);
            } else { // non-positional: unity, no panner (the direct output is already unity)
                memcpy(d.right, d.left, sizeof d.right);
            }
        } else { // no effect (library missing): plain copy, raylib pans the stream itself, as on staging
            memcpy(d.left, d.block, sizeof d.left);
            memcpy(d.right, d.block, sizeof d.right);
        }
        const float a = d.alpha.load(std::memory_order_relaxed);
        if (a < 1.0f)
            for (int i = 0; i < n; ++i) { d.lp += a * (d.left[i] - d.lp); d.left[i] = d.lp; d.lpR += a * (d.right[i] - d.lpR); d.right[i] = d.lpR; }
        if (debugLR.load(std::memory_order_relaxed)) {
            if (d.dbgClear.exchange(false)) { d.dbgL.store(0.0f); d.dbgR.store(0.0f); d.dbgN.store(0); }
            float el = 0.0f, er = 0.0f;
            for (int i = 0; i < n; ++i) { el += d.left[i] * d.left[i]; er += d.right[i] * d.right[i]; }
            d.dbgL.store(d.dbgL.load() + el);
            d.dbgR.store(d.dbgR.load() + er);
            d.dbgN.store(d.dbgN.load() + (uint32_t)n);
        }
        d.fifo.fill(d.left, d.right);
    }
    void FillVoiceStereo(VoiceDsp& d, float* out, unsigned int frames) {
        unsigned int done = 0;
        while (done < frames) {
            if (d.fifo.available() == 0) RenderBlock(d);
            done += (unsigned int)d.fifo.pop(out + 2 * done, (int)(frames - done));
        }
    }
    // (#3206) Begin a voice playing from a PcmSource ring. No device calls; the caller must have a ready audio device.
    int BeginRingVoice(double now, int slot, AudioBus bus, AudioPriority priority, const DVec3* pos, const AudioAttenuation& att) {
        const int v = mixer.play(now, -1, bus, priority, 1.0f, 1.0f, -1.0f);
        if (v < 0) return -1;
        pcmSources[slot].used = true;
        pcmSources[slot].voice = v;
        pcmSources[slot].ring.Reset();
        VoiceDsp& q = dsp[v];
        q.data = nullptr;
        q.len = 0;
        q.loop = false;
        q.cursor = 0;
        q.lp = q.lpR = 0.0f;
        q.done.store(false);
        q.alpha.store(1.0f);
        q.blend.store(0.0f);
        q.pan.store(0.5f);
        q.hrtfWeight.store(0.0f);
        hrtfPick.reset(v);
        q.send.store(0.0f);
        q.sendCursor = 0;
        q.fifo.clear();
        SteamAudio::ResetVoice(q.fx);
        q.ring = &pcmSources[slot].ring;
        q.ringEnded.store(false, std::memory_order_relaxed);
        vs[v] = VoiceState{};
        vs[v].kind = VKind::Pcm;
        vs[v].sound = -1;
        vs[v].emitter = -1;
        vs[v].srcSlot = slot;
        vs[v].positional = (pos != nullptr);
        vs[v].att = att;
        if (pos) {
            vs[v].pos = *pos;
            vs[v].anchor = Audio_AnchorOf(*pos);
        }
        return v;
    }
    void StopRingSource(int slot) {
        PcmSource& s = pcmSources[slot];
        const int v = s.voice;
        s.voice = -1;
        if (v >= 0 && vs[v].srcSlot == slot) {
            if (ready) StopAudioStream(voiceStream[v]);
            dsp[v].ring = nullptr;
            dsp[v].ringEnded.store(false, std::memory_order_relaxed);
            vs[v] = VoiceState{};
            mixer.release(v);
        }
        s.ring.Reset();
    }
    // raylib's stream callbacks carry no user pointer: one function per voice.
    template <int V> void VoiceCallback(void* out, unsigned int frames) {
        if (steam) FillVoiceStereo(dsp[V], (float*)out, frames);
        else FillVoice(dsp[V], (float*)out, frames);
    }
    template <int... I> constexpr std::array<AudioCallback, sizeof...(I)> MakeCallbacks(std::integer_sequence<int, I...>) { return { &VoiceCallback<I>... }; }
    constexpr auto kCallbacks = MakeCallbacks(std::make_integer_sequence<int, AudioMixer::kVoices>{});

    // f(t, u): t = seconds, u = 0..1 progress; returns -1..1. Scaled as the old 16-bit sounds were (x 30000 / 32768).
    template <typename F>
    std::vector<float> Synth(float seconds, F f) {
        const int frames = (int)(seconds * kRate);
        std::vector<float> pcm(frames);
        for (int i = 0; i < frames; ++i) {
            const float t = (float)i / kRate, u = (float)i / frames;
            pcm[i] = std::fmax(-1.0f, std::fmin(1.0f, f(t, u))) * (30000.0f / 32768.0f);
        }
        return pcm;
    }

    Sound SoundFromPcm(const std::vector<float>& pcm) { // the old engine's 16-bit Sound (the same samples as before, to an LSB)
        short* data = (short*)MemAlloc((unsigned int)(pcm.size() * sizeof(short)));
        for (size_t i = 0; i < pcm.size(); ++i) data[i] = (short)(pcm[i] * 32768.0f);
        Wave w = { (unsigned int)pcm.size(), (unsigned int)kRate, 16, 1, data };
        Sound s = LoadSoundFromWave(w);
        UnloadWave(w);
        return s;
    }

    // (#6722) The borrowed effects, in Sfx's order after Fanfare: the event's sound name and whose synth it plays.
    struct Borrowed { Sfx sfx; const char* name; Sfx synth; };
    constexpr Borrowed kBorrowed[] = {
        { Sfx::Chop,          "chop",           Sfx::Dig },
        { Sfx::Dismantle,     "dismantle",      Sfx::Dig },
        { Sfx::FluidPour,     "fluid_pour",     Sfx::Dig },
        { Sfx::KeystoneDrop,  "keystone_drop",  Sfx::Dig },
        { Sfx::RubbleLand,    "rubble_land",    Sfx::Dig },
        { Sfx::ShotBreak,     "shot_break",     Sfx::Dig },
        { Sfx::TreeFall,      "tree_fall",      Sfx::Build },
        { Sfx::Headlamp,      "headlamp",       Sfx::Build },
        { Sfx::Telescope,     "telescope",      Sfx::Build },
        { Sfx::Equip,         "equip",          Sfx::Build },
        { Sfx::FlareThrow,    "flare_throw",    Sfx::Build },
        { Sfx::TrapPlate,     "trap_plate",     Sfx::Build },
        { Sfx::AnvilStrike,   "anvil_strike",   Sfx::Build },
        { Sfx::BlueprintSave, "blueprint_save", Sfx::Build },
        { Sfx::ItemMove,      "item_move",      Sfx::Pickup },
        { Sfx::ItemDrop,      "item_drop",      Sfx::Pickup },
        { Sfx::ItemUse,       "item_use",       Sfx::Pickup },
        { Sfx::NoteRead,      "note_read",      Sfx::Pickup },
        { Sfx::BedSet,        "bed_set",        Sfx::Pickup },
        { Sfx::PlantSeed,     "plant_seed",     Sfx::Pickup },
        { Sfx::AnimalFeed,    "animal_feed",    Sfx::Pickup },
        { Sfx::FishingCast,   "fishing_cast",   Sfx::Pickup },
        { Sfx::FluidScoop,    "fluid_scoop",    Sfx::Pickup },
        { Sfx::ContainerOpen, "container_open", Sfx::Pickup },
        { Sfx::PhialUse,      "phial_use",      Sfx::Pickup },
        { Sfx::AnvilPlace,    "anvil_place",    Sfx::Pickup },
        { Sfx::HandPump,      "hand_pump",      Sfx::Pickup },
        { Sfx::CacheOpen,     "cache_open",     Sfx::Pickup },
        { Sfx::VaultUnlock,   "vault_unlock",   Sfx::Pickup },
        { Sfx::LeverPull,     "lever_pull",     Sfx::Pickup },
        { Sfx::Rift,          "rift",           Sfx::Pickup },
    };
    constexpr int kOwnSfx = (int)Sfx::Fanfare + 1; // the effects with a synth of their own
    static_assert(sizeof kBorrowed / sizeof kBorrowed[0] == (size_t)Sfx::Count - kOwnSfx, "one row per borrowed effect");

    // The seven effects, in the order the old engine made them (the same noise).
    void MakeProceduralSfx(std::vector<float> out[(int)Sfx::Count]) {
        std::mt19937 rng(1234);
        std::uniform_real_distribution<float> n(-1.0f, 1.0f);
        float lp = 0.0f;
        // Crunchy low-passed noise burst.
        out[(int)Sfx::Dig] = Synth(0.14f, [&](float, float u) { lp += (n(rng) - lp) * 0.25f; return lp * 1.6f * (1.0f - u) * (1.0f - u); });
        // Soft thump: falling sine plus a little noise.
        out[(int)Sfx::Build] = Synth(0.18f, [&](float t, float u) { return (sinf(6.2832f * (140.0f - 90.0f * u) * t) * 0.8f + n(rng) * 0.1f) * (1.0f - u); });
        // Two-tone chime.
        out[(int)Sfx::Craft] = Synth(0.3f, [&](float t, float u) { const float f = u < 0.4f ? 660.0f : 990.0f; return sinf(6.2832f * f * t) * 0.5f * (1.0f - u); });
        // Rising whoosh.
        out[(int)Sfx::Jump] = Synth(0.2f, [&](float t, float u) { lp += (n(rng) - lp) * (0.05f + 0.3f * u); return lp * 0.9f * sinf(3.1416f * u) + sinf(6.2832f * (200 + 300 * u) * t) * 0.1f; });
        out[(int)Sfx::Pickup] = Synth(0.08f, [&](float t, float u) { return sinf(6.2832f * 1320.0f * t) * 0.35f * (1.0f - u); });
        out[(int)Sfx::Error] = Synth(0.2f, [&](float t, float u) { return (fmodf(t * 180.0f, 1.0f) < 0.5f ? 0.3f : -0.3f) * (1.0f - u); });
        // (#226) A tier reached: a rising arpeggio (C E G, then a long high C), each note a struck bell (fast attack, decay).
        out[(int)Sfx::Fanfare] = Synth(1.6f, [&](float t, float) {
            static const float kNotes[4] = { 523.25f, 659.25f, 783.99f, 1046.5f };
            const int i = std::min(3, (int)(t / 0.18f));
            const float s = t - i * 0.18f;                        // time into this note
            const float env = std::min(1.0f, s * 200.0f) * expf(-s * (i == 3 ? 2.2f : 6.0f));
            const float f = kNotes[i];
            return (sinf(6.2832f * f * t) * 0.45f + sinf(6.2832f * 2.0f * f * t) * 0.12f) * env;
        });
        for (const Borrowed& b : kBorrowed) out[(int)b.sfx] = out[(int)b.synth];
    }

    // A seamless loop: `seconds` of sound whose last `xfade` seconds were blended into its start.
    template <typename F>
    std::vector<float> SynthLoop(float seconds, float xfade, F f) {
        std::vector<float> a = Synth(seconds + xfade, f);
        const int len = (int)(seconds * kRate), x = (int)a.size() - len;
        for (int i = 0; i < x; ++i) { const float w = (float)i / x; a[i] = a[i] * w + a[len + i] * (1.0f - w); }
        a.resize(len);
        return a;
    }

    // (#1240) Footsteps, one short sound per surface (footsteps.cpp plays them with a little pitch jitter): noise shaped by
    // a fast attack and a decay, filtered to the surface's colour, with its own extra (a click, a thump, grains, a ring).
    bool MakeProceduralStep(const std::string& surface, std::vector<float>& out) {
        std::mt19937 rng(std::hash<std::string>{}(surface) & 0xffffffffu);
        std::uniform_real_distribution<float> n(-1.0f, 1.0f), u01(0.0f, 1.0f);
        float lp = 0.0f, lp2 = 0.0f, grain = 0.0f;
        auto env = [](float t, float attack, float decay) { return std::min(1.0f, t / attack) * expf(-t * decay); };
        if (surface == "stone") { // a hard tap: bright noise and a click
            out = Synth(0.12f, [&](float t, float) { const float x = n(rng); lp += (x - lp) * 0.3f;
                return ((x - lp) * 0.9f * env(t, 0.001f, 55.0f)) + sinf(6.2832f * 2300.0f * t) * 0.25f * expf(-t * 220.0f); });
        } else if (surface == "dirt") { // a dull thud
            out = Synth(0.15f, [&](float t, float) { lp += (n(rng) - lp) * 0.08f;
                return lp * 2.2f * env(t, 0.003f, 35.0f) + sinf(6.2832f * 90.0f * t) * 0.35f * expf(-t * 40.0f); });
        } else if (surface == "grass") { // two quick rustles
            out = Synth(0.2f, [&](float t, float) { const float x = n(rng); lp += (x - lp) * 0.35f; lp2 += (x - lp2) * 0.06f;
                const float band = lp - lp2;
                return band * 1.4f * (env(t, 0.004f, 30.0f) + 0.6f * (t > 0.045f ? env(t - 0.045f, 0.004f, 35.0f) : 0.0f)); });
        } else if (surface == "sand") { // a soft, longer hiss
            out = Synth(0.22f, [&](float t, float) { lp += (n(rng) - lp) * 0.4f;
                return lp * 0.7f * env(t, 0.012f, 22.0f); });
        } else if (surface == "gravel") { // a crunch: dense little clicks over low noise
            out = Synth(0.2f, [&](float t, float) {
                if (u01(rng) < 500.0f / kRate) grain = 0.6f + 0.4f * u01(rng);
                grain *= 0.985f;
                lp += (n(rng) - lp) * 0.15f;
                return (grain * n(rng) * 0.8f + lp * 0.8f) * env(t, 0.002f, 20.0f); });
        } else if (surface == "snow") { // a squeaky crunch, dull
            out = Synth(0.24f, [&](float t, float) {
                if (u01(rng) < 250.0f / kRate) grain = 1.0f;
                grain *= 0.993f;
                lp += (n(rng) * grain - lp) * 0.12f;
                return lp * 2.5f * env(t, 0.01f, 16.0f); });
        } else if (surface == "wood") { // a hollow knock: a resonance near 170 Hz and its octave
            out = Synth(0.2f, [&](float t, float) { lp += (n(rng) - lp) * 0.25f;
                return (sinf(6.2832f * 170.0f * t) * 0.5f + sinf(6.2832f * 340.0f * t) * 0.2f) * expf(-t * 28.0f) + lp * 0.5f * expf(-t * 90.0f); });
        } else if (surface == "metal") { // a ringing clank: inharmonic partials
            out = Synth(0.35f, [&](float t, float) { lp += (n(rng) - lp) * 0.5f;
                return (sinf(6.2832f * 520.0f * t) * 0.3f * expf(-t * 12.0f) + sinf(6.2832f * 1310.0f * t) * 0.2f * expf(-t * 16.0f) +
                        sinf(6.2832f * 2150.0f * t) * 0.12f * expf(-t * 22.0f)) + lp * 0.4f * expf(-t * 120.0f); });
        } else if (surface == "water") { // a splash: noise and a few bubbles
            float bubF = 0.0f, bubT = 1.0f, bubPh = 0.0f;
            out = Synth(0.3f, [&](float t, float) { lp += (n(rng) - lp) * 0.3f;
                if (u01(rng) < 60.0f / kRate) { bubF = 400.0f + 700.0f * u01(rng); bubT = 0.0f; }
                float b = 0.0f;
                if (bubT < 0.03f) { bubPh += 6.2832f * bubF * (1.0f + 10.0f * bubT) / kRate; b = sinf(bubPh) * (1.0f - bubT / 0.03f) * 0.3f; bubT += 1.0f / kRate; }
                return lp * 1.2f * env(t, 0.004f, 12.0f) + b * expf(-t * 6.0f); });
        } else return false;
        return true;
    }

    // Procedural loops for emitters (later steps tune them and add more; files in resources/audio replace them).
    bool MakeProceduralLoop(const std::string& name, std::vector<float>& out) {
        std::mt19937 rng(std::hash<std::string>{}(name) & 0xffffffffu);
        std::uniform_real_distribution<float> n(-1.0f, 1.0f);
        if (name == "hum") { // a machine hum: 55 Hz and its harmonics, a slow wobble; whole cycles in 2 s, so it loops as is
            out = Synth(2.0f, [&](float t, float) {
                float s = 0.0f;
                for (int k = 1; k <= 6; ++k) s += sinf(6.2832f * 55.0f * k * t) / k * (k % 2 ? 1.0f : 0.5f);
                return 0.3f * s * (1.0f + 0.1f * sinf(6.2832f * 0.5f * t));
            });
            return true;
        }
        if (name == "test_noise") { // white noise: broadband, so the HRTF's level difference between the ears shows (audio/directions, #1724)
            out = Synth(2.0f, [&](float, float) { return 0.3f * n(rng); });
            return true;
        }
        if (name == "wind") { // low-passed noise with a slowly moving cutoff and gusts
            float lp = 0.0f, lp2 = 0.0f;
            out = SynthLoop(6.0f, 1.0f, [&](float t, float) {
                const float g = 0.5f + 0.25f * sinf(6.2832f * 0.21f * t) + 0.25f * sinf(6.2832f * 0.13f * t + 1.0f);
                lp += (n(rng) - lp) * (0.01f + 0.04f * g);
                lp2 += (lp - lp2) * 0.2f;
                return lp2 * 3.0f * (0.4f + 0.6f * g);
            });
            return true;
        }
        if (name == "water") { // a brook: brown noise and bubbles (short rising chirps)
            float brown = 0.0f, hp = 0.0f, bubF = 0.0f, bubT = 1.0f, bubPh = 0.0f;
            std::uniform_real_distribution<float> u01(0.0f, 1.0f);
            out = SynthLoop(4.0f, 0.5f, [&](float, float) {
                brown = brown * 0.995f + n(rng) * 0.05f;
                hp += (brown - hp) * 0.02f;
                if (u01(rng) < 30.0f / kRate) { bubF = 300.0f + 600.0f * u01(rng); bubT = 0.0f; }
                float b = 0.0f;
                if (bubT < 0.04f) { bubPh += 6.2832f * bubF * (1.0f + 8.0f * bubT) / kRate; b = sinf(bubPh) * (1.0f - bubT / 0.04f) * 0.25f; bubT += 1.0f / kRate; }
                return (brown - hp) * 1.5f + b;
            });
            return true;
        }
        if (name == "gas_hiss") { // (#1472) a cave gas pocket: high-passed noise with a slow, uneven flutter (a leak's hiss)
            float lp = 0.0f;
            out = SynthLoop(3.0f, 0.5f, [&](float t, float) {
                const float x = n(rng);
                lp += (x - lp) * 0.35f;
                const float flutter = 0.7f + 0.2f * sinf(6.2832f * 1.7f * t) + 0.1f * sinf(6.2832f * 4.1f * t + 0.6f);
                return (x - lp) * 0.6f * flutter;
            });
            return true;
        }
        if (AudioSynth_MachineLine(name, (unsigned)(std::hash<std::string>{}(name) & 0xffffffffu), out)) return true; // (#5253)
        if (name.rfind("step_", 0) == 0) return MakeProceduralStep(name.substr(5), out); // (#1240)
        // (#1241) ambience beds (12 s loops of layered wind, birds, crickets, frogs, insects, surf, rain) and thunder
        const unsigned seed = (unsigned)(std::hash<std::string>{}(name) & 0xffffffffu);
        if (AudioBedRecipe r; AudioSynth_BedRecipe(name, r)) { out = AudioSynth_Bed(r, 12.0f, seed); return true; }
        if (name == "thunder_near") { out = AudioSynth_Thunder(1.0f, seed); return true; }
        if (name == "thunder_far") { out = AudioSynth_Thunder(0.0f, seed); return true; }
        if (name == "drip") { out = AudioSynth_Drip(seed); return true; } // (#1242) cave drips
        if (AudioSynth_PlayerCue(name, seed, out)) return true;          // (#5252) the player's cues
        if (AudioSynth_CreatureCue(name, seed, out)) return true;        // (#5255) creature and combat cues, wildlife voices
        if (AudioSynth_Machine(name, seed, out)) return true;            // (#1243) machine hums, the factory bed, cues
        if (AudioSynth_Music(name, seed, out)) return true;              // (#1245) generative music until real pieces exist
        if (AudioSynth_UiCue(name, seed, out)) return true;              // (#5256) the interface's cues
        if (name.rfind("creature_", 0) == 0) {                           // (#1246) creature_<event>_<voice>
            const size_t us = name.find('_', 9);
            if (us != std::string::npos && AudioSynth_Creature(name.substr(9, us - 9), name.substr(us + 1), seed, out)) return true;
        }
        if (AudioSynth_SpellCue(name, seed, out)) return true;             // (#5254) spells, potions, rituals
        return false;
    }

    bool LoadPcmFile(const std::string& path, std::vector<float>& out) {
        Wave w = LoadWave(path.c_str());
        if (!IsWaveValid(w)) return false;
        WaveFormat(&w, kRate, 32, 1);
        out.assign((const float*)w.data, (const float*)w.data + w.frameCount);
        UnloadWave(w);
        return !out.empty();
    }

    bool WantsStream(const std::string& name, const std::string& path) {
        std::string ext = std::filesystem::path(path).extension().string();
        for (char& c : ext) c = (char)tolower((unsigned char)c);
        if (ext == ".wav") return false;
        if (name.rfind("music_", 0) == 0 || name.rfind("bed_", 0) == 0) return true;
        std::error_code ec;
        return std::filesystem::file_size(path, ec) > (1u << 20) && !ec;
    }

    // Pick the next variant for a one-shot: own xorshift32 state only, never the game RNG, no lock, no allocation.
    // Avoids repeating lastVariant when there is more than one variant to choose from.
    int PickVariant(SoundDef& d) {
        if (d.variants.empty()) return -1;
        if (d.variants.size() == 1) { d.lastVariant = 0; return 0; }
        if (d.lastVariant < 0) { d.lastVariant = 0; return 0; } // first pick: base variant, before the RNG runs
        uint32_t x = d.variantRand;
        x ^= x << 13; x ^= x >> 17; x ^= x << 5;
        if (x == 0) x = 0x9E3779B9u;
        d.variantRand = x;
        int pick = (int)(x % d.variants.size());
        if (pick == d.lastVariant) pick = (pick + 1) % (int)d.variants.size();
        d.lastVariant = pick;
        return pick;
    }

    // The PCM and voice length for the next play of a one-shot: the picked variant, or nullptr when there
    // is no pool (the caller then uses d.pcm / d.seconds). Pure selection: no device, no allocation.
    const std::vector<float>* PickVariantPcm(SoundDef& d, float& seconds) {
        const int pick = PickVariant(d);
        if (pick < 0) return nullptr;
        seconds = d.variantSeconds[pick];
        return &d.variants[pick];
    }

    // The variant pool for one entry: the base PCM first (when given), then name_1, name_2, ... from
    // AudioFindVariants (audiomixer.cpp). Returns false, leaving both outputs untouched, when no numbered
    // file loads, so a name without numbered files keeps its single base sound.
    bool LoadVariantPool(const std::string& dir, const char* name, const std::vector<float>* basePcm,
                         std::vector<std::vector<float>>& variants, std::vector<float>& variantSeconds) {
        std::vector<std::string> paths;
        AudioFindVariants(dir, name, paths);
        std::vector<std::vector<float>> numbered;
        for (const std::string& p : paths) {
            std::vector<float> pcm;
            if (!LoadPcmFile(p, pcm)) continue; // skip a file that fails to load, keep the rest
            numbered.push_back(std::move(pcm));
        }
        if (numbered.empty()) return false;
        if (basePcm && !basePcm->empty()) {
            variants.push_back(*basePcm);
            variantSeconds.push_back((float)basePcm->size() / kRate);
        }
        for (std::vector<float>& pcm : numbered) {
            variantSeconds.push_back((float)pcm.size() / kRate);
            variants.push_back(std::move(pcm));
        }
        return true;
    }

    // The asset slot for one entry: a file replaces the procedural sound (or makes a sound that has none).
    void LoadFromFile(SoundDef& d, bool allowStream) {
        const std::string path = AudioFindAsset("resources/audio", d.name.c_str());
        if (path.empty()) {
            // No base file: the numbered variants join any procedural base in the pool; with no base at
            // all they alone make the sound exist (d.pcm falls back to variants[0]).
            if (!LoadVariantPool("resources/audio", d.name.c_str(), d.pcm.empty() ? nullptr : &d.pcm, d.variants, d.variantSeconds)) return;
            if (d.pcm.empty()) {
                d.pcm = d.variants[0];
                d.seconds = d.variantSeconds[0];
            }
            d.fromFile = true;
            return;
        }
        if (allowStream && WantsStream(d.name, path)) {
            Music m = LoadMusicStream(path.c_str());
            if (!IsMusicValid(m)) { LOG_WARN("Audio", "could not stream %s\n", path.c_str()); return; }
            d.music = m;
            d.stream = true;
            d.pcm.clear();
            d.seconds = GetMusicTimeLength(m);
        } else {
            std::vector<float> pcm;
            if (!LoadPcmFile(path, pcm)) { LOG_WARN("Audio", "could not load %s: keeping the procedural sound\n", path.c_str()); return; }
            d.pcm = std::move(pcm);
            d.seconds = (float)d.pcm.size() / kRate;
            // Numbered variants belong to PCM one-shots only, never to a stream.
            LoadVariantPool("resources/audio", d.name.c_str(), &d.pcm, d.variants, d.variantSeconds);
        }
        d.fromFile = true;
        LOG_INFO("Audio", "asset slot: %s is '%s'%s\n", path.c_str(), d.name.c_str(), d.stream ? " (streamed)" : "");
    }

    void StopVoiceRaw(int v) {
        VoiceState& s = vs[v];
        if (s.kind == VKind::Pcm) { StopAudioStream(voiceStream[v]); dsp[v].ring = nullptr; dsp[v].ringEnded.store(false, std::memory_order_relaxed); }
        else if (s.kind == VKind::Stream && s.sound >= 0) {
            SoundDef& d = table[s.sound];
            if (d.musicVoice == v) { StopMusicStream(d.music); d.musicVoice = -1; }
        }
        s = VoiceState{};
    }

    void StartVoice(int v, int sound, bool loop, float pitch, const std::vector<float>* variantPcm = nullptr) {
        StopVoiceRaw(v);
        SoundDef& d = table[sound];
        VoiceState& s = vs[v];
        s.sound = sound;
        if (d.stream) {
            if (d.musicVoice >= 0 && d.musicVoice != v) { // one stream at a time: the newer play wins
                const int old = d.musicVoice;
                mixer.release(old);
                StopVoiceRaw(old);
            }
            d.music.looping = loop;
            StopMusicStream(d.music);  // rewinds
            PlayMusicStream(d.music);
            d.musicVoice = v;
            s.kind = VKind::Stream;
            return;
        }
        VoiceDsp& q = dsp[v];
        q.data = variantPcm ? variantPcm->data() : d.pcm.data();
        q.len = (uint32_t)(variantPcm ? variantPcm->size() : d.pcm.size());
        q.loop = loop;
        q.cursor = 0;
        q.lp = q.lpR = 0.0f;
        q.done.store(false);
        q.alpha.store(1.0f);
        q.blend.store(0.0f);
        q.pan.store(0.5f);
        q.hrtfWeight.store(0.0f);
        hrtfPick.reset(v);
        q.send.store(0.0f);
        q.sendCursor = 0; // (behind the reader: its first block resyncs it)
        q.fifo.clear();
        SteamAudio::ResetVoice(q.fx); // no HRTF tail from the last sound
        SetAudioStreamVolume(voiceStream[v], 0.0f); // set properly right after (ApplyVoice)
        SetAudioStreamPitch(voiceStream[v], pitch);
        PlayAudioStream(voiceStream[v]);
        s.kind = VKind::Pcm;
    }

    // Where a placed voice is now (global); false for a centred one.
    bool VoiceWorldPos(int v, DVec3& pos) {
        const VoiceState& s = vs[v];
        if (s.emitter >= 0) {
            const AudioEmitters::Emitter* em = emitters.get(s.emitter);
            if (!em || !em->positional) return false;
            pos = em->pos;
        } else if (s.positional) pos = Audio_AnchorPos(s.anchor, s.pos);
        else return false;
        return true;
    }

    // (#1020) Recent ray answers, for the guess of a sound that has to wait for its own.
    constexpr double kOcclusionMemoryAge = 5.0; // s
    struct OccMemory {
        double time = -1.0;
        float value = 0.0f;
        DVec3 source{}, listener{};              // global, used in space where there is no body to anchor to
        AudioAnchor sourceAnchor{}, listenerAnchor{};
    };
    OccMemory occMemory[AudioMixer::kVoices];
    int occMemoryNext = 0;

    void RememberOcclusion(const DVec3& src, float value, double now) {
        occMemory[occMemoryNext] = { now, value, src, listener.pos, Audio_AnchorOf(src), Audio_AnchorOf(listener.pos) };
        occMemoryNext = (occMemoryNext + 1) % AudioMixer::kVoices;
    }

    // The newest answer cast from about here to about there; else muffled when the source is under cover and the listener is not.
    float GuessOcclusion(const DVec3& src, double now) {
        const OccMemory* best = nullptr;
        for (const OccMemory& m : occMemory)
            if (m.time >= 0.0 && now - m.time <= kOcclusionMemoryAge && (!best || m.time > best->time)
                && (src - Audio_AnchorPos(m.sourceAnchor, m.source)).length() <= kOcclusionMove
                && (listener.pos - Audio_AnchorPos(m.listenerAnchor, m.listener)).length() <= kOcclusionMove)
                best = &m;
        if (best) return best->value;
        const DVec3 origin = Audio_AnchorPos(worldAnchor, worldScene->origin);
        return worldScene->underCover((src - origin).toFloat()) && !worldScene->underCover((listener.pos - origin).toFloat()) ? 1.0f : 0.0f;
    }

    // (#1020) Whether our own rays occlude this voice, and where it is. Not while Steam Audio occludes (#1293), nor with
    // RAYLIBGAME_AUDIO_OCCLUSION=0, nor beyond the sound's hearing range (silent there: no ray is longer than it).
    bool VoiceUsesOwnRays(int v, DVec3& src) {
        static const bool off = [] { const char* e = getenv("RAYLIBGAME_AUDIO_OCCLUSION"); return e && e[0] == '0'; }();
        const VoiceState& s = vs[v];
        if (off || SteamAudio::Occluding() || !worldScene || s.kind != VKind::Pcm || !VoiceWorldPos(v, src)) return false;
        const AudioEmitters::Emitter* em = s.emitter >= 0 ? emitters.get(s.emitter) : nullptr;
        return (src - listener.pos).length() < (em ? em->att : s.att).maxDistance;
    }

    // Its answer is missing or old, or the source or the listener moved since.
    bool OcclusionStale(const VoiceState& s, const DVec3& src, double now) {
        return s.occTime < 0.0 || now - s.occTime >= kOcclusionPeriod
            || (src - Audio_AnchorPos(s.occSource, src)).length() > kOcclusionMove
            || (listener.pos - Audio_AnchorPos(s.occListener, listener.pos)).length() > kOcclusionMove;
    }

    void CastOcclusionRay(int v, const DVec3& src, double now) {
        PROFILE_SCOPE("audio:occlusion ray");
        VoiceState& s = vs[v];
        const bool first = s.occTime < 0.0;
        const DVec3 origin = Audio_AnchorPos(worldAnchor, worldScene->origin);
        s.occTarget = Audio_OcclusionBlocked(*worldScene, origin, listener.pos, src) ? 1.0f : 0.0f;
        s.occTime = now;
        // An anchor keeps the point on its body (in space there is none: only the time counts).
        s.occSource = Audio_AnchorOf(src);
        s.occListener = Audio_AnchorOf(listener.pos);
        if (first && !s.occGuessed) { s.occ = s.occTarget; s.occGlideTime = now; } // a new sound starts as it is
        RememberOcclusion(src, s.occTarget, now);
    }

    // Audio_Update's rays: the stale voices, as many as the frame's budget has room for.
    void CastDueOcclusionRays(double now) {
        AudioRayBudget::Request due[AudioMixer::kVoices];
        DVec3 src[AudioMixer::kVoices];
        int n = 0;
        for (int v = 0; v < AudioMixer::kVoices; ++v) {
            const VoiceState& s = vs[v];
            if (!mixer.voice(v).active || !VoiceUsesOwnRays(v, src[v]) || !OcclusionStale(s, src[v], now)) continue;
            const bool first = s.occTime < 0.0;
            due[n++] = { v, first, first ? mixer.voice(v).start : s.occTime };
        }
        occlusionBudget.Run(due, due + n, [&](int v) { CastOcclusionRay(v, src[v], now); });
    }

    // (#1020) The floor under "new sounds first": the refresh that has waited longest, if more than kOcclusionOverdue,
    // is cast as a budget frame starts, before any sound played in it. One a frame.
    void CastOverdueOcclusionRay(double now) {
        int oldest = -1;
        DVec3 src, at;
        for (int v = 0; v < AudioMixer::kVoices; ++v) {
            const double t = vs[v].occTime;
            if (t < 0.0 || now - t <= kOcclusionPeriod + kOcclusionOverdue || (oldest >= 0 && t >= vs[oldest].occTime)
                || !mixer.voice(v).active || !VoiceUsesOwnRays(v, at)) continue;
            oldest = v;
            src = at;
        }
        if (oldest >= 0) occlusionBudget.TryCast([&] { CastOcclusionRay(oldest, src, now); });
    }

    // (#1020) How occluded a voice is (0 free .. 1 behind something), gliding to its last ray's answer. A sound just
    // played casts its first ray here if the frame has room; else it starts at a guess and a later Audio_Update casts it.
    float VoiceOcclusion(int v, double now) {
        VoiceState& s = vs[v];
        DVec3 src;
        if (!VoiceUsesOwnRays(v, src)) return 0.0f;
        if (s.occTime < 0.0 && !s.occGuessed && !occlusionBudget.TryCast([&] { CastOcclusionRay(v, src, now); })) {
            s.occGuessed = true;
            s.occ = s.occTarget = GuessOcclusion(src, now);
            s.occGlideTime = now;
        }
        s.occ += (s.occTarget - s.occ) * std::min(1.0f, (float)(now - s.occGlideTime) * kOcclusionGlide);
        s.occGlideTime = now;
        return s.occ;
    }

    // Has a value moved enough from the one raylib holds to hand it over again? Only then is `held` updated: a slow
    // change (a distant river while walking up: under 1e-4 a frame) adds up to a step and is not lost (#6210).
    bool Moved(float value, float& held, float eps) {
        if (fabsf(value - held) <= eps) return false;
        held = value;
        return true;
    }

    // The mixer's own spatialisation for a voice: no HRTF, so the panner (and behind model) apply. An emitter's
    // attenuation is e->att, the same one VoiceSpatial's e->spatial was computed with.
    AudioSpatial OwnSpatial(int v) {
        const VoiceState& s = vs[v];
        if (s.emitter >= 0) if (const AudioEmitters::Emitter* e = emitters.get(s.emitter); e && e->positional) {
            AudioListener l = listener; l.hrtf = false;
            return Audio_Spatialize(l, e->pos, e->att);
        }
        if (!s.positional) return Audio_Spatialize2D(listener);
        AudioListener l = listener; l.hrtf = false;
        return Audio_Spatialize(l, Audio_AnchorPos(s.anchor, s.pos), s.att);
    }

    void ApplyVoice(int v, float gainIn, const AudioSpatial& sp, float pitch, const AudioSpatial& own, float hrtfW) {
        VoiceState& s = vs[v];
        // (#1310) A one-shot at a place gets its distance gain here (an emitter's voice volume has it already).
        float gain = s.emitter >= 0 ? gainIn : gainIn * sp.gain;
        const bool placed = s.positional || (s.emitter >= 0 && emitters.get(s.emitter) && emitters.get(s.emitter)->positional);
        if (steam && placed && sp.gain > 1e-6f) {
            // The direct effect covers distance air absorption and occlusion, not the head-shadow behind factor.
            // own.gain and sp.gain share the distance gain, so their ratio is that factor only; blend it by
            // (1 - hrtfW) so a fading voice does not jump at the HRTF boundary.
            gain *= 1.0f + (own.gain / sp.gain - 1.0f) * (1.0f - hrtfW);
        }
        const AudioOcclusion occ = Audio_OcclusionFor(VoiceOcclusion(v, GetTime()));
        float alpha = AudioOnePoleAlpha(std::min(sp.cutoffHz, occ.cutoffHz), (float)kRate);
        if (steam && placed) {
            // Behind-only dullness, no second distance low-pass on top of Steam's air absorption.
            const float behindAlpha = AudioOnePoleAlpha(std::min(own.behindCutoffHz, occ.cutoffHz), (float)kRate);
            alpha = hrtfW * alpha + (1.0f - hrtfW) * behindAlpha;
        }
        if (reverbLive && s.kind == VKind::Pcm) {
            // (#1294) The reverb send: the room's wet level, the sound's level with only half its distance loss (a
            // room's reverb is about as loud anywhere in it). Not for UI and music, nor for centred ambience beds.
            const AudioBus bus = mixer.voice(v).bus;
            const bool placed = s.positional || (s.emitter >= 0 && emitters.get(s.emitter) && emitters.get(s.emitter)->positional);
            const bool sends = bus != AudioBus::UI && bus != AudioBus::Music && (placed || bus != AudioBus::Ambience);
            const float dist = placed ? std::max(sp.gain, 1e-3f) : 1.0f;
            dsp[v].send.store(sends ? std::min(1.0f, SteamAudio::ReverbWet() * gain / sqrtf(dist)) : 0.0f, std::memory_order_relaxed);
        }
        s.openGain = gain;
        gain *= occ.gain; // (#1020) after the send: the reverb's level does not change with it
        if (s.kind == VKind::Pcm) {
            if (Moved(gain, s.gain, 1e-4f)) SetAudioStreamVolume(voiceStream[v], gain);
            if (!steam && Moved(sp.pan, s.pan, 1e-3f)) SetAudioStreamPan(voiceStream[v], sp.pan); // with Steam Audio the callback pans
            if (Moved(pitch, s.pitch, 1e-4f)) SetAudioStreamPitch(voiceStream[v], pitch);
            if (Moved(alpha, s.alpha, 1e-4f)) dsp[v].alpha.store(alpha, std::memory_order_relaxed);
            if (steam) { // (#1292) the direction, how much is spatialised, air absorption by distance
                VoiceDsp& q = dsp[v];
                const bool placed = s.positional || (s.emitter >= 0 && emitters.get(s.emitter) && emitters.get(s.emitter)->positional);
                q.dir[0].store(sp.dir.x, std::memory_order_relaxed);
                q.dir[1].store(sp.dir.y, std::memory_order_relaxed);
                q.dir[2].store(sp.dir.z, std::memory_order_relaxed);
                q.blend.store(placed ? sp.blend : 0.0f, std::memory_order_relaxed);
                q.pan.store(own.pan, std::memory_order_relaxed);
                q.hrtfWeight.store(hrtfW, std::memory_order_relaxed);
                float air[3];
                AudioAirAbsorption(placed ? sp.distance : 0.0f, kAirScale, air);
                for (int k = 0; k < 3; ++k) q.air[k].store(air[k], std::memory_order_relaxed);
            }
        } else if (s.kind == VKind::Stream) {
            Music& m = table[s.sound].music;
            if (Moved(gain, s.gain, 1e-4f)) SetMusicVolume(m, gain);
            if (Moved(pitch, s.pitch, 1e-4f)) SetMusicPitch(m, pitch);
        }
    }

    void ApplyVoice(int v, float gainIn, const AudioSpatial& sp, float pitch) {
        ApplyVoice(v, gainIn, sp, pitch, OwnSpatial(v), hrtfPick.weight(v));
    }

    AudioSpatial VoiceSpatial(int v) {
        const VoiceState& s = vs[v];
        if (s.emitter >= 0) if (const AudioEmitters::Emitter* e = emitters.get(s.emitter)) return e->spatial;
        return s.positional ? Audio_Spatialize(listener, Audio_AnchorPos(s.anchor, s.pos), s.att) : Audio_Spatialize2D(listener);
    }

    // Audio_Update's voices: the due rays, then every voice's gain, pan and pitch.
    void UpdateVoices(double now) {
        CastDueOcclusionRays(now);
        if (steam) {
            float dist[AudioMixer::kVoices];
            bool want[AudioMixer::kVoices];
            for (int v = 0; v < AudioMixer::kVoices; ++v) {
                const bool positional = vs[v].positional || (vs[v].emitter >= 0 && emitters.get(vs[v].emitter) && emitters.get(vs[v].emitter)->positional);
                want[v] = mixer.voice(v).active && positional;
                dist[v] = want[v] ? VoiceSpatial(v).distance : 0.0f;
            }
            const float dt = lastPickTime ? (float)std::min(0.1, std::max(0.0, now - lastPickTime)) : 0.016f;
            hrtfPick.Update(dist, want, AudioMixer::kVoices, dt);
            lastPickTime = now;
        }
        for (int v = 0; v < AudioMixer::kVoices; ++v) {
            if (!mixer.voice(v).active) { if (vs[v].kind != VKind::None) StopVoiceRaw(v); continue; }
            float pitch = mixer.voice(v).pitch;
            if (vs[v].emitter >= 0) if (const AudioEmitters::Emitter* em = emitters.get(vs[v].emitter)) pitch = em->pitch;
            ApplyVoice(v, mixer.gain(v), VoiceSpatial(v), pitch, OwnSpatial(v), hrtfPick.weight(v));
        }
        // The next frame starts here: a sound played before the next update casts from a full budget, and that update's
        // refreshes get what is left.
        occlusionBudget.BeginFrame();
        CastOverdueOcclusionRay(now);
    }

    void PlayOneShot(int sound, AudioBus bus, AudioPriority priority, float volume, float pitch, const DVec3* pos, const AudioAttenuation& att) {
        if (sound < 0 || sound >= (int)table.size() || table[sound].missing) return;
        if (pos && Audio_Spatialize(listener, *pos, att).gain <= 0.0f) return; // out of earshot: no voice spent
        SoundDef& d = table[sound];
        Subtitles_OnSound(d.name, pos, listener); // caption before voice allocation: a dropped one-shot still captions
        if (captionOnly) return;
        float len = d.seconds;
        const std::vector<float>* variantPcm = PickVariantPcm(d, len); // before mixer.play: the pick sets the voice length
        const int v = mixer.play(GetTime(), sound, bus, priority, volume, pitch, len);
        if (v < 0) return; // dropped: every voice holds a higher priority
        StartVoice(v, sound, false, pitch, variantPcm);
        vs[v].emitter = -1;
        vs[v].positional = pos != nullptr;
        if (pos) { vs[v].pos = *pos; vs[v].anchor = Audio_AnchorOf(*pos); vs[v].att = att; }
        ApplyVoice(v, mixer.gain(v), VoiceSpatial(v), mixer.voice(v).pitch, OwnSpatial(v),
                   pos ? hrtfPick.startWeight(v) : hrtfPick.weight(v));
    }

    bool V2Ready() { return ready && Audio_V2(); }
    bool CaptionsReady() { return Audio_V2() && (ready || captionOnly); }
    // (#1244) A playing loop keeps its caption up (it has no start to report), decided by distance alone: not by whether
    // a voice was won, the buses or the master, so a loop still captions without a device. Not when nearly silent.
    void CaptionEmitters() {
        for (int e = 0; e < AudioEmitters::kMax; ++e) {
            const AudioEmitters::Emitter* em = emitters.get(e);
            if (em && em->playing && em->volume * em->spatial.gain > 0.02f && em->sound >= 0 && em->sound < (int)table.size())
                Subtitles_OnSound(table[em->sound].name, em->positional ? &em->pos : nullptr, listener);
        }
    }
}

// (#1003) The procedural dispatch, opened up so Audio_HasProcedural can ask it (the anonymous namespace above
// otherwise hides it from the rest of the file).
namespace {
    bool MakeProceduralLoop(const std::string& name, std::vector<float>& out);
}

namespace { bool forceQueries = false, failDevice = false; int inactiveCount = 0, deviceFailures = 0, playCount = 0; }

bool Audio_Active() {
    const bool active = Audio_V2() && (ready || forceQueries);
    if (!active) ++inactiveCount;
    return active;
}
bool Audio_CaptionsWanted() { return Audio_V2() && (ready || captionOnly) && Subtitles_Level() != SubtitleLevel::Off; }
void Audio_DebugForceQueries(bool on) { forceQueries = on; }
void Audio_DebugFailDevice(bool on) { failDevice = on; }
int Audio_DebugInactiveCount() { return inactiveCount; }

bool Audio_V2Wanted(const char* env) { return !(env && env[0] == '0'); }

bool Audio_V2() {
    static const bool on = Audio_V2Wanted(getenv("RAYLIBGAME_AUDIO_V2"));
    return on;
}

const char* Audio_SfxName(Sfx s) {
    static const char* kNames[] = { "dig", "build", "craft", "jump", "pickup", "error", "fanfare" };
    if ((int)s >= kOwnSfx && (int)s < (int)Sfx::Count) return kBorrowed[(int)s - kOwnSfx].name;
    return (int)s < kOwnSfx ? kNames[(int)s] : "?";
}

AudioBus Audio_SfxBus(Sfx s) {
    switch (s) {
        case Sfx::Craft: case Sfx::Error: case Sfx::Fanfare: return AudioBus::UI;
        default: return AudioBus::Effects; // dig, build, jump, pickup: tool and world feedback
    }
}

AudioPriority Audio_SfxPriority(Sfx s) {
    if ((int)s >= kOwnSfx && (int)s < (int)Sfx::Count) s = kBorrowed[(int)s - kOwnSfx].synth; // (#6722) as before the split
    switch (s) {
        case Sfx::Dig: return AudioPriority::Low;      // many a second while digging
        case Sfx::Fanfare: return AudioPriority::High;
        default: return AudioPriority::Normal;
    }
}

void Audio_Init() {
    captionOnly = false;
#if RAYLIBGAME_HEADLESS_PLATFORM
    if (!failDevice) return; // the Linux dedicated server build: no audio device at all (#1238)
#endif
    if (Headless()) return; // --host / --headless: a server never plays a sound
    if (!failDevice) InitAudioDevice();
    if (failDevice || !IsAudioDeviceReady()) {
        ++deviceFailures;
        LOG_WARN("Audio", "no audio device: no sound\n");
        if (Audio_V2()) { // caption-only: names only, so sounds still caption without a device
            Subtitles_Load();
            captionOnly = true;
            table.clear();
            for (int i = 0; i < (int)Sfx::Count; ++i) {
                SoundDef d;
                d.name = Audio_SfxName((Sfx)i);
                d.missing = false;
                table.push_back(std::move(d));
            }
        }
        return;
    }
    std::vector<float> pcm[(int)Sfx::Count];
    MakeProceduralSfx(pcm);
    if (Audio_V2()) {
        Subtitles_Load(); // (#1244)
        table.clear();
        for (int i = 0; i < (int)Sfx::Count; ++i) {
            SoundDef d;
            d.name = Audio_SfxName((Sfx)i);
            d.pcm = std::move(pcm[i]);
            LoadFromFile(d, false);
            d.seconds = (float)d.pcm.size() / kRate;
            table.push_back(std::move(d));
        }
        // (#1292) Steam Audio when its library is there: every voice stereo, through HRTF; else our own panning.
        steam = SteamAudio::Load();
        for (int v = 0; v < AudioMixer::kVoices && steam; ++v)
            if (!(dsp[v].fx = SteamAudio::CreateVoice(v))) {
                LOG_WARN("Audio", "steam audio: a voice's effects could not be made: using the fallback panning\n");
                for (int k = 0; k < v; ++k) { SteamAudio::DestroyVoice(dsp[k].fx); dsp[k].fx = nullptr; }
                SteamAudio::Shutdown();
                steam = false;
            }
        listener.hrtf = steam;
        if (steam) SteamAudio::StartSimulation(); // (#1293) occlusion and transmission (RAYLIBGAME_AUDIO_OCCLUSION=0: off)
        for (int v = 0; v < AudioMixer::kVoices; ++v) {
            voiceStream[v] = LoadAudioStream(kRate, 32, steam ? 2 : 1);
            SetAudioStreamCallback(voiceStream[v], kCallbacks[v]);
        }
        if (steam && SteamAudio::ReverbOn()) { // (#1294) the reverb's own stream, always playing (silent when dry)
            reverbStream = LoadAudioStream(kRate, 32, 2);
            SetAudioStreamCallback(reverbStream, ReverbCallback);
            PlayAudioStream(reverbStream);
            reverbLive = true;
        }
        SetMasterVolume(1.0f); // the master volume is a bus gain in v2 (the mixer applies it per voice)
        LOG_INFO("Audio", "audio v2: %d voices, buses, positional sound, emitters and the asset slot (RAYLIBGAME_AUDIO_V2); steam audio: %s\n",
                 AudioMixer::kVoices, SteamAudio::Status());
    } else {
        for (int i = 0; i < (int)Sfx::Count; ++i) sounds[i] = SoundFromPcm(pcm[i]);
        SetMasterVolume(masterVolume);
    }
    mixer.setBusVolume(AudioBus::Master, masterVolume);
    ready = true;
}

void Audio_Shutdown() {
    if (captionOnly) { captionOnly = false; table.clear(); return; }
    if (!ready) return;
    if (Audio_V2()) {
        for (int v = 0; v < AudioMixer::kVoices; ++v) { StopVoiceRaw(v); UnloadAudioStream(voiceStream[v]); }
        if (reverbLive) { StopAudioStream(reverbStream); UnloadAudioStream(reverbStream); reverbLive = false; }
        for (SoundDef& d : table) if (d.stream) UnloadMusicStream(d.music);
        table.clear();
        for (PcmSource& s : pcmSources) { s.used = false; s.voice = -1; s.ring.Reset(); }
        for (VoiceDsp& q : dsp) { q.ring = nullptr; q.ringEnded.store(false); }
        for (VoiceDsp& q : dsp) { SteamAudio::DestroyVoice(q.fx); q.fx = nullptr; } // the streams are gone: no callback runs
        SteamAudio::Shutdown();
        worldScene.reset();
        steam = false;
    } else {
        for (Sound& s : sounds) UnloadSound(s);
    }
    CloseAudioDevice();
    ready = false;
}

void Audio_Update() {
    if (captionOnly) { // no device: resolve places and caption by distance alone; no mixer, voices, occlusion or Steam Audio
        for (int e = 0; e < AudioEmitters::kMax; ++e) {
            AudioEmitters::Emitter* em = emitters.get(e);
            if (!em) continue;
            DVec3 pg, vg;
            if (emFramed[e]) { if (Frames_ToGlobal(emFrame[e], pg, vg)) em->pos = pg; }
            else if (emAnchor[e].body) em->pos = Audio_AnchorPos(emAnchor[e], em->pos);
            em->spatial = em->positional ? Audio_Spatialize(listener, em->pos, em->att) : Audio_Spatialize2D(listener);
        }
        CaptionEmitters();
        return;
    }
    if (!V2Ready()) return;
    PROFILE_SCOPE("audio:update");
    const double now = GetTime();
    static double last = now;
    const float dt = (float)std::min(0.25, std::max(0.0, now - last));
    last = now;
    // Finished one-shots (the callback reached the end; a stream stopped) are free again; streams are fed.
    for (int v = 0; v < AudioMixer::kVoices; ++v) {
        const AudioMixer::Voice& vo = mixer.voice(v);
        if (!vo.active) continue;
        if (vs[v].kind == VKind::Pcm && dsp[v].done.load(std::memory_order_relaxed)) {
            if (dsp[v].ring) for (PcmSource& s : pcmSources) if (s.voice == v) s.voice = -1; // (#3206) source ended
            mixer.release(v);
        }
        else if (vs[v].kind == VKind::Stream) {
            Music& m = table[vs[v].sound].music;
            UpdateMusicStream(m);
            if (!IsMusicStreamPlaying(m) && now - vo.start > 0.1) mixer.release(v);
        }
    }
    // Emitters: places in a body's frame follow the body; then voices are taken and given back.
    // (#1724) Every placed sound is resolved to global here, at the listener's instant: the ground turns under a global
    // position kept as it was set (about 100 m/s on this planet), so it would drift west.
    for (int e = 0; e < AudioEmitters::kMax; ++e) {
        AudioEmitters::Emitter* em = emitters.get(e);
        if (!em) continue;
        DVec3 pg, vg;
        if (emFramed[e]) { if (Frames_ToGlobal(emFrame[e], pg, vg)) em->pos = pg; }
        else if (emAnchor[e].body) em->pos = Audio_AnchorPos(emAnchor[e], em->pos);
    }
    actions.clear();
    emitters.update(mixer, listener, now, dt, actions);
    CaptionEmitters();
    for (const AudioEmitters::Action& a : actions) {
        if (a.kind == AudioEmitters::Action::Stop) { if (vs[a.voice].emitter == a.emitter) StopVoiceRaw(a.voice); }
        else if (const AudioEmitters::Emitter* em = emitters.get(a.emitter)) {
            StartVoice(a.voice, em->sound, true, em->pitch);
            vs[a.voice].emitter = a.emitter;
        }
    }
    mixer.update(now, dt);
    UpdateVoices(now);
    // (#1293) The occlusion simulation: where each placed voice is, the listener, the world snapshot.
    if (SteamAudio::Simulating() && worldScene) {
        PROFILE_SCOPE("audio:occlusion inputs");
        SteamAudio::SimVoice sv[SteamAudio::kMaxVoices];
        for (int v = 0; v < AudioMixer::kVoices; ++v) {
            if (!mixer.voice(v).active || vs[v].kind != VKind::Pcm) continue;
            DVec3 pos;
            if (VoiceWorldPos(v, pos)) sv[v] = { true, pos };
        }
        const float ahead[3] = { listener.forward.x, listener.forward.y, listener.forward.z }, up[3] = { listener.up.x, listener.up.y, listener.up.z };
        SteamAudio::SetSimInputs(worldScene, listener.pos, ahead, up, sv);
    }
}

void Audio_SetWorld(Scene& world) {
    // (#1293) A fresh snapshot of the ground and parts around the listener four times a second, or after 4 m: for Steam
    // Audio's simulation, or else our own occlusion rays (#1020).
    if (!V2Ready()) return;
    static double lastTime = -1e9;
    static DVec3 lastPos{ 1e30, 1e30, 1e30 };
    const double now = GetTime();
    if (now - lastTime < 0.25 && (listener.pos - lastPos).length() < 4.0) return;
    PROFILE_SCOPE("audio:scene snapshot");
    lastTime = now;
    lastPos = listener.pos;
    worldScene = AudioScene_Snapshot(world, listener.pos);
    worldAnchor = Audio_AnchorOf(listener.pos);
}

// ---- Our own occlusion (#1020) ----

AudioOcclusion Audio_OcclusionFor(float amount) {
    const float a = std::clamp(amount, 0.0f, 1.0f);
    // The cutoff falls evenly in octaves, the gain linearly.
    return { 1.0f - 0.65f * a, kAudioNoFilterHz * powf(1500.0f / kAudioNoFilterHz, a) };
}

bool Audio_OcclusionBlocked(const AudioScene& scene, const DVec3& originNow, const DVec3& listenerGlobal, const DVec3& src) {
    const Vector3 from = (listenerGlobal - originNow).toFloat();
    const Vector3 to = (src - originNow).toFloat();
    const Vector3 d = { to.x - from.x, to.y - from.y, to.z - from.z };
    const float len = sqrtf(d.x * d.x + d.y * d.y + d.z * d.z);
    if (len <= 0.0f) return false;
    return scene.anyHit(from, { d.x / len, d.y / len, d.z / len }, 0.0f, len, &from);
}

int Audio_TestPlayCount() { return playCount; } // (#4024)
void Audio_PlayOn(Sfx s, AudioBus bus, AudioPriority priority, float volume, float pitch) {
    ++playCount; // (#4024) count the request even when no device is ready
    if ((!ready && !captionOnly) || (int)s < 0 || (int)s >= (int)Sfx::Count) return;
    if (!Audio_V2()) {
        Sound& snd = sounds[(int)s];
        SetSoundVolume(snd, volume);
        SetSoundPitch(snd, pitch);
        PlaySound(snd);
        return;
    }
    PROFILE_SCOPE("audio:play");
    PlayOneShot((int)s, bus, priority, volume, pitch, nullptr, {});
}

void Audio_Play(Sfx s, float volume, float pitch) {
    Audio_PlayOn(s, Audio_SfxBus(s), Audio_SfxPriority(s), volume, pitch);
}

// ---- Positional sound and emitters (#1239) ----

void Audio_SetListener(const DVec3& posGlobal, Vector3 forward, Vector3 up) {
    listener.pos = posGlobal;
    listener.forward = forward;
    listener.up = up;
}

const AudioListener& Audio_GetListener() { return listener; }
void Audio_SetMuffle(float cutoffHz) { listener.muffleHz = std::max(0.0f, cutoffHz); }

int Audio_Sound(const char* name) {
    if (!Audio_V2() || !name || !*name) return -1;
    for (int i = 0; i < (int)table.size(); ++i)
        if (table[i].name == name) return table[i].missing ? -1 : i;
    if (captionOnly) { // name only: captions need the name, not PCM
        if (AudioFindAsset("resources/audio", name).empty() && !Audio_HasProcedural(name)) return -1;
        SoundDef d;
        d.name = name;
        d.missing = false;
        table.push_back(std::move(d));
        return (int)table.size() - 1;
    }
    if (!ready) return -1;
    SoundDef d;
    d.name = name;
    LoadFromFile(d, true);
    if (!d.fromFile) {
        if (MakeProceduralLoop(d.name, d.pcm)) d.seconds = (float)d.pcm.size() / kRate;
        else { d.missing = true; LOG_WARN("Audio", "no sound '%s' (no file in resources/audio, no procedural one)\n", name); }
    }
    table.push_back(std::move(d));
    return table.back().missing ? -1 : (int)table.size() - 1;
}

bool Audio_HasProcedural(const char* name) {
    if (!name || !*name) return false;
    std::vector<float> scratch; // the dispatch is the single source of truth: never a copied name list
    return MakeProceduralLoop(name, scratch);
}

void Audio_PlayAt(Sfx s, const DVec3& posGlobal, float volume, float pitch, const AudioAttenuation& att) {
    if ((!ready && !captionOnly) || (int)s < 0 || (int)s >= (int)Sfx::Count) return;
    if (!Audio_V2()) { // the old engine: 2D, quieter with distance
        const float g = AudioDistanceGain((float)(posGlobal - listener.pos).length(), att);
        if (g > 0.0f) Audio_PlayOn(s, Audio_SfxBus(s), Audio_SfxPriority(s), volume * g, pitch);
        return;
    }
    PROFILE_SCOPE("audio:play");
    PlayOneShot((int)s, Audio_SfxBus(s), Audio_SfxPriority(s), volume, pitch, &posGlobal, att);
}

void Audio_PlaySound(int sound, AudioBus bus, AudioPriority priority, float volume, float pitch) {
    if (CaptionsReady()) PlayOneShot(sound, bus, priority, volume, pitch, nullptr, {});
}

void Audio_PlaySoundAt(int sound, const DVec3& posGlobal, AudioBus bus, AudioPriority priority, float volume, float pitch, const AudioAttenuation& att) {
    if (CaptionsReady()) PlayOneShot(sound, bus, priority, volume, pitch, &posGlobal, att);
}

int Audio_EmitterCreate(int sound, AudioBus bus, AudioPriority priority, const AudioAttenuation& att, bool positional) {
    if (!CaptionsReady() || sound < 0 || sound >= (int)table.size() || table[sound].missing) return -1;
    const int e = emitters.create(sound, bus, priority, att, positional && !table[sound].stream); // streams play centred
    if (e >= 0) { emFramed[e] = false; emAnchor[e] = {}; }
    return e;
}

void Audio_EmitterDestroy(int e) {
    if (!CaptionsReady() || e < 0) return;
    const int v = emitters.destroy(mixer, e);
    if (v >= 0 && vs[v].emitter == e) StopVoiceRaw(v);
    if (e < AudioEmitters::kMax) { emFramed[e] = false; emAnchor[e] = {}; }
}

void Audio_EmitterSetPosition(int e, const DVec3& posGlobal) {
    if (AudioEmitters::Emitter* em = CaptionsReady() ? emitters.get(e) : nullptr) { em->pos = posGlobal; emFramed[e] = false; emAnchor[e] = Audio_AnchorOf(posGlobal); }
}

void Audio_EmitterSetFrame(int e, const FramePos& p) {
    if (AudioEmitters::Emitter* em = CaptionsReady() ? emitters.get(e) : nullptr) {
        emFrame[e] = p;
        emFramed[e] = true;
        DVec3 pg, vg;
        if (Frames_ToGlobal(p, pg, vg)) em->pos = pg;
    }
}

void Audio_EmitterSetPlaying(int e, bool playing) {
    if (AudioEmitters::Emitter* em = CaptionsReady() ? emitters.get(e) : nullptr) em->playing = playing;
}

void Audio_EmitterSetVolume(int e, float volume) {
    if (AudioEmitters::Emitter* em = CaptionsReady() ? emitters.get(e) : nullptr) em->volume = std::clamp(volume, 0.0f, 4.0f);
}

void Audio_EmitterSetPitch(int e, float pitch) {
    if (AudioEmitters::Emitter* em = CaptionsReady() ? emitters.get(e) : nullptr) em->pitch = std::clamp(pitch, 0.05f, 8.0f);
}

void Audio_EmitterStats(int& count, int& voiced) {
    count = emitters.count();
    voiced = emitters.voiced();
}

// ---- Volumes ----

void Audio_SetMasterVolume(float v) {
    masterVolume = v < 0.0f ? 0.0f : (v > 1.0f ? 1.0f : v);
    mixer.setBusVolume(AudioBus::Master, masterVolume);
    if (ready && !Audio_V2()) SetMasterVolume(masterVolume);
}

float Audio_GetMasterVolume() { return masterVolume; }

void Audio_SetBusVolume(AudioBus b, float v) {
    if (b == AudioBus::Master) Audio_SetMasterVolume(v);
    else mixer.setBusVolume(b, v);
}

float Audio_GetBusVolume(AudioBus b) { return b == AudioBus::Master ? masterVolume : mixer.busVolume(b); }

void Audio_DuckFor(double seconds) {
    if (V2Ready()) mixer.duckFor(GetTime(), seconds);
}

AudioMixer::Stats Audio_Stats() { return mixer.stats(); }
const AudioMixer& Audio_Mixer() { return mixer; }

float Audio_SoundSeconds(int sound) { return sound >= 0 && sound < (int)table.size() ? table[sound].seconds : 0.0f; }
bool Audio_SoundFromFile(int sound) { return sound >= 0 && sound < (int)table.size() && table[sound].fromFile; }

const char* Audio_SpatialBackend() {
    static std::string s;
    if (!V2Ready()) return Audio_V2() ? "off (no audio device)" : "off (the old engine)";
    s = (steam ? std::string("steam audio ") : std::string("own panning; steam audio ")) + SteamAudio::Status();
    if (SteamAudio::Simulating()) { // (#1293)
        const SteamAudio::SimStats st = SteamAudio::GetSimStats();
        char buf[160];
        int occluded = 0;
        for (float o : st.occlusion) occluded += o < 0.99f ? 1 : 0;
        snprintf(buf, sizeof buf, "\nocclusion: %lld runs, %.2f ms (max %.2f), %d sources, %d occluded", st.ticks, st.lastMs, st.maxMs, st.sources, occluded);
        s += buf;
        if (reverbLive) { // (#1294)
            snprintf(buf, sizeof buf, "\nreverb: enclosed %.0f%%, mean %.1f m, RT60 %.2f/%.2f/%.2f s, wet %.2f",
                     st.enclosure * 100.0f, st.meanDistance, st.rt60[0], st.rt60[1], st.rt60[2], st.wet);
            s += buf;
        }
    }
    return s.c_str();
}

// ---- Test hooks (#1724) ----

void Audio_DebugLR(bool on) { debugLR.store(on); }

void Audio_SetRayTimeBudget(bool on) { occlusionBudget.SetTimed(on); }
void Audio_DebugOwnOcclusion(bool on) { SteamAudio::DebugBypassOcclusion(on); }

float Audio_DebugVoiceGain(int voice) { return V2Ready() && voice >= 0 && voice < AudioMixer::kVoices ? vs[voice].gain : -1.0f; }

int Audio_DebugEmitterVoice(int e) {
    const AudioEmitters::Emitter* em = V2Ready() ? emitters.get(e) : nullptr;
    return em && em->voice >= 0 && mixer.voice(em->voice).active && mixer.voice(em->voice).seq == em->voiceSeq ? em->voice : -1;
}

bool Audio_DebugVoiceLR(int voice, float* l, float* r, bool reset) {
    if (!V2Ready() || !steam || voice < 0 || voice >= AudioMixer::kVoices) return false;
    VoiceDsp& d = dsp[voice];
    const uint32_t n = d.dbgN.load();
    if (n == 0) return false;
    if (l) *l = sqrtf(d.dbgL.load() / (float)n);
    if (r) *r = sqrtf(d.dbgR.load() / (float)n);
    if (reset) d.dbgClear.store(true);
    return true;
}

// ---- Generated PCM sources (#3206) ----
// The slot pool is static (a ring is never freed), so a voice callback still draining one after Stop cannot touch freed memory.

namespace {
    // The voice a source plays on, or -1 when it ended, was stolen by a louder sound, or was never placed.
    int LiveSourceVoice(int src) {
        if (src < 0 || src >= AudioMixer::kVoices || !pcmSources[src].used) return -1;
        const int v = pcmSources[src].voice;
        if (v >= 0 && mixer.voice(v).active && vs[v].srcSlot == src && dsp[v].ring == &pcmSources[src].ring) return v;
        pcmSources[src].voice = -1;
        return -1;
    }
}

int Audio_PcmSourceCreate(AudioBus bus, AudioPriority priority, const AudioAttenuation& att, const DVec3* pos, const char* caption) {
    if (!V2Ready()) return -1;
    if (pos && Audio_Spatialize(listener, *pos, att).gain <= 0.0f) return -1; // out of earshot: no voice spent
    int slot = -1;
    for (int i = 0; i < AudioMixer::kVoices && slot < 0; ++i) if (!pcmSources[i].used) slot = i;
    if (slot < 0) return -1;
    const int v = BeginRingVoice(GetTime(), slot, bus, priority, pos, att);
    if (v < 0) return -1;
    SetAudioStreamVolume(voiceStream[v], 0.0f); // set properly right after (ApplyVoice)
    SetAudioStreamPitch(voiceStream[v], 1.0f);
    PlayAudioStream(voiceStream[v]);
    ApplyVoice(v, mixer.gain(v), VoiceSpatial(v), mixer.voice(v).pitch);
    if (caption && caption[0]) Subtitles_Event(caption, false, pos, listener);
    return slot;
}

int Audio_PcmSourcePush(int src, const float* samples, int n, bool endOfStream) {
    const int v = LiveSourceVoice(src);
    if (v < 0 || n < 0 || (!samples && n > 0)) return 0;
    const int written = n > 0 ? pcmSources[src].ring.Push(samples, n) : 0;
    if (endOfStream) dsp[v].ringEnded.store(true, std::memory_order_release);
    return written;
}

uint64_t Audio_PcmSourceUnderruns(int src) {
    if (src < 0 || src >= AudioMixer::kVoices || !pcmSources[src].used) return 0;
    return pcmSources[src].ring.Underruns(); // not LiveSourceVoice: still readable after the stream ended
}

void Audio_PcmSourceSetPosition(int src, const DVec3& posGlobal) {
    const int v = LiveSourceVoice(src);
    if (v < 0) return;
    vs[v].positional = true;
    vs[v].pos = posGlobal;
    vs[v].anchor = Audio_AnchorOf(posGlobal);
}

void Audio_PcmSourceStop(int src) {
    if (src < 0 || src >= AudioMixer::kVoices || !pcmSources[src].used) return;
    StopRingSource(src);
}

void Audio_PcmSourceDestroy(int src) {
    if (src < 0 || src >= AudioMixer::kVoices || !pcmSources[src].used) return;
    StopRingSource(src);
    pcmSources[src].used = false;
}

// ---- Anchors (#1724) ----

AudioAnchor Audio_AnchorOf(const DVec3& g) {
    AudioAnchor a;
    Planetoid* best = nullptr;
    double bestD = 1e300;
    for (Planetoid* p : Planetoid::All()) {
        if (!p || !p->field || p->vehicle) continue;
        const double reach = (double)p->field->maxRadius() * p->scale + 3000.0; // on or near it
        const double d = (g - p->worldPos).length();
        if (d < reach && d < bestD) { best = p; bestD = d; }
    }
    if (!best) return a; // in space: global
    a.body = best->id;
    a.local = best->toLocalD(g);
    return a;
}

DVec3 Audio_AnchorPos(const AudioAnchor& a, const DVec3& fallback) {
    if (!a.body) return fallback;
    const Planetoid* b = Planetoid::find(a.body);
    return b ? b->toWorldD(a.local) : fallback;
}

DVec3 Audio_DebugEmitterPos(int e) {
    const AudioEmitters::Emitter* em = V2Ready() ? emitters.get(e) : nullptr;
    return em ? em->pos : DVec3{};
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#1003): the procedural registry ----
#include "unit_helpers.h"

TEST(Audio, PlayCountTracksRequests) {
    const int before = Audio_TestPlayCount();
    Audio_Play(Sfx::Error, 0.5f);
    EXPECT_EQ(Audio_TestPlayCount(), before + 1);
}

TEST(AudioRegistry, HasProceduralTrueForDispatchNames) {
    const char* yes[] = { "hum", "test_noise", "wind", "water", "gas_hiss",
        "step_stone", "step_water", "bed_forest_day", "bed_cold", "bed_shore", "bed_rain",
        "thunder_near", "thunder_far", "drip", "hum_fire", "mech_gears", "machine_click",
        "music_pad_day", "music_danger", "creature_idle_beast", "creature_telegraph_construct" };
    for (const char* n : yes) EXPECT_TRUE(Audio_HasProcedural(n)) << n;
}

TEST(AudioRegistry, HasProceduralFalseForUnknownNames) {
    EXPECT_FALSE(Audio_HasProcedural(nullptr));
    EXPECT_FALSE(Audio_HasProcedural(""));
    EXPECT_FALSE(Audio_HasProcedural("no_such_sound"));
    EXPECT_FALSE(Audio_HasProcedural("step_marble"));
    EXPECT_FALSE(Audio_HasProcedural("bed_nonsense"));
    EXPECT_FALSE(Audio_HasProcedural("machine_nope"));
    EXPECT_FALSE(Audio_HasProcedural("creature_idle_dragon"));
}

#include <fstream>
#include <set>
#include <sstream>

TEST(AudioRegistry, DataFileNamesResolveToProceduralOrAsset) {
    // (#1003) Every name the shipped data files ask for must resolve, so a typo fails here instead of logging
    // "no sound" at runtime (Audio_Sound).
    std::vector<std::string> names;
    {
        std::ifstream f("resources/data/ambience.txt");
        if (!f.is_open()) GTEST_SKIP() << "run from the repo root";
        std::string line;
        while (std::getline(f, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back(); // CRLF checkouts
            const size_t first = line.find_first_not_of(" \t");
            if (first == std::string::npos || line[first] == '#') continue; // blank and comment lines carry no names
            std::stringstream ss(line);
            std::string token;
            std::vector<std::string> tokens;
            while (ss >> token) tokens.push_back(token);
            if (tokens.empty()) continue;
            if (tokens[0].rfind("@", 0) == 0 && tokens.size() > 1) names.push_back(tokens[1]); // "@rain bed_rain": the layer's sound is token 1
            else if (tokens.size() > 2) { names.push_back(tokens[1]); names.push_back(tokens[2]); } // "biome day night volume"
        }
    }
    {
        std::ifstream f("resources/data/music.txt");
        if (!f.is_open()) GTEST_SKIP() << "run from the repo root";
        std::string line;
        while (std::getline(f, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            const size_t first = line.find_first_not_of(" \t");
            if (first == std::string::npos || line[first] == '#') continue;
            std::stringstream ss(line);
            std::string kind, name;
            if (!(ss >> kind >> name)) continue;
            if (kind != "piece") continue; // "piece <name> <places...>": the places are biomes, not sounds
            names.push_back(name);
        }
    }
    ASSERT_FALSE(names.empty()) << "no sound names read from the data files";
    for (const std::string& name : names)
        EXPECT_TRUE(Audio_HasProcedural(name.c_str()) || !AudioFindAsset("resources/audio", name.c_str()).empty())
            << "unresolved sound name: " << name;
}

TEST(AudioRegistry, BorrowedEffectsKeepTheSynthUnderTheirOwnName) {
    std::vector<float> pcm[(int)Sfx::Count];
    MakeProceduralSfx(pcm);
    std::set<std::string> names;
    for (int i = 0; i < (int)Sfx::Count; ++i) EXPECT_TRUE(names.insert(Audio_SfxName((Sfx)i)).second) << Audio_SfxName((Sfx)i);
    for (const Borrowed& b : kBorrowed) {
        EXPECT_STREQ(Audio_SfxName(b.sfx), b.name) << "row out of Sfx's order";
        EXPECT_FALSE(pcm[(int)b.sfx].empty()) << b.name;
        EXPECT_EQ(pcm[(int)b.sfx], pcm[(int)b.synth]) << b.name;
        EXPECT_EQ(Audio_SfxPriority(b.sfx), Audio_SfxPriority(b.synth)) << b.name;
        EXPECT_EQ(Audio_SfxBus(b.sfx), Audio_SfxBus(b.synth)) << b.name;
        EXPECT_FALSE(Audio_HasProcedural(b.name)) << "taken by a named sound: " << b.name;
        // None has a recording today; drop a name from this check when it gets one.
        EXPECT_EQ(AudioFindAsset("resources/audio", b.name), "") << b.name;
    }
}

TEST(AudioRegistry, PickVariantNeverRepeatsImmediately) {
    SoundDef d;
    d.variants.assign(3, std::vector<float>(1, 0.0f));
    int prev = -1;
    for (int i = 0; i < 200; ++i) {
        const int pick = PickVariant(d);
        EXPECT_GE(pick, 0);
        EXPECT_LT(pick, 3);
        EXPECT_NE(pick, prev);
        prev = pick;
    }
}

TEST(AudioRegistry, PickVariantSingleAndNone) {
    SoundDef d;
    EXPECT_EQ(PickVariant(d), -1);
    d.variants.assign(1, std::vector<float>(1, 0.0f));
    EXPECT_EQ(PickVariant(d), 0);
    EXPECT_EQ(PickVariant(d), 0);
}

TEST(AudioRegistry, VariantPoolLoadAndPick) {
    const std::string dir = UnitTest::ScratchDir();
    auto writeWav = [&](const std::string& path, int samples, int16_t value) {
        FILE* fp = fopen(path.c_str(), "wb");
        ASSERT_NE(fp, nullptr);
        const uint32_t dataBytes = (uint32_t)samples * 2;
        char hdr[44] = {};
        std::memcpy(hdr, "RIFF", 4);
        uint32_t u32 = 36 + dataBytes; std::memcpy(hdr + 4, &u32, 4);
        std::memcpy(hdr + 8, "WAVEfmt ", 8);
        u32 = 16; std::memcpy(hdr + 16, &u32, 4);
        uint16_t u16 = 1; std::memcpy(hdr + 20, &u16, 2); // PCM
        u16 = 1; std::memcpy(hdr + 22, &u16, 2);           // mono
        u32 = 44100; std::memcpy(hdr + 24, &u32, 4);
        u32 = 44100 * 2; std::memcpy(hdr + 28, &u32, 4);
        u16 = 2; std::memcpy(hdr + 32, &u16, 2);
        u16 = 16; std::memcpy(hdr + 34, &u16, 2);
        std::memcpy(hdr + 36, "data", 4);
        u32 = dataBytes; std::memcpy(hdr + 40, &u32, 4);
        ASSERT_EQ(fwrite(hdr, 1, 44, fp), 44u);
        for (int i = 0; i < samples; ++i) ASSERT_EQ(fwrite(&value, 2, 1, fp), 1u);
        fclose(fp);
    };
    writeWav(dir + "/dig.wav", 441, 8192);
    writeWav(dir + "/dig_1.wav", 882, 16384);
    writeWav(dir + "/dig_2.wav", 1323, -24576);
    SoundDef d;
    d.name = "dig";
    ASSERT_TRUE(LoadPcmFile(dir + "/dig.wav", d.pcm));
    ASSERT_TRUE(LoadVariantPool(dir, "dig", &d.pcm, d.variants, d.variantSeconds));
    ASSERT_EQ(d.variants.size(), 3u);
    ASSERT_EQ(d.variantSeconds.size(), 3u);
    EXPECT_EQ(d.variants[0].size(), 441u);
    EXPECT_EQ(d.variants[1].size(), 882u);
    EXPECT_EQ(d.variants[2].size(), 1323u);
    EXPECT_FLOAT_EQ(d.variantSeconds[0], 441.0f / kRate);
    EXPECT_FLOAT_EQ(d.variantSeconds[1], 882.0f / kRate);
    EXPECT_FLOAT_EQ(d.variantSeconds[2], 1323.0f / kRate);
    EXPECT_NEAR(d.variants[0][0], 0.25f, 1e-3f);
    EXPECT_NEAR(d.variants[1][0], 0.5f, 1e-3f);
    EXPECT_NEAR(d.variants[2][0], -0.75f, 1e-3f);
    const float amp[3] = { 0.25f, 0.5f, -0.75f };
    int prev = -1;
    bool seen[3] = {};
    for (int i = 0; i < 200; ++i) {
        float len = -1.0f;
        const std::vector<float>* picked = PickVariantPcm(d, len);
        ASSERT_NE(picked, nullptr);
        int idx = -1;
        for (int k = 0; k < 3; ++k) if (picked == &d.variants[k]) idx = k;
        ASSERT_GE(idx, 0) << "pick must be a pool entry, not d.pcm";
        EXPECT_FLOAT_EQ(len, d.variantSeconds[idx]);
        EXPECT_NEAR((*picked)[0], amp[idx], 1e-3f);
        EXPECT_NE(idx, prev);
        seen[idx] = true;
        prev = idx;
    }
    EXPECT_TRUE(seen[0] && seen[1] && seen[2]);
    // Only dig_1 added beside a base: the pool is base + dig_1 and the picks alternate.
    const std::string only = dir + "/only";
    std::filesystem::create_directories(only);
    writeWav(only + "/dig_1.wav", 882, 16384);
    SoundDef e;
    e.name = "dig";
    e.pcm.assign(100, 0.125f);
    ASSERT_TRUE(LoadVariantPool(only, "dig", &e.pcm, e.variants, e.variantSeconds));
    ASSERT_EQ(e.variants.size(), 2u);
    EXPECT_EQ(e.variants[0], e.pcm);
    EXPECT_EQ(e.variants[1].size(), 882u);
    for (int i = 0; i < 20; ++i) {
        float len = -1.0f;
        const std::vector<float>* picked = PickVariantPcm(e, len);
        ASSERT_NE(picked, nullptr);
        EXPECT_EQ(picked, &e.variants[i % 2]);
        EXPECT_FLOAT_EQ(len, e.variantSeconds[i % 2]);
    }
}

TEST(AudioRegistry, RecordedFilesLoad) {
    if (!std::filesystem::exists("resources/audio")) GTEST_SKIP() << "run from the repo root";
    int files = 0;
    for (const auto& e : std::filesystem::directory_iterator("resources/audio")) {
        if (e.path().extension() != ".wav") continue;
        std::vector<float> pcm;
        EXPECT_TRUE(LoadPcmFile(e.path().string(), pcm)) << e.path().string();
        ++files;
    }
    EXPECT_GE(files, 1);
}

TEST(AudioOcclusion, MapsFreeToOpenAndBlockedToQuietAndDull) {
    const AudioOcclusion open = Audio_OcclusionFor(0.0f), half = Audio_OcclusionFor(0.5f), shut = Audio_OcclusionFor(1.0f);
    EXPECT_FLOAT_EQ(open.gain, 1.0f);
    EXPECT_FLOAT_EQ(open.cutoffHz, kAudioNoFilterHz);
    EXPECT_NEAR(shut.gain, 0.35f, 1e-6f);
    EXPECT_NEAR(shut.cutoffHz, 1500.0f, 0.5f);
    EXPECT_LT(half.gain, open.gain);
    EXPECT_GT(half.gain, shut.gain);
    EXPECT_LT(half.cutoffHz, open.cutoffHz);
    EXPECT_GT(half.cutoffHz, shut.cutoffHz);
    EXPECT_FLOAT_EQ(Audio_OcclusionFor(-1.0f).gain, 1.0f);
    EXPECT_FLOAT_EQ(Audio_OcclusionFor(2.0f).gain, shut.gain);
}

TEST(AudioPcmSource, EmptyRingIsSilenceAndEndsWhenDrained) {
    const int v = BeginRingVoice(0.0, 0, AudioBus::Effects, AudioPriority::Normal, nullptr, {});
    ASSERT_GT(v, -1);
    float in[3] = { 0.5f, 0.5f, 0.5f };
    ASSERT_EQ(3, dsp[v].ring->Push(in, 3));
    float out[4] = {};
    FillVoice(dsp[v], out, 4);
    EXPECT_FLOAT_EQ(out[0], 0.5f);
    EXPECT_FLOAT_EQ(out[1], 0.5f);
    EXPECT_FLOAT_EQ(out[2], 0.5f);
    EXPECT_FLOAT_EQ(out[3], 0.0f);
    EXPECT_FALSE(dsp[v].done.load());
    EXPECT_GE(dsp[v].ring->Underruns(), 1u);
    dsp[v].ringEnded.store(true);
    float o2[1] = { 9.0f };
    FillVoice(dsp[v], o2, 1);
    EXPECT_TRUE(dsp[v].done.load());
    EXPECT_FLOAT_EQ(o2[0], 0.0f);
    StopRingSource(0);
    pcmSources[0].used = false;
}
TEST(AudioPcmSource, ToneThroughTheVoicePathAndPlacedLeftPansLeft) {
    const DVec3 left{ -10, 0, 0 }, right{ 10, 0, 0 };
    listener = AudioListener{};
    const int v = BeginRingVoice(0.0, 0, AudioBus::Effects, AudioPriority::Normal, &left, {});
    ASSERT_GT(v, -1);
    std::vector<float> tone(64);
    for (size_t i = 0; i < tone.size(); ++i) tone[i] = 0.5f * sinf(0.3f * (float)i);
    ASSERT_EQ(64, dsp[v].ring->Push(tone.data(), 64));
    float out[64] = {};
    FillVoice(dsp[v], out, 64);
    EXPECT_NEAR(out[10], tone[10], 0.1f); // one-pole smoothing at alpha 1: passes the tone
    EXPECT_GT(VoiceSpatial(v).pan, 0.9f);  // raylib: 1 = left
    vs[v].pos = right; vs[v].anchor = Audio_AnchorOf(right); // what Audio_PcmSourceSetPosition does
    EXPECT_LT(VoiceSpatial(v).pan, 0.1f);
    StopRingSource(0);
    pcmSources[0].used = false;
}

TEST(AudioPcmSource, StopFreesTheVoiceAndTheSlot) {
    const int v = BeginRingVoice(0.0, 1, AudioBus::Effects, AudioPriority::Normal, nullptr, {});
    ASSERT_GT(v, -1);
    EXPECT_TRUE(mixer.voice(v).active);
    EXPECT_EQ(v, pcmSources[1].voice);
    StopRingSource(1);
    EXPECT_FALSE(mixer.voice(v).active);
    EXPECT_EQ(-1, pcmSources[1].voice);
    EXPECT_EQ(nullptr, dsp[v].ring);
    EXPECT_EQ(-1, vs[v].srcSlot);
    EXPECT_EQ(0, pcmSources[1].ring.Available());
    pcmSources[1].used = false;
}

TEST(AudioSwitch, V2IsOnUnlessTheValueStartsWithZero) {
    EXPECT_TRUE(Audio_V2Wanted(nullptr));
    EXPECT_TRUE(Audio_V2Wanted(""));
    EXPECT_TRUE(Audio_V2Wanted("1"));
    EXPECT_FALSE(Audio_V2Wanted("0"));
}

// No device: Audio_Init's failure path, forced. Nothing becomes ready and v2 calls are no-ops.
TEST(AudioNoDevice, InitFailureLeavesEverythingOff) {
    ASSERT_FALSE(ready);
    const int before = deviceFailures;
    Audio_DebugFailDevice(true);
    Audio_Init();
    Audio_DebugFailDevice(false);
    EXPECT_EQ(before + 1, deviceFailures);
    EXPECT_FALSE(ready);
    EXPECT_FALSE(Audio_Active());
    EXPECT_GE(Audio_Sound("water"), 0);
    const int ec = Audio_EmitterCreate(0, AudioBus::Ambience, AudioPriority::Low);
    EXPECT_GE(ec, 0);
    if (ec >= 0) Audio_EmitterDestroy(ec);
    EXPECT_EQ(-1, Audio_PcmSourceCreate(AudioBus::Effects, AudioPriority::Normal));
    Audio_Play(Sfx::Dig);
    Audio_PlayAt(Sfx::Build, DVec3{});
    Audio_PlaySound(0, AudioBus::Effects, AudioPriority::Normal);
    Audio_EmitterSetPlaying(0, true);
    Audio_EmitterDestroy(0);
    Audio_DuckFor(1.0);
    Audio_Update();
    Audio_Shutdown();
    EXPECT_EQ(0, Audio_Stats().active);
    EXPECT_STREQ(Audio_V2() ? "off (no audio device)" : "off (the old engine)", Audio_SpatialBackend());
}

TEST(AudioNoDevice, LoopCaptionWithoutDeviceAndWithoutVoice) {
    Subtitles_SetLevel(SubtitleLevel::All);
    Audio_DebugFailDevice(true);
    Audio_Init();
    Audio_DebugFailDevice(false);
    const int id = Audio_Sound("hum_lv");
    const int e = Audio_EmitterCreate(id, AudioBus::Machines, AudioPriority::Low, {}, true);
    ASSERT_GE(e, 0);
    Subtitles_Remove("Machine humming");
    Audio_EmitterSetPlaying(e, true);
    Audio_Update();
    EXPECT_TRUE(Subtitles_DebugLine("Machine humming", nullptr, nullptr));
    Audio_EmitterDestroy(e);
    Audio_Shutdown();
    Subtitles_SetLevel(SubtitleLevel::Important);
}

TEST(AudioNoDevice, OneShotCaptionWithoutDevice) {
    Subtitles_SetLevel(SubtitleLevel::All);
    Audio_DebugFailDevice(true);
    Audio_Init();
    Audio_DebugFailDevice(false);
    const int id = Audio_Sound("machine_stall");
    ASSERT_GE(id, 0);
    Subtitles_Remove("Machine stalled");
    Audio_PlaySound(id, AudioBus::Effects, AudioPriority::Normal, 1.0f, 1.0f);
    EXPECT_TRUE(Subtitles_DebugLine("Machine stalled", nullptr, nullptr));
    Audio_Shutdown();
    Subtitles_SetLevel(SubtitleLevel::Important);
}

TEST(AudioNoDevice, CaptionsWantedWithoutDevice) {
    Subtitles_SetLevel(SubtitleLevel::All);
    Audio_DebugFailDevice(true);
    Audio_Init();
    Audio_DebugFailDevice(false);
    EXPECT_FALSE(Audio_Active());
    EXPECT_TRUE(Audio_CaptionsWanted());
    Subtitles_SetLevel(SubtitleLevel::Off);
    EXPECT_FALSE(Audio_CaptionsWanted());
    Audio_Shutdown();
    Subtitles_SetLevel(SubtitleLevel::Important);
}

TEST(AudioNoDevice, RowOnlyNameWithoutDeviceReturnsMinusOne) {
    Audio_DebugFailDevice(true);
    Audio_Init();
    Audio_DebugFailDevice(false);
    EXPECT_GE(Audio_Sound("machine_stall"), 0); // captioned control: has a procedural synth
    EXPECT_EQ(-1, Audio_Sound("scav_shout")); // row-only name: no file, no procedural synth
    Audio_Shutdown();
}

// Steam Audio's library missing: Load is pointed at a name that does not exist, so it takes its real failure path even
// where the library is installed. No voice effects, reverb or simulation; the panner path plays.
TEST(AudioNoSteamAudio, MissingLibraryFallsBack) {
    SteamAudio::Shutdown();
    SteamAudio::DebugLibraryName("phonon-forced-missing");
    const bool loaded = SteamAudio::Load(true);
    SteamAudio::DebugLibraryName(nullptr);
    EXPECT_FALSE(loaded);
    EXPECT_FALSE(SteamAudio::Active());
    EXPECT_NE(std::string::npos, std::string(SteamAudio::Status()).find("not found (phonon-forced-missing"));
    EXPECT_EQ(nullptr, SteamAudio::CreateVoice(0));
    SteamAudio::ResetVoice(nullptr);
    SteamAudio::DestroyVoice(nullptr);
    EXPECT_FALSE(SteamAudio::StartSimulation());
    EXPECT_FALSE(SteamAudio::Occluding()); // so the mixer's own ray occludes (#1020)
    EXPECT_FALSE(SteamAudio::ReverbOn());
    SteamAudio::Shutdown();
    std::vector<float> tone(1024, 0.5f);
    static VoiceDsp d; // fx stays null, as when the library is missing
    d.data = tone.data();
    d.len = (uint32_t)tone.size();
    d.loop = true;
    float out[2 * AudioBlockFifo::kBlock] = {};
    FillVoiceStereo(d, out, AudioBlockFifo::kBlock);
    EXPECT_FLOAT_EQ(0.5f, out[0]);
    EXPECT_FLOAT_EQ(0.5f, out[1]);
    d.data = nullptr;
}

// Mixer cost probe: CPU time of our per-voice DSP for all 32 voices, per second of audio. Prints, never fails on time;
// only an optimised build's numbers mean anything. raylib's own resampling and summing are not in it.
TEST(AudioMixCost, AllVoicesPerSecondOfAudio) {
    constexpr int kSeconds = 10, kChunk = 441; // 10 ms periods
    std::vector<float> noise(kRate);
    std::mt19937 rng(7);
    std::uniform_real_distribution<float> n(-0.5f, 0.5f);
    for (float& x : noise) x = n(rng);
    std::unique_ptr<VoiceDsp[]> voices(new VoiceDsp[AudioMixer::kVoices]);
    auto reset = [&] {
        for (int v = 0; v < AudioMixer::kVoices; ++v) {
            VoiceDsp& d = voices[v];
            d.data = noise.data(); d.len = (uint32_t)noise.size(); d.loop = true; d.cursor = 0;
            d.alpha.store(0.5f);
        }
    };
    float out[2 * kChunk] = {};
    float sink = 0.0f;
    auto run = [&](bool stereo) {
        reset();
        const auto t0 = std::chrono::steady_clock::now();
        for (int c = 0; c < kSeconds * kRate / kChunk; ++c)
            for (int v = 0; v < AudioMixer::kVoices; ++v) {
                if (stereo) FillVoiceStereo(voices[v], out, kChunk); else FillVoice(voices[v], out, kChunk);
                sink += out[0];
            }
        return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count() / kSeconds;
    };
    printf("mix cost, panner path, %d voices: %.3f ms CPU per second of audio\n", AudioMixer::kVoices, run(false));
    if (!SteamAudio::Load(true)) {
        printf("mix cost, steam audio path: not measured (%s)\n", SteamAudio::Status());
    } else {
        for (int v = 0; v < AudioMixer::kVoices; ++v) {
            voices[v].fx = SteamAudio::CreateVoice(v);
            EXPECT_NE(nullptr, voices[v].fx);
            voices[v].blend.store(1.0f);
            voices[v].hrtfWeight.store(1.0f); // measure the HRTF path, not the panner
            voices[v].dir[0].store(0.6f); voices[v].dir[2].store(-0.8f);
        }
        printf("mix cost, steam audio HRTF path, %d voices (no occlusion simulation, no reverb): %.3f ms CPU per second of audio\n",
               AudioMixer::kVoices, run(true));
        for (int v = 0; v < AudioMixer::kVoices; ++v) { SteamAudio::DestroyVoice(voices[v].fx); voices[v].fx = nullptr; }
        SteamAudio::Shutdown();
    }
    EXPECT_TRUE(std::isfinite(sink));
}

// (#1020) The ray budget, with a clock that only the fake rays advance.
namespace {
    struct FakeRays {
        double t = 0.0, cost = 0.0;
        std::vector<int> cast;
        AudioRayBudget budget{ [this] { return t; } };
        std::vector<int> Frame(std::vector<AudioRayBudget::Request> due) {
            cast.clear();
            budget.BeginFrame();
            budget.Run(due.data(), due.data() + due.size(), [this](int v) { cast.push_back(v); t += cost; });
            return cast;
        }
    };
    std::vector<AudioRayBudget::Request> OldVoices(int n) {
        std::vector<AudioRayBudget::Request> r;
        for (int v = 0; v < n; ++v) r.push_back({ v, false, (double)v });
        return r;
    }
}

TEST(AudioRayBudget, CheapRaysStopAtTheCap) {
    FakeRays f;
    f.cost = 0.00001;
    EXPECT_EQ((int)f.Frame(OldVoices(20)).size(), AudioRayBudget::kMaxRays);
}

TEST(AudioRayBudget, StopsOnceTheTimeIsSpent) {
    FakeRays f;
    f.cost = 0.0002; // the third ray passes 0.5 ms
    EXPECT_EQ(f.Frame(OldVoices(20)), (std::vector<int>{ 0, 1, 2 }));
}

TEST(AudioRayBudget, CastsAtLeastOneHoweverSlow) {
    FakeRays f;
    f.cost = 0.002;
    EXPECT_EQ(f.Frame(OldVoices(3)), (std::vector<int>{ 0 }));
    EXPECT_EQ(f.Frame(OldVoices(3)), (std::vector<int>{ 0 }));
}

TEST(AudioRayBudget, TheRestCarryOverLongestWaitingFirst) {
    FakeRays f;
    f.cost = 0.0003; // two a frame
    std::vector<AudioRayBudget::Request> due = OldVoices(5);
    for (const std::vector<int>& want : { std::vector<int>{ 0, 1 }, std::vector<int>{ 2, 3 }, std::vector<int>{ 4, 0 } }) {
        const std::vector<int> got = f.Frame(due);
        EXPECT_EQ(got, want);
        for (int v : got) due[v].since += 100.0; // answered: now the latest
    }
}

TEST(AudioRayBudget, NewSoundsGoBeforeAnyRefresh) {
    FakeRays f;
    f.cost = 0.002; // one a frame
    std::vector<AudioRayBudget::Request> due = OldVoices(30);
    due.push_back({ 31, true, 1001.0 });
    due.push_back({ 30, true, 1000.0 });
    EXPECT_EQ(f.Frame(due), (std::vector<int>{ 30 }));
    due.pop_back();
    EXPECT_EQ(f.Frame(due), (std::vector<int>{ 31 }));
}

// Every voice of a full mixer waiting and every ray slow: each is cast once in kVoices frames, in turn (533 ms at 60 fps).
TEST(AudioRayBudget, RoundRobinAtTheVoiceCap) {
    FakeRays f;
    f.cost = 0.002;
    constexpr int n = AudioMixer::kVoices;
    std::vector<AudioRayBudget::Request> due = OldVoices(n);
    std::vector<int> last(n, -1);
    int longest = 0;
    for (int frame = 0; frame < 3 * n; ++frame) {
        const std::vector<int> got = f.Frame(due);
        ASSERT_EQ(got.size(), 1u);
        const int v = got[0];
        EXPECT_EQ(v, frame % n);
        longest = std::max(longest, frame - last[v]);
        last[v] = frame;
        due[v].since = 1000.0 + frame;
    }
    EXPECT_EQ(longest, n);
}

TEST(AudioRayBudget, UntimedCountsRaysOnly) {
    FakeRays f;
    f.cost = 0.002;
    f.budget.SetTimed(false);
    EXPECT_EQ((int)f.Frame(OldVoices(20)).size(), AudioRayBudget::kMaxRays);
}

TEST(AudioRayBudget, RaysAtPlayTimeShareTheFrame) {
    FakeRays f;
    f.cost = 0.0003;
    f.budget.BeginFrame();
    const auto ray = [&] { f.t += f.cost; };
    EXPECT_TRUE(f.budget.TryCast(ray));
    EXPECT_TRUE(f.budget.TryCast(ray));
    EXPECT_FALSE(f.budget.TryCast(ray));
    f.budget.BeginFrame();
    EXPECT_TRUE(f.budget.TryCast(ray));
}

// (#6210) A distant river's gain and low-pass move by under the threshold each frame: the steps add up.
TEST(AudioVoice, SlowChangesReachTheStream) {
    listener = AudioListener{};
    const int v = BeginRingVoice(0.0, 0, AudioBus::Ambience, AudioPriority::Low, nullptr, {});
    ASSERT_GT(v, -1);
    const AudioStream was = voiceStream[v];
    voiceStream[v] = {}; // no device: raylib ignores an empty stream
    AudioSpatial sp;
    sp.cutoffHz = 2000.0f;
    ApplyVoice(v, 0.001f, sp, 1.0f);
    ApplyVoice(v, 0.00105f, sp, 1.0f);
    EXPECT_FLOAT_EQ(vs[v].gain, 0.001f); // under a step: raylib still holds the first
    for (int k = 2; k <= 400; ++k) {
        sp.cutoffHz = 2000.0f + 0.5f * (float)k; // under 1e-4 of alpha a frame
        ApplyVoice(v, 0.001f + 0.00005f * (float)k, sp, 1.0f);
    }
    EXPECT_NEAR(vs[v].gain, 0.021f, 1e-4f);
    EXPECT_NEAR(dsp[v].alpha.load(), AudioOnePoleAlpha(2200.0f, (float)kRate), 1e-4f);
    voiceStream[v] = was;
    StopRingSource(0);
    pcmSources[0].used = false;
}

// (#1020) A sound that finds the frame's rays spent starts at a guess and fades to its ray's answer.
TEST(AudioOcclusionVoice, GuessesWhenTheBudgetIsSpentThenFadesToTheRay) {
    listener = AudioListener{};
    worldScene = std::make_shared<AudioScene>(); // no bodies: every ray is free, nothing is under cover
    worldAnchor = {};
    for (OccMemory& m : occMemory) m = {};
    occlusionBudget.SetTimed(false);
    occlusionBudget.BeginFrame();
    for (int i = 0; i < AudioRayBudget::kMaxRays; ++i) occlusionBudget.TryCast([] {});
    const DVec3 at{ 10, 0, 0 };
    RememberOcclusion(at, 1.0f, 100.0); // a sound here was blocked a moment ago
    const int v = BeginRingVoice(0.0, 0, AudioBus::Effects, AudioPriority::Normal, &at, {});
    ASSERT_GT(v, -1);
    EXPECT_FLOAT_EQ(VoiceOcclusion(v, 100.0), 1.0f);
    EXPECT_FLOAT_EQ(VoiceOcclusion(v, 100.016), 1.0f); // still waiting: the value is kept
    occlusionBudget.BeginFrame();
    CastOcclusionRay(v, at, 100.032);
    const float next = VoiceOcclusion(v, 100.032);
    EXPECT_GT(next, 0.6f); // no jump
    EXPECT_LT(next, 1.0f);
    EXPECT_NEAR(VoiceOcclusion(v, 101.0), 0.0f, 1e-6f);
    // Beyond its hearing range a sound casts no ray.
    DVec3 src;
    EXPECT_TRUE(VoiceUsesOwnRays(v, src));
    vs[v].att.maxDistance = 5.0f;
    EXPECT_FALSE(VoiceUsesOwnRays(v, src));
    StopRingSource(0);
    pcmSources[0].used = false;
    worldScene.reset();
    occlusionBudget.SetTimed(true);
}

// (#1020) Refreshes that spend an update's rays leave a sound played before the next update its own ray.
TEST(AudioOcclusionVoice, ANewSoundAfterTheUpdateCastsItsOwnRay) {
    listener = AudioListener{};
    worldScene = std::make_shared<AudioScene>();
    worldAnchor = {};
    for (OccMemory& m : occMemory) m = {};
    occlusionBudget.SetTimed(false);
    occlusionBudget.BeginFrame();
    constexpr int n = AudioRayBudget::kMaxRays;
    const DVec3 at{ 10, 0, 0 };
    int old[n];
    for (int i = 0; i < n; ++i) {
        old[i] = BeginRingVoice(0.0, i, AudioBus::Effects, AudioPriority::Normal, &at, {});
        ASSERT_GT(old[i], -1);
        CastOcclusionRay(old[i], at, 100.0);
    }
    UpdateVoices(101.0); // every old answer is due: the update casts all it may
    for (int i = 0; i < n; ++i) EXPECT_DOUBLE_EQ(vs[old[i]].occTime, 101.0);
    const int v = BeginRingVoice(0.0, n, AudioBus::Effects, AudioPriority::Normal, &at, {});
    ASSERT_GT(v, -1);
    VoiceOcclusion(v, 101.01);
    EXPECT_DOUBLE_EQ(vs[v].occTime, 101.01);
    EXPECT_FALSE(vs[v].occGuessed);
    for (int i = 0; i <= n; ++i) {
        StopRingSource(i);
        pcmSources[i].used = false;
    }
    worldScene.reset();
    occlusionBudget.SetTimed(true);
    occlusionBudget.BeginFrame();
}

// (#1020) New sounds that spend every frame's rays do not hold an old sound's refresh off for good.
TEST(AudioOcclusionVoice, AnOverdueRefreshGoesAheadOfAFloodOfNewSounds) {
    listener = AudioListener{};
    worldScene = std::make_shared<AudioScene>();
    worldAnchor = {};
    for (OccMemory& m : occMemory) m = {};
    occlusionBudget.SetTimed(false);
    occlusionBudget.BeginFrame();
    constexpr int kOld = 2, kNew = AudioRayBudget::kMaxRays;
    constexpr double dt = 0.0625, floorAge = kOcclusionPeriod + kOcclusionOverdue;
    const DVec3 at{ 10, 0, 0 };
    int old[kOld];
    double last[kOld];
    for (int i = 0; i < kOld; ++i) {
        old[i] = BeginRingVoice(0.0, i, AudioBus::Effects, AudioPriority::Normal, &at, {});
        ASSERT_GT(old[i], -1);
        CastOcclusionRay(old[i], at, 100.0);
        last[i] = 100.0;
    }
    occlusionBudget.BeginFrame();
    int refreshes = 0;
    for (int frame = 1; frame <= 64; ++frame) {
        const double now = 100.0 + frame * dt;
        for (int i = kOld; i < kOld + kNew; ++i) {
            const int v = BeginRingVoice(0.0, i, AudioBus::Effects, AudioPriority::Normal, &at, {});
            ASSERT_GT(v, -1);
            VoiceOcclusion(v, now);
        }
        UpdateVoices(now);
        int cast = 0;
        for (int i = 0; i < kOld; ++i) {
            EXPECT_LE(now - last[i], floorAge + kOld * dt) << "voice " << i;
            if (vs[old[i]].occTime == last[i]) continue;
            EXPECT_GT(now - last[i], floorAge); // the new sounds left it no other ray
            last[i] = vs[old[i]].occTime;
            ++cast;
        }
        EXPECT_LE(cast, 1) << "frame " << frame;
        refreshes += cast;
        for (int i = kOld; i < kOld + kNew; ++i) {
            StopRingSource(i);
            pcmSources[i].used = false;
        }
    }
    EXPECT_GE(refreshes, 2 * kOld);
    for (int i = 0; i < kOld; ++i) {
        StopRingSource(i);
        pcmSources[i].used = false;
    }
    worldScene.reset();
    occlusionBudget.SetTimed(true);
    occlusionBudget.BeginFrame();
}

TEST(AudioPcmSource, EmptyEndOfStreamPushEndsTheStream) {
    const int v = BeginRingVoice(0.0, 0, AudioBus::Effects, AudioPriority::Normal, nullptr, {});
    ASSERT_GT(v, -1);
    pcmSources[0].used = true;
    EXPECT_EQ(0, Audio_PcmSourcePush(0, nullptr, 0, true));
    EXPECT_TRUE(dsp[v].ringEnded.load());
    float out[1] = { 9.0f };
    FillVoice(dsp[v], out, 1);
    EXPECT_TRUE(dsp[v].done.load());
    EXPECT_EQ(0u, Audio_PcmSourceUnderruns(0));
    StopRingSource(0);
    pcmSources[0].used = false;
}

TEST(AudioPcmSource, UnderrunsMatchOnBothMixerPaths) {
    const int mono = BeginRingVoice(0.0, 0, AudioBus::Effects, AudioPriority::Normal, nullptr, {});
    const int stereo = BeginRingVoice(0.0, 1, AudioBus::Effects, AudioPriority::Normal, nullptr, {});
    ASSERT_GT(mono, -1);
    ASSERT_GT(stereo, -1);
    float out[2 * 100] = {};
    for (int call = 0; call < 7; ++call) { // 700 frames starved: three 256-sample blocks
        FillVoice(dsp[mono], out, 100);
        FillVoiceStereo(dsp[stereo], out, 100);
    }
    EXPECT_EQ(3u, Audio_PcmSourceUnderruns(0));
    EXPECT_EQ(3u, Audio_PcmSourceUnderruns(1));
    dsp[mono].ringEnded.store(true);
    dsp[stereo].ringEnded.store(true);
    for (int call = 0; call < 7; ++call) { // after the end of the stream silence is not an underrun
        FillVoice(dsp[mono], out, 100);
        FillVoiceStereo(dsp[stereo], out, 100);
    }
    EXPECT_EQ(3u, Audio_PcmSourceUnderruns(0));
    EXPECT_EQ(3u, Audio_PcmSourceUnderruns(1));
    for (int slot = 0; slot < 2; ++slot) {
        StopRingSource(slot);
        pcmSources[slot].used = false;
        EXPECT_EQ(0u, Audio_PcmSourceUnderruns(slot));
    }
    EXPECT_EQ(0u, Audio_PcmSourceUnderruns(-1));
}

TEST(AudioOneShot, DroppedForHigherPriorityStillCaptions) {
    Subtitles_Load();
    Subtitles_SetLevel(SubtitleLevel::All);
    for (int v = 0; v < AudioMixer::kVoices; ++v) ASSERT_GE(mixer.play(0.0, 0, AudioBus::Effects, AudioPriority::High, 1.0f, 1.0f, 10.0f), 0);
    SoundDef d; d.name = "machine_stall"; d.seconds = 1.0f; table.push_back(d);
    const int idx = (int)table.size() - 1;
    ready = true;
    Subtitles_Remove("Machine stalled");
    PlayOneShot(idx, AudioBus::Effects, AudioPriority::Low, 1.0f, 1.0f, nullptr, {});
    EXPECT_TRUE(Subtitles_DebugLine("Machine stalled", nullptr, nullptr));
    for (int v = 0; v < AudioMixer::kVoices; ++v) mixer.release(v);
    table.pop_back();
    ready = false;
    Subtitles_SetLevel(SubtitleLevel::Important);
}
#endif // RAYLIBGAME_UNIT_TESTS
