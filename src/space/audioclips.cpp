// LOCAL ONLY (audio-integration, never PR'd): renders the new cues to listening clips. Run:
//   RG_CLIPS=<dir> $TESTS --gtest_filter=AudioClips.*
#ifdef RAYLIBGAME_UNIT_TESTS
#include "audio.h"
#include "creaturecues.h"
#include "creaturesounds.h"
#include "machinesounds.h"
#include "mana.h"
#include "music.h"
#include "playercues.h"
#include "spacesounds.h"
#include "spellsounds.h"
#include "uicues.h"
#include "unit_helpers.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <memory>
#include <functional>
#include <string>
#include <vector>

void Audio_OfflineBegin();
bool Audio_OfflineFromFile(const char* name);
int Audio_OfflineBlock(std::vector<float>& out, int frames, bool* offCentre);

namespace {
    constexpr int kRate = 44100, kBlock = 441;
    const DVec3 kNear(0.0, 0.0, -2.0); // 2 m ahead of the listener: full gain, centred

    struct Item {
        std::string name, note;
        std::function<void()> start;
        double hold = 0.0;                      // loops: seconds until stop()
        std::function<void(double)> tick;       // loops: each block
        std::function<void()> stop;
    };

    std::vector<float> Render(const Item& it, bool& offCentre) {
        std::vector<float> out;
        if (it.start) it.start();
        bool stopped = it.hold <= 0.0;
        for (int b = 0; b < 1500; ++b) {
            const double t = (double)b * kBlock / kRate;
            if (!stopped && it.tick) it.tick(t);
            if (!stopped && t >= it.hold) { it.stop(); stopped = true; }
            const int active = Audio_OfflineBlock(out, kBlock, &offCentre);
            if (stopped && active == 0 && b > 2) break;
        }
        while (!out.empty() && std::fabs(out.back()) < 1e-5f) out.pop_back();
        return out;
    }

    Item One(const std::string& name, std::function<void()> play, const std::string& note = "") { return { name, note, std::move(play) }; }

    Item Loop(const std::string& name, const std::string& label, AudioBus bus, float volume, double hold, bool positional, const std::string& note = "") {
        auto e = std::make_shared<int>(-1);
        Item it{ label, note };
        it.start = [=] {
            AudioAttenuation att;
            att.maxDistance = 64.0f;
            const AudioPriority p = bus == AudioBus::Machines ? AudioPriority::Low : AudioPriority::Normal;
            *e = Audio_EmitterCreate(Audio_Sound(name.c_str()), bus, p, att, positional);
            if (positional) Audio_EmitterSetPosition(*e, kNear);
            Audio_EmitterSetVolume(*e, volume);
            Audio_EmitterSetPlaying(*e, true);
        };
        it.hold = hold;
        it.stop = [=] { Audio_EmitterSetPlaying(*e, false); };
        return it;
    }

    void Wav(const std::string& path, const std::vector<float>& a) {
        FILE* f = fopen(path.c_str(), "wb");
        ASSERT_NE(f, nullptr) << path;
        auto u32 = [&](uint32_t v) { fwrite(&v, 4, 1, f); };
        auto u16 = [&](uint16_t v) { fwrite(&v, 2, 1, f); };
        const uint32_t bytes = (uint32_t)a.size() * 2;
        fwrite("RIFF", 1, 4, f); u32(36 + bytes); fwrite("WAVEfmt ", 1, 8, f);
        u32(16); u16(1); u16(1); u32(kRate); u32(kRate * 2); u16(2); u16(16);
        fwrite("data", 1, 4, f); u32(bytes);
        for (float s : a) u16((uint16_t)(int16_t)std::lround(std::clamp(s, -1.0f, 1.0f) * 32767.0f));
        fclose(f);
    }

    float Db(float x) { return 20.0f * std::log10(std::max(x, 1e-6f)); }

    // gap < 0: chosen so the clip lasts about `target` seconds.
    void Clip(const std::string& dir, const std::string& file, const std::vector<Item>& items, double target, double gap = -1.0) {
        std::vector<std::vector<float>> parts;
        bool offCentre = false;
        double sound = 0.0;
        for (const Item& it : items) { parts.push_back(Render(it, offCentre)); sound += (double)parts.back().size() / kRate; }
        if (gap < 0.0) gap = std::clamp((target - sound) / (double)items.size(), 0.25, 1.5);
        std::vector<float> clip(kRate / 2, 0.0f);
        std::string text = "cue | start s | length s | peak dBFS | RMS dBFS | flags, note\n";
        for (size_t i = 0; i < items.size(); ++i) {
            const std::vector<float>& a = parts[i];
            float peak = 0.0f;
            double sq = 0.0;
            for (float s : a) { peak = std::max(peak, std::fabs(s)); sq += (double)s * s; }
            const float rms = a.empty() ? 0.0f : (float)std::sqrt(sq / a.size());
            std::string flags = peak < 0.01f ? "SILENT " : peak >= 1.0f ? "CLIPS " : "";
            char line[400];
            snprintf(line, sizeof line, "%s | %.2f | %.2f | %.1f | %.1f | %s%s\n", items[i].name.c_str(), (double)clip.size() / kRate,
                     (double)a.size() / kRate, Db(peak), Db(rms), flags.c_str(), items[i].note.c_str());
            text += line;
            printf("CUE %s %s", file.c_str(), line);
            clip.insert(clip.end(), a.begin(), a.end());
            clip.insert(clip.end(), (size_t)(gap * kRate), 0.0f);
        }
        float peak = 0.0f;
        for (float s : clip) peak = std::max(peak, std::fabs(s));
        char tail[200];
        snprintf(tail, sizeof tail, "clip: %.1f s, peak %.1f dBFS%s; master volume 1.0 (game default 0.35 is 9.1 dB quieter)\n",
                 (double)clip.size() / kRate, Db(peak), offCentre ? ", OFF-CENTRE VOICE (left channel only)" : "");
        text += tail;
        printf("CLIP %s %s", file.c_str(), tail);
        Wav(dir + "/" + file + ".wav", clip);
        FILE* f = fopen((dir + "/" + file + ".txt").c_str(), "w");
        ASSERT_NE(f, nullptr);
        fputs(text.c_str(), f);
        fclose(f);
    }
}

TEST(AudioClips, Render) {
    const char* dir = getenv("RG_CLIPS");
    if (!dir) GTEST_SKIP() << "set RG_CLIPS";
    setenv("RAYLIBGAME_AUDIO_V2", "1", 1);
    ASSERT_TRUE(Audio_V2());
    std::filesystem::create_directories(dir);
    Audio_SetMasterVolume(1.0f);
    Audio_OfflineBegin();
    ASSERT_TRUE(Mana_Load());

    // UI first: the discovery sting is on the Music bus, which later Critical cues would duck.
    std::vector<Item> ui;
    for (int i = 0; i < (int)UiCue::Count; ++i) ui.push_back(One(UiCue_Name((UiCue)i), [i] { UiCue_Play((UiCue)i); }));
    ui.push_back(One("music_discovery", [] { EXPECT_TRUE(Music_Event(MusicEvent::Discovery)); }, "place-discovery sting, Music bus"));
    Clip(dir, "ui", ui, 26.0);

    std::vector<Item> spells;
    for (const char* id : { "fire", "water", "earth", "air", "storm", "frost", "none" }) {
        int kind = -1;
        for (int k = 0; k < Mana_Count(); ++k) if (Mana_Kind(k).id == std::string(id)) kind = k;
        spells.push_back(One(SpellSound_Name(SpellSoundPhase::Windup, kind), [kind] { SpellSounds_Windup(kind, 700); }));
        spells.push_back(One(SpellSound_Name(SpellSoundPhase::Release, kind), [kind] { SpellSounds_Release(kind); }));
        const std::string impact = SpellSound_Name(SpellSoundPhase::Impact, kind);
        spells.push_back(One(impact, [impact] { Audio_PlaySoundAt(Audio_Sound(impact.c_str()), kNear, AudioBus::Effects, AudioPriority::Normal); }, "placed 2 m ahead"));
    }
    spells.push_back(One("potion_drink", [] { SpellSounds_Cue("potion_drink", Sfx::Pickup, 0.5f, 0.7f); }));
    spells.push_back(One("essence_fizzle", [] { SpellSounds_Fizzle(kNear); }, "placed 2 m ahead"));
    spells.push_back(One("ritual_start", [] { SpellSounds_Cue("ritual_start", Sfx::Craft, 0.7f); }));
    spells.push_back(One("ritual_refuse", [] { SpellSounds_Cue("ritual_refuse", Sfx::Error, 0.5f); }));
    Clip(dir, "spells", spells, 34.0);

    std::vector<Item> creatures;
    for (int i = 0; i < (int)CreatureCue::Count; ++i) {
        const CreatureCue c = (CreatureCue)i;
        const bool local = CreatureCue_Range(c) <= 0.0f;
        creatures.push_back(One(CreatureCue_Name(c), [=] { if (local) CreatureCue_Play(c); else CreatureCue_PlayAt(c, kNear); }, local ? "" : "placed 2 m ahead"));
    }
    static const float kVolume[5] = { 0.5f, 0.8f, 1.0f, 0.8f, 0.9f }; // creaturesounds.cpp OnEvent: idle, alert, telegraph, hurt, death
    for (const char* species : { "woolback", "clucker", "settler" })
        for (CreatureEvent e : { CreatureEvent::Idle, CreatureEvent::Alert, CreatureEvent::Hurt, CreatureEvent::Death }) {
            const bool passive = CreatureSound_PassiveVoice(species) != nullptr;
            const std::string name = CreatureSound_Name(species, passive ? "" : "villager", e);
            if (name.empty()) continue;
            creatures.push_back(One(name, [=] {
                AudioAttenuation att;
                att.refDistance = 3.0f;
                Audio_PlaySoundAt(Audio_Sound(name.c_str()), kNear, AudioBus::Creatures, CreatureSound_Priority(e),
                                  kVolume[(int)e] * (passive && e == CreatureEvent::Idle ? 0.6f : 1.0f), CreatureSound_Pitch(species), att);
            }, std::string(species) + " pitch, placed 2 m ahead"));
        }
    Clip(dir, "creatures", creatures, 36.0);

    std::vector<Item> rocket;
    for (int i = 0; i < (int)SpaceCue::Count; ++i)
        rocket.push_back(One(SpaceSound_Name((SpaceCue)i), [i] { SpaceSound_Play((SpaceCue)i); }));
    for (int craft = 0; craft < 2; ++craft) {
        Item it{ craft ? "space_engine (ship)" : "space_engine (rocket)", "loop, throttle 0.15 -> 1.0" };
        it.hold = 4.0;
        it.tick = [craft](double t) { const float level = 0.15f + 0.85f * (float)std::min(1.0, t / 3.0); SpaceSound_Engines(craft ? 0.0f : level, craft ? level : 0.0f); };
        it.stop = [] { SpaceSound_Engines(0.0f, 0.0f); };
        rocket.push_back(it);
    }
    Clip(dir, "rocket-ship", rocket, 36.0);

    std::vector<Item> machines;
    machines.push_back(Loop("hum_mana", "hum_mana", AudioBus::Machines, MachineSound_WorkVolume(1.0f), 3.0, true, "new (#5253)"));
    for (int l = 0; l < (int)MachineLine::Count; ++l) {
        const std::string n = MachineSound_LineLoop((MachineLine)l);
        machines.push_back(Loop(n, n, AudioBus::Machines, 0.35f, 3.0, true, "new (#5253) line loop"));
    }
    for (const char* n : { "hum_fire", "hum_steam", "hum_lv", "mech_press" })
        machines.push_back(Loop(n, n, AudioBus::Machines, MachineSound_WorkVolume(1.0f), 2.5, true, "older sound, now also on more machines"));
    // Added since 12-21: the alternator hums as hum_mv (#5966), the gantry shaft clatters as mech_gears (#3839).
    machines.push_back(Loop("hum_mv", "hum_mv", AudioBus::Machines, MachineSound_WorkVolume(1.0f), 2.5, true, "older sound, now also the alternator"));
    machines.push_back(Loop("mech_gears", "mech_gears", AudioBus::Machines, MachineSound_WorkVolume(1.0f), 2.5, true, "older sound, now also the gantry shaft"));
    const std::pair<const char*, float> kCues[] = { { "machine_stall", 0.6f }, { "machine_click", 0.5f }, { "machine_done", 0.45f } };
    for (const auto& [n, vol] : kCues)
        machines.push_back(One(n, [n = n, vol = vol] { Audio_PlaySoundAt(Audio_Sound(n), kNear, AudioBus::Machines, AudioPriority::Normal, vol); }, "older state cue"));
    Clip(dir, "machines", machines, 34.0);

    std::vector<Item> move;
    for (int i = 0; i < (int)PlayerCue::Count; ++i) {
        const PlayerCue c = (PlayerCue)i;
        if (c == PlayerCue::OxygenLow || c == PlayerCue::OxygenCritical) continue;
        const std::string n = PlayerCue_Name(c);
        if (c == PlayerCue::Jetpack) move.push_back(Loop(n, n, AudioBus::Effects, 0.35f, 2.0, false, "loop"));
        else move.push_back(One(n, [c] { PlayerCue_Play(c); }));
    }
    Clip(dir, "movement-survival", move, 37.0);

    std::vector<Item> oxygen;
    auto alarm = [](PlayerCue c, const char* note) { return One(PlayerCue_Name(c), [c] { PlayerCue_Play(c); }, note); };
    oxygen.push_back(alarm(PlayerCue::OxygenLow, "suit O2 at 25%"));
    oxygen.push_back(alarm(PlayerCue::OxygenLow, "repeat"));
    oxygen.push_back(alarm(PlayerCue::OxygenCritical, "suit O2 below 10%"));
    oxygen.push_back(alarm(PlayerCue::OxygenCritical, "repeat"));
    oxygen.push_back(One("space_air_low", [] { SpaceSound_Play(SpaceCue::AirLow); }, "cabin air"));
    oxygen.push_back(One("space_air_out", [] { SpaceSound_Play(SpaceCue::AirOut); }, "cabin air"));
    oxygen.push_back(One("hurt_suffocate", [] { PlayerCue_Play(PlayerCue::HurtSuffocate); }, "O2 empty"));
    Clip(dir, "low-oxygen", oxygen, 27.0, 3.0); // gaps shortened: in game the alarm repeats every 10 s
}
#endif
