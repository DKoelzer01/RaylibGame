#ifndef AUDIO_H
#define AUDIO_H

#include "audiomixer.h"
#include "audiospatial.h"
#include "frames.h"

// Tiny procedural sound-effect set: generated at startup, no audio assets needed yet.
// (#6722) Everything after Fanfare is an event that borrows another effect's synth under a name of its own, so a recording
// of dig, build or pickup is not heard there (the table kBorrowed in audio.cpp: a file of its own name can give it one).
enum class Sfx { Dig, Build, Craft, Jump, Pickup, Error, Fanfare, // Fanfare: a tier reached (#226)
    Chop, Dismantle, FluidPour, KeystoneDrop, RubbleLand, ShotBreak,                                   // dig's synth
    TreeFall, Headlamp, Telescope, Equip, FlareThrow, TrapPlate, AnvilStrike, BlueprintSave,           // build's synth
    ItemMove, ItemDrop, ItemUse, NoteRead, BedSet, PlantSeed, AnimalFeed, FishingCast, FluidScoop,     // pickup's synth
    ContainerOpen, PhialUse, AnvilPlace, HandPump, CacheOpen, VaultUnlock, LeverPull, Rift,
    Count };

// The audio engine v2 (#1238, plan #1003): buses, a 32-voice pool with priorities, ducking and the asset slot
// (resources/audio/<name>.wav|ogg|flac|mp3 replaces a procedural sound). On by default; RAYLIBGAME_AUDIO_V2=0 keeps
// the old engine: one Sound per effect, the master volume only.
bool Audio_V2();
bool Audio_V2Wanted(const char* env); // what Audio_V2 makes of the variable's value (null = unset): off only for a leading 0

void Audio_Init();       // never opens a device on a dedicated server (--headless) or the headless platform build
void Audio_Shutdown();
// v2 with an open device: whether the game-side sound systems (machines, water and caves, ambience) should query the
// world at all. Without a device nothing would play, so they skip.
bool Audio_Active();
bool Audio_CaptionsWanted(); // v2, a device or caption-only mode, and subtitles not Off: run the world queries so captions still raise
void Audio_DebugForceQueries(bool on); // test hook: Audio_Active with no device (a scenario timing those queries)
void Audio_DebugFailDevice(bool on);   // test hook: Audio_Init takes its "no device opened" path (any platform)
int Audio_DebugInactiveCount();        // how often Audio_Active has said no
int Audio_TestPlayCount();             // (#4024) Audio_PlayOn requests since process start, for tests
void Audio_Update();     // once a frame: emitters, ducking, finished voices, gains, panning (v2; nothing in the old engine)
class Scene;
// (#1293) Once a frame, before Audio_Update: the world for occlusion (a snapshot of the ground and parts around the
// listener, taken four times a second; Steam Audio's simulation reads it, or else our own rays, #1020).
void Audio_SetWorld(Scene& world);
// Plays on the effect's default bus and priority (Audio_SfxBus / Audio_SfxPriority).
void Audio_Play(Sfx s, float volume = 1.0f, float pitch = 1.0f);
void Audio_PlayOn(Sfx s, AudioBus bus, AudioPriority priority, float volume = 1.0f, float pitch = 1.0f);
AudioBus Audio_SfxBus(Sfx s);
AudioPriority Audio_SfxPriority(Sfx s);
const char* Audio_SfxName(Sfx s);   // "dig", "build", ...: the asset slot's file name

// ---- Positional sound and emitters (#1239, v2) ----
// The listener: the camera, in global coordinates (Scene::cameraWorld) and its axes. Set once a frame before Audio_Update.
void Audio_SetListener(const DVec3& posGlobal, Vector3 forward, Vector3 up);
const AudioListener& Audio_GetListener();
void Audio_SetMuffle(float cutoffHz);   // > 0: everything low-passed (vacuum through the suit, underwater); 0 = off

// Sounds by name (v2): the Sfx names, the procedural loops ("hum", "wind", "water"), or any file in resources/audio
// (a long .ogg/.mp3/.flac over 1 MB, or one named music_* / bed_*, is streamed: centred, no low-pass, one at a time).
// -1 when there is no such sound: no file in resources/audio and no procedural synth, or audio is off outside caption-only mode. Sfx s is sound id (int)s.
int Audio_Sound(const char* name);
// (#1245) A sound's length at pitch 1 (s), and whether it comes from a file in resources/audio (a recording or a real
// piece of music) rather than the procedural fallback. 0 / false for no such sound.
float Audio_SoundSeconds(int sound);
bool Audio_SoundFromFile(int sound);
// (#1003) True when the procedural dispatch (MakeProceduralLoop in audio.cpp) has a synth for this name:
// what Audio_Sound synthesises when resources/audio has no file for it. Pure CPU: no device; works with audio off.
bool Audio_HasProcedural(const char* name);
// One-shots at a place (the old engine: a 2D sound with the distance's gain).
void Audio_PlayAt(Sfx s, const DVec3& posGlobal, float volume = 1.0f, float pitch = 1.0f, const AudioAttenuation& att = {});
void Audio_PlaySound(int sound, AudioBus bus, AudioPriority priority, float volume = 1.0f, float pitch = 1.0f);
void Audio_PlaySoundAt(int sound, const DVec3& posGlobal, AudioBus bus, AudioPriority priority, float volume = 1.0f,
                       float pitch = 1.0f, const AudioAttenuation& att = {});

// Looping emitters (v2; -1 and no-ops otherwise). Created stopped: set a position and Audio_EmitterSetPlaying(e, true).
// A positional emitter's place is either global (SetPosition, kept as is) or in a body's frame (SetFrame, converted to
// global every frame, so a machine on a spinning planet stays put). positional = false: a centred bed (wind, rain).
int Audio_EmitterCreate(int sound, AudioBus bus, AudioPriority priority, const AudioAttenuation& att = {}, bool positional = true);
void Audio_EmitterDestroy(int e);
void Audio_EmitterSetPosition(int e, const DVec3& posGlobal);
void Audio_EmitterSetFrame(int e, const FramePos& p);
void Audio_EmitterSetPlaying(int e, bool playing);
void Audio_EmitterSetVolume(int e, float volume);
void Audio_EmitterSetPitch(int e, float pitch);
void Audio_EmitterStats(int& count, int& voiced);
// (#1292) How sounds are placed: "steam audio 4.8.1, HRTF", or our own panning and why (not found, off, ...).
const char* Audio_SpatialBackend();
// (#1020) Our own occlusion, when Steam Audio does not simulate: one ray per placed voice. `amount` 0 (free) .. 1
// (behind something) gives the voice's gain factor and low-pass cutoff (1.0 and 20 kHz .. 0.35 and 1.5 kHz).
struct AudioOcclusion { float gain; float cutoffHz; };
AudioOcclusion Audio_OcclusionFor(float amount);
// Whether solid lies between listener and source. originNow: where the snapshot's origin point is now (global).
struct AudioScene;
bool Audio_OcclusionBlocked(const AudioScene& scene, const DVec3& originNow, const DVec3& listenerGlobal, const DVec3& sourceGlobal);
// (#1724) Where a placed sound is: on a body, in its local frame, so it turns and moves with the ground (a global position
// kept as set would drift: the planet spins 100 m/s under it, the sound lagging west). Callers still pass global
// positions; the engine anchors them (the nearest body within its field's reach + 3 km, else global: space) and
// resolves them again at each update, the listener's instant.
struct AudioAnchor { uint64_t body = 0; DVec3 local{}; };   // body = Planetoid::id, 0 = none (global)
AudioAnchor Audio_AnchorOf(const DVec3& posGlobal);
DVec3 Audio_AnchorPos(const AudioAnchor& a, const DVec3& fallbackGlobal);   // now, in global coordinates
// (#1724) Test hooks: with Steam Audio running and Audio_DebugLR(true), each voice sums the energy of the left and right
// samples it renders (after the HRTF and the low-pass; before raylib's volume and pan). Audio_DebugVoiceLR gives the RMS
// since the last reset (false: none, or no Steam Audio); Audio_DebugEmitterVoice: the voice an emitter holds now, or -1.
void Audio_DebugLR(bool on);
DVec3 Audio_DebugEmitterPos(int e);   // where the emitter was last resolved to (global)
int Audio_DebugEmitterVoice(int e);
bool Audio_DebugVoiceLR(int voice, float* l, float* r, bool reset = true);
float Audio_DebugVoiceGain(int voice); // the volume last handed to raylib (#1020), -1: no voice
void Audio_SetRayTimeBudget(bool on); // (#1020) off: our own rays are limited by count only (scenarios)
void Audio_DebugOwnOcclusion(bool on); // (#1020) our own rays occlude in place of Steam Audio's simulation

// ---- Generated PCM sources (#3206, v2): mono 44100 Hz float PCM pushed into a ring, played by a
// positional voice. endOfStream: the voice ends when the ring drains (empty alone = underrun); samples may be null
// when n is 0, to end a stream without more PCM.
int Audio_PcmSourceCreate(AudioBus bus, AudioPriority priority, const AudioAttenuation& att = {}, const DVec3* pos = nullptr, const char* caption = nullptr);
int Audio_PcmSourcePush(int src, const float* samples, int n, bool endOfStream = false);
void Audio_PcmSourceSetPosition(int src, const DVec3& posGlobal);
void Audio_PcmSourceStop(int src);
void Audio_PcmSourceDestroy(int src);
// Underruns since Create: blocks of AudioPcmRing::kUnderrunBlock (256) output samples with missing PCM. The two mixer
// paths pop at different times (Steam Audio renders a block ahead), so under live pushing their counts may differ;
// they match only when starved throughout. Waiting for the first push counts; silence after endOfStream does not.
// 0 for a bad or destroyed handle; Stop resets it.
uint64_t Audio_PcmSourceUnderruns(int src);

// Master volume 0..1 (applies to every sound). Default 0.35: the procedural effects are loud at full.
void Audio_SetMasterVolume(float v);
float Audio_GetMasterVolume();
// Per-bus volume 0..1 (v2; Master is Audio_SetMasterVolume). Kept in the old engine too, so Settings round-trips.
void Audio_SetBusVolume(AudioBus b, float v);
float Audio_GetBusVolume(AudioBus b);
void Audio_DuckFor(double seconds); // music and ambience -6 dB for a while (combat; alarms duck by themselves)
AudioMixer::Stats Audio_Stats();
const AudioMixer& Audio_Mixer();

#endif
