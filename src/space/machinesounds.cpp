#include "machinesounds.h"

#include "audio.h"
#include "spacesounds.h"
#include "factory.h"
#include "multiblock.h"
#include "net.h"
#include "netclient.h"
#include "player.h"
#include "profiler.h"
#include "scene.h"
#include "waterworks.h"
#include "world.h"
#include "worldtypes.h"

#include <raymath.h>
#include <algorithm>
#include <fstream>
#include <utility>
#include <vector>
#include <cmath>
#include <cstring>
#include <numeric>
#include <unordered_map>

const char* MachineSound_Hum(PartType t) {
    switch (t) {
        case PartType::Campfire: case PartType::Kiln: case PartType::CokeOven: case PartType::BlastFurnace: return "hum_fire";
        case PartType::Boiler: case PartType::SteamMacerator: case PartType::ForgeHammer: case PartType::AlloySmelter: return "hum_steam";
        // (#5253) steam and rotation age; LV and above; magic and alchemy (the cauldron has its own fire)
        case PartType::Bloomery: case PartType::Cauldron: return "hum_fire";
        case PartType::SteamEngine: case PartType::SteamTurbine: case PartType::SteamLab: case PartType::Bellows: return "hum_steam";
        case PartType::Dynamo: case PartType::Motor: case PartType::LvAssembler: case PartType::Compressor: case PartType::Cutter: case PartType::LvLab: return "hum_lv";
        case PartType::MvLab: case PartType::Alternator: return "hum_mv";
        case PartType::HvLab: return "hum_hv";
        case PartType::SteamAssembler: return "mech_press";
        case PartType::ManaSiphon: case PartType::ManaDynamo: case PartType::Distillery: case PartType::ManaMixer: case PartType::InfusionCoil:
        case PartType::TransmutationChamberLv: case PartType::TransmutationChamberMv: return "hum_mana";
        case PartType::Generator: case PartType::Furnace: case PartType::Macerator: case PartType::Battery:
        case PartType::OreWasher: case PartType::Centrifuge: case PartType::WaterPump: case PartType::LvBoreholeRig: return "hum_lv";
        case PartType::MvGenerator: case PartType::Electrolyzer: case PartType::ChemicalReactor: case PartType::Miner: return "hum_mv";
        case PartType::HvGenerator: case PartType::ArcFurnace: case PartType::Refinery: case PartType::PrecisionAssembler: return "hum_hv";
        case PartType::FusionReactor: case PartType::MassDriver: return "hum_ev";
        // (#1269, #1270) mechanical power: transmission clatter, and each rotation machine and source its own voice
        case PartType::Shaft: case PartType::Cogwheel: case PartType::LargeCogwheel: case PartType::Gearbox: case PartType::HandCrank: case PartType::GantryShaft: return "mech_gears";
        case PartType::Millstone: return "mech_millstone";
        case PartType::Saw: return "mech_saw";
        case PartType::Press: case PartType::Lathe: case PartType::Wiremill: case PartType::TripHammer: case PartType::BoreholeRig: return "mech_press"; // (#2071) the rig's bit strokes as a press (the user confirmed, 2026-11-28)
        case PartType::Mixer: case PartType::RotarySieve: case PartType::RotaryPump: return "mech_millstone"; // (#1734) GUESS: a slow grinding turn
        case PartType::WaterWheel: return "mech_waterwheel";
        case PartType::Windmill: return "mech_windmill";
        default: return nullptr; // chests, hand pumps, rocket parts, connectors, gauges
    }
}

bool MachineSound_IsTransmission(PartType t) {
    return t == PartType::Shaft || t == PartType::Cogwheel || t == PartType::LargeCogwheel || t == PartType::Gearbox || t == PartType::HandCrank || t == PartType::GantryShaft;
}

float MachineSound_RpmPitch(float rpm) {
    return std::clamp(fabsf(rpm) / 64.0f, 0.5f, 2.0f); // the loops are made at 64 RPM: slower turning plays them slower
}

float MachineSound_RatePitch(float rate) {
    return 0.85f + 0.15f * std::clamp(rate, 0.0f, 1.0f); // (#1356) full speed plays the loop as made; a slow machine lower
}

float MachineSound_WorkVolume(float rate) {
    return SpaceSound_Level("machine_work", 0.8f) * (0.5f + 0.5f * std::clamp(rate, 0.0f, 1.0f)); // (#1356) the working hum's volume: 0.8 at full speed
}

bool MachineSound_IdleHums(PartType t) {
    const char* h = MachineSound_Hum(t);
    return MachineSound_IsElectric(h) && !IsRotationPart(t) && t != PartType::Generator && // (a still motor or dynamo is silent)
           t != PartType::MvGenerator && t != PartType::HvGenerator; // a generator idle is off; a powered consumer hums
}

bool MachineSound_IsElectric(const char* h) {
    return h && (!strcmp(h, "hum_lv") || !strcmp(h, "hum_mv") || !strcmp(h, "hum_hv") || !strcmp(h, "hum_ev"));
}

PartType MachineSound_MultiblockType(const std::string& machine) {
    if (machine.empty()) return PartType::Count;
    for (int t = 0; t < (int)PartType::Count; ++t) {
        const char* m = PartMachineName((PartType)t);
        if (m && machine == m) return (PartType)t;
    }
    return PartType::Count;
}

const char* MachineSound_MultiblockHum(const std::string& machine) {
    return MachineSound_Hum(MachineSound_MultiblockType(machine)); // (Count: none)
}

const char* MachineSound_LineLoop(MachineLine line) {
    static const char* const names[(int)MachineLine::Count] = { "loop_belt", "loop_pipe", "loop_cable" };
    return line < MachineLine::Count ? names[(int)line] : nullptr;
}

MachineLine MachineSound_LineOf(PartType t) {
    switch (t) {
        case PartType::Conveyor: return MachineLine::Belt;
        case PartType::Pipe: case PartType::Outlet: return MachineLine::Pipe;
        case PartType::Cable: return MachineLine::Cable;
        default: return MachineLine::Count;
    }
}

bool MachineSound_LineActive(MachineLine line, bool beltMoving, bool anyWorking, bool waterFlowing, bool electricWorking) {
    switch (line) {
        case MachineLine::Belt: return beltMoving || anyWorking;
        case MachineLine::Pipe: return waterFlowing;
        case MachineLine::Cable: return electricWorking;
        default: return false;
    }
}

MachineCue MachineSound_Cue(int was, int now) {
    if (was == now || was < 0) return MachineCue::None; // (was < 0: just seen)
    if (now == 2) return MachineCue::Stall;            // stopped for a reason: no power, output full, no fuel, no water
    if (was == 1 && now == 0) return MachineCue::Done; // ran out of work: the batch is done
    return MachineCue::None;
}

float MachineSound_BedVolume(int count) {
    if (count <= 0) return 0.0f;
    return std::min(1.0f, SpaceSound_Level("machine_bed", 0.18f) * log2f(1.0f + (float)count)); // 1: 0.18, 7: 0.54, 31: 0.9, 63+: 1
}

void MachineSound_Pick(const std::vector<float>& distances, const std::vector<bool>& audible, int max, std::vector<int>& out) {
    out.clear();
    std::vector<int> idx(distances.size());
    std::iota(idx.begin(), idx.end(), 0);
    std::sort(idx.begin(), idx.end(), [&](int a, int b) { return distances[a] < distances[b]; });
    for (int i : idx) {
        if ((int)out.size() >= max) break;
        if (audible[i]) out.push_back(i);
    }
}

namespace {
    constexpr float kRange = 64.0f;      // machines within this of the listener are considered
    constexpr float kCueRange = 40.0f;   // state cues within this
    constexpr float kLineRange = 32.0f;  // (#5253) line loops are quiet: heard closer than machines
    struct Spot { int part; PartType type; PartType as; const char* hum; Vector3 centre; }; // centre in plot metres; as: a multiblock's machine
    struct LinePart { MachineLine line; Vector3 centre; };
    struct PlotCache { uint32_t version = ~0u; std::vector<Spot> spots; std::vector<LinePart> lines; };
    std::unordered_map<uint64_t, PlotCache> cache;
    struct Live { uint64_t key; uint64_t body; uint32_t plot; int part; PartType type; DVec3 pos; float dist; int state; const char* hum; float pitch = 1.0f; float rate = 1.0f; bool idles = false; };
    std::vector<Live> live;
    std::unordered_map<uint64_t, int> lastState;
    std::unordered_map<uint64_t, double> nextClick;
    struct Slot { int emitter = -1, sound = -1; uint64_t key = 0; bool used = false; };
    Slot slots[kMachineIndividual];
    int bedEmitter = -1;
    struct Line { uint64_t key; MachineLine line; DVec3 pos; float dist; };
    std::vector<Line> lines;
    Slot lineSlots[kMachineLineVoices];
    double nextScan = 0.0;

    uint64_t KeyOf(uint64_t body, uint32_t plot, int part) { return (body * 1315423911ull) ^ ((uint64_t)plot << 20) ^ (uint64_t)part; }

    void PlayCue(const char* name, const DVec3& at, float volume) {
        const int snd = Audio_Sound(name);
        if (snd < 0) return;
        AudioAttenuation att;
        att.refDistance = 2.0f;
        att.maxDistance = kCueRange;
        att.lowpassDistance = 30.0f;
        Audio_PlaySoundAt(snd, at, AudioBus::Machines, AudioPriority::Normal, SpaceSound_Level(name, volume), 1.0f, att);
    }

    // (#5253) A plot's lines: one source per kind, at its nearest point to the listener.
    void ScanLines(Planetoid& p, Plot& plot, const PlotCache& pc, Vector3 lis, bool anyWorking, bool electricWorking) {
        constexpr int kKinds = (int)MachineLine::Count;
        float best[kKinds];
        Vector3 bestAt[kKinds];
        std::fill(best, best + kKinds, kLineRange);
        auto offer = [&](MachineLine line, Vector3 plotPos) {
            const Vector3 at = plot.toBody(plotPos);
            const float d = Vector3Distance(at, lis);
            if (d < best[(int)line]) { best[(int)line] = d; bestAt[(int)line] = at; }
        };
        const bool water = Waterworks_Flowing(p.id, plot.id);
        for (const LinePart& l : pc.lines)
            if (MachineSound_LineActive(l.line, false, anyWorking, water, electricWorking)) offer(l.line, l.centre);
        // Thin belts: the runs in range first, so a far plot's belts are never copied out.
        static std::unordered_map<int, Vector3> nearRuns; // run id -> its nearest point, plot metres
        nearRuns.clear();
        if (!plot.belts.empty()) {
            const Vector3 ear = plot.toPlot(lis);
            for (const ConduitRun& run : plot.belts) {
                float runBest = kLineRange;
                for (size_t i = 0; i + 1 < run.points.size(); ++i) { // the nearest point of each segment (slots: 1/8 cell)
                    const Vector3 a = Vector3Scale({ (float)run.points[i].x, (float)run.points[i].y, (float)run.points[i].z }, kCellSize / 8.0f);
                    const Vector3 b = Vector3Scale({ (float)run.points[i + 1].x, (float)run.points[i + 1].y, (float)run.points[i + 1].z }, kCellSize / 8.0f);
                    const Vector3 ab = Vector3Subtract(b, a);
                    const float len2 = Vector3DotProduct(ab, ab);
                    const float t = len2 > 0.0f ? std::clamp(Vector3DotProduct(Vector3Subtract(ear, a), ab) / len2, 0.0f, 1.0f) : 0.0f;
                    const Vector3 at = Vector3Add(a, Vector3Scale(ab, t));
                    const float d = Vector3Distance(at, ear);
                    if (d < runBest) { runBest = d; nearRuns[run.id] = at; }
                }
            }
        }
        if (!nearRuns.empty()) {
            auto moving = [&](int run) { const auto it = nearRuns.find(run); if (it != nearRuns.end()) offer(MachineLine::Belt, it->second); };
            if (gNetRole == NetRole::Client) { // a joined client runs no factory: its replica of the host's belts
                const BeltReplica* rep = gNetClient ? gNetClient->belts.find({ p.netId, plot.id }) : nullptr;
                if (rep && rep->valid()) {
                    for (const BeltLine& bl : rep->lines()) if (!bl.asleep && !bl.items.empty()) moving(bl.id);
                    for (const TubeLine& tl : rep->tubes()) if (!tl.asleep && !tl.packets.empty()) moving(tl.id); // (#3814)
                }
            } else {
                static Factory::BeltPlotView view;
                if (Factory::BeltItems(p.id, plot.id, view))
                    for (const Factory::BeltLineView& bl : view.lines) if (!bl.asleep && !bl.pos.empty()) moving(bl.run);
            }
        }
        for (int k = 0; k < kKinds; ++k)
            if (best[k] < kLineRange) lines.push_back({ KeyOf(p.id, plot.id, -2 - k), (MachineLine)k, p.toWorldD(DVec3(bestAt[k])), best[k] });
    }

    void UpdateLines() {
        std::vector<float> dist(lines.size());
        for (size_t i = 0; i < lines.size(); ++i) dist[i] = lines[i].dist;
        std::vector<int> picked;
        MachineSound_Pick(dist, std::vector<bool>(lines.size(), true), kMachineLineVoices, picked);
        for (Slot& s : lineSlots) s.used = false;
        std::vector<int> unplaced;
        for (int i : picked) { // keep a line on the slot it already had
            bool kept = false;
            for (Slot& s : lineSlots)
                if (!s.used && s.emitter >= 0 && s.key == lines[i].key) {
                    Audio_EmitterSetPosition(s.emitter, lines[i].pos);
                    Audio_EmitterSetPlaying(s.emitter, true);
                    s.used = kept = true;
                    break;
                }
            if (!kept) unplaced.push_back(i);
        }
        for (int i : unplaced) {
            Slot* free = nullptr;
            for (Slot& s : lineSlots) if (!s.used) { free = &s; break; }
            if (!free) break;
            const int snd = Audio_Sound(MachineSound_LineLoop(lines[i].line));
            if (snd < 0) continue;
            if (free->sound != snd) {
                Audio_EmitterDestroy(free->emitter);
                AudioAttenuation att;
                att.refDistance = 1.5f;
                att.maxDistance = kLineRange;
                att.lowpassDistance = 20.0f;
                free->emitter = Audio_EmitterCreate(snd, AudioBus::Machines, AudioPriority::Low, att, true);
                free->sound = snd;
            }
            free->key = lines[i].key;
            free->used = free->emitter >= 0;
            if (!free->used) continue;
            Audio_EmitterSetPosition(free->emitter, lines[i].pos);
            Audio_EmitterSetVolume(free->emitter, SpaceSound_Level("machine_line", 0.35f));
            Audio_EmitterSetPlaying(free->emitter, true);
        }
        for (Slot& s : lineSlots)
            if (s.emitter >= 0 && !s.used) Audio_EmitterSetPlaying(s.emitter, false);
    }

    void Scan(Planetoid& p) {
        live.clear();
        lines.clear();
        if (!p.plots) return;
        const Vector3 lis = p.toLocalD(Audio_GetListener().pos).toFloat();
        std::vector<std::pair<Int3, CellShape>> cells;
        for (auto& plotPtr : p.plots->plots) {
            Plot& plot = *plotPtr;
            if (plot.cells.empty() || Vector3Distance(plot.toBody({ 0, 0, 0 }), lis) > kRange + 200.0f) continue;
            PlotCache& pc = cache[(p.id * 1315423911ull) ^ plot.id];
            if (pc.version != plot.version) {
                pc.version = plot.version;
                pc.spots.clear();
                pc.lines.clear();
                const bool probeOn = PartsProbe_On(); // (#3564) gate on the env flag: Windows test processes read GetTime() ~0 (kb core.gotcha-headless-gettime)
                const double probeScan0 = probeOn ? GetTime() : 0.0; // (#3564)
                for (size_t i = 0; i < plot.parts.size(); ++i) {
                    const Part& part = plot.parts[i];
                    if (part.type == PartType::Count) continue;
                    const MachineLine line = MachineSound_LineOf(part.type);
                    const char* hum = MachineSound_Hum(part.type);
                    PartType as = part.type;
                    if (part.type == PartType::MbController) { // (#5253)
                        const MbDef* def = Multiblock_DefForController(part);
                        as = def ? MachineSound_MultiblockType(def->machine) : PartType::Count;
                        hum = MachineSound_Hum(as);
                    }
                    if (!hum && line == MachineLine::Count) continue;
                    Plot::Footprint(part, cells);
                    Vector3 c{ 0, 0, 0 };
                    for (const auto& cell : cells) c = Vector3Add(c, { cell.first.x + 0.5f, cell.first.y + 0.5f, cell.first.z + 0.5f });
                    if (!cells.empty()) c = Vector3Scale(c, kCellSize / (float)cells.size());
                    if (hum) pc.spots.push_back({ (int)i, part.type, as, hum, c });
                    else pc.lines.push_back({ line, c });
                }
                if (probeOn) Profiler_Sample("probe:machinesounds scan", (GetTime() - probeScan0) * 1000.0); // (#3564)
            }
            if (pc.spots.empty() && pc.lines.empty() && plot.belts.empty()) continue;
            bool anyWorking = false, electricWorking = false;
            const std::vector<int> stalled = Factory::StalledParts(p.id, plot.id);
            // (#1269) Rotation parts turn at their network's speed: transmission parts of a plot sound as one clatter at
            // their middle (a 20-shaft line is one voice, not twenty); machines and sources each by their own RPM.
            static std::vector<std::pair<int, float>> rpms;
            rpms.clear();
            bool anyRotation = false;
            for (const Spot& s : pc.spots) anyRotation = anyRotation || IsRotationPart(s.type);
            if (anyRotation) Factory::RotationSpeeds(p.id, plot.id, rpms);
            auto rpmOf = [&](int part) { for (const auto& kv : rpms) if (kv.first == part) return kv.second; return 0.0f; };
            Vector3 gearSum{ 0, 0, 0 };
            int gearN = 0;
            float gearRpm = 0.0f;
            for (const Spot& s : pc.spots) {
                const Vector3 at = plot.toBody(s.centre);
                const float d = Vector3Distance(at, lis);
                if (d > kRange) continue;
                if (IsRotationPart(s.type)) {
                    const float rpm = fabsf(rpmOf(s.part));
                    if (MachineSound_IsTransmission(s.type)) { gearSum = Vector3Add(gearSum, at); ++gearN; gearRpm += rpm; continue; }
                    anyWorking = anyWorking || rpm > 1.0f;
                    electricWorking = electricWorking || (rpm > 1.0f && (s.type == PartType::Motor || s.type == PartType::Dynamo || s.type == PartType::Alternator)); // (#5253) they draw or feed the cables
                    live.push_back({ KeyOf(p.id, plot.id, s.part), p.id, plot.id, s.part, s.type, p.toWorldD(DVec3(at)), d, rpm > 1.0f ? 1 : 0, s.hum, MachineSound_RpmPitch(rpm) });
                    continue;
                }
                const bool working = Factory::Working(p.id, plot.id, s.part);
                const bool stall = !working && std::find(stalled.begin(), stalled.end(), s.part) != stalled.end();
                const float rate = working ? std::clamp(Factory::WorkRate(p.id, plot.id, s.part), 0.0f, 1.0f) : 1.0f; // (#1356)
                anyWorking = anyWorking || working;
                electricWorking = electricWorking || (working && MachineSound_IsElectric(s.hum));
                const bool idles = MachineSound_IdleHums(s.as) && // (an unformed multiblock is silent)
                    (s.type != PartType::MbController || std::binary_search(plot.formed.begin(), plot.formed.end(), s.part));
                live.push_back({ KeyOf(p.id, plot.id, s.part), p.id, plot.id, s.part, s.type, p.toWorldD(DVec3(at)), d, working ? 1 : stall ? 2 : 0, s.hum, MachineSound_RatePitch(rate), rate, idles });
            }
            if (gearN > 0) {
                const Vector3 at = Vector3Scale(gearSum, 1.0f / gearN);
                const float rpm = gearRpm / gearN;
                live.push_back({ KeyOf(p.id, plot.id, -1), p.id, plot.id, -1, PartType::Shaft, p.toWorldD(DVec3(at)), Vector3Distance(at, lis),
                                 rpm > 1.0f ? 1 : 0, MachineSound_Hum(PartType::Shaft), MachineSound_RpmPitch(rpm) });
            }
            ScanLines(p, plot, pc, lis, anyWorking, electricWorking);
        }
    }
}

void MachineSounds_Reset() {
    for (Slot& s : slots) { Audio_EmitterDestroy(s.emitter); s = Slot{}; }
    for (Slot& s : lineSlots) { Audio_EmitterDestroy(s.emitter); s = Slot{}; }
    lines.clear();
    Waterworks_ResetFlow();
    Audio_EmitterDestroy(bedEmitter);
    bedEmitter = -1;
    cache.clear(); live.clear(); lastState.clear(); nextClick.clear();
}

void MachineSounds_Update(Scene& world, float dt) {
    (void)world; (void)dt;
    if (!Audio_Active() && !Audio_CaptionsWanted()) return;
    const double now = GetTime();
    if (now < nextScan) return;
    nextScan = now + 0.25;
    Planetoid* p = player.nearest;
    if (!p) return;
    PROFILE_SCOPE("audio:machines");
    Scan(*p);

    UpdateLines();

    // State cues (a machine first seen has no "before": no cue).
    std::unordered_map<uint64_t, int> seen;
    for (const Live& m : live) {
        auto it = lastState.find(m.key);
        const MachineCue cue = MachineSound_Cue(it == lastState.end() ? -1 : it->second, m.state);
        if (m.dist < kCueRange && !IsRotationPart(m.type)) { // (a shaft stopping is no finished batch)
            if (cue == MachineCue::Stall) { PlayCue("machine_stall", m.pos, 0.6f); nextClick[m.key] = now + 3.0; }
            else if (cue == MachineCue::Done) PlayCue("machine_done", m.pos, 0.45f);
            else if (m.state == 2 && m.dist < 24.0f && now >= nextClick[m.key]) { PlayCue("machine_click", m.pos, 0.5f); nextClick[m.key] = now + 3.0; }
        }
        seen[m.key] = m.state;
    }
    lastState.swap(seen);

    // The nearest audible machines get their own voices; the other working ones make the factory bed.
    std::vector<float> dist(live.size());
    std::vector<bool> audible(live.size());
    for (size_t i = 0; i < live.size(); ++i) {
        dist[i] = live[i].dist;
        audible[i] = live[i].state == 1 || (live[i].state == 0 && live[i].idles);
    }
    std::vector<int> picked;
    MachineSound_Pick(dist, audible, kMachineIndividual, picked);
    for (Slot& s : slots) s.used = false;
    std::vector<int> unplaced;
    for (int i : picked) { // keep a machine on the slot it already had
        bool kept = false;
        for (Slot& s : slots)
            if (!s.used && s.emitter >= 0 && s.key == live[i].key) { s.used = true; kept = true; break; }
        if (!kept) unplaced.push_back(i);
    }
    for (int i : unplaced) {
        Slot* free = nullptr;
        for (Slot& s : slots) if (!s.used) { free = &s; break; }
        if (!free) break;
        const int snd = Audio_Sound(live[i].hum);
        if (snd < 0) continue;
        if (free->sound != snd) { // another kind of hum: a new emitter
            Audio_EmitterDestroy(free->emitter);
            AudioAttenuation att;
            att.refDistance = 2.0f;
            att.maxDistance = kRange;
            att.lowpassDistance = 40.0f;
            free->emitter = Audio_EmitterCreate(snd, AudioBus::Machines, AudioPriority::Low, att, true);
            free->sound = snd;
        }
        free->key = live[i].key;
        free->used = free->emitter >= 0;
    }
    for (Slot& s : slots) {
        if (s.emitter < 0) continue;
        if (!s.used) { Audio_EmitterSetPlaying(s.emitter, false); continue; }
        const Live* m = nullptr;
        for (const Live& l : live) if (l.key == s.key) { m = &l; break; }
        if (!m) { Audio_EmitterSetPlaying(s.emitter, false); continue; }
        Audio_EmitterSetPosition(s.emitter, m->pos);
        Audio_EmitterSetVolume(s.emitter, m->state == 1 ? MachineSound_WorkVolume(m->rate) : SpaceSound_Level("machine_idle", 0.2f)); // (#1356) a slowed machine is quieter; idle: a quiet hum
        Audio_EmitterSetPitch(s.emitter, m->state == 1 ? m->pitch : 0.97f); // (rotation: by its RPM; #1356: working pitch by its work rate)
        Audio_EmitterSetPlaying(s.emitter, true);
    }
    // The bed: every other working machine in range, at their middle.
    int count = 0;
    DVec3 sum{};
    for (size_t i = 0; i < live.size(); ++i) {
        if (live[i].state != 1 || std::find(picked.begin(), picked.end(), (int)i) != picked.end()) continue;
        ++count;
        sum += live[i].pos;
    }
    if (bedEmitter < 0 && count > 0) {
        const int snd = Audio_Sound("factory_bed");
        AudioAttenuation att;
        att.refDistance = 12.0f;
        att.maxDistance = 140.0f;
        att.lowpassDistance = 90.0f;
        if (snd >= 0) bedEmitter = Audio_EmitterCreate(snd, AudioBus::Machines, AudioPriority::Low, att, true);
    }
    if (bedEmitter >= 0) {
        if (count > 0) Audio_EmitterSetPosition(bedEmitter, sum * (1.0 / count));
        Audio_EmitterSetVolume(bedEmitter, MachineSound_BedVolume(count));
        Audio_EmitterSetPlaying(bedEmitter, count > 0);
    }
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#1243): hums by type, cues by state change, the bed's growth, the nearest-first pick ----
#include "unit_helpers.h"
#include "subtitles.h"
#include <set>

TEST(MachineSounds, CueLevelsInShippedFile) {
    std::ifstream in("resources/data/sound_levels.txt", std::ios::binary);
    ASSERT_TRUE(in);
    const std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    std::vector<std::pair<std::string, float>> parsed;
    ASSERT_TRUE(SpaceSound_ParseLevels(text, parsed));
    const auto find = [&](const char* n) {
        for (const auto& p : parsed) if (p.first == n) return p.second;
        return -1.0f;
    };
    EXPECT_FLOAT_EQ(find("machine_stall"), 0.6f);
    EXPECT_FLOAT_EQ(find("machine_done"), 0.45f);
    EXPECT_FLOAT_EQ(find("machine_click"), 0.5f);
}

TEST(MachineSounds, LoopLevelsInShippedFile) {
    std::ifstream in("resources/data/sound_levels.txt", std::ios::binary);
    ASSERT_TRUE(in);
    const std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    std::vector<std::pair<std::string, float>> parsed;
    ASSERT_TRUE(SpaceSound_ParseLevels(text, parsed));
    const auto find = [&](const char* n) {
        for (const auto& p : parsed) if (p.first == n) return p.second;
        return -1.0f;
    };
    EXPECT_FLOAT_EQ(find("machine_work"), 0.8f);
    EXPECT_FLOAT_EQ(find("machine_idle"), 0.2f);
    EXPECT_FLOAT_EQ(find("machine_line"), 0.35f);
    EXPECT_FLOAT_EQ(find("machine_bed"), 0.18f);
}

TEST(MachineSounds, HumsByTypeAndTier) {
    EXPECT_STREQ(MachineSound_Hum(PartType::Campfire), "hum_fire");
    EXPECT_STREQ(MachineSound_Hum(PartType::Boiler), "hum_steam");
    EXPECT_STREQ(MachineSound_Hum(PartType::Macerator), "hum_lv");
    EXPECT_STREQ(MachineSound_Hum(PartType::Electrolyzer), "hum_mv");
    EXPECT_STREQ(MachineSound_Hum(PartType::ArcFurnace), "hum_hv");
    EXPECT_STREQ(MachineSound_Hum(PartType::FusionReactor), "hum_ev");
    EXPECT_EQ(MachineSound_Hum(PartType::Chest), nullptr);
    // (#1269) mechanical power
    EXPECT_STREQ(MachineSound_Hum(PartType::Shaft), "mech_gears");
    EXPECT_STREQ(MachineSound_Hum(PartType::Gearbox), "mech_gears");
    EXPECT_STREQ(MachineSound_Hum(PartType::WaterWheel), "mech_waterwheel");
    EXPECT_STREQ(MachineSound_Hum(PartType::Millstone), "mech_millstone");
    EXPECT_EQ(MachineSound_Hum(PartType::StressGauge), nullptr);
    EXPECT_TRUE(MachineSound_IsTransmission(PartType::Cogwheel));
    EXPECT_FALSE(MachineSound_IsTransmission(PartType::Windmill));
    EXPECT_FALSE(MachineSound_IdleHums(PartType::Shaft));
    EXPECT_FLOAT_EQ(MachineSound_RpmPitch(64.0f), 1.0f);
    EXPECT_FLOAT_EQ(MachineSound_RpmPitch(-128.0f), 2.0f);
    EXPECT_FLOAT_EQ(MachineSound_RpmPitch(8.0f), 0.5f);
    EXPECT_FLOAT_EQ(MachineSound_RpmPitch(1000.0f), 2.0f);
    EXPECT_TRUE(MachineSound_IdleHums(PartType::Macerator));
    EXPECT_FALSE(MachineSound_IdleHums(PartType::Generator));
    EXPECT_FALSE(MachineSound_IdleHums(PartType::Campfire));
}

TEST(MachineSounds, CuesOnStateChanges) {
    EXPECT_EQ(MachineSound_Cue(-1, 2), MachineCue::None);  // just seen
    EXPECT_EQ(MachineSound_Cue(1, 2), MachineCue::Stall);
    EXPECT_EQ(MachineSound_Cue(0, 2), MachineCue::Stall);
    EXPECT_EQ(MachineSound_Cue(1, 0), MachineCue::Done);
    EXPECT_EQ(MachineSound_Cue(2, 0), MachineCue::None);   // a stall cleared by taking the outputs: no chime
    EXPECT_EQ(MachineSound_Cue(0, 1), MachineCue::None);
    EXPECT_EQ(MachineSound_Cue(1, 1), MachineCue::None);
}

TEST(MachineSounds, RateScalesPitchAndVolume) {
    EXPECT_FLOAT_EQ(MachineSound_RatePitch(1.0f), 1.0f);
    EXPECT_FLOAT_EQ(MachineSound_RatePitch(0.0f), 0.85f);
    EXPECT_FLOAT_EQ(MachineSound_RatePitch(0.625f), 0.94375f);
    EXPECT_FLOAT_EQ(MachineSound_RatePitch(2.0f), 1.0f) << "clamped";
    EXPECT_FLOAT_EQ(MachineSound_RatePitch(-1.0f), 0.85f) << "clamped";
    EXPECT_FLOAT_EQ(MachineSound_WorkVolume(1.0f), 0.8f) << "full speed: the volume it had";
    EXPECT_FLOAT_EQ(MachineSound_WorkVolume(0.5f), 0.6f);
    EXPECT_FLOAT_EQ(MachineSound_WorkVolume(0.0f), 0.4f);
    EXPECT_LT(MachineSound_WorkVolume(0.0f), MachineSound_WorkVolume(1.0f));
}

TEST(MachineSounds, TheBedStaysTameAndThePickIsNearestFirst) {
    EXPECT_FLOAT_EQ(MachineSound_BedVolume(0), 0.0f);
    EXPECT_LT(MachineSound_BedVolume(1), MachineSound_BedVolume(10));
    EXPECT_LT(MachineSound_BedVolume(100) - MachineSound_BedVolume(50), 0.2f);
    EXPECT_LE(MachineSound_BedVolume(100000), 1.0f);
    const std::vector<float> d = { 30, 5, 12, 2, 50, 8 };
    const std::vector<bool> a = { true, true, false, true, true, true };
    std::vector<int> out;
    MachineSound_Pick(d, a, 3, out);
    ASSERT_EQ(out.size(), 3u);
    EXPECT_EQ(out[0], 3);
    EXPECT_EQ(out[1], 1);
    EXPECT_EQ(out[2], 5); // (index 2 is nearer but silent)
}

TEST(MachineSounds, SteamLvAndMagicMachinesHum) {
    const std::pair<PartType, const char*> table[] = {
        { PartType::SteamEngine, "hum_steam" }, { PartType::Dynamo, "hum_lv" }, { PartType::Motor, "hum_lv" }, { PartType::SteamLab, "hum_steam" },
        { PartType::SteamAssembler, "mech_press" }, { PartType::Bellows, "hum_steam" }, { PartType::Bloomery, "hum_fire" },
        { PartType::LvAssembler, "hum_lv" }, { PartType::Compressor, "hum_lv" }, { PartType::Cutter, "hum_lv" }, { PartType::LvLab, "hum_lv" },
        { PartType::MvLab, "hum_mv" }, { PartType::HvLab, "hum_hv" }, { PartType::Cauldron, "hum_fire" },
        { PartType::ManaSiphon, "hum_mana" }, { PartType::ManaDynamo, "hum_mana" }, { PartType::Distillery, "hum_mana" },
        { PartType::ManaMixer, "hum_mana" }, { PartType::InfusionCoil, "hum_mana" },
        { PartType::TransmutationChamberLv, "hum_mana" }, { PartType::TransmutationChamberMv, "hum_mana" },
        { PartType::SteamTurbine, "hum_steam" }, { PartType::Alternator, "hum_mv" } };
    for (const auto& [type, hum] : table) EXPECT_STREQ(MachineSound_Hum(type), hum) << (int)type;
    EXPECT_EQ(MachineSound_Hum(PartType::TransmutationCircle), nullptr) << "by hand";
    EXPECT_FALSE(MachineSound_IdleHums(PartType::Motor)) << "a still motor is silent";
    EXPECT_FALSE(MachineSound_IdleHums(PartType::Dynamo));
    EXPECT_FALSE(MachineSound_IdleHums(PartType::ManaDynamo));
    EXPECT_TRUE(MachineSound_IdleHums(PartType::LvAssembler));
}

TEST(MachineSounds, EveryHumAndLineLoopCanBeSynthesised) {
    std::set<std::string> names;
    for (int t = 0; t < (int)PartType::Count; ++t)
        if (const char* h = MachineSound_Hum((PartType)t)) names.insert(h);
    for (int l = 0; l < (int)MachineLine::Count; ++l) names.insert(MachineSound_LineLoop((MachineLine)l));
    for (const std::string& n : names) EXPECT_TRUE(Audio_HasProcedural(n.c_str())) << n;
}

TEST(MachineSounds, MultiblocksHumAsTheirMachine) {
    EXPECT_STREQ(MachineSound_MultiblockHum("coke_oven"), "hum_fire");
    EXPECT_STREQ(MachineSound_MultiblockHum("boiler"), "hum_steam");
    EXPECT_STREQ(MachineSound_MultiblockHum("macerator"), "hum_lv");
    EXPECT_EQ(MachineSound_MultiblockHum(""), nullptr) << "a tank";
    EXPECT_TRUE(MachineSound_IdleHums(MachineSound_MultiblockType("macerator"))) << "a powered idle multiblock hums";
    EXPECT_FALSE(MachineSound_IdleHums(MachineSound_MultiblockType("coke_oven")));
    EXPECT_FALSE(MachineSound_IdleHums(MachineSound_MultiblockType("generator")));
    EXPECT_FALSE(MachineSound_IdleHums(MachineSound_MultiblockType("")));
    for (const MbDef& def : Multiblock_All().defs)
        if (!def.machine.empty()) EXPECT_NE(MachineSound_MultiblockHum(def.machine), nullptr) << def.id;
}

TEST(MachineSounds, LinesByPartAndWhenTheySound) {
    EXPECT_EQ(MachineSound_LineOf(PartType::Conveyor), MachineLine::Belt);
    EXPECT_EQ(MachineSound_LineOf(PartType::Pipe), MachineLine::Pipe);
    EXPECT_EQ(MachineSound_LineOf(PartType::Outlet), MachineLine::Pipe);
    EXPECT_EQ(MachineSound_LineOf(PartType::Cable), MachineLine::Cable);
    EXPECT_EQ(MachineSound_LineOf(PartType::Chest), MachineLine::Count);
    EXPECT_FALSE(MachineSound_LineActive(MachineLine::Belt, false, false, true, true));
    EXPECT_TRUE(MachineSound_LineActive(MachineLine::Belt, true, false, false, false));
    EXPECT_TRUE(MachineSound_LineActive(MachineLine::Belt, false, true, false, false));
    EXPECT_FALSE(MachineSound_LineActive(MachineLine::Pipe, true, true, false, true));
    EXPECT_TRUE(MachineSound_LineActive(MachineLine::Pipe, false, false, true, false));
    EXPECT_FALSE(MachineSound_LineActive(MachineLine::Cable, true, true, true, false));
    EXPECT_TRUE(MachineSound_LineActive(MachineLine::Cable, false, false, false, true));
}

TEST(MachineSounds, CaptionsWantedRunsWithoutDevice) {
    SubtitleLevel lvl = Subtitles_Level();
    Planetoid* savedNearest = player.nearest;
    Subtitles_SetLevel(SubtitleLevel::All);
    player.nearest = nullptr;
    Audio_DebugFailDevice(true);
    Audio_Init();
    Audio_DebugFailDevice(false);
    ASSERT_FALSE(Audio_Active());
    ASSERT_TRUE(Audio_CaptionsWanted());
    const int before = Audio_DebugInactiveCount();
    MachineSounds_Update(UnitTest::FieldOnlyScene(), 0.016f);
    EXPECT_EQ(before + 1, Audio_DebugInactiveCount()); // the gate consulted Audio_Active exactly once, then ran into the no-planet return
    Audio_Shutdown();
    Subtitles_SetLevel(lvl);
    player.nearest = savedNearest;
}

TEST(MachineSounds, ManyLinesKeepToTheVoiceCap) {
    std::vector<float> d;
    for (int i = 0; i < 200; ++i) d.push_back(200.0f - i);
    std::vector<int> out;
    MachineSound_Pick(d, std::vector<bool>(d.size(), true), kMachineLineVoices, out);
    ASSERT_EQ((int)out.size(), kMachineLineVoices);
    EXPECT_EQ(out[0], 199) << "the nearest";
}
#endif
