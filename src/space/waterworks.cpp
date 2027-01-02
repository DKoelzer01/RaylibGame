#include "waterworks.h"
#include "factory.h"
#include "factorywater.h"
#include "fluid.h"
#include "pipetanknet.h"
#include "plots.h"
#include "s0world.h"
#include "world.h"
#include "worldtypes.h"
#include "plantedfault.h"

#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <string>
#include <tuple>

namespace {
    double accum = 0.0;
    WaterworksStats stats;
    double flowClock = 0.0; // (#5253) sim seconds, for the hold below
    std::map<std::pair<uint64_t, uint32_t>, double> flowUntil; // (#5253) plots whose pumps moved water lately: until when
    // (#5253) How long one delivery counts as flowing: the pump's cycle plus a margin (machine_recipes.txt: water pump 40
    // ticks; rotary pump 500 ticks at its rated 32 RPM, longer on a slower shaft, 8 RPM the least). Hand pump: each pass.
    float FlowHold(PartType pump, float rpm) {
        if (pump == PartType::HandPump) return 1.0f;
        if (pump == PartType::RotaryPump) return 25.0f * 32.0f / std::max(8.0f, fabsf(rpm)) + 3.0f;
        return 4.0f;
    }
    void NoteFlow(uint64_t body, uint32_t plot, float hold) {
        double& until = flowUntil[{ body, plot }];
        until = std::max(until, flowClock + hold);
    }
    std::unordered_map<std::string, float> handPumped; // "body/plot/part" -> m^3 pumped by hand since the last pass (#280)
    // A hand pump's S0 take is answered a step later: its strokes are kept for that many passes until the water is collected.
    constexpr int kHandWaitPasses = 10;
    std::unordered_map<std::string, int> handWaits; // passes a hand pump has waited, by HandKey
    std::string HandKey(uint64_t body, uint32_t plot, int part) { return std::to_string(body) + "/" + std::to_string(plot) + "/" + std::to_string(part); }
    inline int64_t CellKey(Int3 c) { return PipeTankNet_CellKey({ c.x, c.y, c.z }); }
    // The sinks one pump reaches, each part once, ascending part index. tank: the lowest cell key of the first network it
    // touches (pumps on one network share it), or -1 - part for sinks against the pump alone.
    struct PumpRoute { int pump; std::vector<int> outlets, tanks; int64_t tank = 0; std::vector<int64_t> tankKeys; }; // tankKeys: every joined network's front key; tank is the first
    struct PlotScan { // (#3564) per-plot scan cache: a plot is rescanned only when its version changed
        uint32_t version = 0xFFFFFFFFu; // the plot version the scan was built from
        uint64_t mix = 0;               // body id and plot id mixed; used only for pruning
        std::vector<PumpRoute> routes; // one per pump, in part order
        std::vector<PipeTankNetwork> nets; // (#3682) the pipe networks this scan was built from, for carrying tanks across layout changes
    };
    std::map<std::pair<uint64_t, uint32_t>, PlotScan> plotScans; // key (body id, plot id): neither is reused in a process
    // (#3682) What each network's tank keeps between passes (under a litre per sink tank plus a fill unit; not saved).
    // (#5768) wantCarry, pourCarry: the 1/255 ml rests of the S0 calls (pourCarry is water, not yet poured). refusedUm: what
    // S0 outlets had no room for on the last pass; it is back in the tank, and the next intake is that much smaller.
    struct NetTank { PipeTank tank; int64_t residue = 0, wantCarry = 0, pourCarry = 0, refusedUm = 0; };
    std::map<std::tuple<uint64_t, uint32_t, int64_t>, NetTank> netTanks; // body, plot, PumpRoute::tank

    // (#3682) Every world-water call of the pipes, in whole fill units of a 0.25 m cell (kPipeTankCellUnitMl / 255 ml). The
    // half unit keeps the fluid sim's float -> units truncation from losing one.
    constexpr double kUnitM3 = kPipeTankCellUnitMl * 1e-6 / kPipeTankFillUnitsPerCell;
    float UnitsToM3(int64_t units) { return (float)((units + 0.5) * kUnitM3); }
    int64_t M3ToUnits(double m3) { return (int64_t)floor(m3 / kUnitM3 + 0.25); }
    // +-2.5 m: the reach 1 m cells gave a 1.6 m radius (cells to +-2, reaching 2.5 m; W4c)
    constexpr float kIntakeReachM = 2.5f;
    // The old water's calls (tests put a finite one in their place).
    float (*oldTake)(Planetoid&, Vector3, float) = [](Planetoid& body, Vector3 at, float m3) { return Fluid::Take(body, at, m3, kIntakeReachM); };
    void (*oldPour)(Planetoid&, Vector3, float) = [](Planetoid& body, Vector3 at, float m3) { Fluid::Pour(body, at, m3); };

    // (#4176) The pump or outlet part, as S0 knows it from pass to pass.
    uint64_t Who(uint64_t body, uint32_t plot, int part) {
        return ((body * 0x9E3779B97F4A7C15ull + plot) * 0x9E3779B97F4A7C15ull + (uint64_t)part) | (1ull << 63); // not the bucket's
    }

    // (#6371) One fill unit and one water unit in 1/255 ml, the measure of a powered pump's remainder.
    constexpr int64_t kFillHeld = kPipeTankCellUnitMl;
    static_assert(kPumpUnitHeld == (int64_t)(kWaterPerUnit * factorywater::kUmPerM3) * kPipeTankFillUnitsPerCell);

    // (#5768) The pump's intake, up to `units` fill units. The old water's comes back in `oldUnits`. Returns the ml taken;
    // the caller credits them. exactUm (#6371): what S0 is asked for, in ml (-1: the fill units').
    double Intake(Planetoid& body, Vector3 at, int64_t units, int64_t exactUm, NetTank& net, int64_t& oldUnits, uint64_t who, bool& askedS0) {
        oldUnits = 0;
        askedS0 = false;
        if (units <= 0) return 0.0;
        int64_t carry = net.wantCarry;
        const int64_t ask = exactUm >= 0 ? exactUm : factorywater::UmFromUnits(units, carry);
        const int64_t um = factorywater::Take(body, at, kIntakeReachM, ask, who);
        if (um != factorywater::kNotS0) {
            askedS0 = true;
            net.wantCarry = carry;
            return (double)um;
        }
        oldUnits = std::min(units, M3ToUnits(oldTake(body, at, UnitsToM3(units))));
        return oldUnits * kUnitM3 * factorywater::kUmPerM3;
    }
    // (#5768) One outlet's share of a pass. What S0 had no room for goes back into the tank (refusedUm).
    // (#6185) So does all of it where S0 does not answer under "S0 only": the old water refuses every pour there.
    void Outflow(Planetoid& body, Vector3 at, int64_t units, NetTank& net, uint64_t who) {
        if (units <= 0) return;
        int64_t carry = net.pourCarry;
        const int64_t um = factorywater::UmFromUnits(units, carry);
        int64_t added = factorywater::Pour(body, at, um, who);
        if (added == factorywater::kNotS0) {
            if (!s0world::Owns(body)) { oldPour(body, at, UnitsToM3(units)); return; }
            added = 0;
        }
        net.pourCarry = carry;
        net.tank.fluid = 0;
        net.tank.amount += um - added;
        net.refusedUm += um - added;
    }
}

namespace {
    // (#3682) Network membership is the shared pipe component (PipeTankNet_BuildCells): a pump reaches the sinks face-joined
    // to its own cells or to any pipe network its cells touch. Sinks never carry water on to further pipes.
    void RouteNetworks(const Plot& pl, std::vector<PumpRoute>& routes, const std::vector<CInt3>& pipeCells,
                       const std::unordered_map<int64_t, int>& outlets, const std::unordered_map<int64_t, int>& tanks) {
        if (routes.empty()) return;
        const std::vector<PipeTankNetwork> nets = PipeTankNet_BuildCells(pipeCells);
        std::unordered_map<int64_t, int> netOf; // pipe cell key -> network
        for (int n = 0; n < (int)nets.size(); ++n)
            for (int64_t key : nets[n].runIds) netOf[key] = n;
        const int d[6][3] = { { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
        std::vector<PumpRoute> netSinks(nets.size(), PumpRoute{ -1, {}, {} });
        // What touches `key`'s cell: sinks into `to`, pipe networks into `joined` (nullable).
        const auto touch = [&](Int3 c, PumpRoute& to, std::set<int>* joined) {
            for (auto& o : d) {
                const int64_t k = CellKey({ c.x + o[0], c.y + o[1], c.z + o[2] });
                if (auto it = outlets.find(k); it != outlets.end()) to.outlets.push_back(it->second);
                else if (auto t = tanks.find(k); t != tanks.end()) to.tanks.push_back(t->second);
                else if (auto p = netOf.find(k); joined && p != netOf.end()) joined->insert(p->second);
            }
        };
        for (const CInt3& c : pipeCells) touch({ c.x, c.y, c.z }, netSinks[netOf[CellKey({ c.x, c.y, c.z })]], nullptr);
        std::vector<std::pair<Int3, CellShape>> fp;
        const auto unique = [](std::vector<int>& v) { std::sort(v.begin(), v.end()); v.erase(std::unique(v.begin(), v.end()), v.end()); };
        for (PumpRoute& r : routes) {
            std::set<int> joined;
            Plot::Footprint(pl.parts[r.pump], fp);
            for (auto& c : fp) touch(c.first, r, &joined);
            r.tank = joined.empty() ? -1 - (int64_t)r.pump : nets[*joined.begin()].runIds.front();
            for (int n : joined) r.tankKeys.push_back(nets[n].runIds.front());
            for (int n : joined) {
                r.outlets.insert(r.outlets.end(), netSinks[n].outlets.begin(), netSinks[n].outlets.end());
                r.tanks.insert(r.tanks.end(), netSinks[n].tanks.begin(), netSinks[n].tanks.end());
            }
            unique(r.outlets);
            unique(r.tanks);
        }
    }
}

WaterworksScanStats& Waterworks_ScanStats() { static WaterworksScanStats s; return s; } // (#3564)

void Waterworks_Update(Scene& world, float dt) {
    accum += dt;
    flowClock += dt;
    if (accum < 0.5) return;
    accum = 0.0;
    stats.pumps = stats.networks = stats.outlets = stats.dry = 0;
    std::vector<std::pair<Int3, CellShape>> fp;
    std::unordered_set<uint64_t> live; // (#3564) mixes of the (body, plot) pairs this pass saw
    for (auto& obj : world.objects) {
        Planetoid* body = dynamic_cast<Planetoid*>(obj.get());
        if (!body || !body->plots) continue;
        for (auto& pl : body->plots->plots) {
            PROFILE_SCOPE("waterworks scan"); // (#3564) this plot's part scan (covers its pipe networks too)
            // (#3564) version gate: the scan is cached per plot; rebuild only when the version changed.
            const uint64_t mix = body->id * 0x9E3779B97F4A7C15ull + pl->id;
            live.insert(mix);
            PlotScan& sc = plotScans[{ body->id, pl->id }];
            if (sc.version != pl->version) {
                // (#3682) Carry each old network's tank and residue into the rebuild, so a layout change neither
                // loses water nor strands it under a key the new networks no longer use.
                bool hadNets = false;
                std::vector<PipeTankNetwork> oldNets;
                std::vector<NetTank> oldStates;
                if (!sc.nets.empty()) {
                    hadNets = true;
                    oldNets = sc.nets;
                    for (auto& net : oldNets) {
                        auto it = net.runIds.empty() ? netTanks.end() : netTanks.find({ body->id, pl->id, net.runIds.front() });
                        if (it != netTanks.end()) { net.tank.fluid = it->second.tank.fluid; net.tank.amount = it->second.tank.amount; net.residue = it->second.residue; oldStates.push_back(it->second); } // (#3682) keep the capacity built from the pipe cells: the held tank's INT64_MAX/1024 pass-through capacity would overflow PipeTank_Split on a split with 1025+ cells
                        else oldStates.push_back(NetTank{});
                    }
                }
                sc.routes.clear();
                std::vector<CInt3> pipeCells;
                std::unordered_map<int64_t, int> outlets, tanks; // cell -> part index
                for (int i = 0; i < (int)pl->parts.size(); ++i) {
                    ++Waterworks_ScanStats().waterworksPartsScanned; // (#3564) every part the scan actually looks at
                    const Part& part = pl->parts[i];
                    if (IsWaterPump(part.type)) sc.routes.push_back({ i, {}, {} }); // (#1734, #3004) every pump type
                    else if (part.type == PartType::Pipe || part.type == PartType::Outlet) {
                        Plot::Footprint(part, fp);
                        for (auto& c : fp) {
                            if (part.type == PartType::Pipe) pipeCells.push_back({ c.first.x, c.first.y, c.first.z });
                            else outlets[CellKey(c.first)] = i;
                        }
                    } else if (Factory::TakesWater(part.type, part.material)) { // (#2260: fluid input hatches too)
                        Plot::Footprint(part, fp);
                        for (auto& c : fp) tanks[CellKey(c.first)] = i;
                    }
                }
                RouteNetworks(*pl, sc.routes, pipeCells, outlets, tanks);
                if (hadNets) {
                    std::vector<PipeTankNetwork> carried = PipeTankNet_RebuildCells(oldNets, pipeCells);
                    for (auto it = netTanks.begin(); it != netTanks.end();) {
                        // (#3682) Direct-sink pumps key their tank `-1 - pump` (negative); they have no pipe
                        // network to rebuild into, so their held water must survive any rescan untouched.
                        if (std::get<0>(it->first) == body->id && std::get<1>(it->first) == pl->id && std::get<2>(it->first) >= 0) it = netTanks.erase(it);
                        else ++it;
                    }
                    // (#3682) The S0 rests follow the residue: each old net's wantCarry/pourCarry/refusedUm go to the
                    // last carried net (in `carried` order) sharing a runId with it -- the highest-index destination,
                    // as Carry gives the residue -- accumulating when several old nets map to one destination.
                    std::vector<NetTank> rests(carried.size());
                    for (int i = 0; i < (int)oldNets.size(); ++i) {
                        int dest = -1;
                        for (int j = 0; j < (int)carried.size(); ++j) {
                            bool shares = false;
                            for (int64_t id : oldNets[i].runIds)
                                if (std::binary_search(carried[j].runIds.begin(), carried[j].runIds.end(), id)) { shares = true; break; }
                            if (shares) dest = j; // keep scanning: the last match is the highest-index destination
                        }
                        if (dest >= 0) {
                            rests[dest].wantCarry += oldStates[i].wantCarry;
                            rests[dest].pourCarry += oldStates[i].pourCarry;
                            rests[dest].refusedUm += oldStates[i].refusedUm;
                        }
                    }
                    for (int j = 0; j < (int)carried.size(); ++j) {
                        auto& net = carried[j];
                        const NetTank& old = rests[j];
                        if (net.tank.amount > 0 || net.residue > 0 || old.wantCarry > 0 || old.pourCarry > 0 || old.refusedUm > 0)
                            netTanks[{ body->id, pl->id, net.runIds.front() }] = NetTank{ net.tank, net.residue, old.wantCarry, old.pourCarry, old.refusedUm };
                    }
                    sc.nets = carried;
                } else sc.nets = PipeTankNet_BuildCells(pipeCells);
                sc.version = pl->version;
                sc.mix = mix;
            }
            for (const PumpRoute& route : sc.routes) {
                const int pump = route.pump;
                ++stats.pumps;
                Plot::Footprint(pl->parts[pump], fp);
                std::vector<Int3> pumpCells;
                Vector3 bottom = { 0, 0, 0 };
                int minY = INT32_MAX;
                for (auto& c : fp) { pumpCells.push_back(c.first); minY = std::min(minY, c.first.y); }
                int nb = 0;
                for (const Int3& c : pumpCells) if (c.y == minY) { bottom = Vector3Add(bottom, { (float)c.x, (float)c.y, (float)c.z }); ++nb; }
                bottom = Vector3Scale(bottom, 1.0f / std::max(1, nb));
                // Hand pumping since the last pass is used now or dropped: never banked while nothing takes it (#280 review).
                const bool byHand = pl->parts[pump].type == PartType::HandPump;
                float handM3 = 0.0f;
                if (byHand) { auto it = handPumped.find(HandKey(body->id, pl->id, pump)); if (it != handPumped.end()) { handM3 = it->second; handPumped.erase(it); } }
                // Boilers take only the room left in their tanks (#229 review): a full boiler is not a sink, so the
                // world's water is never pumped into nothing.
                std::vector<std::pair<int, int>> tankRooms; // part, litres of room
                for (int part : route.tanks) {
                    const int r = Factory::TankRoom(body->id, pl->id, part);
                    if (r >= 100) tankRooms.push_back({ part, r });
                }
                // (#6371) A pump with a remainder that does not ask this pass is no longer "found no water".
                const auto notAsking = [&] {
                    if (!byHand && Factory::PumpHeld(body->id, pl->id, pump) > 0) Factory::PumpDrain(body->id, pl->id, pump, 0, 0);
                };
                if (route.outlets.empty() && tankRooms.empty()) { notAsking(); continue; } // nowhere to send it: the pump fills up and stops
                ++stats.networks;
                const std::vector<int>& outParts = route.outlets;
                stats.outlets += (int)outParts.size();
                int units = byHand ? (int)ceilf(handM3 / kWaterPerUnit) : Factory::PumpWater(body->id, pl->id, pump); // less what earlier drains still have queued
                if (units <= 0) { notAsking(); continue; }
                // From under the pump; only the units the world actually gave leave the pump (a dry or short
                // intake keeps the rest).
                const Vector3 intake = Vector3Subtract(pl->toBody({ (bottom.x + 0.5f) * kCellSize, bottom.y * kCellSize, (bottom.z + 0.5f) * kCellSize }), Vector3Scale(pl->up, 0.7f));
                NetTank& net = netTanks[{ body->id, pl->id, route.tank }];
                std::vector<int> rooms; // litres
                int64_t roomL = 0;
                for (const auto& [part, room] : tankRooms) { rooms.push_back(room); roomL += room; }
                // (#6371) A powered pump sends on whole units only and keeps what it has of the next one. Tanks alone: no
                // more units than they have room for.
                const int64_t heldWas = byHand ? 0 : Factory::PumpHeld(body->id, pl->id, pump);
                if (!byHand && outParts.empty()) units = (int)std::min<int64_t>(units, roomL / (int64_t)(kWaterPerUnit * 1000));
                if (units <= 0) { notAsking(); continue; }
                int64_t want = byHand ? M3ToUnits(handM3) : (units * kPumpUnitHeld - heldWas + kFillHeld - 1) / kFillHeld;
                if (byHand && outParts.empty()) want = std::min(want, PipeTankNet_UnitsForRoom(net.tank, net.residue, roomL)); // no more than they hold
                if (PlantedFault("factory-pump-no-lift")) want = 0; // (#3715) planted fault: the pump's intake takes nothing
                int64_t got = 0; // old-water fill units
                // (#5768) Water the outlets refused is still in the tank: take that much less (tanks alone: counted above).
                int64_t held = 0;
                if (net.refusedUm > 0 && !outParts.empty())
                    held = std::min(want, (net.tank.amount * kPipeTankFillUnitsPerCell + net.residue + net.pourCarry
                                           + kPipeTankCellUnitMl - 1) / kPipeTankCellUnitMl);
                int64_t ask = want - held, exactUm = -1; // fill units; ml for S0 (-1: the fill units')
                if (!byHand) {
                    // (#6371) The rest of the pump's units; no more than them with what already waits in the tank.
                    const int64_t need = want == 0 ? 0 : std::max<int64_t>(0, units * kPumpUnitHeld - std::max(heldWas, held * kFillHeld));
                    ask = (need + kFillHeld - 1) / kFillHeld;
                    exactUm = (need + kPipeTankFillUnitsPerCell - 1) / kPipeTankFillUnitsPerCell;
                }
                bool askedS0 = false;
                const double gotUm = Intake(*body, intake, ask, exactUm, net, got, Who(body->netId, pl->id, pump), askedS0);
                if (byHand && askedS0) {
                    net.tank.fluid = 0;
                    net.tank.amount += (int64_t)gotUm;
                }
                if (byHand) {
                    const std::string key = HandKey(body->id, pl->id, pump);
                    if (askedS0 && gotUm <= 0.0 && ++handWaits[key] < kHandWaitPasses) handPumped[key] = handM3;
                    else handWaits.erase(key);
                }
                const bool dry = gotUm <= 0.0 && (held == 0 || (byHand ? held < want : ask > 0));
                if (dry) ++stats.dry; // it asked and got nothing
                stats.pumped += std::max(0.0, gotUm) / factorywater::kUmPerM3;
                bool sent = gotUm > 0.0;
                if (!byHand) {
                    // (#6371) Exact: S0 answers in ml, the old water in fill units.
                    const int64_t total = heldWas + (askedS0 ? (int64_t)std::max(0.0, gotUm) * kPipeTankFillUnitsPerCell : got * kFillHeld);
                    const int full = (int)(total / kPumpUnitHeld);
                    if (gotUm > 0.0) Factory::PumpDrain(body->id, pl->id, pump, full, (int)(total - full * kPumpUnitHeld - heldWas));
                    else if (dry && heldWas > 0) Factory::PumpDry(body->id, pl->id, pump); // it shows "no water"
                    else notAsking(); // what waits in the pipes covers it
                    if (gotUm > 0.0) stats.pumpedMl += (int64_t)gotUm;
                    if (full > 0) {
                        net.tank.fluid = 0;
                        net.tank.amount += full * (kPumpUnitHeld / kPipeTankFillUnitsPerCell);
                    }
                    got = 0; // the pass has nothing of its own to credit
                    sent = full > 0;
                } else if (gotUm > 0.0 && got == 0) stats.pumpedMl += (int64_t)gotUm; // S0's: the pass's ledger counts fill units only
                if (!sent && held == 0) continue;
                if (sent)
                    NoteFlow(body->id, pl->id, FlowHold(pl->parts[pump].type, // (#5253)
                        pl->parts[pump].type == PartType::RotaryPump ? Factory::RotationAt(body->id, pl->id, pump).rpm : 0.0f));
                net.refusedUm = 0;
                PipeTankLedger ledger;
                const PipeTankPass pass = PipeTankNet_RunPass(net.tank, net.residue, got, rooms, (int)outParts.size(), &ledger);
                stats.pumpedMl += ledger.pumped;
                for (size_t i = 0; i < tankRooms.size(); ++i) Factory::AddWater(body->id, pl->id, tankRooms[i].first, pass.drawLitres[i]);
                for (size_t i = 0; i < outParts.size(); ++i) {
                    Plot::Footprint(pl->parts[outParts[i]], fp);
                    const Int3 c = fp.empty() ? pl->parts[outParts[i]].origin : fp[0].first;
                    Outflow(*body, pl->toBody({ (c.x + 0.5f) * kCellSize, (c.y + 0.5f) * kCellSize, (c.z + 0.5f) * kCellSize }), pass.outletUnits[i], net, Who(body->netId, pl->id, outParts[i]));
                }
            }
        }
    }
    for (auto it = plotScans.begin(); it != plotScans.end();) { // (#3564) drop entries of plots that are gone
        if (live.count(it->second.mix)) ++it; else it = plotScans.erase(it);
    }
}

WaterworksStats Waterworks_Stats() { return stats; }
bool Waterworks_Flowing(uint64_t body, uint32_t plot) {
    const auto it = flowUntil.find({ body, plot });
    return it != flowUntil.end() && it->second > flowClock;
}

void Waterworks_ResetFlow() { flowUntil.clear(); netTanks.clear(); handWaits.clear(); }

namespace {
NetTank* BucketNet(uint64_t body, uint32_t plot, Int3 cell) { // the held tank of the scanned network holding `cell`
    auto sc = plotScans.find({ body, plot });
    if (sc == plotScans.end()) return nullptr;
    const int64_t key = CellKey(cell);
    for (const auto& net : sc->second.nets)
        if (std::binary_search(net.runIds.begin(), net.runIds.end(), key)) {
            int64_t tankKey = net.runIds.front();
            for (const auto& route : sc->second.routes) // a pump touching several networks keys one shared tank
                if (std::find(route.tankKeys.begin(), route.tankKeys.end(), net.runIds.front()) != route.tankKeys.end()) { tankKey = route.tank; break; }
            NetTank& entry = netTanks[{ body, plot, tankKey }]; // a never-pumped network: fresh entry at cell capacity
            int64_t cells = (int64_t)net.runIds.size(); // every call: RunPass leaves INT64_MAX/1024, which must not leak into pours
            for (const auto& route : sc->second.routes) // a shared tank sums every joined network's cells
                if (std::find(route.tankKeys.begin(), route.tankKeys.end(), net.runIds.front()) != route.tankKeys.end()) {
                    cells = 0;
                    for (const auto& held : sc->second.nets)
                        if (!held.runIds.empty() && std::find(route.tankKeys.begin(), route.tankKeys.end(), held.runIds.front()) != route.tankKeys.end()) cells += (int64_t)held.runIds.size();
                    break;
                }
            entry.tank.capacity = cells * kPipeTankCellMl; // amount is never truncated: PipeTank_Exchange clamps free room at 0
            return &entry;
        }
    return nullptr;
}
} // namespace

int64_t Waterworks_BucketScoop(uint64_t body, uint32_t plot, Int3 cell, int64_t wantMl, PipeTankBucket& bucket) {
    NetTank* net = BucketNet(body, plot, cell);
    if (!net) return 0;
    PipeTankLedger ledger;
    const int64_t moved = PipeTank_Scoop(net->tank, bucket, wantMl, &ledger);
    stats.bucketMl += ledger.bucket;
    return moved;
}

int64_t Waterworks_BucketPour(uint64_t body, uint32_t plot, Int3 cell, int64_t wantMl, PipeTankBucket& bucket) {
    NetTank* net = BucketNet(body, plot, cell);
    if (!net) return 0;
    PipeTankLedger ledger;
    const int64_t moved = PipeTank_Pour(net->tank, bucket, wantMl, &ledger);
    stats.bucketMl += ledger.bucket;
    return moved;
}

void Waterworks_HandPump(uint64_t body, uint32_t plot, int part, float dt) {
    float& v = handPumped[HandKey(body, plot, part)];
    v = std::min(v + kHandPumpRate * dt, kHandPumpRate * 0.6f); // at most a pass (0.5 s) of pumping waits (#280 review)
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#3564) ----
#include <gtest/gtest.h>
#include "inventory.h"
#include "unit_helpers.h"
#include "voxel.h"
#include <chrono>
#include <cstdlib>
#include <future>
#include <thread>

TEST(Waterworks, UnchangedPlotIsNotRescanned) {
    Scene& world = UnitTest::FieldOnlyScene(); // shared static Scene: isolate its objects
    auto saved = std::move(world.objects); // earlier tests leave bodies in it
    auto body = std::make_unique<Planetoid>("scan", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 7u, 20.0f);
    body->plots = std::make_unique<PlotSet>();
    Plot* pl = body->plots->createAt(1, { 0, 40, 0 }); // up = radial
    ASSERT_NE(pl, nullptr);
    const int N = 500;
    for (int i = 0; i < N; ++i) ASSERT_GE(pl->place({ PartType::Cube, { i, 0, 0 }, 0, 0 }), 0);
    world.objects.push_back(std::move(body));
    long& scanned = Waterworks_ScanStats().waterworksPartsScanned;
    accum = 0.0; scanned = 0;
    Waterworks_Update(world, 0.6f); // first pass: scans all N parts
    ASSERT_EQ(scanned, (long)N);
    Waterworks_Update(world, 0.6f); // no edit: the version gate skips the plot
    EXPECT_EQ(scanned, (long)N);
    ASSERT_GE(pl->place({ PartType::Cube, { N, 0, 0 }, 0, 0 }), 0); // one edit bumps the version
    Waterworks_Update(world, 0.6f); // rescanned once, now N+1 parts
    EXPECT_EQ(scanned, (long)N + (long)(N + 1));
    Waterworks_Update(world, 0.6f); // and skipped again
    EXPECT_EQ(scanned, (long)N + (long)(N + 1));
    world.objects.pop_back();
    accum = 0.0;
    world.objects = std::move(saved); // leave the shared scene as it was
}

TEST(Waterworks, FlowHoldsAcrossThePassesBetweenDeliveries) { // (#5253)
    Scene& world = UnitTest::FieldOnlyScene();
    auto saved = std::move(world.objects);
    world.objects.clear();
    const std::pair<PartType, int> pumps[] = { { PartType::WaterPump, 4 }, { PartType::RotaryPump, 50 } }; // passes a cycle
    for (const auto& [type, cycle] : pumps) {
        flowUntil.clear();
        EXPECT_FALSE(Waterworks_Flowing(7, 1));
        for (int delivery = 0; delivery < 3; ++delivery) {
            NoteFlow(7, 1, FlowHold(type, 32.0f));
            for (int pass = 0; pass < cycle; ++pass) {
                Waterworks_Update(world, 0.5f);
                EXPECT_TRUE(Waterworks_Flowing(7, 1)) << (int)type << " pass " << pass;
            }
        }
        for (int pass = 0; pass < 10; ++pass) Waterworks_Update(world, 0.5f); // the pump stopped
        EXPECT_FALSE(Waterworks_Flowing(7, 1)) << (int)type;
    }
    NoteFlow(7, 1, 4.0f);
    Waterworks_ResetFlow();
    EXPECT_FALSE(Waterworks_Flowing(7, 1)) << "a new world";
    EXPECT_GT(FlowHold(PartType::RotaryPump, 8.0f), 100.0f) << "a cycle at 8 RPM";
    flowUntil.clear();
    accum = 0.0;
    world.objects = std::move(saved);
}

namespace {
    // (#5768) The fakes: one finite column S0 owns and one finite stock the old water owns, behind the same pumps.
    struct FakeWater {
        int64_t s0LeftUm = 0, s0OutUm = 0;   // S0: the column under the pumps, and what the outlets got
        int64_t oldLeft = 0, oldOut = 0;     // old water, in fill units
        int64_t outletRoomUm = INT64_MAX;    // what S0 pours can still add
        bool intakeS0 = true, outletS0 = true; // which side of the window each end is on
        bool late = false, ready = false;    // late: a take answers 0 first and gives at the next call, as the window does
        bool oneFull = false, haveFull = false; // oneFull: the first outlet poured into has no room
        Vector3 full = { 0, 0, 0 };
    } fake;
    int64_t FakeTake(const Planetoid&, Vector3, float, int64_t want, uint64_t) {
        if (!fake.intakeS0) return factorywater::kNotS0;
        if (fake.late && (fake.ready = !fake.ready)) return 0;
        const int64_t got = std::min(want, fake.s0LeftUm);
        fake.s0LeftUm -= got;
        return got;
    }
    int64_t FakePour(const Planetoid&, Vector3 at, int64_t um, uint64_t) {
        if (!fake.outletS0) return factorywater::kNotS0;
        if (fake.oneFull) {
            if (!fake.haveFull) { fake.full = at; fake.haveFull = true; }
            if (Vector3Equals(at, fake.full)) return 0;
        }
        const int64_t added = std::min(um, fake.outletRoomUm);
        fake.outletRoomUm -= added;
        fake.s0OutUm += added;
        return added;
    }
    const factorywater::S0Side kFakeS0 = { FakeTake, FakePour };

    // Everything the fakes and the networks hold, in 1/255 ml.
    int64_t Held() {
        int64_t h = (fake.s0LeftUm + fake.s0OutUm) * 255 + (fake.oldLeft + fake.oldOut) * kPipeTankCellUnitMl;
        for (const auto& [key, n] : netTanks) h += n.tank.amount * 255 + n.residue + n.pourCarry;
        return h;
    }

    // Hand pumps 8 cells apart, each with a pipe and two outlets (so shares split unevenly), over the fakes.
    struct PumpRig {
        Scene& world = UnitTest::FieldOnlyScene();
        decltype(world.objects) saved = std::move(world.objects);
        decltype(oldTake) savedTake = oldTake;
        decltype(oldPour) savedPour = oldPour;
        uint64_t body = 0;
        uint32_t plot = 0;
        std::vector<int> pumps;
        explicit PumpRig(int count, PartType type = PartType::HandPump) {
            world.objects.clear();
            auto b = std::make_unique<Planetoid>("s0pump", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 7u, 20.0f);
            b->plots = std::make_unique<PlotSet>();
            Plot* pl = b->plots->createAt(1, { 0, 40, 0 });
            for (int i = 0; i < count; ++i) {
                const int x = i * 8;
                pumps.push_back(pl->place({ type, { x, 0, 0 }, 0, 0 }));
                pl->place({ PartType::Pipe, { x + 2, 0, 0 }, 0, 0 });
                pl->place({ PartType::Outlet, { x + 3, 0, 0 }, 0, 0 });
                pl->place({ PartType::Outlet, { x + 2, 0, 1 }, 0, 0 });
            }
            body = b->id;
            plot = pl->id;
            world.objects.push_back(std::move(b));
            fake = {};
            factorywater::SetS0Side(&kFakeS0);
            oldTake = [](Planetoid&, Vector3, float m3) {
                const int64_t got = std::min(M3ToUnits(m3), fake.oldLeft);
                fake.oldLeft -= got;
                return got > 0 ? UnitsToM3(got) : 0.0f;
            };
            oldPour = [](Planetoid&, Vector3, float m3) { fake.oldOut += M3ToUnits(m3); };
            Waterworks_ResetFlow();
            accum = 0.0;
        }
        void Step() { // every pump worked for a whole pass
            for (int p : pumps) Waterworks_HandPump(body, plot, p, 1.0f);
            Waterworks_Update(world, 0.5f);
        }
        ~PumpRig() {
            factorywater::SetS0Side(nullptr);
            oldTake = savedTake;
            oldPour = savedPour;
            Waterworks_ResetFlow();
            handPumped.clear();
            accum = 0.0;
            world.objects = std::move(saved);
        }
    };
    constexpr int64_t kStepUnits = 489; // a hand pump's pass: 0.03 m^3
}

TEST(Waterworks, S0TakenPlusLeftIsExactUntilTheColumnIsDry) { // (#5768)
    PumpRig rig(1);
    fake.s0LeftUm = 100'000; // three full takes and part of a fourth
    const int64_t all = Held();
    for (int i = 0; i < 8; ++i) {
        rig.Step();
        ASSERT_EQ(Held(), all) << "pass " << i;
    }
    EXPECT_EQ(fake.s0LeftUm, 0);
    EXPECT_LT(100'000 - fake.s0OutUm, 200) << "only the sub-unit rest stays in the network";
    EXPECT_EQ(Waterworks_Stats().dry, 1);
}

TEST(Waterworks, S0TwoPumpsShareOneColumnInOnePass) { // (#5768)
    PumpRig rig(2);
    fake.s0LeftUm = 40'000; // one full take and a part
    const int64_t all = Held();
    rig.Step();
    EXPECT_EQ(fake.s0LeftUm, 0);
    EXPECT_EQ(Held(), all);
    EXPECT_EQ(Waterworks_Stats().pumps, 2);
    EXPECT_EQ(Waterworks_Stats().dry, 0) << "the second got the rest";
    rig.Step();
    EXPECT_EQ(Waterworks_Stats().dry, 2);
    EXPECT_EQ(Held(), all);
}

TEST(Waterworks, S0PumpKeepsItsRateAcrossTheWindowEdge) { // (#5768)
    PumpRig rig(1);
    fake.s0LeftUm = 10'000'000;
    fake.oldLeft = 1'000'000;
    const int64_t all = Held();
    // { intake in the window, outlets in the window }: every pairing, the edge crossed both ways
    const bool walk[][2] = { { true, true }, { false, false }, { true, false }, { false, true }, { true, true } };
    int64_t outBefore = 0;
    for (const auto& w : walk) {
        fake.intakeS0 = w[0];
        fake.outletS0 = w[1];
        for (int i = 0; i < 3; ++i) {
            rig.Step();
            ASSERT_EQ(Held(), all);
        }
        // Summed over the passes: one pass can leave about a unit in the tank for the next one.
        const int64_t out = fake.s0OutUm * 255 + fake.oldOut * kPipeTankCellUnitMl;
        EXPECT_NEAR((double)(out - outBefore) / kPipeTankCellUnitMl, 3.0 * kStepUnits, 2.0) << w[0] << w[1];
        outBefore = out;
    }
}

TEST(Waterworks, S0OneFullOutletLeavesTheOtherRunning) { // (#5768)
    PumpRig rig(1);
    fake.s0LeftUm = 10'000'000;
    fake.oneFull = true;
    const int64_t all = Held();
    int64_t outBefore = 0;
    for (int i = 0; i < 20; ++i) {
        rig.Step();
        ASSERT_EQ(Held(), all) << "pass " << i;
        EXPECT_GT(fake.s0OutUm - outBefore, 14'000) << "the open outlet's half, pass " << i;
        outBefore = fake.s0OutUm;
    }
}

TEST(Waterworks, S0RefusedPourWaitsAndTakesNoMore) { // (#5768)
    PumpRig rig(1);
    fake.s0LeftUm = 1'000'000;
    fake.outletRoomUm = 0;
    const int64_t all = Held();
    rig.Step();
    const int64_t left = fake.s0LeftUm;
    for (int i = 0; i < 3; ++i) rig.Step();
    EXPECT_EQ(fake.s0LeftUm, left) << "a blocked outlet stops the intake";
    EXPECT_EQ(fake.s0OutUm, 0);
    EXPECT_EQ(Held(), all);
    fake.outletRoomUm = INT64_MAX;
    rig.Step();
    EXPECT_GT(fake.s0OutUm, 29'000);
    EXPECT_EQ(Held(), all);
}

TEST(Waterworks, S0OneHandStrokeIsDeliveredOnce) { // (#4176)
    PumpRig rig(1);
    fake.s0LeftUm = 1'000'000;
    fake.late = true;
    const int64_t all = Held();
    Waterworks_HandPump(rig.body, rig.plot, rig.pumps[0], 1.0f);
    for (int i = 0; i < 4; ++i) {
        Waterworks_Update(rig.world, 0.5f);
        ASSERT_EQ(Held(), all) << "pass " << i;
    }
    EXPECT_GT(fake.s0OutUm, 29'000);
    EXPECT_LT(fake.s0OutUm, 31'000);
}

TEST(Waterworks, MergeCarriesBothNetworksExactlyOnce) { // (#3682)
    PumpRig rig(2); // pipes at {2,0,0} and {10,0,0}
    fake.s0LeftUm = 1000000;
    fake.outletRoomUm = 0;
    rig.Step();
    rig.Step();
    std::vector<std::pair<std::tuple<uint64_t, uint32_t, int64_t>, NetTank>> entries;
    for (const auto& [key, n] : netTanks)
        if (std::get<0>(key) == rig.body && std::get<1>(key) == rig.plot) entries.push_back({ key, n });
    ASSERT_EQ(entries.size(), 2u);
    int64_t sumAmount = 0, sumContent = 0;
    for (const auto& [key, n] : entries) { ASSERT_GT(n.tank.amount, 0); sumAmount += n.tank.amount; sumContent += n.tank.amount * kPipeTankFillUnitsPerCell + n.residue; }
    auto* body = static_cast<Planetoid*>(rig.world.objects[0].get());
    Plot* pl = body->plots->plots[0].get();
    // The chain takes the first rig's outlet cell and the second rig's pump cell.
    for (int i = (int)pl->parts.size() - 1; i >= 0; --i)
        if (pl->parts[i].origin.y == 0 && pl->parts[i].origin.z == 0 && pl->parts[i].origin.x >= 3 && pl->parts[i].origin.x <= 9
            && pl->parts[i].type != PartType::Pipe) ASSERT_TRUE(pl->remove(i));
    for (int x = 3; x <= 9; ++x) ASSERT_GE(pl->place({ PartType::Pipe, { x, 0, 0 }, 0, 0 }), 0); // chain merging both
    Waterworks_Update(rig.world, 0.5f);
    entries.clear();
    for (const auto& [key, n] : netTanks)
        if (std::get<0>(key) == rig.body && std::get<1>(key) == rig.plot) entries.push_back({ key, n });
    ASSERT_EQ(entries.size(), 1u);
    EXPECT_EQ(entries[0].first, std::make_tuple(rig.body, rig.plot, PipeTankNet_CellKey({ 2, 0, 0 })));
    EXPECT_EQ(entries[0].second.tank.amount, sumAmount);
    EXPECT_EQ(entries[0].second.tank.amount * kPipeTankFillUnitsPerCell + entries[0].second.residue, sumContent);
}

TEST(Waterworks, SplitCarriesBothDestinations) { // (#3682)
    PumpRig rig(1);
    fake.s0LeftUm = 1000000;
    fake.outletRoomUm = 0;
    auto* body = static_cast<Planetoid*>(rig.world.objects[0].get());
    Plot* pl = body->plots->plots[0].get();
    ASSERT_GE(pl->place({ PartType::Pipe, { 2, 0, -1 }, 0, 0 }), 0);
    ASSERT_GE(pl->place({ PartType::Pipe, { 2, 0, -2 }, 0, 0 }), 0); // chain on {2,0,0}
    rig.Step();
    rig.Step();
    auto mine = [&] {
        std::vector<std::pair<std::tuple<uint64_t, uint32_t, int64_t>, NetTank>> v;
        for (const auto& [key, n] : netTanks)
            if (std::get<0>(key) == rig.body && std::get<1>(key) == rig.plot) v.push_back({ key, n });
        return v;
    };
    auto entries = mine();
    ASSERT_EQ(entries.size(), 1u);
    ASSERT_GT(entries[0].second.tank.amount, 0);
    const int64_t saved = entries[0].second.tank.amount * kPipeTankFillUnitsPerCell + entries[0].second.residue;
    int target = -1;
    for (int i = 0; i < (int)pl->parts.size(); ++i)
        if (pl->parts[i].type == PartType::Pipe && pl->parts[i].origin == Int3{ 2, 0, -1 }) target = i;
    ASSERT_GE(target, 0);
    ASSERT_TRUE(pl->remove(target));
    Waterworks_Update(rig.world, 0.5f);
    entries = mine();
    ASSERT_EQ(entries.size(), 2u);
    int64_t sum = 0;
    for (const auto& [key, n] : entries) { ASSERT_GT(n.tank.amount, 0); sum += n.tank.amount * kPipeTankFillUnitsPerCell + n.residue; }
    EXPECT_TRUE(std::find_if(entries.begin(), entries.end(), [&](const auto& e) { return e.first == std::make_tuple(rig.body, rig.plot, PipeTankNet_CellKey({ 2, 0, 0 })); }) != entries.end());
    EXPECT_TRUE(std::find_if(entries.begin(), entries.end(), [&](const auto& e) { return e.first == std::make_tuple(rig.body, rig.plot, PipeTankNet_CellKey({ 2, 0, -2 })); }) != entries.end());
    EXPECT_EQ(sum, saved);
}

TEST(Waterworks, LargeSplitCarriesContentExactly) { // (#3682) a split side of 1025+ cells must not overflow on the held tank's pass-through capacity
    PumpRig rig(1);
    fake.s0LeftUm = 1000000;
    fake.outletRoomUm = 0;
    auto* body = static_cast<Planetoid*>(rig.world.objects[0].get());
    Plot* pl = body->plots->plots[0].get();
    for (int z = -1; z >= -1026; --z) ASSERT_GE(pl->place({ PartType::Pipe, { 2, 0, z }, 0, 0 }), 0); // 1026-pipe tail on {2,0,0}
    rig.Step();
    rig.Step();
    auto mine = [&] {
        std::vector<std::pair<std::tuple<uint64_t, uint32_t, int64_t>, NetTank>> v;
        for (const auto& [key, n] : netTanks)
            if (std::get<0>(key) == rig.body && std::get<1>(key) == rig.plot) v.push_back({ key, n });
        return v;
    };
    auto entries = mine();
    ASSERT_EQ(entries.size(), 1u);
    ASSERT_GT(entries[0].second.tank.amount, 0);
    EXPECT_EQ(entries[0].second.tank.capacity, INT64_MAX / 1024) << "the pass set the pass-through capacity the carry must not copy";
    const int64_t saved = entries[0].second.tank.amount * kPipeTankFillUnitsPerCell + entries[0].second.residue;
    int target = -1;
    for (int i = 0; i < (int)pl->parts.size(); ++i)
        if (pl->parts[i].type == PartType::Pipe && pl->parts[i].origin == Int3{ 2, 0, -1 }) target = i;
    ASSERT_GE(target, 0);
    ASSERT_TRUE(pl->remove(target)); // split off the 1026-cell tail
    // Without the fix this hangs in PipeTank_Split's capacity remainder loop: fail on timeout instead.
    std::future<void>* update = new std::future<void>(std::async(std::launch::async, [&] { Waterworks_Update(rig.world, 0.5f); }));
    if (update->wait_for(std::chrono::seconds(10)) == std::future_status::timeout) {
        EXPECT_TRUE(false) << "the split did not finish: the carry copied the pass-through capacity into PipeTank_Split";
        return; // leaked future: its thread is stuck in the overflowed remainder loop
    }
    update->get();
    delete update;
    entries = mine();
    ASSERT_EQ(entries.size(), 2u);
    int64_t sum = 0;
    for (const auto& [key, n] : entries) { ASSERT_GT(n.tank.amount, 0); sum += n.tank.amount * kPipeTankFillUnitsPerCell + n.residue; }
    EXPECT_EQ(sum, saved);
}

TEST(Waterworks, SplitKeepsS0RestsExactlyOnce) { // (#3682)
    PumpRig rig(1);
    auto* body = static_cast<Planetoid*>(rig.world.objects[0].get());
    Plot* pl = body->plots->plots[0].get();
    ASSERT_GE(pl->place({ PartType::Pipe, { 2, 0, -1 }, 0, 0 }), 0);
    ASSERT_GE(pl->place({ PartType::Pipe, { 2, 0, -2 }, 0, 0 }), 0); // chain on {2,0,0}
    fake.s0LeftUm = 1000000;
    fake.outletRoomUm = 0;
    rig.Step();
    rig.Step();
    auto mine = [&] {
        std::vector<std::pair<std::tuple<uint64_t, uint32_t, int64_t>, NetTank>> v;
        for (const auto& [key, n] : netTanks)
            if (std::get<0>(key) == rig.body && std::get<1>(key) == rig.plot) v.push_back({ key, n });
        return v;
    };
    auto entries = mine();
    ASSERT_EQ(entries.size(), 1u);
    ASSERT_GT(entries[0].second.tank.amount, 0);
    ASSERT_GT(entries[0].second.pourCarry + entries[0].second.refusedUm, 0);
    const int64_t before = entries[0].second.wantCarry + entries[0].second.pourCarry + entries[0].second.refusedUm;
    int target = -1;
    for (int i = 0; i < (int)pl->parts.size(); ++i)
        if (pl->parts[i].type == PartType::Pipe && pl->parts[i].origin == Int3{ 2, 0, -1 }) target = i;
    ASSERT_GE(target, 0);
    ASSERT_TRUE(pl->remove(target));
    Waterworks_Update(rig.world, 0.5f);
    entries = mine();
    int64_t sum = 0;
    int nonZero = 0;
    for (const auto& [key, n] : entries) {
        sum += n.wantCarry + n.pourCarry + n.refusedUm;
        if (n.wantCarry > 0 || n.pourCarry > 0 || n.refusedUm > 0) {
            ++nonZero;
            EXPECT_EQ(key, std::make_tuple(rig.body, rig.plot, PipeTankNet_CellKey({ 2, 0, 0 })))
                << "the S0 rests belong on the highest-index destination";
        }
    }
    EXPECT_EQ(sum, before);
    EXPECT_EQ(nonZero, 1);
}

TEST(Waterworks, DirectSinkTankSurvivesUnrelatedEdit) { // (#3682)
    PumpRig rig(1);
    auto* body = static_cast<Planetoid*>(rig.world.objects[0].get());
    Plot* pl = body->plots->plots[0].get();
    // The pump's 2x2x2 footprint covers {1,0,0}, so the direct outlet goes against its -x face instead.
    // Drop the rig's pipe (it would join the pump) and keep an isolated pipe network for the rebuild.
    for (int i = (int)pl->parts.size() - 1; i >= 0; --i)
        if (pl->parts[i].type == PartType::Pipe) ASSERT_TRUE(pl->remove(i));
    ASSERT_GE(pl->place({ PartType::Outlet, { -1, 0, 0 }, 0, 0 }), 0);
    ASSERT_GE(pl->place({ PartType::Pipe, { 10, 0, 0 }, 0, 0 }), 0);
    fake.s0LeftUm = 1000000;
    fake.outletRoomUm = 0;
    rig.Step();
    rig.Step();
    const auto key = std::make_tuple(rig.body, rig.plot, -1 - (int64_t)rig.pumps[0]);
    auto it = netTanks.find(key);
    ASSERT_NE(it, netTanks.end());
    ASSERT_GT(it->second.tank.amount, 0);
    const NetTank before = it->second;
    ASSERT_GE(pl->place({ PartType::Pipe, { 10, 0, 1 }, 0, 0 }), 0);
    Waterworks_Update(rig.world, 0.5f);
    it = netTanks.find(key);
    ASSERT_NE(it, netTanks.end());
    EXPECT_EQ(it->second.tank.amount, before.tank.amount);
    EXPECT_EQ(it->second.residue, before.residue);
    EXPECT_EQ(it->second.wantCarry, before.wantCarry);
    EXPECT_EQ(it->second.pourCarry, before.pourCarry);
    EXPECT_EQ(it->second.refusedUm, before.refusedUm);
}

TEST(Waterworks, BucketExchangesWithPipeTank) { // (#3682) scoop/pour against the network tank, ledger cause "bucket"
    PumpRig rig(1); // pipe at {2,0,0}
    fake.s0LeftUm = 1000000;
    fake.outletRoomUm = 0; // outlets refuse: the pass keeps its water in the network tank
    rig.Step();
    rig.Step();
    const auto key = std::make_tuple(rig.body, rig.plot, PipeTankNet_CellKey({ 2, 0, 0 }));
    auto it = netTanks.find(key);
    ASSERT_NE(it, netTanks.end());
    ASSERT_GT(it->second.tank.amount, 0);
    const int64_t before = it->second.tank.amount;
    const int64_t bucketBefore = Waterworks_Stats().bucketMl;
    PipeTankBucket bucket; // empty, fluid kPipeTankEmpty, capacity 1 m^3
    EXPECT_EQ(Waterworks_BucketScoop(rig.body, rig.plot, { 9, 0, 0 }, 1000, bucket), 0) << "no network holds that cell";
    EXPECT_EQ(Waterworks_BucketScoop(rig.body, rig.plot, { 2, 0, 0 }, 1000, bucket), 1000);
    EXPECT_EQ(bucket.amount, 1000);
    EXPECT_EQ(bucket.fluid, 0);
    EXPECT_EQ(it->second.tank.amount, before - 1000);
    EXPECT_EQ(Waterworks_Stats().bucketMl, bucketBefore + 1000);
    EXPECT_GT(before, 2000); // passes accumulate above one cell's 1000 ml, even after scooping 1000
    EXPECT_EQ(Waterworks_BucketPour(rig.body, rig.plot, { 2, 0, 0 }, 400, bucket), 0) << "amount above cell capacity: free room clamps at 0, nothing destroyed";
    EXPECT_EQ(bucket.amount, 1000);
    EXPECT_EQ(it->second.tank.amount, before - 1000);
    EXPECT_EQ(it->second.tank.capacity, 1000);
    EXPECT_EQ(Waterworks_Stats().bucketMl, bucketBefore + 1000);
    PipeTankBucket wrong; wrong.fluid = 3; wrong.amount = 100;
    EXPECT_EQ(Waterworks_BucketPour(rig.body, rig.plot, { 2, 0, 0 }, 100, wrong), 0) << "mixed kinds move nothing";
    EXPECT_EQ(it->second.tank.amount, before - 1000);
}

TEST(Waterworks, BucketPourAfterPassRefusedWhenFull) { // (#3682) a bucket call keeps the refused holdback: blocked outlets keep the tank at held, open outlets drain it
    PumpRig rig(1);
    fake.s0LeftUm = 1000000;
    fake.outletRoomUm = 0;
    rig.Step();
    rig.Step();
    auto it = netTanks.find(std::make_tuple(rig.body, rig.plot, PipeTankNet_CellKey({ 2, 0, 0 })));
    ASSERT_NE(it, netTanks.end());
    ASSERT_GT(it->second.tank.amount, 1000);
    PipeTankBucket bucket; bucket.fluid = 0; bucket.amount = 2000;
    EXPECT_EQ(Waterworks_BucketPour(rig.body, rig.plot, { 2, 0, 0 }, 2000, bucket), 0);
    EXPECT_EQ(bucket.amount, 2000);
    EXPECT_EQ(it->second.tank.capacity, 1000);
    const int64_t held = it->second.tank.amount;
    for (int i = 0; i < 3; ++i) { // repeated bucket calls and passes with outlets blocked: no growth
        EXPECT_EQ(Waterworks_BucketPour(rig.body, rig.plot, { 2, 0, 0 }, 2000, bucket), 0);
        rig.Step();
        EXPECT_EQ(it->second.tank.amount, held);
    }
    fake.outletRoomUm = 1000000; // outlets open: the held water drains
    for (int i = 0; i < 3; ++i) rig.Step();
    EXPECT_LT(it->second.tank.amount, held);
}

TEST(Waterworks, BucketCapacityAndDry) { // (#3682) never-pumped 1-cell network: pour clamps to 1000 ml; scoop of a dry tank moves 0
    PumpRig rig(1);
    Waterworks_Update(rig.world, 0.5f); // scan only: no pass, no netTanks entry yet
    PipeTankBucket bucket; bucket.fluid = 0; bucket.amount = 2000;
    EXPECT_EQ(Waterworks_BucketPour(rig.body, rig.plot, { 2, 0, 0 }, 2000, bucket), 1000);
    EXPECT_EQ(bucket.amount, 1000);
    auto it = netTanks.find(std::make_tuple(rig.body, rig.plot, PipeTankNet_CellKey({ 2, 0, 0 })));
    ASSERT_NE(it, netTanks.end());
    EXPECT_EQ(it->second.tank.amount, 1000);
    EXPECT_EQ(it->second.tank.capacity, 1000);
    EXPECT_EQ(Waterworks_BucketPour(rig.body, rig.plot, { 2, 0, 0 }, 1000, bucket), 0) << "full tank";
    EXPECT_EQ(bucket.amount, 1000);
    PipeTankBucket empty;
    EXPECT_EQ(Waterworks_BucketScoop(rig.body, rig.plot, { 2, 0, 0 }, 1000, empty), 1000);
    EXPECT_EQ(it->second.tank.amount, 0);
    EXPECT_EQ(Waterworks_BucketScoop(rig.body, rig.plot, { 2, 0, 0 }, 1000, empty), 0) << "dry tank";
    EXPECT_EQ(empty.amount, 1000);
}

TEST(Waterworks, BucketTwoNetworksOnePump) { // (#3682) one pump, two networks sharing one tank: both cells reach it, capacity sums both (2000 ml)
    PumpRig rig(1);
    auto* body = static_cast<Planetoid*>(rig.world.objects[0].get());
    Plot* pl = body->plots->plots[0].get();
    ASSERT_GE(pl->place({ PartType::Pipe, { 1, 0, 2 }, 0, 0 }), 0); // second network, against the pump footprint, not face-joined to {2,0,0}
    fake.s0LeftUm = 1000000;
    fake.outletRoomUm = 0;
    rig.Step();
    rig.Step();
    PipeTankBucket bucket;
    EXPECT_EQ(Waterworks_BucketScoop(rig.body, rig.plot, { 1, 0, 2 }, 1000, bucket), 1000);
    EXPECT_EQ(bucket.amount, 1000);
    int64_t held = 0;
    for (const auto& [key, n] : netTanks)
        if (std::get<0>(key) == rig.body && std::get<1>(key) == rig.plot) held += n.tank.amount;
    EXPECT_GT(held, 2000); // passes accumulate above the shared 2-cell capacity
    EXPECT_EQ(Waterworks_BucketPour(rig.body, rig.plot, { 2, 0, 0 }, 400, bucket), 0) << "amount above shared capacity";
    EXPECT_EQ(bucket.amount, 1000);
    auto it = netTanks.find(std::make_tuple(rig.body, rig.plot, PipeTankNet_CellKey({ 1, 0, 2 })));
    ASSERT_NE(it, netTanks.end());
    EXPECT_EQ(it->second.tank.capacity, 2000);
    EXPECT_EQ(it->second.tank.amount, held);
    EXPECT_EQ(Waterworks_BucketPour(rig.body, rig.plot, { 1, 0, 2 }, 200, bucket), 0);
    EXPECT_EQ(bucket.amount, 1000);
}

TEST(Waterworks, BucketSurvivesRescan) { // (#3682) water poured by bucket is still there after a rescan from a block placed elsewhere
    PumpRig rig(1);
    Waterworks_Update(rig.world, 0.5f);
    PipeTankBucket bucket; bucket.fluid = 0; bucket.amount = 1000;
    ASSERT_EQ(Waterworks_BucketPour(rig.body, rig.plot, { 2, 0, 0 }, 1000, bucket), 1000);
    auto* body = static_cast<Planetoid*>(rig.world.objects[0].get());
    Plot* pl = body->plots->plots[0].get();
    ASSERT_GE(pl->place({ PartType::Pipe, { 20, 0, 0 }, 0, 0 }), 0);
    Waterworks_Update(rig.world, 0.5f);
    auto it = netTanks.find(std::make_tuple(rig.body, rig.plot, PipeTankNet_CellKey({ 2, 0, 0 })));
    ASSERT_NE(it, netTanks.end());
    EXPECT_EQ(it->second.tank.amount, 1000);
    EXPECT_EQ(it->second.tank.capacity, 1000);
    PipeTankBucket empty;
    EXPECT_EQ(Waterworks_BucketScoop(rig.body, rig.plot, { 2, 0, 0 }, 1000, empty), 1000);
    EXPECT_EQ(empty.amount, 1000);
}

namespace {
    // (#6185) The switch "S0 only" for one test.
    struct S0OnlySwitch {
        const std::string was = std::getenv("RAYLIBGAME_WATER_S0_ONLY") ? std::getenv("RAYLIBGAME_WATER_S0_ONLY") : "";
        static void Set(const char* v) {
#ifdef _WIN32
            _putenv_s("RAYLIBGAME_WATER_S0_ONLY", v);
#else
            if (*v) setenv("RAYLIBGAME_WATER_S0_ONLY", v, 1);
            else unsetenv("RAYLIBGAME_WATER_S0_ONLY");
#endif
        }
        S0OnlySwitch() { Set("1"); }
        ~S0OnlySwitch() { Set(was.c_str()); }
    };
    // What the pipe networks hold, in 1/255 ml.
    int64_t InPipes() {
        int64_t h = 0;
        for (const auto& [key, n] : netTanks) h += n.tank.amount * 255 + n.residue + n.pourCarry;
        return h;
    }
}

TEST(Waterworks, S0OnlyRefusedOutletKeepsItsWater) { // (#6185)
    const S0OnlySwitch only;
    PumpRig rig(1);
    auto* body = static_cast<Planetoid*>(rig.world.objects[0].get());
    body->field = std::make_shared<PlanetField>(7u, 20.0f, false);
    ASSERT_TRUE(s0world::Owns(*body));
    oldTake = rig.savedTake; // the game's own old-water calls, which refuse here
    oldPour = rig.savedPour;
    fake.s0LeftUm = 1'000'000;
    fake.outletS0 = false;
    const int64_t all = Held();
    rig.Step();
    const int64_t left = fake.s0LeftUm;
    EXPECT_LT(left, 1'000'000);
    for (int i = 0; i < 5; ++i) {
        rig.Step();
        ASSERT_EQ(Held(), all) << "pass " << i;
    }
    EXPECT_EQ(fake.s0LeftUm, left) << "a blocked outlet stops the intake";
    EXPECT_EQ(fake.s0OutUm, 0);
    fake.intakeS0 = false; // fake side only (the real window books a take past its edge): S0 answers neither end
    for (int i = 0; i < 3; ++i) rig.Step();
    EXPECT_EQ(Held(), all);
    fake.intakeS0 = fake.outletS0 = true;
    rig.Step();
    EXPECT_GT(fake.s0OutUm, 29'000) << "tried again, and delivered";
    EXPECT_EQ(Held(), all);
}

namespace {
    constexpr float kWinR = 60000.0f; // the planet and the S0 region's floor
    constexpr int kWinRegion = 512, kWinMid = kWinRegion / 2;
    // Ground 5 m over the floor; a lake 2 m deep, its bed at 2 m, over 20 x 20 columns round the region's middle.
    struct LakeSource : s0sites::ColumnSource {
        void chunk(int cx, int cy, s0sites::Column* out) const override {
            for (int j = 0; j < s0sites::kChunk; ++j)
                for (int i = 0; i < s0sites::kChunk; ++i) {
                    const int x = cx * s0sites::kChunk + i - kWinMid, y = cy * s0sites::kChunk + j - kWinMid;
                    const bool lake = x >= -10 && x < 10 && y >= -10 && y < 10;
                    s0sites::Column c;
                    c.bedUm = lake ? 2000000 : 5000000;
                    c.depthUm = lake ? 2000000 : 0;
                    out[j * s0sites::kChunk + i] = c;
                }
        }
    };
    s0world::Job LakeRegion(const Planetoid&, const s0world::Anchor&) {
        return [](s0world::Region& r, std::string&) {
            r.source = std::make_shared<LakeSource>();
            r.cfg.regionNx = r.cfg.regionNy = kWinRegion;
            r.cfg.layers = 16;
            r.cfg.window = 64;
            r.cfg.moveAt = 16;
            r.cfg.swapTicks = 0;
            r.floorRadius = kWinR;
            return true;
        };
    }
}

// (#6185) The real S0 window, "S0 only": the player walks so that the outlet, then the whole waterworks, leaves the window,
// and then a second pump pours out above the window's top layer. The water of every region, anything refused and what the pipes hold never changes.
TEST(Waterworks, S0OnlyMassIsExactAcrossTheWindowEdge) {
    const S0OnlySwitch only;
    Scene& world = UnitTest::FieldOnlyScene();
    struct Restore { // also after a failed ASSERT
        Scene& world;
        decltype(Scene::objects) saved = std::move(world.objects);
        ~Restore() {
            s0world::SetMaker({});
            Waterworks_ResetFlow();
            handPumped.clear();
            accum = 0.0;
            world.objects = std::move(saved);
        }
    } restore{ world };
    world.objects.clear();
    auto owned = std::make_unique<Planetoid>("s0edge", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 42u, kWinR);
    Planetoid& body = *owned;
    body.field = std::make_shared<PlanetField>(42u, kWinR, false);
    body.plots = std::make_unique<PlotSet>();
    // over the region's middle (the lake): the anchor's up, which is not exactly the direction asked for
    const s0world::Anchor a = s0world::AnchorAt({ 0, 1, 0 }, kWinR);
    Plot* pl = body.plots->createAt(1, Vector3Scale(a.up, kWinR + 4.7f));
    ASSERT_NE(pl, nullptr);
    const int pump = pl->place({ PartType::HandPump, { 0, 0, 0 }, 0, 0 });
    for (int x = 2; x <= 81; ++x) ASSERT_GE(pl->place({ PartType::Pipe, { x, 0, 0 }, 0, 0 }), 0);
    ASSERT_GE(pl->place({ PartType::Outlet, { 82, 0, 0 }, 0, 0 }), 0);
    // a second pump beside it, its own pipes going up to an outlet above the window's top layer (16 m over the floor)
    constexpr int kUp = static_cast<int>(16.0f / kCellSize);
    const int upPump = pl->place({ PartType::HandPump, { 0, 0, 8 }, 0, 0 });
    ASSERT_GE(upPump, 0);
    for (int y = 0; y <= kUp; ++y) ASSERT_GE(pl->place({ PartType::Pipe, { 2, y, 8 }, 0, 0 }), 0); // y is up
    ASSERT_GE(pl->place({ PartType::Outlet, { 3, kUp, 8 }, 0, 0 }), 0);
    world.objects.push_back(std::move(owned));
    Waterworks_ResetFlow();
    accum = 0.0;
    s0world::SetMaker(LakeRegion);

    // Player places, in metres back from the pump along the pipe (the outlet is 41 m ahead; the window reaches 32 m and answers within 24 m):
    // -20 between the two, both in the window; 18 behind the pump, only the outlet past the edge; 150, both past it.
    const Vector3 run = Vector3Normalize(Vector3Subtract(pl->toBody({ 41.0f, 0.0f, 0.0f }), pl->toBody({ 0.0f, 0.0f, 0.0f })));
    const auto player = [&](float back) {
        const float e = -back * Vector3DotProduct(run, a.east), n = -back * Vector3DotProduct(run, a.north);
        const Vector3 d = Vector3Add(Vector3Scale(a.up, kWinR), Vector3Add(Vector3Scale(a.east, e), Vector3Scale(a.north, n)));
        return Vector3Scale(Vector3Normalize(d), kWinR + 6.0f);
    };
    const Vector3 outlet = pl->toBody({ 82.5f * kCellSize, 0.5f * kCellSize, 0.5f * kCellSize });
    const auto outletPast = [&] { return s0world::GapAt(body, outlet) == s0world::World::Gap::Beyond; };
    // Frames at `at` until a window holds the player (the region and its windows are built on jobs), then a few more.
    const auto frames = [&](Vector3 at) {
        const auto held = [&] {
            const s0world::World::Gap gap = s0world::GapAt(body, at);
            return gap != s0world::World::Gap::NoWindow && gap != s0world::World::Gap::Beyond;
        };
        for (int i = 0, after = 0; i < 12000 && after < 6; ++i) { // at most a minute
            s0world::Frame(&body, at, 0.025);
            s0world::Wait();
            if (held()) ++after;
            else std::this_thread::sleep_for(std::chrono::milliseconds(5));
        }
        ASSERT_TRUE(held());
    };
    // 1/255 ml: what the game would load. Not the save's total, which leaves out the columns equal to the generated water
    // (#6244): a region's site has the window, the stored columns and those, and beside the sites are the save's list and the pipes.
    const auto water = [&] {
        const auto* s = static_cast<const s0world::Saved*>(s0save::gHost.current()); // saving puts held water back first
        int64_t um = 0;
        size_t sites = 0;
        s0world::ForSave([&](uint64_t, s0sites::Site& site) { um += site.savedTotalUm(); ++sites; });
        if (s) {
            EXPECT_EQ(sites, s->regions.size()) << "a saved region without a site is not counted";
            for (const s0world::Saved::Back& b : s->refused) um += b.um;
        }
        return um * 255 + InPipes();
    };
    // Poured but not in a region yet, 1/255 ml: in the pipes, or in the save's list beside the regions.
    const auto waiting = [&] {
        int64_t um = 0;
        if (const auto* s = static_cast<const s0world::Saved*>(s0save::gHost.current()))
            for (const s0world::Saved::Back& b : s->refused) um += b.um;
        return InPipes() + um * 255;
    };
    const auto walk = [&](float back, int passes, int worked) {
        frames(player(back));
        for (int i = 0; i < passes; ++i) {
            Waterworks_HandPump(body.id, pl->id, worked, 1.0f);
            Waterworks_Update(world, 0.5f);
            frames(player(back));
        }
    };

    frames(player(0.0f)); // the region is built round the player's first place: the lake is under the pump
    frames(player(-20.0f));
    const int64_t all = water();
    ASSERT_GT(all, 0);
    double pumped = Waterworks_Stats().pumped;
    walk(-20.0f, 8, pump);
    EXPECT_FALSE(outletPast());
    EXPECT_EQ(water(), all) << "both ends in the window";
    EXPECT_LT(InPipes(), 2000 * 255) << "delivered";
    EXPECT_GT(Waterworks_Stats().pumped, pumped);
    walk(18.0f, 8, pump);
    EXPECT_TRUE(outletPast());
    EXPECT_GT(waiting(), 2000 * 255) << "the pour that could not go in is kept";
    EXPECT_EQ(water(), all) << "the outlet past the edge";
    walk(150.0f, 8, pump);
    EXPECT_EQ(water(), all) << "both ends past the edge";
    pumped = Waterworks_Stats().pumped;
    walk(-20.0f, 8, pump);
    EXPECT_FALSE(outletPast());
    EXPECT_GT(Waterworks_Stats().pumped, pumped);
    EXPECT_EQ(water(), all) << "back";
    EXPECT_LT(InPipes(), 2000 * 255) << "what waited was delivered";
    pumped = Waterworks_Stats().pumped;
    walk(-20.0f, 8, upPump); // a refusal S0 does not book (#6175): only the pipes can keep it
    EXPECT_EQ(s0world::GapAt(body, pl->toBody({ 3.5f * kCellSize, (kUp + 0.5f) * kCellSize, 8.5f * kCellSize })), s0world::World::Gap::Other);
    EXPECT_GT(Waterworks_Stats().pumped, pumped);
    EXPECT_GT(InPipes(), 2000 * 255) << "held in the pipes";
    EXPECT_EQ(water(), all) << "the outlet above the top layer";
}

namespace {
    // (#6371) One powered water pump with `units` water units in its outputs (from a save line: it has no power here), its
    // pipe and two outlets over the fakes, and the factory's own thread.
    constexpr int64_t kUnitUm = 500'000, kUm255 = kPipeTankFillUnitsPerCell; // one water unit in ml; 1 ml in 1/255 ml
    struct PoweredRig : PumpRig {
        PoweredRig(int units, bool s0) : PumpRig(1, PartType::WaterPump) {
            fake.intakeS0 = s0;
            Factory::Reset();
            Load({ "m " + std::to_string(plot) + " " + std::to_string(pumps[0]) + " -1 0 0 0 0 1 water " + std::to_string(units) });
        }
        ~PoweredRig() {
            Factory::Reset();
            Factory::WaitTicks(1);
            Factory::Stop();
        }
        void Load(const std::vector<std::string>& lines) {
            Factory::LoadSaved(body, lines);
            Tick();
        }
        void Power() { // a fuelled generator and a cable against the pump
            Plot* pl = static_cast<Planetoid*>(world.objects[0].get())->plots->plots[0].get();
            const int gen = pl->place({ PartType::Generator, { -3, 0, 0 }, 0, 0 });
            EXPECT_GE(gen, 0);
            EXPECT_GE(pl->place({ PartType::Cable, { -1, 0, 0 }, 0, 0 }), 0);
            Tick();
            Factory::Seed(body, plot, gen, "coal", 64);
            Tick();
        }
        void Tick() {
            Factory::Sync(world);
            Factory::WaitTicks(2);
        }
        void Pass() {
            Waterworks_Update(world, 0.5f);
            Factory::WaitTicks(2);
        }
        void Add(int64_t um) { // water comes within reach
            if (fake.intakeS0) fake.s0LeftUm += um;
            else fake.oldLeft += M3ToUnits(um * 1e-6);
        }
        int64_t Out() const { return fake.s0OutUm * kUm255 + fake.oldOut * kPipeTankCellUnitMl; } // 1/255 ml
        int64_t Kept() const { return Factory::PumpHeld(body, plot, pumps[0]); }
        int Units() const { return Factory::PumpWater(body, plot, pumps[0]); }
        int64_t All() const { return Held() + Kept(); }
        MachineStatus Status() {
            Factory::View(body, plot, pumps[0]);
            Factory::WaitTicks(2);
            return Factory::View(body, plot, pumps[0]).status;
        }
    };
}

TEST(Waterworks, PoweredPumpBooksAUnitOnlyWhenItIsFull) { // (#6371) 334.8 L, then the rest
    for (const bool s0 : { true, false }) {
        PoweredRig rig(1, s0);
        rig.Power();
        rig.Add(334'800);
        const int64_t all = rig.All();
        rig.Pass();
        EXPECT_EQ(Waterworks_Stats().outlets, 2);
        EXPECT_EQ(rig.Units(), 1) << s0 << ": no unit booked for a part of one";
        EXPECT_EQ(rig.Out(), 0) << s0;
        EXPECT_NEAR((double)rig.Kept() / kUm255, 334'800.0, 62.0) << s0;
        EXPECT_EQ(rig.All(), all) << s0;
        rig.Pass(); // nothing left within reach
        EXPECT_EQ(rig.Status(), MachineStatus::NoWater) << s0;
        EXPECT_EQ(rig.Units(), 1) << s0;
        EXPECT_EQ(rig.All(), all) << s0 << ": neither dropped nor made up";
        rig.Add(1'000'000);
        const int64_t more = rig.All();
        rig.Pass();
        rig.Pass();
        EXPECT_EQ(rig.Units(), 0) << s0;
        EXPECT_NEAR((double)rig.Out() / kUm255, (double)kUnitUm, 62.0) << s0;
        EXPECT_LT(rig.Kept(), kPipeTankCellUnitMl) << s0 << ": under a fill unit of the old water's";
        EXPECT_NEAR((double)(fake.s0LeftUm * kUm255 + fake.oldLeft * kPipeTankCellUnitMl) / kUm255, 834'800.0, 125.0) << s0 << ": only the rest was asked for";
        EXPECT_EQ(rig.All(), more) << s0;
        EXPECT_NE(rig.Status(), MachineStatus::NoWater) << s0;
    }
}

TEST(Waterworks, PoweredPumpGathersManySmallAnswers) { // (#6371)
    PoweredRig rig(2, true);
    constexpr int64_t kDrop = 7001;
    for (int i = 1; i <= 72; ++i) {
        rig.Add(kDrop);
        const int64_t all = rig.All();
        rig.Pass();
        ASSERT_EQ(rig.All(), all) << "pass " << i;
        ASSERT_EQ(fake.s0LeftUm, 0) << "pass " << i;
        ASSERT_EQ(rig.Units(), i < 72 ? 2 : 1) << "pass " << i << ": no unit booked before one is full";
        ASSERT_EQ(rig.Kept(), i * kDrop % kUnitUm * kUm255) << "pass " << i;
        ASSERT_EQ(rig.Out(), i < 72 ? 0 : kUnitUm * kUm255) << "pass " << i;
    }
}

TEST(Waterworks, PoweredPumpKeepsItsRemainderOverSaveAndLoad) { // (#6371)
    PoweredRig rig(1, true);
    rig.Add(200'000);
    rig.Pass();
    ASSERT_EQ(rig.Kept(), 200'000 * kUm255);
    FILE* f = UnitTest::ScratchFile();
    Factory::Save(f, rig.body);
    rewind(f);
    const std::vector<std::string> lines = Factory::ReadSaved(f);
    fclose(f);
    ASSERT_EQ(lines.size(), 1u);
    EXPECT_NE(lines[0].find(" ph " + std::to_string(200'000 * kUm255)), std::string::npos) << lines[0];
    Factory::Reset();
    Factory::WaitTicks(1);
    ASSERT_EQ(rig.Kept(), 0);
    rig.Load(lines);
    EXPECT_EQ(rig.Kept(), 200'000 * kUm255);
    EXPECT_EQ(rig.Units(), 1);
    rig.Add(1'000'000);
    rig.Pass();
    EXPECT_EQ(rig.Units(), 0);
    EXPECT_EQ(rig.Out(), kUnitUm * kUm255);
    EXPECT_EQ(fake.s0LeftUm, 700'000) << "300 L taken";
}

TEST(Waterworks, PoweredPumpRemovedHalfFullBooksItsWaterAsRemoved) { // (#6371)
    PoweredRig rig(1, true);
    rig.Add(200'000);
    rig.Pass();
    auto* body = static_cast<Planetoid*>(rig.world.objects[0].get());
    ASSERT_EQ(Factory::PumpHeldRemoved(), 0);
    ASSERT_TRUE(body->plots->plots[0]->remove(rig.pumps[0]));
    rig.Tick();
    EXPECT_EQ(Factory::PumpHeldRemoved(), 200'000 * kUm255);
    EXPECT_EQ(rig.Kept(), 0);
    EXPECT_EQ(rig.Out(), 0);
}

TEST(Waterworks, PoweredPumpWaitsForRoomForAWholeUnit) { // (#6371) a boiler alone
    struct InventoryRestore7029 { Inventory saved; InventoryRestore7029() : saved(inventory) {} ~InventoryRestore7029() { inventory = saved; } } restoreInventory;
    for (const int water : { 3700, 3000 }) {
        PoweredRig rig(1, true);
        auto* body = static_cast<Planetoid*>(rig.world.objects[0].get());
        Plot* pl = body->plots->plots[0].get();
        for (int i = (int)pl->parts.size() - 1; i >= 0; --i)
            if (pl->parts[i].type == PartType::Outlet) { ASSERT_TRUE(pl->remove(i)); }
        const int boiler = pl->place({ PartType::Boiler, { 3, 0, 0 }, 0, 0 }); // at the pipe's end
        ASSERT_GE(boiler, 0);
        rig.Load({ "m " + std::to_string(rig.plot) + " " + std::to_string(boiler) + " -1 0 0 0 0 0 w " + std::to_string(water) });
        rig.Add(1'000'000);
        for (int i = 0; i < 3; ++i) rig.Pass();
        const bool room = water <= 3500;
        EXPECT_EQ(fake.s0LeftUm, room ? 500'000 : 1'000'000) << water << " L in the boiler";
        EXPECT_EQ(rig.Units(), room ? 0 : 1) << water;
        EXPECT_EQ(rig.Kept(), 0) << water;
    }
}

TEST(Waterworks, PoweredPumpWithManyUnitsStillSendsThem) { // (#6371) 17 units pass 2^31 in 1/255 ml
    for (const auto& [units, s0] : { std::pair{ 17, true }, std::pair{ 17, false }, std::pair{ 5000, true } }) {
        PoweredRig rig(units, s0);
        rig.Add(units * kUnitUm);
        const int64_t all = rig.All();
        rig.Pass();
        rig.Pass();
        EXPECT_EQ(rig.Units(), 0) << units << " " << s0;
        EXPECT_NEAR((double)rig.Out() / kUm255, (double)(units * kUnitUm), 125.0) << units << " " << s0;
        EXPECT_EQ(rig.Kept(), 0) << units << " " << s0;
        EXPECT_EQ(rig.All(), all) << units << " " << s0;
    }
}

TEST(Waterworks, PoweredPumpThatStopsAskingNoLongerShowsNoWater) { // (#6371)
    for (const bool boiler : { false, true }) { // nowhere to send it; a boiler alone with under a unit of room
        PoweredRig rig(1, true);
        rig.Add(200'000);
        rig.Pass();
        rig.Pass(); // nothing left within reach
        EXPECT_EQ(rig.Status(), MachineStatus::NoPower) << boiler << ": no power still shows";
        rig.Power();
        rig.Pass();
        ASSERT_EQ(rig.Status(), MachineStatus::NoWater) << boiler;
        rig.Add(1'000'000);
        auto* body = static_cast<Planetoid*>(rig.world.objects[0].get());
        Plot* pl = body->plots->plots[0].get();
        for (int i = (int)pl->parts.size() - 1; i >= 0; --i)
            if (pl->parts[i].type == PartType::Outlet) { ASSERT_TRUE(pl->remove(i)); }
        if (boiler) {
            const int part = pl->place({ PartType::Boiler, { 3, 0, 0 }, 0, 0 });
            ASSERT_GE(part, 0);
            rig.Load({ "m " + std::to_string(rig.plot) + " " + std::to_string(part) + " -1 0 0 0 0 0 w 3700" });
        } else rig.Tick();
        rig.Pass();
        EXPECT_EQ(fake.s0LeftUm, 1'000'000) << boiler << ": it did not ask";
        EXPECT_NE(rig.Status(), MachineStatus::NoWater) << boiler;
        EXPECT_EQ(rig.Kept(), 200'000 * kUm255) << boiler;
    }
}

// (#3682) membership: a pump reaches what its pipe networks and its own faces touch; a sink carries nothing further.
TEST(Waterworks, PumpReachesItsPipeNetworksOnly) {
    Scene& world = UnitTest::FieldOnlyScene();
    auto saved = std::move(world.objects);
    auto body = std::make_unique<Planetoid>("route", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 7u, 20.0f);
    body->plots = std::make_unique<PlotSet>();
    Plot* pl = body->plots->createAt(1, { 0, 40, 0 });
    ASSERT_NE(pl, nullptr);
    const auto put = [&](PartType t, int x, int z) { ASSERT_GE(pl->place({ t, { x, 0, z }, 0, 0 }), 0); };
    put(PartType::HandPump, 0, 0); // 2 x 2 x 2 cells: x and z 0..1
    put(PartType::Pipe, 2, 0); put(PartType::Pipe, 3, 0); put(PartType::Outlet, 4, 0); // one network, its outlet
    put(PartType::Pipe, 5, 0); put(PartType::Outlet, 6, 0);                             // past the outlet: not joined
    put(PartType::Pipe, 0, 2); put(PartType::Outlet, 0, 3);                             // a second network at the pump
    put(PartType::Outlet, -1, 0);                                                       // against the pump itself
    world.objects.push_back(std::move(body));
    accum = 0.0;
    Waterworks_Update(world, 0.6f);
    EXPECT_EQ(Waterworks_Stats().pumps, 1);
    EXPECT_EQ(Waterworks_Stats().outlets, 3);
    accum = 0.0;
    world.objects = std::move(saved);
}
#endif
