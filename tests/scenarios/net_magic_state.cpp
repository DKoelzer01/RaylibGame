// net/magic-state (#2400): the host keeps each player's magic state (sight, the Aether pool, studies, potions) and sends it
// to its owner, whole, when it changes and with the join; it is saved in the player's record and comes back at a rejoin.
// The game hosts (--host; needs a GameNetworkingSockets build, else one SKIP check passes) with RAYLIBGAME_MAGIC=1. bob joins;
// the host gives his remote player sight, a pool of 62.5 and three studies of a storm node: his client hears them within
// 3 s (the clients run in this process, so they don't apply them: the checks read what the client received). bob then drinks
// a potion and studies the rock at his feet over the wire (#5327): the server applies both, and finds magic for him when he
// holds a resonant crystal. The research table spends iron over the wire: refused without the team page and out of reach, then
// iron for its metal by a table, kept by the next MagicState. He takes a transmutation circle's dirt, straining once for what the factory took. At that circle
// he asks for rituals (#5443): refused away from it, unlearned and without reagents; done once paid for, the weather call once a day. Then drawn glyphs, judged by the server:
// oversized refused, the host's own reading and strain, and forbidden magic on a creature charged to him. An unchanged
// state (the pool refilling on its own included) is not sent again. bob leaves and joins again: the record brings the same state back with the join.
#include "scenario.h"
#include "hostserver.h"
#include "netclient.h"
#include "net.h"
#include "magic.h"
#include "alchemy.h"
#include "potions.h"
#include "world.h"
#include "buildtool.h"
#include "factory.h"
#include "plots.h"
#include "terraintool.h"
#include "transmute.h"
#include "playerrecord.h"
#include "ritual.h"
#include "tome.h"
#include "weather.h"
#include "animals.h"
#include "glyphritual.h"
#include "glyphui.h"       // kGlyphCircleTier
#include "playersession.h"
#include "sealrecognizer.h"
#include <random>
#include <raymath.h>
#include <algorithm>
#include <string>
#include <thread>

namespace {
// A frame at most every 1/60 s of wall time (as net/team-store: a client polled thousands of times a second floods).
void RealTime() {
    static double next = 0.0;
    const double now = GetTime(); // wall-clock: real-time pacing of a socket client
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}
constexpr uint16_t kPort = 27957;
struct State {
    NetClient bob, bob2;
    double t0 = 0.0, gaveAt = -1.0;
    int sentAfterFirst = 0;
    uint64_t bodyNet = 0;
    uint32_t plotId = 0;
    int circle = -1, dirtBefore = 0;
    float strainBefore = 0.0f, strainPeak = 0.0f; // the most seen above strainBefore
    bool fed = false;
    int rituals = 0, ask = 0;
    uint32_t tablePlotId = 0; int tablePart = -1, tableStage = 0; // 0: no page, 1: waiting, 2: out of reach, 3: waiting for the spend
    float ritualStrain = 0.0f;
    MsgGlyphCast glyph;
    bool skip = false, left = false;
} S;
float Strain(uint32_t session) {
    const std::string text = Host_TestMagicText(session);
    const size_t at = text.find("magic_burden "); // "magic_burden <strain> <burden> <charm>", absent at 0
    return at == std::string::npos ? 0.0f : std::stof(text.substr(at + 13));
}
bool Joined(const NetClient& n) { return n.state == NetClient::State::Joined; }
void UpdateAll() { RealTime(); for (NetClient* n : { &S.bob, &S.bob2 }) if (n->state != NetClient::State::Idle) NetClient_Update(*n); }
// (#5443) Send a ritual request; true once its answer is in (c.fail after 10 s).
bool RitualAnswer(ScenarioCtx& c) {
    c.waitingFor(TextFormat("ritual answer %d (%s)", S.rituals + 1, S.bob.lastRitual.text.c_str()));
    if (S.bob.ritualResults > S.rituals) { S.rituals = S.bob.ritualResults; return true; }
    if (c.clock - S.t0 > 10.0) c.fail("no ritual answer within 10 s");
    return false;
}
void AskRitual(const char* id) { NetClient_Ritual(S.bob, id); S.t0 = 0.0; } // (asked as a step ends: the next step's clock starts at 0)
void AskGlyph(const MsgGlyphCast& m) { NetClient_CastGlyph(S.bob, m); S.t0 = 0.0; }
bool Said(const char* part) { return !S.bob.lastRitual.done && S.bob.lastRitual.text.find(part) != std::string::npos; }
int Studied(const NetClient& n) { const auto it = n.magic.studied.find("node:storm"); return it == n.magic.studied.end() ? 0 : it->second; }
}

SCENARIO("net/magic-state") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-magic-state.sav", "--port", std::to_string(kPort) };
    s.env = { { "RAYLIBGAME_MAGIC", "1" } };
    s.timeout = 120.0;
    s.realTime = true; // joins over real sockets
    s.step("bob joins", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) { // (#3435: a skip without GNS, a failure with it)
            Scenario_NotListening(c);
            S.skip = true; return true;
        }
        c.check("magic is on", Magic_Enabled());
        if (S.bob.state == NetClient::State::Idle) {
            NetClient_Connect(S.bob, TextFormat("127.0.0.1:%d", kPort), "bob");
            S.t0 = c.clock;
        }
        UpdateAll();
        c.waitingFor(TextFormat("bob %s", NetClient_StateName(S.bob.state)));
        if (!Joined(S.bob)) {
            if (c.clock - S.t0 > 30.0) c.fail("bob not joined after 30 s");
            return false;
        }
        c.check("the server's host-side text for a fresh player is the default pool", Host_TestMagicText(S.bob.welcome.session).find("magic_pool") != std::string::npos);
        c.check("the host gave bob sight, a pool and studies", Host_TestMagic(S.bob.welcome.session, 62.5f, 3));
        S.gaveAt = c.clock;
        return true;
    });
    s.step("bob hears his magic state, once", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        c.waitingFor(TextFormat("bob's states %d, sight %d, pool %.1f", S.bob.magicStates, (int)S.bob.magic.sight, S.bob.magic.pool));
        if (!(S.bob.magic.sight && Studied(S.bob) == 3)) {
            if (c.clock - S.gaveAt > 10.0) c.fail("bob didn't hear his magic state within 10 s");
            return false;
        }
        c.lt("s from the host's change to bob's state (sent within a second)", c.clock, 3.0); // (#3539) the host's change was the last step's last frame: this step's clock is the wait (a stamp from that step is on another clock)
        c.near("bob's pool", S.bob.magic.pool, 62.5, 0.5);
        c.eq("three studies of the storm node", Studied(S.bob), 3);
        S.sentAfterFirst = Host_MagicStatesSent();
        AskRitual("purification"); // (#5443) before any circle stands
        return true;
    });
    s.step("an unchanged state is not sent again", 6.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        c.waitingFor("3 s of quiet");
        if (c.clock - S.t0 < 3.0) return false;
        c.eq("no further MagicState sent", Host_MagicStatesSent(), S.sentAfterFirst);
        const uint32_t id = S.bob.welcome.session;
        c.check("bob has an own state", S.bob.haveOwn);
        c.check("the host gave bob a night-eye draught", Host_TestGive(id, "potion_night_vision", 1));
        NetClient_UseItem(S.bob, "potion_night_vision"); // (#5327)
        c.check("the host gave bob a resonant crystal (a first find, #5327)", Host_TestGive(id, "resonant_crystal", 1));
        const Vector3 feet = S.bob.own.local.toFloat();
        NetClient_Study(S.bob, MsgStudy{ 2, 0, { feet.x, feet.y, feet.z } });
        S.t0 = 0.0; // (the next step's clock starts at 0)
        return true;
    });
    s.step("bob's drink and study are the server's", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        int rocks = 0;
        for (const auto& [type, n] : S.bob.magic.studied) if (type.rfind("rock:", 0) == 0) rocks += n;
        const float night = Potion_Left(S.bob.potions, (int)PotionEffect::NightVision);
        c.waitingFor(TextFormat("rock studies %d, night vision %.1f s", rocks, night));
        if (!(rocks == 1 && night > 0.0f && S.bob.magic.found)) {
            if (c.clock - S.t0 > 10.0) c.fail("the drink or the study didn't come back within 10 s");
            return false;
        }
        const std::string text = Host_TestMagicText(S.bob.welcome.session);
        c.check("the server keeps the study", text.find("magic_studied rock:") != std::string::npos);
        c.check("the server's potion timer runs", text.find("magic_potion 1 ") != std::string::npos);
        uint64_t body = 0; DVec3 local; // a transmutation circle 3 m east of him
        if (!c.check("bob is in the world on the host", Host_PlayerLocal(c.world, S.bob.welcome.session, body, local))) return true;
        if (!c.check("on the scenario's body", Planetoid::findNet(body) == c.body)) return true;
        S.bodyNet = body;
        terrainTool.creative = true;
        const Vector3 up = Vector3Normalize(local.toFloat());
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, up));
        const Vector3 at = Vector3Normalize(Vector3Add(Vector3Scale(up, Vector3Length(local.toFloat())), Vector3Scale(east, 3.0f)));
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        Plot* plot = c.body->plots->plotFor(Vector3Scale(at, c.field->radius + c.field->elevation(at) + 0.05f), 0.0f, true);
        if (!c.check("a transmutation circle placed", BuildTool_Place(*c.body, *plot, { PartType::TransmutationCircle, { 0, 0, 0 }, 0 }, false))) return true;
        S.plotId = plot->id;
        S.circle = plot->partAt({ 0, 0, 0 });
        S.t0 = c.clock;
        return true;
    });
    s.step("the research table spends iron over the wire", 30.0, [](ScenarioCtx& c) {
        if (S.skip) return true; UpdateAll();
        const uint32_t id = S.bob.welcome.session;
        if (S.tableStage == 0) {
            c.check("the host gave bob iron", Host_TestGive(id, "iron_ingot", 2));
            NetClient_SpendItem(S.bob, "iron_ingot");
            S.t0 = c.clock; S.tableStage = 1; return false;
        }
        if (S.tableStage == 1) {
            if (c.clock - S.t0 < 2.0) return false;
            c.eq("iron still with bob, unspent (no team page)", Host_ItemCount(id, "iron_ingot"), 2);
            Tome_Team(Teams_Of(Host_SessionUuid(id))).Grant("research_table");
            uint64_t body = 0; DVec3 local;
            if (!c.check("bob is in the world on the host", Host_PlayerLocal(c.world, id, body, local))) return true;
            if (!c.check("on the scenario's body", Planetoid::findNet(body) == c.body)) return true;
            terrainTool.creative = true;
            const Vector3 up = Vector3Normalize(local.toFloat());
            const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, up));
            const Vector3 at = Vector3Normalize(Vector3Add(Vector3Scale(up, Vector3Length(local.toFloat())), Vector3Scale(east, 3.0f)));
            if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
            Plot* plot = c.body->plots->plotFor(Vector3Scale(at, c.field->radius + c.field->elevation(at) + 0.05f), 0.0f, true);
            if (!c.check("a research table placed", BuildTool_Place(*c.body, *plot, { PartType::ResearchTable, { 0, 0, 0 }, 0 }, false))) return true;
            S.tablePlotId = plot->id;
            S.tablePart = plot->partAt({ 0, 0, 0 });
            S.bodyNet = body;
            const Int3 o = plot->parts[S.tablePart].origin;
            const Vector3 spot = plot->toBody({ o.x * kCellSize, o.y * kCellSize, o.z * kCellSize });
            c.check("bob teleported beyond reach of the table", Host_TeleportPlayer(c.world, id, body, DVec3(Vector3Add(spot, Vector3Scale(Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, Vector3Normalize(spot))), 20.0f))), true));
            NetClient_SpendItem(S.bob, "iron_ingot");
            S.t0 = c.clock; S.tableStage = 2; return false;
        }
        if (S.tableStage == 2) {
            if (c.clock - S.t0 < 2.0) return false;
            c.eq("iron still with bob, unspent (out of reach)", Host_ItemCount(id, "iron_ingot"), 2);
            c.check("no metal aspect yet on the client", S.bob.magic.aspects.find("metal") == S.bob.magic.aspects.end());
            Plot* plot = nullptr;
            for (const auto& p : Planetoid::findNet(S.bodyNet)->plots->plots) if (p && p->id == S.tablePlotId) plot = p.get();
            if (!c.check("the research table's plot", plot != nullptr)) return true;
            const Int3 o = plot->parts[S.tablePart].origin;
            const Vector3 spot = plot->toBody({ o.x * kCellSize, o.y * kCellSize, o.z * kCellSize });
            c.check("bob stands at the table", Host_TeleportPlayer(c.world, id, S.bodyNet, DVec3(Vector3Add(spot, Vector3Scale(Vector3Normalize(spot), 0.5f))), true));
            NetClient_SpendItem(S.bob, "iron_ingot");
            S.t0 = c.clock; S.tableStage = 3; return false;
        }
        const auto asp = S.bob.magic.aspects.find("metal");
        if (!(Host_ItemCount(id, "iron_ingot") == 1 && asp != S.bob.magic.aspects.end() && asp->second == 3.0)) {
            if (c.clock - S.t0 > 10.0) c.fail("the research-table spend didn't come back within 10 s");
            return false;
        }
        c.eq("one iron spent", Host_ItemCount(id, "iron_ingot"), 1);
        c.near("metal aspect from the iron, via MagicState", asp->second, 3.0, 0.001);
        S.t0 = 0.0; return true;
    });
    s.step("the circle makes two dirt", 40.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        Factory::Sync(c.world);
        Factory::WaitTicks(1); // (the sim takes a layout only on a granted tick)
        const Factory::MachineKey key{ c.body->id, S.plotId, S.circle };
        c.waitingFor("the factory to know the circle");
        if (!S.fed) {
            const std::vector<Factory::FluidSlots> known = Factory::ReadFluids({ key });
            if (known.empty() || !known[0].valid) return false;
            Factory::FluidMove aether; aether.hasTo = true; aether.to = key; aether.toWhich = 0; aether.item = "essence_aether"; aether.count = 4; aether.cap = 16;
            if (Factory::MoveFluids({ aether })[0] != 4) return false;
            Factory::SetSpeed(20);
            Factory::SetPick(c.body->id, S.plotId, S.circle, "dirt");
            Factory::Insert(c.body->id, S.plotId, S.circle, "stone", 10);
            S.fed = true;
        }
        const MachineView v = Factory::View(c.body->id, S.plotId, S.circle);
        int slot = -1, dirt = 0;
        for (size_t i = 0; i < v.outSlots.size(); ++i) if (v.outSlots[i].first == "dirt") { slot = (int)i; dirt = v.outSlots[i].second; }
        c.waitingFor(TextFormat("two dirt in the circle (%d)", dirt));
        if (dirt < 2) return false;
        Factory::SetSpeed(1);
        // The host's one local watch moves elsewhere, as with a listen host's open screen: the charge must not read it.
        Factory::View(c.body->id, S.plotId, -1);
        const uint32_t id = S.bob.welcome.session;
        S.dirtBefore = Host_ItemCount(id, "dirt");
        S.strainBefore = Strain(id);
        // One dirt, then the whole slot twice, all in one tick: two dirt are taken and two are charged.
        for (int count : { 1, 0, 0 }) NetClient_MachineAction(S.bob, S.bodyNet, S.plotId, S.circle, 5, "", count, slot, 1);
        S.t0 = 0.0; // (the next step's clock starts at 0)
        return true;
    });
    s.step("the takes strain bob once for what was taken", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        Factory::Sync(c.world);
        const uint32_t id = S.bob.welcome.session;
        // Strain drains by sim time, which runs on while world work holds the step clock: judge the peak, not the end value.
        S.strainPeak = std::max(S.strainPeak, Strain(id) - S.strainBefore);
        const int got = Host_ItemCount(id, "dirt") - S.dirtBefore;
        c.waitingFor(TextFormat("two dirt with bob (%d)", got));
        if (got < 2 || c.clock - S.t0 < 0.5) {
            if (c.clock - S.t0 > 10.0) c.fail("the dirt didn't arrive within 10 s");
            return false;
        }
        const float want = Transmute_HandStrain("dirt", 2);
        c.eq("two dirt, no more", got, 2);
        c.between("strain of two dirt, once (less a little drain)", S.strainPeak, want - 1.5, want + 0.01);
        c.check("a ritual away from any circle is refused", S.bob.ritualResults == 1 && Said("stand at"));
        S.rituals = S.bob.ritualResults;
        const Planetoid* b = Planetoid::findNet(S.bodyNet);
        Plot* plot = nullptr;
        for (const auto& p : b->plots->plots) if (p && p->id == S.plotId) plot = p.get();
        if (!c.check("the circle's plot", plot != nullptr)) return true;
        const Int3 o = plot->parts[S.circle].origin;
        const Vector3 spot = plot->toBody({ o.x * kCellSize, o.y * kCellSize, o.z * kCellSize });
        c.check("bob stands at the circle", Host_TeleportPlayer(c.world, id, S.bodyNet, DVec3(Vector3Add(spot, Vector3Scale(Vector3Normalize(spot), 0.5f))), true));
        const int team = Teams_Join(Host_SessionUuid(id), "bob", 0xFFFFFF); // (his own team, as the join made it)
        Tome_Team(team).pages.erase("circle_rituals");
        AskRitual("purification");
        return true;
    });
    s.step("an unlearned ritual is refused", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        if (!RitualAnswer(c)) return false;
        c.check("refused as not learned", Said("not learned"));
        Tome_Team(Teams_Of(Host_SessionUuid(S.bob.welcome.session))).Grant("circle_rituals");
        AskRitual("purification");
        return true;
    });
    s.step("a ritual without its reagents is refused", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        if (!RitualAnswer(c)) return false;
        c.check("refused for the reagents", Said("missing essence_"));
        const uint32_t id = S.bob.welcome.session;
        for (const char* item : { "essence_air", "essence_water" }) c.check("the host gave bob essence", Host_TestGive(id, item, 16));
        S.ritualStrain = Strain(id);
        AskRitual("weather_calling");
        return true;
    });
    s.step("bob's ritual is run and paid for by the server", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        if (!RitualAnswer(c)) return false;
        const uint32_t id = S.bob.welcome.session;
        c.check("done", S.bob.lastRitual.done);
        c.eq("8 air essence left of 16 on the server", Host_ItemCount(id, "essence_air"), 8);
        c.between("the ritual's 15 strain (less a little drain)", Strain(id) - S.ritualStrain, 12.0, 15.01);
        WeatherState w;
        Weather_ApplyRitual(w);
        c.check("the server's weather is rain", w.kind == WeatherKind::Rain);
        AskRitual("weather_calling");
        return true;
    });
    s.step("the daily ritual is refused a second time", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        if (!RitualAnswer(c)) return false;
        c.check("refused as already done today", Said("already done today"));
        c.eq("and costs nothing", Host_ItemCount(S.bob.welcome.session, "essence_air"), 8);
        Weather_CallRitual(-1, 0.0f);
        // (#5443) Now glyphs: one past the bounds first.
        MsgGlyphCast bad;
        bad.strokes.assign(kNetGlyphMaxStrokes + 1, NetGlyphStroke(1));
        AskGlyph(bad);
        return true;
    });
    s.step("an oversized glyph is refused, not a disconnect", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        if (!RitualAnswer(c)) return false;
        c.check("refused as unreadable", Said("cannot be read") && S.bob.lastGlyph.glyph);
        c.check("bob is still joined", Joined(S.bob));
        std::mt19937 rng(42);
        S.glyph.strokes = Glyph_Quantise(SynthesizeSeal("aether", "mend", {}, 0, 0.05f, { 200.0f, 200.0f }, 168.0f, rng));
        AskGlyph(S.glyph);
        c.check("a second cast waits for the first's answer", !NetClient_CastGlyph(S.bob, S.glyph));
        return true;
    });
    s.step("a drawn glyph without its reagents is refused", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        if (!RitualAnswer(c)) return false;
        c.check("refused for the reagents, naming the rite", Said("Purification: missing essence_"));
        const uint32_t id = S.bob.welcome.session;
        for (const char* item : { "essence_aether", "essence_life", "essence_rot" }) c.check("the host gave bob essence", Host_TestGive(id, item, 16));
        S.ritualStrain = Strain(id);
        AskGlyph(S.glyph);
        return true;
    });
    s.step("bob's drawn glyph is judged as the host's own would be", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        if (!RitualAnswer(c)) return false;
        const uint32_t id = S.bob.welcome.session;
        c.check("done", S.bob.lastGlyph.done && S.bob.lastGlyph.id == "purification");
        c.eq("8 aether essence left of 16 on the server", Host_ItemCount(id, "essence_aether"), 8);
        GlyphRitual host; // what this process reads in the same points, as its own window does
        std::string why;
        c.check("the host reads the drawing", BindRitual(ReadGlyphWire(S.glyph.strokes, kGlyphCircleTier), kGlyphCircleTier, host, why));
        const float want = host.strain + Ritual_Find("purification")->strain;
        c.between("the host's strain for that drawing (less a little drain)", Strain(id) - S.ritualStrain, want - 3.0, want + 0.01);
        c.check("an empty circle is not forbidden", Host_TestMagicText(id).find("magic_taint") == std::string::npos);
        Planetoid* b = Planetoid::findNet(S.bodyNet);
        Plot* plot = nullptr;
        for (const auto& p : b->plots->plots) if (p && p->id == S.plotId) plot = p.get();
        if (!c.check("the circle's plot again",plot != nullptr)) return true;
        const Int3 o = plot->parts[S.circle].origin;
        DVec3 centre;
        c.check("the circle's centre", !Ritual_NearSite(*b->plots, DVec3(plot->toBody({ o.x * kCellSize, o.y * kCellSize, o.z * kCellSize })), &centre).empty());
        c.check("a creature stands in the circle", Animals_Spawn(c.world, *b, "thornback", centre.toFloat(), 1, false, 0.01f) == 1);
        AskGlyph(S.glyph);
        return true;
    });
    s.step("a glyph on a living creature taints the caster, not the host", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        if (!RitualAnswer(c)) return false;
        c.check("done, and it says so", S.bob.lastGlyph.done && S.bob.lastGlyph.text.find("living flesh") != std::string::npos);
        c.check("bob is tainted", Host_TestMagicText(S.bob.welcome.session).find("magic_taint") != std::string::npos);
        c.check("the host is not", LocalSession().magic.forbidden.taint == 0.0f);
        NetClient_Disconnect(S.bob);
        S.left = true; S.t0 = 0.0; // (the next step's clock starts at 0)
        return true;
    });
    s.step("bob joins again: the record brings his state back with the join", 40.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        c.waitingFor("the host to write bob's record, then bob2");
        if (c.clock - S.t0 < 2.0) return false;
        if (S.bob2.state == NetClient::State::Idle) NetClient_Connect(S.bob2, TextFormat("127.0.0.1:%d", kPort), "bob");
        if (!Joined(S.bob2) || S.bob2.magicStates == 0) {
            if (c.clock - S.t0 > 30.0) c.fail("bob2 not joined with a magic state after 30 s");
            return false;
        }
        c.check("sight came back", S.bob2.magic.sight);
        c.check("the found flag came back", S.bob2.magic.found);
        c.between("the pool came back, refilled a little by the server meanwhile", S.bob2.magic.pool, 62.5, 99.0);
        c.eq("the studies came back", Studied(S.bob2), 3);
        c.check("the potion timer came back", Potion_Left(S.bob2.potions, (int)PotionEffect::NightVision) > 0.0f);
        c.eq("sends the transport refused", Net_SendFailures(), 0);
        NetClient_Disconnect(S.bob2);
        return true;
    });
}
