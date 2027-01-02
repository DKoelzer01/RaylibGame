#include "spellhost.h"

#include "focusbooks.h"
#include "foci.h"
#include "gear.h"
#include "inventory.h"
#include "itemdata.h"
#include "mana.h"
#include "spellcompile.h"
#include "spellgraph.h"
#include "spelltokens.h"

#include "burden.h"
#include "envflag.h"
#include "spellcast.h"
#include "spellcarriers.h"
#include "spelleffects.h"
#include "spellplans.h"
#include "spellworld.h"
#include "survival.h"

#include <raylib.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <map>
#include <memory>
#include <random>

namespace {
SpellEditResult Refuse(const char* why) { SpellEditResult r; r.error = why; return r; }
}

bool SpellHost_EnsureTables() {
    if (!Mana_Loaded() && !Mana_Load()) return false;          // (effects name a mana kind: first)
    if (SpellTokens_All().empty() && !SpellTokens_Load()) return false;
    if (Foci_Types().empty() && !Foci_Load()) return false;
    return true;
}

SpellEditResult SpellHost_ApplyEdit(Inventory& inv, const std::string& item, uint32_t book, int slot, const std::string& program,
                                    const TomeState& team, bool allTokens, bool winding) {
    if (!SpellHost_EnsureTables()) return Refuse("spells are not available");
    const int type = Foci_Find(item);
    if (type < 0) return Refuse("that is not a focus");
    const FocusType& focus = Foci_Types()[type];
    if (slot < 0 || slot >= focus.slots) return Refuse("this focus has no such slot");
    if (winding) return Refuse("a cast is under way");

    // The program first: nothing is touched (no book, no conversion) unless it is good.
    std::string canonical;
    if (!program.empty()) {
        SpellGraph graph;
        std::string perr;
        if (!SpellGraph_Parse(program, graph, &perr)) return Refuse(Spell_ErrorLine({ Spell_ParseIssue(perr) }).c_str()); // (#3698) named
        std::vector<bool> unlocked(SpellTokens_All().size());
        for (size_t t = 0; t < unlocked.size(); ++t) unlocked[t] = SpellTokens_Unlocked(team, SpellTokens_All()[t].id, allTokens);
        CompileInput in;
        in.graph = &graph; in.focus = &focus; in.unlocked = &unlocked;
        SpellPlan plan;
        std::vector<SpellIssue> issues;
        if (!Spell_Compile(in, plan, issues)) return Refuse(Spell_ErrorLine(issues).c_str()); // (#3698) named
        canonical = SpellGraph_Text(graph);
    }

    SpellEditResult r;
    if (book == 0) {
        int plainCell = -1;
        for (int i = 0; i < (int)inv.grid().size(); ++i)
            if (!inv.grid()[i].empty() && inv.grid()[i].id == item && Focus_BookId(inv.grid()[i].data) == 0) { plainCell = i; break; }
        if (plainCell < 0) return Refuse("you do not hold that focus");
        const std::string plainData = inv.grid()[plainCell].data;   // before removing: its wait keys ride onto the new instance
        const uint32_t fresh = FocusBooks_New();
        if (fresh == 0) return Refuse("the spell cannot be stored");   // the book table is full
        if (focus.id == "wand") FocusBooks_Set(fresh, 0, SpellGraph_Text(SpellGraph_Starter()));   // what the plain wand cast
        std::string freshData = Focus_Record(fresh);
        if (ItemData::Has(plainData, "t") && ItemData::Has(plainData, "p")) {
            freshData = ItemData::SetInt(freshData, "t", ItemData::GetInt(plainData, "t", 0));
            freshData = ItemData::SetInt(freshData, "p", ItemData::GetInt(plainData, "p", 0));
        }
        const std::vector<InvSlot> before = inv.grid();
        inv.takeInstance(plainCell);
        const bool removed = inv.grid()[plainCell].empty();
        if (!removed || inv.addInstance(item, freshData) < 0) {
            inv.grid() = before;       // no free cell for the inscribed copy: the plain one goes back to its own cell (#3586)
            FocusBooks_Remove(fresh);
            return Refuse("no room in your pack");
        }
        r.book = fresh; r.converted = true;
    } else {
        if (!FocusBooks_Has(book) || Focus_FindCell(inv, item, book) < 0) return Refuse("you do not hold that focus");
        r.book = book;
    }
    if (!FocusBooks_Set(r.book, slot, canonical)) return Refuse("the spell cannot be stored");
    r.ok = true;
    return r;
}

// ---- The cast (F1, #2596) ----

namespace {
struct HostState {
    SpellHostCasterFn rigCasters;
    SpellWorldApi* rigApi = nullptr;
    std::unique_ptr<SpellCastCore> core;
    Scene* world = nullptr;
    std::vector<SpellHostEvent> events;
    uint32_t seq = 0;
    std::map<uint64_t, long long> windStart;   // the tick a caster's wind-up was accepted at
    std::map<uint64_t, uint32_t> picked;       // (#2597) a remote caster's copy, from its last CastRequest: the book (0: a plain copy)
};
HostState& H() { static HostState h; return h; }

uint32_t StampEpoch();   // defined below: Resolve uses it first

// The caster `id` now and the focus it holds (item id and record). The local caster with RAYLIBGAME_MAGIC_SPELL set and no focus in
// hand counts as holding a wand.
bool Resolve(uint64_t id, SpellCaster& c, std::string& item, std::string& data) {
    HostState& h = H();
    c = SpellCaster();
    item.clear(); data.clear();
    const bool ok = h.rigCasters ? h.rigCasters(id, c, item, data) : (h.world && SpellWorld_Caster(*h.world, id, c, item, data));
    if (!ok) return false;
    c.id = id;
    if (id == kSpellLocalCaster && Foci_Find(item) < 0) {
        const char* env = std::getenv("RAYLIBGAME_MAGIC_SPELL");
        if (env && env[0]) { item = "wand"; data.clear(); }
    }
    // (#2597) A remote caster named its copy: the inventory must hold it, else it holds no focus.
    const auto pick = id < kSpellLocalCaster ? h.picked.find(id) : h.picked.end();
    if (pick != h.picked.end() && Foci_Find(item) >= 0) {
        const InvSlot* found = nullptr;
        if (c.inventory) {
            // Two passes: a ready identical copy first, so a waiting copy does not block the cast; any match as a fallback.
            for (const InvSlot& cell : c.inventory->grid()) {
                if (cell.id != item || cell.empty()) continue;
                if (!(pick->second == 0 ? Focus_BookId(cell.data) == 0 : Focus_BookId(cell.data) == pick->second)) continue;
                const bool waiting = ItemData::Has(cell.data, "t") && (!ItemData::Has(cell.data, "p") || ItemData::GetInt(cell.data, "p", 0) == (int)StampEpoch());
                if (!waiting) { found = &cell; break; }
            }
            if (!found)
                for (const InvSlot& cell : c.inventory->grid()) {
                    if (cell.id != item || cell.empty()) continue;
                    if (pick->second == 0 ? Focus_BookId(cell.data) == 0 : Focus_BookId(cell.data) == pick->second) { found = &cell; break; }
                }
        }
        if (found) data = found->data;   // (#3675) with its gear keys: the cast reads the affixes off it
        else { item.clear(); data.clear(); }
    }
    return true;
}

// The cell holding the copy Resolve returned, whose stamp is its wait: the held cell when it has exactly that data, else a cell
// that does; with no exact data anywhere, the held cell of that item and book, else the first such cell. nullptr: no copy.
const InvSlot* WaitCell(const SpellCaster& c, const std::string& item, const std::string& data) {
    if (!c.inventory) return nullptr;
    const std::vector<InvSlot>& g = c.inventory->grid();
    const uint32_t book = Focus_BookId(data);
    auto match = [&](const InvSlot& cell) { return !cell.empty() && cell.id == item && Focus_BookId(cell.data) == book; };
    const InvSlot* held = c.heldCell >= 0 && c.heldCell < (int)g.size() && match(g[c.heldCell]) ? &g[c.heldCell] : nullptr;
    if (held && held->data == data) return held;
    for (const InvSlot& cell : g)
        if (match(cell) && cell.data == data) return &cell;
    if (held) return held;
    for (const InvSlot& cell : g)
        if (match(cell)) return &cell;
    return nullptr;
}

bool View(uint64_t id, SpellCasterView& v) {
    v = SpellCasterView();
    SpellCaster c; std::string item, data;
    if (!Resolve(id, c, item, data)) return false;
    v.alive = c.survival && !c.survival->dead;
    v.item = item;
    v.holdsFocus = Foci_Find(item) >= 0;
    v.book = Focus_BookId(data);
    if (v.holdsFocus) { // (#3675) this copy's focus affixes shorten its waits
        const GearMods mods = Gear_ModsOf(item, data);
        v.delayScale = 1.0f - mods.get("focus_delay");
        v.rechargeScale = 1.0f - mods.get("focus_recharge");
    }
    v.staggers = c.survival ? c.survival->staggers : 0;
    v.magic = c.magic;
    bool hasCell = false;
    if (const InvSlot* cell = WaitCell(c, item, data)) {
        hasCell = true;
        if (ItemData::Has(cell->data, "t") && (!ItemData::Has(cell->data, "p") || ItemData::GetInt(cell->data, "p", 0) == (int)StampEpoch()))
            v.readyTick = ItemData::GetInt(cell->data, "t", 0);
        else
            v.readyTick = 0;   // epoch mismatch: a stamp from another process, ready
    }
    v.hasCell = hasCell;
    if (!hasCell) {   // no matching cell: the deck's own wait still binds (a heldCell naming a grid cell is a fresh copy: ready)
        const FocusDeck* deck = H().core ? H().core->Deck(id) : nullptr;
        if (c.heldCell >= 0 && c.inventory && c.heldCell < (int)c.inventory->grid().size() && !c.inventory->grid()[c.heldCell].empty())
            v.readyTick = 0;
        else if (deck && deck->readyTick > 0) v.readyTick = deck->readyTick;
    }
    return true;
}

// One non-zero epoch per process, drawn once: stamps from another process carry a different epoch and read as ready.
uint32_t StampEpoch() {
    static const uint32_t epoch = [] {
        std::random_device rd;
        const auto ns = (uint32_t)std::chrono::steady_clock::now().time_since_epoch().count();
        std::mt19937 gen((unsigned)rd() ^ ns);
        uint32_t v = 0;
        while (v == 0) v = gen();
        return v;
    }();
    return epoch;
}

// (#3695) Stamp the deck's readyTick on the held copy, so the wait travels with the copy.
void StampReadyTick(const SpellCaster& c, const std::string& item, const std::string& data, long long readyTick) {
    if (!c.inventory) return;
    const std::vector<InvSlot>& g = c.inventory->grid();
    int idx = -1;
    if (c.heldCell >= 0 && c.heldCell < (int)g.size() && !g[c.heldCell].empty() && g[c.heldCell].id == item) idx = c.heldCell;
    if (idx < 0) {
        for (int i = 0; i < (int)g.size(); ++i)
            if (!g[i].empty() && g[i].id == item && g[i].data == data) { idx = i; break; }
    }
    if (idx < 0) {
        for (int i = Inventory::kGrid; i < (int)g.size() && idx < 0; ++i)
            if (!g[i].empty() && g[i].id == item && Focus_BookId(g[i].data) == Focus_BookId(data)) idx = i;
        for (int i = 0; i < Inventory::kGrid && idx < 0; ++i)
            if (!g[i].empty() && g[i].id == item && Focus_BookId(g[i].data) == Focus_BookId(data)) idx = i;
    }
    if (idx >= 0) {
        std::string stamped = ItemData::SetInt(g[idx].data, "t", (int)readyTick);
        stamped = ItemData::SetInt(stamped, "p", (int)StampEpoch());   // epoch-tagged: another process's stamp reads as ready
        c.inventory->stampInstanceData(idx, stamped);
    }
}

SpellCastCore& Core() {
    HostState& h = H();
    if (!h.core) h.core = std::make_unique<SpellCastCore>(0, View);   // the world seed comes with F2
    return *h.core;
}

// An override's program: a "g1/..." text as it is, anything else "" (the v1 text "shape:effect" went with #2887).
std::string AsGraphText(const std::string& text) {
    return text.compare(0, 3, "g1/") == 0 ? text : std::string();
}

// RAYLIBGAME_MAGIC_SPELL (spec section 9): "s0=<program>;s1=<program>" (an entry without "s<N>" is slot 0's), or one program,
// which is slot 0's. A program is a "g1/" text.
std::string OverrideProgram(const std::string& env, int slot) {
    if (env.empty()) return "";
    const bool digit0 = env[0] >= '0' && env[0] <= '9';
    const bool sDigit = env[0] == 's' && env.size() > 1 && env[1] >= '0' && env[1] <= '9';
    if (!(digit0 || sDigit || env[0] == '=')) return slot == 0 ? AsGraphText(env) : std::string();
    size_t pos = 0;
    while (pos <= env.size()) {
        size_t end = env.find(';', pos);
        if (end == std::string::npos) end = env.size();
        const std::string entry = env.substr(pos, end - pos);
        pos = end + 1;
        size_t i = 0;
        if (i < entry.size() && entry[i] == 's') ++i;
        int n = 0;
        while (i < entry.size() && entry[i] >= '0' && entry[i] <= '9' && n < 1000) n = n * 10 + (entry[i++] - '0');
        if (i >= entry.size() || entry[i] != '=') continue;
        if (n == slot) return AsGraphText(entry.substr(i + 1));
    }
    return "";
}

bool AllTokens() { return EnvFlag("RAYLIBGAME_MAGIC_ALL"); }

void PushEvent(SpellHostEvent e) {
    HostState& h = H();
    e.seq = ++h.seq;
    h.events.push_back(e);
    if (h.events.size() > 64) h.events.erase(h.events.begin(), h.events.begin() + (h.events.size() - 64));
}

const char* OutcomeName(SpellCastOutcome o) {
    switch (o) {
        case SpellCastOutcome::Cast: return "cast";
        case SpellCastOutcome::Fizzled: return "fizzled";
        case SpellCastOutcome::NoMana: return "no_mana";
        case SpellCastOutcome::Interrupted: return "interrupted";
        case SpellCastOutcome::NoFocus: return "no_focus";
    }
    return "?";
}
}

std::string SpellHost_ProgramOf(Scene* world, uint64_t caster, int slot) {
    HostState& h = H();
    h.world = world;
    SpellCaster c; std::string item, data;
    if (!Resolve(caster, c, item, data)) return "";
    const int type = Foci_Find(item);
    if (type < 0) return "";
    const FocusType& ft = Foci_Types()[type];
    if (slot < 0 || slot >= ft.slots) return "";
    if (caster == kSpellLocalCaster) {
        const char* env = std::getenv("RAYLIBGAME_MAGIC_SPELL");
        if (env && env[0]) {
            const std::string over = OverrideProgram(env, slot);
            if (!over.empty()) return over;
        }
    }
    return Focus_Program(ft, Focus_BookId(data), slot);
}

SpellCastAnswer SpellHost_RequestAt(Scene* world, long long tick, uint64_t caster, int slot, uint64_t hint) {
    if (!SpellHost_EnsureTables()) { SpellCastAnswer a; a.reason = DeckReason::NoFocus; return a; }
    HostState& h = H();
    h.world = world;
    SpellCastRequest r;
    r.caster = caster; r.slot = slot; r.hint = hint;
    SpellCaster c; std::string item, data;
    if (Resolve(caster, c, item, data)) {
        const int type = Foci_Find(item);
        if (type >= 0) {
            r.focusType = type;
            const std::string prog = SpellHost_ProgramOf(world, caster, slot);
            r.slotFilled = !prog.empty();
            if (r.slotFilled) r.plan = SpellPlans_Get(type, prog, Tome_Team(c.team), AllTokens());
        }
    }
    const SpellCastAnswer a = Core().Request(tick, r);
    if (a.reason == DeckReason::None) h.windStart[caster] = tick;
    return a;
}

SpellCastAnswer SpellHost_Request(Scene& world, long long tick, uint64_t caster, int slot, uint64_t hint) {
    return SpellHost_RequestAt(&world, tick, caster, slot, hint);
}

SpellCastAnswer SpellHost_RequestBook(Scene* world, long long tick, uint64_t caster, uint32_t book, int slot, uint64_t hint) {
    HostState& h = H();
    if (caster < kSpellLocalCaster && !(h.core && h.core->Winding(caster))) h.picked[caster] = book;   // (a wind-up keeps its copy: Busy)
    return SpellHost_RequestAt(world, tick, caster, slot, hint);
}

void SpellHost_Drop(uint64_t caster) {
    HostState& h = H();
    if (h.core) h.core->Drop(caster);
    h.windStart.erase(caster);
    h.picked.erase(caster);
}

int SpellHost_WaitMs(uint64_t caster, long long tick) {
    const FocusDeck* d = SpellHost_Deck(caster);
    if (!d) return 0;
    long long until;
    if (d->winding) until = std::max(std::max(d->fireTick, d->readyTick), d->readyTick);
    else {
        SpellCaster c; std::string item, data;
        bool hasCell = false;
        long long cellUntil = 0;
        if (Resolve(caster, c, item, data)) {
            if (const InvSlot* cell = WaitCell(c, item, data)) {
                hasCell = true;
                if (ItemData::Has(cell->data, "t") && (!ItemData::Has(cell->data, "p") || ItemData::GetInt(cell->data, "p", 0) == (int)StampEpoch())) {
                    const long long stored = ItemData::GetInt(cell->data, "t", 0);
                    if (!Deck_DeadlineStale(tick, stored)) cellUntil = stored;
                }
            }
        }
        until = hasCell ? cellUntil : d->readyTick;
    }
    return (int)(std::max(0LL, until - tick) * 1000 / 60);
}

void SpellHost_Step(Scene& world, long long tick, std::vector<SpellCastEvent>* out) { SpellHost_StepAt(&world, tick, out); }

bool SpellHost_Caster(Scene& world, uint64_t id, SpellCaster& out) {
    H().world = &world;
    std::string item, data;
    return Resolve(id, out, item, data);
}

void SpellHost_StepAt(Scene* world, long long tick, std::vector<SpellCastEvent>* out) {
    HostState& h = H();
    h.world = world;
    if (!h.core || (!h.rigApi && !world)) return;
    SpellEffects_RegisterBuiltins();

    std::unique_ptr<SpellWorld> real;
    SpellWorldApi* inner = h.rigApi;
    if (!inner) { real = std::make_unique<SpellWorld>(*world); inner = real.get(); }

    // The world side, with the refunds paid here: the pool is the host's to give back to (SpellWorld::Refund does nothing).
    struct Paying : SpellWorldApi {
        SpellWorldApi* inner = nullptr;
        long long tick = 0;
        std::vector<SpellHostEvent>* pending = nullptr;
        bool Alive(uint64_t caster) override { return inner->Alive(caster); }
        void Aim(uint64_t caster, DVec3& eye, Vector3& dir) override { inner->Aim(caster, eye, dir); }
        bool Touch(const SpellCtx& from, float reachM, SpellTarget& hit, DVec3& at) override { return inner->Touch(from, reachM, hit, at); }
        bool Test(const SpellCtx& ctx, SpellCond cond) override { return inner->Test(ctx, cond); }
        void Apply(const SpellCtx& ctx, const SpellTarget& target, const DVec3& at, int effectToken, int powerPermille, uint32_t castId) override {
            inner->Apply(ctx, target, at, effectToken, powerPermille, castId);
        }
        // (#2767) Carriers that fly or burst are the world's too.
        uint32_t Launch(const SpellCtx& from, int carrierToken, int manaKind, uint8_t finds, uint32_t castId) override {
            return inner->Launch(from, carrierToken, manaKind, finds, castId);
        }
        DVec3 EndCarrier(uint32_t carrier) override { return inner->EndCarrier(carrier); }
        bool Where(uint32_t carrier, DVec3& at) override { return inner->Where(carrier, at); }
        bool Steer(uint32_t carrier, uint64_t hint, float rangeM) override { return inner->Steer(carrier, hint, rangeM); }
        int Burst(const SpellCtx& from, float radiusM, int max, std::vector<SpellTarget>& hits, std::vector<DVec3>& at) override {
            return inner->Burst(from, radiusM, max, hits, at);
        }
        bool Hostile(uint64_t caster, uint64_t player) override { return inner->Hostile(caster, player); }
        void Refund(uint64_t caster, int tenths, float costFactor, uint32_t castId, int reason) override {
            SpellCaster c; std::string item, data;
            if (!Resolve(caster, c, item, data) || !c.magic) return;
            SpellHostEvent e;
            e.refund = true; e.tick = tick; e.caster = caster; e.castId = castId; e.reason = reason;
            e.refunded = Cast_RefundStep(*c.magic, tenths, costFactor, H().core->Big(castId));
            pending->push_back(e);
        }
    };
    std::vector<SpellHostEvent> pending;
    Paying paying;
    paying.inner = inner; paying.tick = tick; paying.pending = &pending;

    std::vector<SpellCastEvent> evs;
    h.core->Step(tick, paying, evs);
    for (const SpellCastEvent& ev : evs) {
        SpellCaster c; std::string item, data;
        const bool known = Resolve(ev.caster, c, item, data);
        if (ev.backlash && known && c.survival && c.magic) {
            c.survival->health = Burden_BacklashHealth(c.survival->health, 100.0f);
            c.magic->pool = 0.0f;
        }
        SpellHostEvent he;
        he.refund = false; he.tick = tick; he.caster = ev.caster; he.outcome = ev.outcome; he.step = ev.step;
        he.spent = ev.spent; he.backlash = ev.backlash; he.castId = ev.castId;
        he.steps = ev.steps; he.waitMs = ev.waitMs; he.burdenOnly = ev.burdenOnly;
        PushEvent(he);
        const FocusDeck* d = SpellHost_Deck(ev.caster);
        if (known && d && (ev.outcome == SpellCastOutcome::Cast || ev.outcome == SpellCastOutcome::Fizzled || ev.outcome == SpellCastOutcome::NoMana))
            StampReadyTick(c, item, data, d->readyTick);
        TraceLog(LOG_INFO, "host: cast %llu %s s%d step %d %s spent %d", (unsigned long long)ev.caster, item.empty() ? "-" : item.c_str(),
                 d ? d->slot : -1, ev.step, OutcomeName(ev.outcome), (int)lroundf(ev.spent * 10.0f));
        if (out) out->push_back(ev);
    }
    for (const SpellHostEvent& e : pending) PushEvent(e);
}

float SpellHost_WindupFill(long long startTick, long long fireTick, long long tick) {
    if (fireTick <= startTick) return 1.0f;
    return std::min(1.0f, std::max(0.0f, (float)(tick - startTick) / (float)(fireTick - startTick)));
}

bool SpellHost_Winding(uint64_t caster, long long tick, float& fraction) {
    fraction = 0.0f;
    const FocusDeck* d = SpellHost_Deck(caster);
    if (!d || !d->winding) return false;
    const auto it = H().windStart.find(caster);
    const long long start = it == H().windStart.end() ? d->fireTick : it->second;
    fraction = SpellHost_WindupFill(start, d->fireTick, tick);
    return true;
}

const FocusDeck* SpellHost_Deck(uint64_t caster) {
    const HostState& h = H();
    return h.core ? h.core->Deck(caster) : nullptr;
}
int SpellHost_CastsRun() { return H().core ? H().core->Casts() : 0; }
int SpellHost_CastsRefused() { return H().core ? H().core->Refused() : 0; }
const std::vector<SpellHostEvent>& SpellHost_Events() { return H().events; }

void SpellHost_OnCarrier(uint32_t carrier, CarrierEnd what, const SpellTarget& target, const DVec3& at, long long tick) {
    HostState& h = H();
    if (!h.core) return;
    SpellRun_OnCarrier(h.core->Run(), carrier, what, target, at, tick);
}

void SpellHost_Reset() {
    HostState& h = H();
    SpellCarriers_Reset();   // (#2767) what still flies belongs to casts that are dropped here
    h.core.reset();
    h.events.clear();
    h.seq = 0;
    h.windStart.clear();
    h.picked.clear();
    h.world = nullptr;   // the rig stays
}

void SpellHost_TestRig(SpellHostCasterFn casters, SpellWorldApi* api) {
    HostState& h = H();
    h.rigCasters = std::move(casters);
    h.rigApi = api;
    SpellHost_Reset();
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

#include "mana.h"

namespace {
const char* kHeal = "g1/rt@1_4,se@8_4,he@15_4/0.0-1,1.0-2";
const char* kChill = "g1/rt@1_4,to@8_4,ch@15_4/0.0-1,1.0-2";
const char* kBurn = "g1/rt@1_4,to@8_4,bu@15_4/0.0-1,1.0-2";

void Fresh() {
    ASSERT_TRUE(Mana_Load());
    ASSERT_TRUE(SpellTokens_Load());
    ASSERT_TRUE(Foci_Load());
    ASSERT_TRUE(Tome_Load());
    FocusBooks_Clear();
}
TomeState Spellcraft() { TomeState t; t.pages.insert("spellcraft"); return t; }
}

TEST(SpellHost, FirstEditOfPlainWandMakesABook) {
    Fresh();
    Inventory inv; inv.add("wand", 1);
    const SpellEditResult r = SpellHost_ApplyEdit(inv, "wand", 0, 1, kHeal, Spellcraft(), false, false);
    ASSERT_TRUE(r.ok) << r.error;
    EXPECT_TRUE(r.converted);
    EXPECT_GT(r.book, 0u);
    EXPECT_EQ(inv.count("wand"), 0) << "the plain copy is gone";
    EXPECT_EQ(inv.findInstance("wand", Focus_Record(r.book)) >= 0, true);
    EXPECT_EQ(FocusBooks_Get(r.book, 0), SpellGraph_Text(SpellGraph_Starter())) << "slot 0 keeps the starter";
    EXPECT_EQ(FocusBooks_Get(r.book, 1), kHeal);
}

TEST(SpellHost, EditWritesCanonicalText) {
    Fresh();
    Inventory inv; inv.add("staff", 1);
    // wires out of order: the book keeps them sorted by (from, pin)
    const SpellEditResult r = SpellHost_ApplyEdit(inv, "staff", 0, 0, "g1/rt@1_4,to@8_4,bu@15_4/1.0-2,0.0-1", Spellcraft(), false, false);
    ASSERT_TRUE(r.ok) << r.error;
    EXPECT_EQ(FocusBooks_Get(r.book, 0), kBurn);
}

TEST(SpellHost, ClearLastSlotKeepsItem) {
    Fresh();
    Inventory inv; inv.add("staff", 1);
    SpellEditResult a = SpellHost_ApplyEdit(inv, "staff", 0, 2, kBurn, Spellcraft(), false, false);
    ASSERT_TRUE(a.ok) << a.error;
    const SpellEditResult b = SpellHost_ApplyEdit(inv, "staff", a.book, 2, "", Spellcraft(), false, false);
    ASSERT_TRUE(b.ok) << b.error;
    EXPECT_FALSE(b.converted);
    EXPECT_EQ(b.book, a.book);
    EXPECT_EQ(FocusBooks_Get(a.book, 2), "");
    EXPECT_GE(inv.findInstance("staff", Focus_Record(a.book)), 0) << "an empty book stays an item";
}

TEST(SpellHost, EditRefusedWhenLocked) {
    Fresh();
    Inventory inv; inv.add("staff", 1);
    const SpellEditResult r = SpellHost_ApplyEdit(inv, "staff", 0, 0, kChill, Spellcraft(), false, false);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error.compare(0, 8, "Locked: "), 0) << r.error;
    EXPECT_EQ(inv.count("staff"), 1) << "nothing converted";
    EXPECT_EQ(FocusBooks_Count(), 0) << "no book made";
    EXPECT_TRUE(SpellHost_ApplyEdit(inv, "staff", 0, 0, kChill, Spellcraft(), true, false).ok) << "creative opens every token";
    EXPECT_EQ(SpellHost_ApplyEdit(inv, "staff", 0, 0, "nonsense", Spellcraft(), false, false).error, "BadFormat: This spell can't be read.");
}

TEST(SpellHost, EditRefusedWhileWinding) {
    Fresh();
    Inventory inv; inv.add("wand", 1);
    EXPECT_FALSE(SpellHost_ApplyEdit(inv, "wand", 0, 1, kHeal, Spellcraft(), false, true).ok);
    EXPECT_EQ(inv.count("wand"), 1);
}

TEST(SpellHost, FailedConversionLeavesNoBookAndKeepsTheCopy) {
    Fresh();
    Inventory inv;
    for (InvSlot& s : inv.grid()) { s.id = "stone"; s.centi = 100; }
    InvSlot& hand = inv.grid()[Inventory::kOffHand];    // no other cell is free, and nothing is added to the off hand
    hand.id = "staff";
    const SpellEditResult r = SpellHost_ApplyEdit(inv, "staff", 0, 0, kBurn, Spellcraft(), false, false);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "no room in your pack");
    EXPECT_EQ(FocusBooks_Count(), 0) << "the new book is freed";
    EXPECT_EQ(inv.offHand().id, "staff") << "the plain copy is back";
    EXPECT_EQ(inv.count("staff"), 1);
    FocusBooks_Clear();
}

TEST(SpellHost, FullBookTableRefusesBeforeConverting) {
    Fresh();
    while (FocusBooks_New() != 0) {}
    Inventory inv; inv.add("wand", 1);
    inv.obtained.clear();
    const SpellEditResult r = SpellHost_ApplyEdit(inv, "wand", 0, 1, kHeal, Spellcraft(), false, false);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(inv.count("wand"), 1);
    EXPECT_TRUE(inv.obtained.empty()) << "the wand was never taken out and put back";
    FocusBooks_Clear();
}

// ---- The cast host (F1, #2596): a rigged caster 7 and a fake world; every call passes world = nullptr ----

namespace {
struct FakeApi : SpellWorldApi {
    bool hits = false;
    uint64_t creature = 55;
    int applied = 0, aims = 0;
    Vector3 dir{ 0.0f, 0.0f, 1.0f };
    bool Alive(uint64_t) override { return true; }
    void Aim(uint64_t, DVec3& eye, Vector3& d) override { ++aims; eye = DVec3{}; d = dir; }
    bool Touch(const SpellCtx&, float, SpellTarget& hit, DVec3&) override {
        if (!hits) return false;
        hit = SpellTarget{ SpellTarget::Creature, creature };
        return true;
    }
    bool Test(const SpellCtx&, SpellCond) override { return false; }
    void Apply(const SpellCtx&, const SpellTarget&, const DVec3&, int, int, uint32_t) override { ++applied; }
    void Refund(uint64_t, int, float, uint32_t, int) override { ADD_FAILURE() << "the host pays refunds itself"; }
    // Carriers that fly (#2767): a launch is counted and given an id; nothing lands unless the test reports it (SpellHost_OnCarrier).
    int launches = 0, ended = 0;
    uint32_t lastCarrier = 0;
    int lastPierce = 0, lastBounces = 0;   // (#2899) what the last launch's ctx asked for
    uint32_t Launch(const SpellCtx& c, int, int, uint8_t, uint32_t) override { ++launches; lastPierce = c.pierce; lastBounces = c.bounces; return ++lastCarrier; }
    DVec3 EndCarrier(uint32_t) override { ++ended; return {}; }
    // A burst (#2808): the creatures in `near` are all within it; what it was asked is kept.
    std::vector<uint64_t> near;
    int bursts = 0, burstMax = 0;
    float burstRadius = 0.0f;
    DVec3 burstAt{};
    int Burst(const SpellCtx& from, float radiusM, int max, std::vector<SpellTarget>& out, std::vector<DVec3>& at) override {
        ++bursts; burstRadius = radiusM; burstMax = max; burstAt = from.origin;
        out.clear(); at.clear();
        for (uint64_t id : near) { out.push_back(SpellTarget{ SpellTarget::Creature, id }); at.push_back(from.origin); }
        return (int)out.size();
    }
};

struct HostRig {
    MagicPlayerState magic;
    SurvivalState sv;
    Inventory inv;
    std::string item = "wand", data;
    int heldCell = -1;
    FakeApi api;
    HostRig() {
        Fresh();
        SpellPlans_Clear();
        SpellHost_TestRig([this](uint64_t id, SpellCaster& c, std::string& i, std::string& d) {
            if (id != 7) return false;
            c.magic = &magic; c.survival = &sv; c.inventory = &inv;
            c.heldCell = heldCell;
            if (heldCell >= 0 && heldCell < (int)inv.grid().size() && !inv.grid()[heldCell].empty()) {
                i = inv.grid()[heldCell].id; d = inv.grid()[heldCell].data;
            } else { i = item; d = data; }
            return true;
        }, &api);
    }
    ~HostRig() { SpellHost_TestRig(nullptr, nullptr); }
};

// Team 0's tome as it was, put back at the end of the test.
struct TomeGuard {
    TomeState saved;
    TomeGuard() : saved(Tome_Team(0)) {}
    ~TomeGuard() { Tome_Team(0) = saved; }
};

// Steps the host once a tick, in increasing order.
struct Clock {
    long long next;
    explicit Clock(long long start) : next(start) {}
    void To(long long t, std::vector<SpellCastEvent>* out = nullptr) { for (; next <= t; ++next) SpellHost_StepAt(nullptr, next, out); }
};

SpellCastAnswer Req(long long tick, int slot = 0) { return SpellHost_RequestAt(nullptr, tick, 7, slot, 0); }

// The rig holds a book of `item` with `p0` in slot 0 (and `p1` in slot 1 when given).
void Hold(HostRig& r, const char* item, const std::string& p0, const std::string& p1 = "") {
    const uint32_t b = FocusBooks_New();
    EXPECT_TRUE(FocusBooks_Set(b, 0, p0));
    if (!p1.empty()) EXPECT_TRUE(FocusBooks_Set(b, 1, p1));
    r.item = item;
    r.data = Focus_Record(b);
}

std::shared_ptr<const SpellPlan> PlanOf(const char* item, const std::string& program) {
    return SpellPlans_Get(Foci_Find(item), program, Tome_Team(0), false);
}

const FocusType& Type(const char* id) { return Foci_Types()[Foci_Find(id)]; }

const char* kTwoStep = "g1/rt,to,bu,to,bu/0.0-1,0.1-3,1.0-2,3.0-4";                     // Touch Burn twice: two steps
const char* kOnHit = "g1/rt,to,bu,oh,to,bu/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5";               // Touch Burn; on hit Touch Burn
const char* kBig = "g1/rt,rp:4,tw,to,bu,to,bu/0.0-1,1.0-2,2.0-3,2.1-5,3.0-4,5.0-6";      // 4 x twin Touch Burn: 8 casts, a big step
}

TEST(SpellHost, RefusalOrder) {
    HostRig rig;
    rig.sv.dead = true;
    EXPECT_EQ(Req(100).reason, DeckReason::Dead);
    rig.sv.dead = false;
    rig.item = "stick";
    EXPECT_EQ(Req(100).reason, DeckReason::NoFocus);
    rig.item = "wand";
    EXPECT_EQ(Req(100, 1).reason, DeckReason::EmptySlot) << "a plain wand has only the starter, in slot 0";
    const SpellCastAnswer a = Req(100, 0);
    EXPECT_EQ(a.reason, DeckReason::None);
    EXPECT_GT(a.windupMs, 0);
    EXPECT_EQ(Req(101, 0).reason, DeckReason::Busy);
    EXPECT_EQ(SpellHost_CastsRefused(), 4);

    SpellHost_Reset();
    EXPECT_EQ(SpellHost_CastsRefused(), 0);
    const uint32_t b = FocusBooks_New();
    ASSERT_TRUE(FocusBooks_Set(b, 0, kChill));
    rig.item = "staff"; rig.data = Focus_Record(b);
    EXPECT_EQ(Req(100).reason, DeckReason::Invalid) << "Chill is locked for team 0";
    EXPECT_EQ(SpellHost_CastsRefused(), 1);
}

TEST(SpellHost, MalformedRequestsRejected) {
    HostRig rig;
    EXPECT_EQ(Req(100, -1).reason, DeckReason::EmptySlot);
    EXPECT_EQ(Req(100, 99).reason, DeckReason::EmptySlot);
    EXPECT_EQ(SpellHost_RequestAt(nullptr, 100, 8, 0, 0).reason, DeckReason::Dead) << "no such caster";
    float f = 5.0f;
    EXPECT_FALSE(SpellHost_Winding(7, 100, f));
    EXPECT_EQ(f, 0.0f);
}

TEST(SpellHost, WindupThenCast) {
    HostRig rig;
    const SpellCastAnswer a = Req(100);
    ASSERT_EQ(a.reason, DeckReason::None);
    ASSERT_GT(a.windupMs, 0);
    const long long fire = 100 + Deck_Ticks(a.windupMs);
    const long long mid = 100 + (fire - 100) / 2;
    ASSERT_GT(mid, 100);
    std::vector<SpellCastEvent> out;
    Clock clock(100);
    for (long long t = 100; t < fire; ++t) {
        clock.To(t, &out);
        if (t != mid) continue;
        float f = 0.0f;
        EXPECT_TRUE(SpellHost_Winding(7, t, f));
        EXPECT_GT(f, 0.0f);
        EXPECT_LT(f, 1.0f);
    }
    EXPECT_TRUE(out.empty()) << "nothing before the fire tick";
    EXPECT_TRUE(SpellHost_Events().empty());
    clock.To(fire, &out);
    ASSERT_EQ(out.size(), 1u);
    EXPECT_EQ(out[0].outcome, SpellCastOutcome::Cast);
    EXPECT_GT(out[0].spent, 0.0f);
    ASSERT_EQ(SpellHost_Events().size(), 1u);
    const SpellHostEvent& e = SpellHost_Events()[0];
    EXPECT_EQ(e.seq, 1u);
    EXPECT_FALSE(e.refund);
    EXPECT_EQ(e.outcome, SpellCastOutcome::Cast);
    EXPECT_EQ(e.tick, fire);
    EXPECT_EQ(e.caster, 7u);
    EXPECT_EQ(e.castId, out[0].castId);
    EXPECT_NE(e.castId, 0u);
    EXPECT_FLOAT_EQ(e.spent, out[0].spent);
    EXPECT_NEAR(rig.magic.pool, 100.0f - out[0].spent, 1e-3f);
    EXPECT_EQ(SpellHost_CastsRun(), 1);
    float f = 0.0f;
    EXPECT_FALSE(SpellHost_Winding(7, fire, f)) << "the wind-up is over";
}

TEST(SpellHost, WindupFloorsToTicks) {
    EXPECT_EQ(Deck_Ticks(494), 29);
    EXPECT_FLOAT_EQ(SpellHost_WindupFill(100, 129, 100), 0.0f);
    EXPECT_FLOAT_EQ(SpellHost_WindupFill(100, 129, 129), 1.0f);
    EXPECT_FLOAT_EQ(SpellHost_WindupFill(100, 129, 500), 1.0f);
    EXPECT_FLOAT_EQ(SpellHost_WindupFill(100, 100, 100), 1.0f);
    EXPECT_FLOAT_EQ(SpellHost_WindupFill(100, 120, 110), 0.5f);
    EXPECT_FLOAT_EQ(SpellHost_WindupFill(100, 129, 50), 0.0f);
}

TEST(SpellHost, DeckAdvancesAndRecharges) {
    HostRig rig;
    std::vector<SpellCastEvent> out;
    {   // a wand: one step, the recharge follows the cast
        const SpellCastAnswer a = Req(100);
        ASSERT_EQ(a.reason, DeckReason::None);
        const long long fire = 100 + Deck_Ticks(a.windupMs);
        Clock clock(100);
        clock.To(fire, &out);
        ASSERT_EQ(out.size(), 1u);
        const FocusDeck* d = SpellHost_Deck(7);
        ASSERT_NE(d, nullptr);
        const long long ready = fire + Deck_Ticks(Type("wand").rechargeMs);
        EXPECT_EQ(d->readyTick, ready);
        EXPECT_EQ(d->pos, 0);
        EXPECT_EQ(Req(ready - 1).reason, DeckReason::Busy);
        EXPECT_EQ(Req(ready).reason, DeckReason::None);
    }
    {   // a staff, two steps: the delay between them, the recharge after the last
        SpellHost_Reset();
        rig.magic = MagicPlayerState();
        Hold(rig, "staff", kTwoStep);
        const auto plan = PlanOf("staff", kTwoStep);
        ASSERT_TRUE(plan != nullptr);
        ASSERT_EQ(plan->steps.size(), 2u);
        out.clear();
        const SpellCastAnswer a0 = Req(200);
        ASSERT_EQ(a0.reason, DeckReason::None);
        EXPECT_EQ(a0.windupMs, plan->steps[0].windupMs);
        const long long fire0 = 200 + Deck_Ticks(a0.windupMs);
        Clock clock(200);
        clock.To(fire0, &out);
        ASSERT_EQ(out.size(), 1u);
        EXPECT_EQ(out[0].step, 0);
        const FocusDeck* d = SpellHost_Deck(7);
        ASSERT_NE(d, nullptr);
        EXPECT_EQ(d->pos, 1);
        const long long ready0 = fire0 + Deck_Ticks(Type("staff").delayMs);
        EXPECT_EQ(d->readyTick, ready0);
        EXPECT_EQ(Req(ready0 - 1).reason, DeckReason::Busy);
        const SpellCastAnswer a1 = Req(ready0);
        ASSERT_EQ(a1.reason, DeckReason::None);
        EXPECT_EQ(a1.windupMs, plan->steps[1].windupMs) << "the second step winds up next";
        const long long fire1 = ready0 + Deck_Ticks(a1.windupMs);
        clock.To(fire1, &out);
        ASSERT_EQ(out.size(), 2u);
        EXPECT_EQ(out[1].step, 1);
        EXPECT_EQ(d->pos, 0);
        const long long ready1 = fire1 + Deck_Ticks(Type("staff").rechargeMs);
        EXPECT_EQ(d->readyTick, ready1);
        EXPECT_EQ(Req(ready1 - 1).reason, DeckReason::Busy);
        EXPECT_EQ(Req(ready1).reason, DeckReason::None);
    }
}

TEST(SpellHost, FocusAffixesShortenTheWaits) { // (#3675)
    ASSERT_TRUE(Gear_Load());
    HostRig rig;
    Hold(rig, "staff", kTwoStep);
    rig.data += ";r=1;a=focus_delay:200";
    std::vector<SpellCastEvent> out;
    const SpellCastAnswer a0 = Req(100);
    ASSERT_EQ(a0.reason, DeckReason::None) << "the book is still read off a record with gear keys";
    const long long fire0 = 100 + Deck_Ticks(a0.windupMs);
    Clock clock(100);
    clock.To(fire0, &out);
    ASSERT_EQ(out.size(), 1u);
    const int delay = (int)std::lround(Type("staff").delayMs * 0.8f);
    ASSERT_LT(Deck_Ticks(delay), Deck_Ticks(Type("staff").delayMs));
    EXPECT_EQ(SpellHost_Deck(7)->readyTick, fire0 + Deck_Ticks(delay));
    rig.data = Focus_Record(Focus_BookId(rig.data)) + ";r=1;a=focus_recharge:250";
    const SpellCastAnswer a1 = Req(fire0 + Deck_Ticks(delay));
    ASSERT_EQ(a1.reason, DeckReason::None);
    const long long fire1 = fire0 + Deck_Ticks(delay) + Deck_Ticks(a1.windupMs);
    clock.To(fire1, &out);
    ASSERT_EQ(out.size(), 2u);
    EXPECT_EQ(SpellHost_Deck(7)->readyTick, fire1 + Deck_Ticks((int)std::lround(Type("staff").rechargeMs * 0.75f)));
}

TEST(SpellHostNet, ANamedCopyKeepsItsAffixes) { // (#3675)
    ASSERT_TRUE(Gear_Load());
    HostRig rig;
    const uint32_t b = FocusBooks_New();
    ASSERT_TRUE(FocusBooks_Set(b, 0, kBurn));
    rig.item = "wand";
    rig.inv.grid()[0] = InvSlot{ "wand", 100, 0.0f, Focus_Record(b) + ";r=1;a=focus_recharge:250" };
    const SpellCastAnswer a = SpellHost_RequestBook(nullptr, 100, 7, b, 0, 0);
    ASSERT_EQ(a.reason, DeckReason::None);
    const long long fire = 100 + Deck_Ticks(a.windupMs);
    std::vector<SpellCastEvent> out;
    Clock clock(100);
    clock.To(fire, &out);
    ASSERT_EQ(out.size(), 1u);
    EXPECT_EQ(SpellHost_Deck(7)->readyTick, fire + Deck_Ticks((int)std::lround(Type("wand").rechargeMs * 0.75f)));
}

TEST(SpellHost, SlotSwitchResetsPositionNotReadyTick) {
    HostRig rig;
    Hold(rig, "staff", kTwoStep, kBurn);
    ASSERT_EQ(Req(100, 0).reason, DeckReason::None);
    const FocusDeck* d = SpellHost_Deck(7);
    ASSERT_NE(d, nullptr);
    const long long fire = d->fireTick;
    std::vector<SpellCastEvent> out;
    Clock clock(100);
    clock.To(fire, &out);
    ASSERT_EQ(out.size(), 1u);
    ASSERT_EQ(d->pos, 1);
    const long long ready = fire + Deck_Ticks(Type("staff").delayMs);
    EXPECT_EQ(Req(ready - 1, 1).reason, DeckReason::Busy) << "the ready tick belongs to the player, not the slot";
    EXPECT_EQ(Req(ready, 1).reason, DeckReason::None);
    EXPECT_EQ(d->pos, 0);
    EXPECT_EQ(d->slot, 1);
}

// ---- F2 (#2597): the copy a remote caster names, the drop, and what a CastResult needs of an event ----

TEST(SpellHostNet, RequestBookNeedsThatCopyInTheInventory) {
    HostRig rig;
    const uint32_t b = FocusBooks_New();
    ASSERT_TRUE(FocusBooks_Set(b, 0, kBurn));
    ASSERT_TRUE(FocusBooks_Set(b, 1, kBurn));
    rig.inv.grid()[0] = InvSlot{ "wand", 100, 0.0f };                  // a plain copy
    EXPECT_EQ(SpellHost_RequestBook(nullptr, 100, 7, b, 1, 0).reason, DeckReason::NoFocus) << "no copy with that book";
    EXPECT_EQ(SpellHost_RequestBook(nullptr, 100, 7, 0, 1, 0).reason, DeckReason::EmptySlot) << "the plain copy has only the starter";
    rig.inv.grid()[1] = InvSlot{ "wand", 100, 0.0f, Focus_Record(b) }; // and the inscribed one
    EXPECT_EQ(SpellHost_RequestBook(nullptr, 100, 7, b + 1, 0, 0).reason, DeckReason::NoFocus) << "another book";
    const SpellCastAnswer a = SpellHost_RequestBook(nullptr, 100, 7, b, 1, 0);
    ASSERT_EQ(a.reason, DeckReason::None) << "slot 1 of the named book";
    const FocusDeck* d = SpellHost_Deck(7);
    ASSERT_NE(d, nullptr);
    EXPECT_EQ(d->book, b);
    EXPECT_EQ(d->slot, 1);
    // A second request with another copy during the wind-up is Busy and does not change the copy the wind-up fires from.
    EXPECT_EQ(SpellHost_RequestBook(nullptr, 101, 7, 0, 0, 0).reason, DeckReason::Busy);
    EXPECT_GT(SpellHost_WaitMs(7, 101), 0);
    std::vector<SpellCastEvent> out;
    Clock clock(100);
    clock.To(100 + Deck_Ticks(a.windupMs), &out);
    ASSERT_EQ(out.size(), 1u);
    EXPECT_EQ(out[0].outcome, SpellCastOutcome::Cast);
}

TEST(SpellHostNet, AnyReadyIdenticalCopyCastsAndStampsThatOne) {
    HostRig rig;
    std::string d = ItemData::SetInt("", "t", 1000);
    d = ItemData::SetInt(d, "p", (int)StampEpoch());
    rig.inv.grid()[0] = InvSlot{ "wand", 100, 0.0f, d };
    rig.inv.grid()[1] = InvSlot{ "wand", 100, 0.0f };
    const SpellCastAnswer a = SpellHost_RequestBook(nullptr, 100, 7, 0, 0, 0);
    ASSERT_EQ(a.reason, DeckReason::None);
    std::vector<SpellCastEvent> out;
    Clock clock(100);
    clock.To(100 + Deck_Ticks(a.windupMs), &out);
    ASSERT_EQ(out.size(), 1u);
    EXPECT_TRUE(ItemData::Has(rig.inv.grid()[1].data, "t"));
    EXPECT_EQ(ItemData::GetInt(rig.inv.grid()[1].data, "t", 0), SpellHost_Deck(7)->readyTick);
    EXPECT_EQ(ItemData::GetInt(rig.inv.grid()[0].data, "t", 0), 1000);
}

TEST(SpellHostNet, AnExpiredStampCountsAsReady) {
    HostRig rig;
    auto stamped = [](int t) { return ItemData::SetInt(ItemData::SetInt("", "t", t), "p", (int)StampEpoch()); };
    rig.inv.grid()[0] = InvSlot{ "wand", 100, 0.0f, stamped(1000) };
    rig.inv.grid()[1] = InvSlot{ "wand", 100, 0.0f, stamped(50) };
    EXPECT_EQ(SpellHost_RequestBook(nullptr, 100, 7, 0, 0, 0).reason, DeckReason::None);
}

TEST(SpellHost, InterruptRetryShowsOnTheHeldCopy) {
    HostRig rig;
    rig.inv.grid()[Inventory::kGrid] = InvSlot{ "wand", 100 };
    rig.heldCell = Inventory::kGrid;
    ASSERT_EQ(Req(100).reason, DeckReason::None);
    ++rig.sv.staggers;
    std::vector<SpellCastEvent> out;
    Clock clock(100); clock.To(101, &out);
    ASSERT_EQ(out.size(), 1u);
    ASSERT_EQ(out[0].outcome, SpellCastOutcome::Interrupted);
    EXPECT_EQ(Req(102).reason, DeckReason::Busy);
    EXPECT_GT(SpellHost_WaitMs(7, 102), 0);
}

TEST(SpellHostNet, TheCopyLeavingTheInventoryCancelsAtTheFireTick) {
    HostRig rig;
    const uint32_t b = FocusBooks_New();
    ASSERT_TRUE(FocusBooks_Set(b, 0, kBurn));
    rig.inv.grid()[0] = InvSlot{ "wand", 100, 0.0f, Focus_Record(b) };
    const SpellCastAnswer a = SpellHost_RequestBook(nullptr, 100, 7, b, 0, 0);
    ASSERT_EQ(a.reason, DeckReason::None);
    rig.inv.grid()[0] = InvSlot{};
    std::vector<SpellCastEvent> out;
    Clock clock(100);
    clock.To(100 + Deck_Ticks(a.windupMs), &out);
    ASSERT_EQ(out.size(), 1u);
    EXPECT_EQ(out[0].outcome, SpellCastOutcome::NoFocus);
    EXPECT_FLOAT_EQ(rig.magic.pool, 100.0f);
}

TEST(SpellHostNet, DropStartsAFreshDeck) {
    HostRig rig;
    Hold(rig, "staff", kTwoStep);
    const SpellCastAnswer a = Req(100);
    ASSERT_EQ(a.reason, DeckReason::None);
    std::vector<SpellCastEvent> out;
    Clock clock(100);
    const long long fire = 100 + Deck_Ticks(a.windupMs);
    clock.To(fire, &out);
    ASSERT_EQ(out.size(), 1u);
    ASSERT_NE(SpellHost_Deck(7), nullptr);
    EXPECT_EQ(SpellHost_Deck(7)->pos, 1);
    EXPECT_EQ(Req(fire + 1).reason, DeckReason::Busy);
    SpellHost_Drop(7);
    EXPECT_EQ(SpellHost_Deck(7), nullptr) << "the deck is gone";
    EXPECT_EQ(SpellHost_WaitMs(7, fire + 1), 0);
    EXPECT_EQ(Req(fire + 1).reason, DeckReason::None) << "a late join casts at once";
    EXPECT_EQ(SpellHost_Deck(7)->pos, 0) << "from the first step";
    SpellHost_Drop(7);
    float f = 1.0f;
    EXPECT_FALSE(SpellHost_Winding(7, fire + 2, f)) << "a dropped caster's wind-up is gone";
    clock.To(fire + 200, &out);
    EXPECT_EQ(out.size(), 1u) << "and never fires";
}

TEST(SpellHostNet, EventsCarryStepsWaitAndTheBurdenFlag) {
    HostRig rig;
    Hold(rig, "staff", kTwoStep);
    const SpellCastAnswer a = Req(100);
    ASSERT_EQ(a.reason, DeckReason::None);
    Clock clock(100);
    const long long fire = 100 + Deck_Ticks(a.windupMs);
    clock.To(fire);
    ASSERT_EQ(SpellHost_Events().size(), 1u);
    const SpellHostEvent e = SpellHost_Events()[0];
    EXPECT_EQ(e.outcome, SpellCastOutcome::Cast);
    EXPECT_EQ(e.step, 0);
    EXPECT_EQ(e.steps, 2);
    EXPECT_EQ(e.waitMs, (int)(Deck_Ticks(Type("staff").delayMs) * 1000 / 60)) << "the cast delay, in whole ticks";
    EXPECT_FALSE(e.burdenOnly);
    EXPECT_EQ(SpellHost_WaitMs(7, fire), e.waitMs);

    // A pool too small for the step: NoMana, the retry wait, no burden flag (the step fits a full pool either way).
    rig.magic.pool = 1.0f;
    const long long t2 = fire + Deck_Ticks(Type("staff").delayMs);
    const SpellCastAnswer a2 = Req(t2);
    ASSERT_EQ(a2.reason, DeckReason::None);
    clock.To(t2 + Deck_Ticks(a2.windupMs));
    ASSERT_EQ(SpellHost_Events().size(), 2u);
    const SpellHostEvent n = SpellHost_Events()[1];
    EXPECT_EQ(n.outcome, SpellCastOutcome::NoMana);
    EXPECT_EQ(n.waitMs, kDeckRetryTicks * 1000 / 60);
    EXPECT_FALSE(n.burdenOnly);

    // A full pool the step fits only without the surcharge: poolMax just at the plain price, with burden.
    const std::shared_ptr<const SpellPlan> plan = PlanOf("staff", kTwoStep);
    ASSERT_NE(plan, nullptr);
    rig.magic.burden = 60.0f;
    if (Burden_CostFactor(rig.magic.burden) > 1.0f) {
        rig.magic.poolMax = e.spent; rig.magic.pool = e.spent;   // (what the same step cost without burden)
        const long long t3 = t2 + Deck_Ticks(a2.windupMs) + kDeckRetryTicks;
        const SpellCastAnswer a3 = Req(t3);
        ASSERT_EQ(a3.reason, DeckReason::None);
        clock.To(t3 + Deck_Ticks(a3.windupMs));
        ASSERT_EQ(SpellHost_Events().size(), 3u);
        EXPECT_EQ(SpellHost_Events()[2].outcome, SpellCastOutcome::NoMana);
        EXPECT_TRUE(SpellHost_Events()[2].burdenOnly);
    }
}

TEST(SpellHost, NoManaDoesNotAdvance) {
    HostRig rig;
    Hold(rig, "staff", kTwoStep);
    rig.magic.pool = 1.0f;
    const SpellCastAnswer a = Req(100);
    ASSERT_EQ(a.reason, DeckReason::None);
    const long long fire = 100 + Deck_Ticks(a.windupMs);
    std::vector<SpellCastEvent> out;
    Clock clock(100);
    clock.To(fire, &out);
    ASSERT_EQ(out.size(), 1u);
    EXPECT_EQ(out[0].outcome, SpellCastOutcome::NoMana);
    EXPECT_FLOAT_EQ(rig.magic.pool, 1.0f);
    EXPECT_EQ(SpellHost_CastsRun(), 0);
    const FocusDeck* d = SpellHost_Deck(7);
    ASSERT_NE(d, nullptr);
    EXPECT_EQ(d->pos, 0) << "a cast that could not be paid for does not move on";
    EXPECT_EQ(d->readyTick, fire + kDeckRetryTicks);
    EXPECT_EQ(Req(fire + kDeckRetryTicks - 1).reason, DeckReason::Busy);
    EXPECT_EQ(Req(fire + kDeckRetryTicks).reason, DeckReason::None);
}

TEST(SpellHost, StaggerInterruptsAndSpendsNothing) {
    HostRig rig;
    ASSERT_EQ(Req(100).reason, DeckReason::None);
    ++rig.sv.staggers;
    std::vector<SpellCastEvent> out;
    Clock clock(100);
    clock.To(101, &out);
    ASSERT_EQ(out.size(), 1u);
    EXPECT_EQ(out[0].outcome, SpellCastOutcome::Interrupted);
    ASSERT_EQ(SpellHost_Events().size(), 1u);
    EXPECT_EQ(SpellHost_Events()[0].outcome, SpellCastOutcome::Interrupted);
    EXPECT_FLOAT_EQ(rig.magic.pool, 100.0f);
    EXPECT_EQ(SpellHost_CastsRun(), 0);
}

TEST(SpellHost, ItemGoneAtFireTime) {
    HostRig rig;
    const SpellCastAnswer a = Req(100);
    ASSERT_EQ(a.reason, DeckReason::None);
    const long long fire = 100 + Deck_Ticks(a.windupMs);
    rig.item = "stick";
    std::vector<SpellCastEvent> out;
    Clock clock(100);
    clock.To(fire, &out);
    ASSERT_EQ(out.size(), 1u);
    EXPECT_EQ(out[0].outcome, SpellCastOutcome::NoFocus);
    EXPECT_FLOAT_EQ(rig.magic.pool, 100.0f);
    EXPECT_EQ(SpellHost_CastsRun(), 0);
}

TEST(SpellHost, AimTakenAtFireTick) {
    HostRig rig;
    const SpellCastAnswer a = Req(100);
    ASSERT_EQ(a.reason, DeckReason::None);
    const long long fire = 100 + Deck_Ticks(a.windupMs);
    EXPECT_EQ(rig.api.aims, 0) << "the request does not aim";
    Clock clock(100);
    clock.To(fire - 1);
    EXPECT_EQ(rig.api.aims, 0) << "nor does the wind-up";
    clock.To(fire);
    EXPECT_EQ(rig.api.aims, 1);
}

TEST(SpellHost, MissRefundsThroughTheHost) {
    HostRig rig;
    TomeGuard tome;
    Tome_Team(0).pages.insert("bound_moments");   // On hit
    ++Tome_Team(0).version;
    Hold(rig, "wand", kOnHit);
    ASSERT_TRUE(PlanOf("wand", kOnHit) != nullptr) << "the program compiles for a wand";

    {   // the first touch finds nothing: the payload that never came is given back
        rig.api.hits = false;
        const SpellCastAnswer a = Req(100);
        ASSERT_EQ(a.reason, DeckReason::None);
        const long long fire = 100 + Deck_Ticks(a.windupMs);
        std::vector<SpellCastEvent> out;
        Clock clock(100);
        clock.To(fire + 10, &out);
        ASSERT_EQ(out.size(), 1u);
        ASSERT_EQ(SpellHost_Events().size(), 2u);
        const SpellHostEvent& cast = SpellHost_Events()[0];
        const SpellHostEvent& refund = SpellHost_Events()[1];
        EXPECT_FALSE(cast.refund);
        EXPECT_EQ(cast.outcome, SpellCastOutcome::Cast);
        EXPECT_TRUE(refund.refund);
        EXPECT_EQ(refund.reason, (int)kRefundMiss);
        EXPECT_EQ(refund.caster, 7u);
        EXPECT_EQ(refund.castId, cast.castId);
        EXPECT_GT(refund.refunded, 0.0f);
        EXPECT_EQ(refund.seq, 2u);
        EXPECT_NEAR(rig.magic.pool, 100.0f - cast.spent + refund.refunded, 0.01f);
        EXPECT_EQ(rig.api.applied, 0);
    }
    {   // both touches hit: nothing to give back
        SpellHost_Reset();
        rig.magic = MagicPlayerState();
        rig.api.hits = true;
        rig.api.applied = 0;
        const SpellCastAnswer a = Req(1000);
        ASSERT_EQ(a.reason, DeckReason::None);
        const long long fire = 1000 + Deck_Ticks(a.windupMs);
        std::vector<SpellCastEvent> out;
        Clock clock(1000);
        clock.To(fire + 10, &out);
        ASSERT_EQ(out.size(), 1u);
        ASSERT_EQ(SpellHost_Events().size(), 1u) << "no refund event";
        EXPECT_EQ(rig.api.applied, 2) << "the carrier and its payload each burned";
        EXPECT_NEAR(rig.magic.pool, 100.0f - out[0].spent, 0.01f);
    }
}

// ---- P4 (#2767; spec build/spec-spell-phase2.md 8.1): bolts through the host, and the strain a refund takes back ----

namespace {
const char* kBoltHit = "g1/rt,bo,bu,oh,se,he/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5";          // Bolt Burn; on hit Self Heal
const char* kBigOnHit = "g1/rt,rp:3,to,bu,oh,se,he/0.0-1,1.0-2,2.0-3,2.1-4,4.0-5,5.0-6";   // 3 x (Touch Burn; on hit Self Heal): a big step that fits a staff's pool
void Pages(std::initializer_list<const char*> pages) {
    for (const char* p : pages) Tome_Team(0).pages.insert(p);
    ++Tome_Team(0).version;
}
}

TEST(SpellHost, PierceStrikesAndFliesOn) {   // (#2899)
    HostRig rig;
    TomeGuard tome;
    Pages({ "spellcraft", "bound_moments", "flung_spells", "swift_and_wide" });
    const char* g = "g1/rt,pi,bo,bu,oh,se,he/0.0-1,1.0-2,2.0-3,2.1-4,4.0-5,5.0-6";   // Pierce Bolt Burn; on hit Self Heal
    Hold(rig, "staff", g);
    const auto plan = PlanOf("staff", g);
    ASSERT_TRUE(plan != nullptr) << "Pierce Bolt Burn; on hit Self Heal compiles for a staff";
    ASSERT_EQ(plan->nodes[plan->steps[0].first].pierce, 1);
    const SpellCastAnswer a = Req(100);
    ASSERT_EQ(a.reason, DeckReason::None);
    const long long fire = 100 + Deck_Ticks(a.windupMs);
    Clock clock(100);
    clock.To(fire);
    ASSERT_EQ(rig.api.launches, 1);
    EXPECT_EQ(rig.api.lastPierce, 1) << "the world flies it through one creature";
    SpellHost_OnCarrier(rig.api.lastCarrier, CarrierEnd::Pass, SpellTarget{ SpellTarget::Creature, 55 }, DVec3{}, fire + 20);
    clock.To(fire + 21);
    EXPECT_EQ(rig.api.applied, 1) << "Burn on the first creature; the on-hit payload waits for its end";
    SpellHost_OnCarrier(rig.api.lastCarrier, CarrierEnd::Creature, SpellTarget{ SpellTarget::Creature, 56 }, DVec3{}, fire + 40);
    clock.To(fire + 41);
    EXPECT_EQ(rig.api.applied, 3) << "Burn on the second creature, then the on-hit Self Heal";
    EXPECT_EQ(rig.api.ended, 0);
}

TEST(SpellHost, EachBounceReleasesOncePerBounceAndRefundsTheRest) {   // (#2786, #2899)
    HostRig rig;
    TomeGuard tome;
    Pages({ "spellcraft", "bound_moments", "flung_spells", "swift_and_wide", "lingering_spells" });
    const char* g = "g1/rt,bn,bo,bu,eb,se,he/0.0-1,1.0-2,2.0-3,2.1-4,4.0-5,5.0-6";   // Bounce Bolt Burn; each bounce Self Heal
    Hold(rig, "staff", g);
    const auto plan = PlanOf("staff", g);
    ASSERT_TRUE(plan != nullptr) << "Bounce Bolt Burn; each bounce Self Heal compiles for a staff";
    const PlanNode& bolt = plan->nodes[plan->steps[0].first];
    ASSERT_EQ(bolt.bounces, 2);
    ASSERT_EQ(bolt.triggers.size(), 2u) << "one payload a bounce it may make";
    const int life = bolt.lifeTicks;
    {   // both bounces come
        const SpellCastAnswer a = Req(100);
        ASSERT_EQ(a.reason, DeckReason::None);
        const long long fire = 100 + Deck_Ticks(a.windupMs);
        Clock clock(100);
        clock.To(fire);
        ASSERT_EQ(rig.api.launches, 1);
        EXPECT_EQ(rig.api.lastBounces, 2) << "the world lets it bounce twice";
        SpellHost_OnCarrier(rig.api.lastCarrier, CarrierEnd::Bounce, SpellTarget{}, DVec3{}, fire + 20);
        clock.To(fire + 21);
        EXPECT_EQ(rig.api.applied, 1) << "the first bounce's Self Heal";
        SpellHost_OnCarrier(rig.api.lastCarrier, CarrierEnd::Bounce, SpellTarget{}, DVec3{}, fire + 40);
        clock.To(fire + 41);
        EXPECT_EQ(rig.api.applied, 2) << "the second bounce's Self Heal";
        clock.To(fire + life + 5);
        for (const SpellHostEvent& e : SpellHost_Events()) EXPECT_FALSE(e.refund) << "every payload came";
    }
    {   // one bounce, then the bolt's life ends: the second payload goes back
        SpellHost_Reset();
        rig.magic = MagicPlayerState();
        rig.api.launches = rig.api.ended = rig.api.applied = 0;
        const SpellCastAnswer a = Req(2000);
        ASSERT_EQ(a.reason, DeckReason::None);
        const long long fire = 2000 + Deck_Ticks(a.windupMs);
        Clock clock(2000);
        clock.To(fire);
        SpellHost_OnCarrier(rig.api.lastCarrier, CarrierEnd::Bounce, SpellTarget{}, DVec3{}, fire + 20);
        clock.To(fire + life + 5);
        EXPECT_EQ(rig.api.applied, 1) << "only the first bounce's Self Heal";
        bool refunded = false;
        for (const SpellHostEvent& e : SpellHost_Events()) refunded = refunded || e.refund;
        EXPECT_TRUE(refunded) << "the bounce that never came is given back";
    }
}

TEST(SpellHost, BoltFliesThroughTheHost) {
    HostRig rig;
    TomeGuard tome;
    Pages({ "spellcraft", "bound_moments", "flung_spells" });
    Hold(rig, "staff", kBoltHit);
    const auto plan = PlanOf("staff", kBoltHit);
    ASSERT_TRUE(plan != nullptr) << "Bolt Burn; on hit Self Heal compiles for a staff";
    const int life = plan->nodes[plan->steps[0].first].lifeTicks;
    ASSERT_EQ(life, 180) << "90 m at 30 m/s";

    {   // the world reports a creature hit 20 ticks after the launch
        const SpellCastAnswer a = Req(100);
        ASSERT_EQ(a.reason, DeckReason::None);
        const long long fire = 100 + Deck_Ticks(a.windupMs);
        Clock clock(100);
        clock.To(fire);
        ASSERT_EQ(rig.api.launches, 1) << "the host hands the launch to the world";
        EXPECT_EQ(rig.api.applied, 0) << "nothing applies at launch";
        SpellHost_OnCarrier(rig.api.lastCarrier, CarrierEnd::Creature, SpellTarget{ SpellTarget::Creature, 55 }, DVec3{}, fire + 20);
        clock.To(fire + 19);
        EXPECT_EQ(rig.api.applied, 0) << "not before its tick";
        clock.To(fire + 21);
        EXPECT_EQ(rig.api.applied, 2) << "Burn on the creature, then the on-hit Self Heal";
        clock.To(fire + life + 5);
        EXPECT_EQ(rig.api.ended, 0) << "a bolt that arrived is not ended again at its life";
        for (const SpellHostEvent& e : SpellHost_Events()) EXPECT_FALSE(e.refund) << "nothing to give back";
    }
    {   // nothing is met: the host ends the bolt at its life and gives the payload back
        SpellHost_Reset();
        rig.magic = MagicPlayerState();
        rig.api.launches = rig.api.ended = rig.api.applied = 0;
        const SpellCastAnswer a = Req(2000);
        ASSERT_EQ(a.reason, DeckReason::None);
        const long long fire = 2000 + Deck_Ticks(a.windupMs);
        Clock clock(2000);
        clock.To(fire + life - 1);
        ASSERT_EQ(rig.api.launches, 1);
        EXPECT_EQ(rig.api.ended, 0);
        clock.To(fire + life + 1);
        EXPECT_EQ(rig.api.ended, 1) << "ended at the end of its life";
        EXPECT_EQ(rig.api.applied, 0) << "Burn reaches no point";
        ASSERT_EQ(SpellHost_Events().size(), 2u);
        const SpellHostEvent& refund = SpellHost_Events()[1];
        EXPECT_TRUE(refund.refund);
        EXPECT_EQ(refund.reason, (int)kRefundMiss);
        EXPECT_NEAR(refund.refunded, 14.8f, 0.01f) << "the Self Heal that hung on the hit";
        EXPECT_EQ(refund.tick, fire + life);
    }
    SpellHost_OnCarrier(9999, CarrierEnd::Solid, SpellTarget{}, DVec3{}, 5000);   // an unknown carrier: ignored
}

// ---- P5 (#2808; spec build/spec-spell-phase2.md 3, 4.2, 8.2): bursts through the host ----

namespace {
const char* kBurstBurn = "g1/rt,br,bu/0.0-1,1.0-2";                                     // Burst Burn: a nova round the caster
const char* kBoltBurst = "g1/rt,bo,bu,oh,br,ch/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5";          // Bolt Burn; on hit Burst Chill
}

TEST(SpellHost, BurstReachesEveryCreatureTheWorldNames) {
    HostRig rig;
    TomeGuard tome;
    Pages({ "spellcraft", "flung_spells" });
    Hold(rig, "staff", kBurstBurn);
    std::vector<SpellIssue> issues;
    const auto plan = SpellPlans_Get(Foci_Find("staff"), kBurstBurn, Tome_Team(0), false, &issues);
    ASSERT_TRUE(plan != nullptr) << "Burst Burn compiles once the Flung Spells page is known: " << (issues.empty() ? "no issue named" : issues[0].text);
    EXPECT_EQ(plan->steps[0].costTenths, 165) << "(50 + 60) x 1.5";

    rig.api.near = { 11, 12, 13 };
    SpellCastAnswer a = Req(100);
    ASSERT_EQ(a.reason, DeckReason::None);
    long long fire = 100 + Deck_Ticks(a.windupMs);
    Clock clock(100);
    clock.To(fire - 1);
    EXPECT_EQ(rig.api.bursts, 0) << "not before the wind-up ends";
    clock.To(fire);
    ASSERT_EQ(rig.api.bursts, 1) << "the host hands the burst to the world";
    EXPECT_FLOAT_EQ(rig.api.burstRadius, 4.0f) << "the token's reach is the radius";
    EXPECT_EQ(rig.api.burstMax, 8) << "the token's area is the most it reaches";
    EXPECT_EQ(rig.api.applied, 3) << "Burn on each creature in it";
    EXPECT_EQ(rig.api.launches, 0) << "a burst does not fly";

    // Nothing in it: Burn reaches no point, and nothing hung on the burst to give back.
    rig.api.near.clear();
    rig.api.applied = 0;
    rig.magic = MagicPlayerState();
    a = Req(2000);
    ASSERT_EQ(a.reason, DeckReason::None);
    fire = 2000 + Deck_Ticks(a.windupMs);
    clock.To(fire + 60);
    EXPECT_EQ(rig.api.bursts, 2);
    EXPECT_EQ(rig.api.applied, 0);
    for (const SpellHostEvent& e : SpellHost_Events()) EXPECT_FALSE(e.refund) << "an empty burst is not a miss";
}

TEST(SpellHost, BoltBurstsWhereItHits) {
    HostRig rig;
    TomeGuard tome;
    Pages({ "spellcraft", "bound_moments", "flung_spells", "cold_and_light" });
    Hold(rig, "scepter", kBoltBurst);
    std::vector<SpellIssue> issues;
    const auto plan = SpellPlans_Get(Foci_Find("scepter"), kBoltBurst, Tome_Team(0), false, &issues);
    ASSERT_TRUE(plan != nullptr) << "Bolt Burn; on hit Burst Chill compiles for a scepter: " << (issues.empty() ? "no issue named" : issues[0].text);
    EXPECT_EQ(plan->steps[0].costTenths, 331) << "150 + (50 + 60) x 1.1 x 1.5 = 181 (spec 8.2)";
    const int life = plan->nodes[plan->steps[0].first].lifeTicks;
    rig.magic.poolMax = 100.0f; rig.magic.pool = 100.0f;

    {   // the bolt meets creature 55: Burn on it, then the burst from that point chills what the world names
        rig.api.near = { 55, 56, 57 };
        const SpellCastAnswer a = Req(100);
        ASSERT_EQ(a.reason, DeckReason::None);
        const long long fire = 100 + Deck_Ticks(a.windupMs);
        Clock clock(100);
        clock.To(fire);
        ASSERT_EQ(rig.api.launches, 1);
        EXPECT_EQ(rig.api.bursts, 0) << "the burst waits for the hit";
        SpellHost_OnCarrier(rig.api.lastCarrier, CarrierEnd::Creature, SpellTarget{ SpellTarget::Creature, 55 }, DVec3{ 1.0, 2.0, 3.0 }, fire + 20);
        clock.To(fire + 21);
        ASSERT_EQ(rig.api.bursts, 1);
        EXPECT_DOUBLE_EQ(rig.api.burstAt.x, 1.0) << "the burst's centre is where the bolt hit";
        EXPECT_DOUBLE_EQ(rig.api.burstAt.y, 2.0);
        EXPECT_DOUBLE_EQ(rig.api.burstAt.z, 3.0);
        EXPECT_EQ(rig.api.applied, 4) << "Burn on the one hit, Chill on the three in the burst";
        clock.To(fire + life + 5);
        for (const SpellHostEvent& e : SpellHost_Events()) EXPECT_FALSE(e.refund) << "nothing to give back";
    }
    {   // the bolt meets the ground: no burst, and what hung on the hit comes back
        SpellHost_Reset();
        rig.magic = MagicPlayerState();
        rig.magic.poolMax = 100.0f; rig.magic.pool = 100.0f;
        rig.api.launches = rig.api.bursts = rig.api.applied = 0;
        const SpellCastAnswer a = Req(3000);
        ASSERT_EQ(a.reason, DeckReason::None);
        const long long fire = 3000 + Deck_Ticks(a.windupMs);
        Clock clock(3000);
        clock.To(fire);
        ASSERT_EQ(rig.api.launches, 1);
        SpellHost_OnCarrier(rig.api.lastCarrier, CarrierEnd::Solid, SpellTarget{}, DVec3{}, fire + 10);
        clock.To(fire + 12);
        EXPECT_EQ(rig.api.bursts, 0) << "on hit never released";
        EXPECT_EQ(rig.api.applied, 0);
        ASSERT_EQ(SpellHost_Events().size(), 2u);
        const SpellHostEvent& refund = SpellHost_Events()[1];
        EXPECT_TRUE(refund.refund);
        EXPECT_EQ(refund.reason, (int)kRefundMiss);
        EXPECT_NEAR(refund.refunded, 18.1f, 0.01f) << "the Burst Chill that hung on the hit";
    }
}

TEST(SpellHost, RefundLowersStrainOnABigStep) {
    HostRig rig;
    TomeGuard tome;
    Pages({ "spellcraft", "bound_moments", "weaving" });
    Hold(rig, "staff", kBigOnHit);
    std::vector<SpellIssue> issues;
    const auto plan = SpellPlans_Get(Foci_Find("staff"), kBigOnHit, Tome_Team(0), false, &issues);
    ASSERT_TRUE(plan != nullptr) << (issues.empty() ? "no issue named" : issues[0].text);
    ASSERT_TRUE(plan->steps[0].big);
    rig.magic.poolMax = 1000.0f; rig.magic.pool = 1000.0f;
    rig.api.hits = false;   // every touch misses: each on-hit payload comes back
    const SpellCastAnswer a = Req(100);
    ASSERT_EQ(a.reason, DeckReason::None);
    std::vector<SpellCastEvent> out;
    Clock clock(100);
    const long long fire = 100 + Deck_Ticks(a.windupMs);
    clock.To(fire, &out);
    ASSERT_EQ(out.size(), 1u);
    ASSERT_EQ(out[0].outcome, SpellCastOutcome::Cast);
    const float spent = out[0].spent;
    EXPECT_NEAR(rig.magic.strain, spent * kCastStrainPerUnit, 0.01f) << "a big step strains 0.5 a unit spent";
    clock.To(fire + 60, &out);
    float refunded = 0.0f;
    int misses = 0;
    for (const SpellHostEvent& e : SpellHost_Events()) if (e.refund) { refunded += e.refunded; misses += e.reason == (int)kRefundMiss; }
    ASSERT_GT(misses, 0);
    ASSERT_GT(refunded, 0.0f);
    EXPECT_NEAR(rig.magic.pool, 1000.0f - spent + refunded, 0.01f);
    EXPECT_NEAR(rig.magic.strain, (spent - refunded) * kCastStrainPerUnit, 0.01f) << "the refund takes its strain back: 0.5 a unit";
}

TEST(SpellHost, BacklashHurtsAndEmptiesThePool) {
    HostRig rig;
    TomeGuard tome;
    Tome_Team(0).pages.insert("weaving");   // Twin, Repeat
    ++Tome_Team(0).version;
    Hold(rig, "staff", kBig);
    const auto plan = PlanOf("staff", kBig);
    ASSERT_TRUE(plan != nullptr);
    ASSERT_EQ(plan->steps.size(), 1u);
    ASSERT_TRUE(plan->steps[0].big);
    rig.magic.strain = 60.0f;   // the step adds 0.5 a pool unit spent
    const SpellCastAnswer a = Req(100);
    ASSERT_EQ(a.reason, DeckReason::None);
    const long long fire = 100 + Deck_Ticks(a.windupMs);
    std::vector<SpellCastEvent> out;
    Clock clock(100);
    clock.To(fire, &out);
    ASSERT_EQ(out.size(), 1u);
    EXPECT_TRUE(out[0].backlash);
    ASSERT_FALSE(SpellHost_Events().empty());
    EXPECT_TRUE(SpellHost_Events()[0].backlash);
    EXPECT_LT(rig.sv.health, 100.0f);
    EXPECT_GE(rig.sv.health, 25.0f) << "a backlash never kills";
    EXPECT_FLOAT_EQ(rig.magic.pool, 0.0f);
}

TEST(SpellHost, PlanCacheKeyedByFocusAndTomeVersion) {
    HostRig rig;
    TomeGuard tome;
    Clock clock(100);
    std::vector<SpellCastEvent> out;
    const SpellCastAnswer a = Req(100);
    ASSERT_EQ(a.reason, DeckReason::None);
    EXPECT_EQ(SpellPlans_Size(), 1);
    clock.To(100 + Deck_Ticks(a.windupMs), &out);
    const FocusDeck* d = SpellHost_Deck(7);
    ASSERT_NE(d, nullptr);
    const long long ready = d->readyTick;
    const SpellCastAnswer b = Req(ready);
    ASSERT_EQ(b.reason, DeckReason::None);
    EXPECT_EQ(SpellPlans_Size(), 1) << "the same program compiles once";
    clock.To(ready + Deck_Ticks(b.windupMs), &out);
    ASSERT_EQ(out.size(), 2u);
    const long long ready2 = d->readyTick;
    ++Tome_Team(0).version;   // a page was written: restored by the guard
    EXPECT_EQ(Req(ready2).reason, DeckReason::None);
    EXPECT_EQ(SpellPlans_Size(), 2) << "a new tome version compiles afresh";
}

TEST(SpellHost, OverrideProgramForms) {
    Fresh();
    EXPECT_EQ(OverrideProgram("", 0), "");
    EXPECT_EQ(OverrideProgram(kBurn, 0), kBurn);
    EXPECT_EQ(OverrideProgram(kBurn, 1), "");
    const std::string both = std::string("s0=") + kBurn + ";s1=" + kHeal;
    EXPECT_EQ(OverrideProgram(both, 0), kBurn);
    EXPECT_EQ(OverrideProgram(both, 1), kHeal);
    EXPECT_EQ(OverrideProgram(both, 2), "");
    EXPECT_EQ(OverrideProgram(std::string("s1=") + kHeal, 0), "");
    EXPECT_EQ(OverrideProgram(std::string("s1=") + kHeal, 1), kHeal);
}

TEST(SpellHost, OverrideProgramTakesGraphTextOnly) {
    Fresh();
    EXPECT_EQ(OverrideProgram("touch:burn", 0), "") << "the v1 text went with SpellGraph_FromLegacy (#2887)";
    EXPECT_EQ(OverrideProgram("s0=touch:burn", 0), "");
    EXPECT_EQ(OverrideProgram(std::string("s0=touch:burn;s1=") + kHeal, 1), kHeal) << "a bad entry does not hide the next one";
    EXPECT_EQ(OverrideProgram("nonsense:zzz", 0), "");
}

TEST(SpellHost, HeldCopyKeepsItsWait) {
    HostRig rig;
    Hold(rig, "wand", kBurn);
    rig.inv.grid()[0] = InvSlot{ "wand", 100, 0.0f, rig.data };
    const auto a = Req(100);
    ASSERT_EQ(a.reason, DeckReason::None);
    const long long fire = 100 + Deck_Ticks(a.windupMs);
    std::vector<SpellCastEvent> out;
    Clock clock(100); clock.To(fire, &out);
    ASSERT_EQ(out.size(), 1u);
    const long long ready = SpellHost_Deck(7)->readyTick;
    EXPECT_EQ(ItemData::GetInt(rig.inv.grid()[0].data, "t", 0), ready);
    Hold(rig, "wand", kBurn);
    rig.inv.grid()[1] = InvSlot{ "wand", 100, 0.0f, rig.data };
    rig.heldCell = 1;
    EXPECT_EQ(Req(fire + 1).reason, DeckReason::None);
    SpellHost_Drop(7);
    rig.heldCell = 0;
    EXPECT_EQ(Req(fire + 1).reason, DeckReason::Busy);
    EXPECT_GT(SpellHost_WaitMs(7, fire + 1), 0);
}

TEST(SpellHost, EqualWandsDoNotShareAWait) {
    HostRig rig;
    rig.inv.grid()[Inventory::kGrid] = InvSlot{ "wand", 100 };
    rig.inv.grid()[Inventory::kGrid + 1] = InvSlot{ "wand", 100 };
    rig.heldCell = Inventory::kGrid;
    const auto a = Req(100);
    ASSERT_EQ(a.reason, DeckReason::None);
    const long long fire = 100 + Deck_Ticks(a.windupMs);
    std::vector<SpellCastEvent> out;
    Clock clock(100); clock.To(fire, &out);
    ASSERT_EQ(out.size(), 1u);
    const long long ready = SpellHost_Deck(7)->readyTick;
    EXPECT_EQ(ItemData::GetInt(rig.inv.grid()[Inventory::kGrid].data, "t", 0), ready);
    rig.inv.swapSlots(Inventory::kGrid, Inventory::kGrid + 1);
    rig.heldCell = Inventory::kGrid;
    EXPECT_EQ(Req(fire + 1).reason, DeckReason::None);
    SpellHost_Drop(7);
    rig.inv.swapSlots(Inventory::kGrid, Inventory::kGrid + 1);
    rig.heldCell = Inventory::kGrid;
    EXPECT_EQ(Req(fire + 1).reason, DeckReason::Busy);
    EXPECT_GT(SpellHost_WaitMs(7, fire + 1), 0);
}

TEST(SpellHost, StaleStoredWaitShowsZero) {
    HostRig rig;
    rig.inv.grid()[Inventory::kGrid] = InvSlot{ "wand", 100 };
    rig.heldCell = Inventory::kGrid;
    const auto a = Req(100);
    ASSERT_EQ(a.reason, DeckReason::None);
    const long long fire = 100 + Deck_Ticks(a.windupMs);
    std::vector<SpellCastEvent> out;
    Clock clock(100); clock.To(fire, &out);
    ASSERT_EQ(out.size(), 1u);
    rig.inv.grid()[Inventory::kGrid].data = ItemData::SetInt(rig.inv.grid()[Inventory::kGrid].data, "t", (int)(fire + 1 + kDeckMaxWaitTicks + 1));
    EXPECT_EQ(SpellHost_WaitMs(7, fire + 1), 0);
    EXPECT_EQ(Req(fire + 1).reason, DeckReason::None);
}

TEST(SpellHost, PlainWandStampIsJournaled) {
    HostRig rig;
    rig.inv.journal = true;
    rig.inv.grid()[Inventory::kGrid] = InvSlot{ "wand", 100 };
    rig.heldCell = Inventory::kGrid;
    const auto a = Req(100);
    ASSERT_EQ(a.reason, DeckReason::None);
    const long long fire = 100 + Deck_Ticks(a.windupMs);
    std::vector<SpellCastEvent> out;
    Clock clock(100); clock.To(fire, &out);
    ASSERT_EQ(out.size(), 1u);
    const long long ready = SpellHost_Deck(7)->readyTick;
    const std::string& stamped = rig.inv.grid()[Inventory::kGrid].data;
    EXPECT_EQ(ItemData::GetInt(stamped, "t", 0), ready);
    ASSERT_EQ(rig.inv.instanceLog.size(), 1u);
    EXPECT_EQ(rig.inv.instanceLog[0].sign, 0);
    EXPECT_EQ(rig.inv.instanceLog[0].id, "wand");
    EXPECT_EQ(rig.inv.instanceLog[0].data, "");
    EXPECT_EQ(rig.inv.instanceLog[0].newData, stamped);
}

TEST(SpellHost, PlainWandCastsAgainAfterItsWait) {
    HostRig rig;
    rig.inv.grid()[Inventory::kGrid] = InvSlot{ "wand", 100 };
    rig.inv.grid()[Inventory::kGrid + 1] = InvSlot{ "wand", 100 };
    rig.heldCell = Inventory::kGrid;
    const auto a = Req(100);
    ASSERT_EQ(a.reason, DeckReason::None);
    const long long fire = 100 + Deck_Ticks(a.windupMs);
    std::vector<SpellCastEvent> out;
    Clock clock(100); clock.To(fire, &out);
    ASSERT_EQ(out.size(), 1u);
    rig.inv.swapSlots(Inventory::kGrid, Inventory::kGrid + 1);
    rig.heldCell = Inventory::kGrid;
    EXPECT_EQ(Req(fire + 1).reason, DeckReason::None);
    SpellHost_Drop(7);
    rig.inv.swapSlots(Inventory::kGrid, Inventory::kGrid + 1);
    rig.heldCell = Inventory::kGrid;
    EXPECT_EQ(Req(fire + 1).reason, DeckReason::Busy);
    EXPECT_GT(SpellHost_WaitMs(7, fire + 1), 0);
    {
        HostRig fresh;
        fresh.inv.grid()[0] = InvSlot{ "wand", 100 };
        fresh.heldCell = 0;
        const auto b = SpellHost_RequestBook(nullptr, 100, 7, 0, 0, 0);
        ASSERT_EQ(b.reason, DeckReason::None);
        const long long f2 = 100 + Deck_Ticks(b.windupMs);
        Clock clock2(100); clock2.To(f2, &out);
        EXPECT_EQ(SpellHost_RequestBook(nullptr, f2 + 1, 7, 0, 0, 0).reason, DeckReason::Busy);
    }
}

TEST(SpellHost, StampedPlainWandCanBeInscribed) {
    Fresh();
    Inventory inv;
    std::string d = ItemData::SetInt("", "t", 999);
    d = ItemData::SetInt(d, "p", 1);
    inv.grid()[Inventory::kGrid] = InvSlot{ "wand", 100, 0.0f, d };
    const SpellEditResult r = SpellHost_ApplyEdit(inv, "wand", 0, 1, kHeal, Spellcraft(), false, false);
    ASSERT_TRUE(r.ok) << r.error;
    EXPECT_TRUE(r.converted);
    int cell = -1;
    for (int i = 0; i < (int)inv.grid().size(); ++i)
        if (!inv.grid()[i].empty() && inv.grid()[i].id == "wand" && Focus_BookId(inv.grid()[i].data) == r.book) { cell = i; break; }
    ASSERT_GE(cell, 0);
    EXPECT_EQ(ItemData::GetInt(inv.grid()[cell].data, "t", 0), 999);
}

TEST(SpellHost, ForeignProcessStampIsReady) {
    HostRig rig;
    rig.inv.grid()[Inventory::kGrid] = InvSlot{ "wand", 100 };
    rig.heldCell = Inventory::kGrid;
    const auto a = Req(100);
    ASSERT_EQ(a.reason, DeckReason::None);
    const long long fire = 100 + Deck_Ticks(a.windupMs);
    std::vector<SpellCastEvent> out;
    Clock clock(100); clock.To(fire, &out);
    ASSERT_EQ(out.size(), 1u);
    rig.inv.grid()[Inventory::kGrid].data = ItemData::SetInt(rig.inv.grid()[Inventory::kGrid].data, "p", 12345);
    EXPECT_EQ(SpellHost_WaitMs(7, fire + 1), 0);
    EXPECT_EQ(Req(fire + 1).reason, DeckReason::None);
}

TEST(SpellHost, SecondPlainWandHasNoWait) {
    HostRig rig;
    rig.inv.grid()[Inventory::kGrid] = InvSlot{ "wand", 100 };
    rig.inv.grid()[Inventory::kGrid + 1] = InvSlot{ "wand", 100 };
    rig.heldCell = Inventory::kGrid;
    const auto a = Req(100);
    ASSERT_EQ(a.reason, DeckReason::None);
    const long long fire = 100 + Deck_Ticks(a.windupMs);
    std::vector<SpellCastEvent> out;
    Clock clock(100); clock.To(fire, &out);
    ASSERT_EQ(out.size(), 1u);
    rig.heldCell = Inventory::kGrid + 1;   // the second, unstamped wand: no swap, just holding it
    EXPECT_EQ(SpellHost_WaitMs(7, fire + 1), 0);
    EXPECT_EQ(Req(fire + 1).reason, DeckReason::None);
}

TEST(SpellHost, FreshWandShowsZeroWait) {
    HostRig rig;
    rig.inv.grid()[Inventory::kGrid] = InvSlot{ "wand", 100 };
    rig.inv.grid()[Inventory::kGrid + 1] = InvSlot{ "wand", 100 };
    rig.heldCell = Inventory::kGrid;
    const auto a = Req(100);
    ASSERT_EQ(a.reason, DeckReason::None);
    const long long fire = 100 + Deck_Ticks(a.windupMs);
    std::vector<SpellCastEvent> out;
    Clock clock(100); clock.To(fire, &out);
    ASSERT_EQ(out.size(), 1u);
    rig.inv.swapSlots(Inventory::kGrid, Inventory::kGrid + 1);
    rig.heldCell = Inventory::kGrid;
    EXPECT_EQ(SpellHost_WaitMs(7, fire + 1), 0);
}

TEST(SpellHost, EditOfForeignBookRefused) {
    Fresh();
    Inventory inv; inv.add("staff", 1);
    const uint32_t foreign = FocusBooks_New();
    EXPECT_FALSE(SpellHost_ApplyEdit(inv, "staff", foreign, 0, kBurn, Spellcraft(), false, false).ok);
    EXPECT_EQ(FocusBooks_Get(foreign, 0), "");
    EXPECT_FALSE(SpellHost_ApplyEdit(inv, "stick", 0, 0, kBurn, Spellcraft(), false, false).ok) << "not a focus";
    EXPECT_FALSE(SpellHost_ApplyEdit(inv, "staff", 0, 4, kBurn, Spellcraft(), false, false).ok) << "a staff has 4 slots";
}
#endif
