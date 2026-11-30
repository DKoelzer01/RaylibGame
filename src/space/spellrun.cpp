#include "spellrun.h"

#include "spelltokens.h"

#include <algorithm>
#include <cstdarg>
#include <cstdio>
#include <map>
#include <set>
#include <tuple>

namespace {
const SpellToken& Tok(int t) { return SpellTokens_All()[t]; }

struct Event {
    long long tick = 0;
    uint32_t cast = 0;
    uint64_t seq = 0;                 // handed out in queueing order: with (tick, cast) it is the whole ordering rule
    enum Kind : uint8_t { Fire, Release } kind = Fire;
    int node = 0, trig = 0;           // Fire: the plan node; Release: the node and the index of its trigger
    SpellCtx ctx;                     // the scope's: origin and target are what a payload starts from
    bool operator<(const Event& o) const { return std::tie(tick, cast, seq) < std::tie(o.tick, o.cast, o.seq); }
};

struct Inst {
    uint32_t id = 0;
    uint64_t caster = 0;
    std::shared_ptr<const SpellPlan> plan;
    int step = 0;
    float costFactor = 1.0f;
    long long born = 0;
    int pending = 0;                  // queued events
    bool kill = false;                // end it at the next Step (death, the ninth instance, too old)
    std::vector<char> paid, fired;    // per plan node: its price was taken at a scope that started; it has fired
    std::vector<std::vector<char>> released;   // per plan node, per trigger
    std::map<int, std::vector<int8_t>> scopeDecided;   // the ifs of each payload scope, decided at its first release
};

bool Matches(const std::vector<int8_t>& decided, const std::vector<PlanCond>& conds) {
    for (const PlanCond& c : conds)
        if (c.ifId < 0 || c.ifId >= (int)decided.size() || decided[c.ifId] != (c.want ? 1 : 0)) return false;
    return true;
}

// What the nodes `kids` (one trigger's payload) cost with the scope's ifs decided as given, an undecided if at its dearer side:
// the rule of SpellPlan_Price, limited to one trigger so a refund can be exact per trigger.
struct KidsPrice {
    const SpellPlan& p; int step, scope; const std::vector<int>& kids; const std::vector<int8_t>& d;
    int Sub(int c) const { return p.nodes[c].costTenths + SpellPlan_Price(p, step, c, {}); }
    int Side(int j, bool want) const {
        int sum = 0;
        for (int c : kids) { const auto& cs = p.nodes[c].conds; if (!cs.empty() && cs.back().ifId == j && cs.back().want == want) sum += Sub(c); }
        for (int k = 0; k < (int)p.ifs.size(); ++k)
            if (p.ifs[k].step == step && p.ifs[k].scope == scope && p.ifs[k].parentIf == j && p.ifs[k].parentWant == (want ? 1 : 0)) sum += Choice(k);
        return sum;
    }
    int Choice(int j) const {
        if (j < (int)d.size() && d[j] >= 0) return Side(j, d[j] != 0);
        return std::max(Side(j, true), Side(j, false));
    }
    int Total() const {
        int sum = 0;
        for (int c : kids) if (p.nodes[c].conds.empty()) sum += Sub(c);
        for (int j = 0; j < (int)p.ifs.size(); ++j) if (p.ifs[j].step == step && p.ifs[j].scope == scope && p.ifs[j].parentIf < 0) sum += Choice(j);
        return sum;
    }
};

uint64_t Mix(uint64_t z) {   // the SplitMix64 finaliser
    z += 0x9E3779B97F4A7C15ull;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
    return z ^ (z >> 31);
}
}

struct SpellRun {
    uint64_t seed = 0;
    uint32_t nextId = 1;
    uint64_t seq = 0;
    int tokOnHit = -1;
    std::map<uint32_t, Inst> inst;    // ordered: the oldest of a caster is its lowest id
    std::set<Event> queue;
    bool trace = false;
    std::string log;

#if defined(__GNUC__)
    __attribute__((format(printf, 2, 3)))
#endif
    void Log(const char* f, ...) {
        if (!trace) return;
        char buf[200];
        va_list ap; va_start(ap, f);
        vsnprintf(buf, sizeof(buf), f, ap);
        va_end(ap);
        log += buf; log += '\n';
    }
    void Push(Inst& in, Event e) {
        e.cast = in.id; e.seq = seq++;
        queue.insert(e);
        ++in.pending;
    }
};

SpellRun* SpellRun_Create(uint64_t seed) {
    SpellRun* r = new SpellRun();
    r->seed = seed;
    r->tokOnHit = SpellTokens_Find("on_hit");
    return r;
}
void SpellRun_Destroy(SpellRun* r) { delete r; }

std::vector<int8_t> SpellRun_Decide(const SpellPlan& plan, int step, int scope, const SpellCtx& ctx, SpellWorldApi& api) {
    std::vector<int8_t> d(plan.ifs.size(), -1);
    for (int j = 0; j < (int)plan.ifs.size(); ++j)
        if (plan.ifs[j].step == step && plan.ifs[j].scope == scope) d[j] = api.Test(ctx, plan.ifs[j].cond) ? 1 : 0;
    return d;
}

uint32_t SpellRun_Start(SpellRun& r, std::shared_ptr<const SpellPlan> plan, int step, const SpellCtx& ctx, const std::vector<int8_t>& decided, float costFactor, long long tick) {
    if (!plan || step < 0 || step >= (int)plan->steps.size()) return 0;
    int live = 0;
    for (auto& kv : r.inst) if (kv.second.caster == ctx.caster && !kv.second.kill) ++live;
    for (auto it = r.inst.begin(); live >= kSpellInstancesPerCaster && it != r.inst.end(); ++it)   // the ninth ends the oldest
        if (it->second.caster == ctx.caster && !it->second.kill) { it->second.kill = true; --live; }

    Inst& in = r.inst[r.nextId];
    in.id = r.nextId++;
    in.caster = ctx.caster; in.plan = plan; in.step = step; in.costFactor = costFactor; in.born = tick;
    in.paid.assign(plan->nodes.size(), 0);
    in.fired.assign(plan->nodes.size(), 0);
    in.released.resize(plan->nodes.size());
    for (size_t i = 0; i < plan->nodes.size(); ++i) in.released[i].assign(plan->nodes[i].triggers.size(), 0);
    r.Log("t=%lld c=%u start step=%d", tick, in.id, step);
    for (int n : plan->steps[step].fire) {
        if (!Matches(decided, plan->nodes[n].conds)) continue;
        in.paid[n] = 1;
        Event e; e.tick = tick + plan->nodes[n].delayTicks; e.kind = Event::Fire; e.node = n; e.ctx = ctx;
        r.Push(in, e);
    }
    return in.id;
}

namespace {
// Ends an instance: what was paid for and never happened goes back. A miss on an on_hit trigger is a Miss; the rest is Ended.
void End(SpellRun& r, Inst& in, SpellWorldApi& api, long long tick) {
    const SpellPlan& p = *in.plan;
    const PlanStep& st = p.steps[in.step];
    int miss = 0, other = 0;
    for (int i = st.first; i < st.first + st.count; ++i) {
        if (!in.paid[i]) continue;
        if (!in.fired[i]) other += p.nodes[i].costTenths;
        for (int t = 0; t < (int)p.nodes[i].triggers.size(); ++t) {
            if (in.released[i][t]) continue;
            const PlanTrigger& tr = p.nodes[i].triggers[t];
            const int price = KidsPrice{ p, in.step, i, tr.children, {} }.Total();
            if (in.fired[i] && tr.token == r.tokOnHit) miss += price; else other += price;
        }
    }
    r.Log("t=%lld c=%u end miss=%d other=%d", tick, in.id, miss, other);
    if (miss > 0) api.Refund(in.caster, miss, in.costFactor, in.id, kRefundMiss);
    if (other > 0) api.Refund(in.caster, other, in.costFactor, in.id, kRefundEnded);
    for (auto it = r.queue.begin(); it != r.queue.end();) it = it->cast == in.id ? r.queue.erase(it) : std::next(it);
    r.inst.erase(in.id);
}

void Fire(SpellRun& r, Inst& in, const Event& e, SpellWorldApi& api, long long tick) {
    const SpellPlan& p = *in.plan;
    const PlanNode& n = p.nodes[e.node];
    if (!api.Alive(in.caster)) { in.kill = true; return; }
    in.fired[e.node] = 1;

    SpellCtx ctx = e.ctx;
    SpellTarget target;
    DVec3 at = ctx.origin;
    bool hit = false;
    if (Tok(n.carrier).reachDm > 0) {   // a reaching carrier (touch): look for something at its end
        if (ctx.target.kind == SpellTarget::Creature) ctx.hint = ctx.target.id;   // a payload goes for what its trigger hit
        hit = api.Touch(ctx, (float)n.reachDm / 10.0f, target, at);
        if (!hit) { target = SpellTarget{ SpellTarget::Point, 0 }; }
    } else {                            // self
        target = SpellTarget{ SpellTarget::Player, in.caster };
    }
    r.Log("t=%lld c=%u fire n=%d hit=%d tk=%d tid=%llu", tick, in.id, e.node, hit ? 1 : 0, (int)target.kind, (unsigned long long)target.id);

    const uint8_t bit = target.kind == SpellTarget::Creature ? kFindCreature : target.kind == SpellTarget::Player ? kFindPlayer : kFindPoint;
    for (int ef : n.effects) {
        if (!(Tok(ef).finds & bit)) continue;
        r.Log("t=%lld c=%u apply n=%d e=%d pw=%d", tick, in.id, e.node, ef, n.powerPermille);
        api.Apply(ctx, target, at, ef, n.powerPermille, in.id);
    }
    for (int t = 0; t < (int)n.triggers.size(); ++t) {
        const PlanTrigger& tr = n.triggers[t];
        Event rel; rel.kind = Event::Release; rel.node = e.node; rel.trig = t;
        rel.ctx = e.ctx; rel.ctx.origin = at; rel.ctx.target = target; rel.ctx.hint = 0;
        if (tr.token == r.tokOnHit) { if (!hit) continue; rel.tick = tick; }
        else rel.tick = tick + (long long)tr.param * kSpellTenthTicks;
        r.Push(in, rel);
    }
}

void Release(SpellRun& r, Inst& in, const Event& e, SpellWorldApi& api, long long tick) {
    const SpellPlan& p = *in.plan;
    const PlanTrigger& tr = p.nodes[e.node].triggers[e.trig];
    in.released[e.node][e.trig] = 1;
    auto it = in.scopeDecided.find(e.node);
    if (it == in.scopeDecided.end()) it = in.scopeDecided.emplace(e.node, SpellRun_Decide(p, in.step, e.node, e.ctx, api)).first;
    const std::vector<int8_t>& decided = it->second;
    const int paid = KidsPrice{ p, in.step, e.node, tr.children, {} }.Total();
    const int actual = KidsPrice{ p, in.step, e.node, tr.children, decided }.Total();
    r.Log("t=%lld c=%u release n=%d trig=%d paid=%d actual=%d", tick, in.id, e.node, e.trig, paid, actual);
    if (paid > actual) api.Refund(in.caster, paid - actual, in.costFactor, in.id, kRefundBranch);
    for (int c : tr.children) {
        if (!Matches(decided, p.nodes[c].conds)) continue;
        in.paid[c] = 1;
        Event f; f.tick = tick + p.nodes[c].delayTicks; f.kind = Event::Fire; f.node = c; f.ctx = e.ctx;
        r.Push(in, f);
    }
}
}

void SpellRun_Step(SpellRun& r, long long tick, SpellWorldApi& api) {
    auto endMarked = [&]() {
        for (auto it = r.inst.begin(); it != r.inst.end();) {
            Inst& in = it->second;
            ++it;   // End erases `in`
            if (in.kill || tick - in.born >= kSpellInstanceTicks) End(r, in, api, tick);
        }
    };
    endMarked();
    int budget = kSpellFiringsPerTick;
    while (!r.queue.empty()) {
        const Event e = *r.queue.begin();
        if (e.tick > tick) break;
        if (e.kind == Event::Fire && budget <= 0) break;   // the rest wait, in order
        r.queue.erase(r.queue.begin());
        auto it = r.inst.find(e.cast);
        if (it == r.inst.end()) continue;
        Inst& in = it->second;
        --in.pending;
        if (in.kill) continue;
        if (e.kind == Event::Fire) { --budget; Fire(r, in, e, api, tick); }
        else Release(r, in, e, api, tick);
    }
    endMarked();
    for (auto it = r.inst.begin(); it != r.inst.end();) {
        Inst& in = it->second;
        ++it;
        if (in.pending <= 0) End(r, in, api, tick);
    }
}

int SpellRun_Live(const SpellRun& r, uint64_t caster) {
    int n = 0;
    for (const auto& kv : r.inst) if (kv.second.caster == caster) ++n;
    return n;
}

void SpellRun_OnCarrier(SpellRun&, uint32_t, CarrierEnd, const SpellTarget&, const DVec3&, long long) {}
bool SpellRun_IsBig(const SpellRun&, uint32_t) { return false; }

float SpellRun_Roll(const SpellRun& r, uint64_t caster, long long tick, uint32_t castCounter) {
    const uint64_t state = Mix(r.seed ^ Mix(caster ^ Mix((uint64_t)tick ^ Mix(castCounter))));
    return (float)(Mix(state) >> 40) / 16777216.0f;   // 24 bits: exact in a float, in [0, 1)
}

void SpellRun_SetTrace(SpellRun& r, bool on) { r.trace = on; if (on) r.log.clear(); }
const std::string& SpellRun_Trace(const SpellRun& r) { return r.log; }
