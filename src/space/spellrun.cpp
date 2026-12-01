#include "spellrun.h"

#include "spelltokens.h"

#include <algorithm>
#include <cstdarg>
#include <cstdio>
#include <map>
#include <set>
#include <tuple>
#include <cmath>

namespace {
const SpellToken& Tok(int t) { return SpellTokens_All()[t]; }

struct Event {
    long long tick = 0;
    uint32_t cast = 0;
    uint64_t seq = 0;                 // handed out in queueing order: with (tick, cast) it is the whole ordering rule
    enum Kind : uint8_t { Fire, Release, Timeout, Arrive, Pulse, Steer } kind = Fire;
    int node = 0, trig = 0;           // Fire: the plan node; Release: the node and the index of its trigger
    uint32_t carrier = 0;             // Timeout, Arrive: the flying carrier
    CarrierEnd what = CarrierEnd::Expire;   // Arrive: how it ended
    SpellCtx ctx;                     // the scope's: origin and target are what a payload starts from; Arrive: where and what it met
    bool operator<(const Event& o) const { return std::tie(tick, cast, seq) < std::tie(o.tick, o.cast, o.seq); }
};

// A bolt in flight: its node and the scope it launched from, and the (tick, seq) of its Timeout event so an arrival can remove it.
struct Carrier {
    int node = 0;
    SpellCtx ctx;
    long long timeoutTick = 0;
    uint64_t timeoutSeq = 0;
    int bounced = 0;   // (#2899) surfaces it has bounced off: the next each-bounce payload is bounceIdx bounced + 1
};

struct Inst {
    uint32_t id = 0;
    std::map<uint32_t, Carrier> carriers;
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

// (#2899) A split's fan: `dir` turned by yawTenths (tenths of a degree) about the local up. Positions are body-local, so up is
// the direction of `origin` from the body's centre; at the centre +y stands in.
Vector3 Fan(Vector3 dir, const DVec3& origin, int yawTenths) {
    if (yawTenths == 0) return dir;
    const double len = origin.length();
    const bool has = len > 1e-6;
    const double ux = has ? origin.x / len : 0.0, uy = has ? origin.y / len : 1.0, uz = has ? origin.z / len : 0.0;
    const double a = yawTenths * 3.14159265358979323846 / 1800.0, c = std::cos(a), s = std::sin(a);
    const double dx = dir.x, dy = dir.y, dz = dir.z, dot = ux * dx + uy * dy + uz * dz;
    // Rodrigues: d cos + (up x d) sin + up (up . d)(1 - cos)
    return Vector3{ (float)(dx * c + (uy * dz - uz * dy) * s + ux * dot * (1.0 - c)),
                    (float)(dy * c + (uz * dx - ux * dz) * s + uy * dot * (1.0 - c)),
                    (float)(dz * c + (ux * dy - uy * dx) * s + uz * dot * (1.0 - c)) };
}
}

struct SpellRun {
    uint64_t seed = 0;
    uint32_t nextId = 1;
    uint64_t seq = 0;
    int tokOnHit = -1;
    std::map<uint32_t, Inst> inst;    // ordered: the oldest of a caster is its lowest id
    std::set<Event> queue;
    std::map<uint32_t, uint32_t> carrierCast;   // flying carrier id -> the instance that launched it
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
    int CarriersOf(uint64_t caster) const {
        int n = 0;
        for (const auto& kv : inst) if (kv.second.caster == caster) n += (int)kv.second.carriers.size();
        return n;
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
    int miss = 0, other = 0, quiet = 0;
    for (int i = st.first; i < st.first + st.count; ++i) {
        if (!in.paid[i]) continue;
        if (!in.fired[i]) other += p.nodes[i].costTenths;
        for (int t = 0; t < (int)p.nodes[i].triggers.size(); ++t) {
            if (in.released[i][t]) continue;
            const PlanTrigger& tr = p.nodes[i].triggers[t];
            const int price = KidsPrice{ p, in.step, i, tr.children, {} }.Total();
            if (tr.pulseTick > 0 || tr.bounceIdx > 0) {   // (#2898, #2899) pulses and bounces that never came: silent (Branch) once one of them fired
                bool any = false;
                for (int u = 0; u < (int)p.nodes[i].triggers.size(); ++u) any = any || ((p.nodes[i].triggers[u].pulseTick > 0 || p.nodes[i].triggers[u].bounceIdx > 0) && p.nodes[i].triggers[u].token == tr.token && in.released[i][u]);
                (any ? quiet : other) += price;
            } else if (in.fired[i] && tr.token == r.tokOnHit) miss += price; else other += price;
        }
    }
    r.Log("t=%lld c=%u end miss=%d other=%d", tick, in.id, miss, other);
    for (const auto& kv : in.carriers) { api.EndCarrier(kv.first); r.carrierCast.erase(kv.first); }   // no effects: it never arrived
    if (miss > 0) api.Refund(in.caster, miss, in.costFactor, in.id, kRefundMiss);
    if (other > 0) api.Refund(in.caster, other, in.costFactor, in.id, kRefundEnded);
    if (quiet > 0) api.Refund(in.caster, quiet, in.costFactor, in.id, kRefundBranch);
    for (auto it = r.queue.begin(); it != r.queue.end();) it = it->cast == in.id ? r.queue.erase(it) : std::next(it);
    r.inst.erase(in.id);
}

uint8_t FindsOf(const PlanNode& n) {
    uint8_t bits = 0;
    for (int ef : n.effects) bits |= Tok(ef).finds;
    return bits;
}

int KindOf(const PlanNode& n) { return n.effects.empty() ? -1 : Tok(n.effects[0]).kind; }   // the first effect's mana kind picks a bolt's look

// Does an effect reach a target? A player is reached by player effects, and also by creature effects (damage) when the caster may
// hurt that player; the caster is never hurt by its own creature effects.
bool Reaches(const SpellToken& ef, const SpellTarget& t, uint64_t caster, SpellWorldApi& api) {
    switch (t.kind) {
    case SpellTarget::Creature: return (ef.finds & kFindCreature) != 0;
    case SpellTarget::Player:
        if (ef.finds & kFindPlayer) return true;
        return (ef.finds & kFindCreature) && t.id != caster && api.Hostile(caster, t.id);
    default: return (ef.finds & kFindPoint) != 0;
    }
}

void ApplyEffects(SpellRun& r, Inst& in, int node, const SpellCtx& ctx, const SpellTarget& target, const DVec3& at, SpellWorldApi& api, long long tick) {
    const PlanNode& n = in.plan->nodes[node];
    SpellCtx applyCtx = ctx;
    applyCtx.durationPermille = n.durationPermille;   // (#2899)
    for (int ef : n.effects) {
        if (!Reaches(Tok(ef), target, in.caster, api)) continue;
        r.Log("t=%lld c=%u apply n=%d e=%d pw=%d", tick, in.id, node, ef, n.powerPermille);
        api.Apply(applyCtx, target, at, ef, n.powerPermille, in.id);
    }
}

// (#2900, `chain`) After the effects struck creature `first`: they jump to the nearest creature within kSpellChainRangeM of the
// last one not yet struck, up to n times. The same effects, the same power; players are not chained.
void Chain(SpellRun& r, Inst& in, int node, const SpellCtx& ctx, const SpellTarget& first, const DVec3& firstAt, SpellWorldApi& api, long long tick) {
    const PlanNode& n = in.plan->nodes[node];
    if (n.chain <= 0 || first.kind != SpellTarget::Creature) return;
    std::vector<uint64_t> struck{ first.id };
    DVec3 from = firstAt;
    for (int j = 0; j < n.chain; ++j) {
        SpellCtx at = ctx; at.origin = from;
        std::vector<SpellTarget> hits;
        std::vector<DVec3> ats;
        api.Burst(at, kSpellChainRangeM, 8 + (int)struck.size(), hits, ats);   // nearest first: the first one not struck yet
        int pick = -1;
        for (int i = 0; i < (int)hits.size() && pick < 0; ++i)
            if (hits[i].kind == SpellTarget::Creature && std::find(struck.begin(), struck.end(), hits[i].id) == struck.end()) pick = i;
        if (pick < 0) return;
        const DVec3 where = pick < (int)ats.size() ? ats[pick] : from;
        r.Log("t=%lld c=%u chain n=%d jump=%d tid=%llu", tick, in.id, node, j + 1, (unsigned long long)hits[pick].id);
        SpellCtx jc = ctx; jc.origin = where; jc.target = hits[pick];
        ApplyEffects(r, in, node, jc, hits[pick], where, api, tick);
        struck.push_back(hits[pick].id);
        from = where;
    }
}

// A carrier that has met its end: `on_hit` payloads release now when it hit, `after` ones that many tenths of a second later.
void ScheduleTriggers(SpellRun& r, Inst& in, int node, const SpellCtx& scope, const DVec3& at, const SpellTarget& target, bool hit, long long tick) {
    const PlanNode& n = in.plan->nodes[node];
    for (int t = 0; t < (int)n.triggers.size(); ++t) {
        const PlanTrigger& tr = n.triggers[t];
        if (tr.pulseTick > 0 || tr.bounceIdx > 0) continue;   // (#2898, #2899) a pulse or a bounce belongs to the flight, not to its end
        Event rel; rel.kind = Event::Release; rel.node = node; rel.trig = t;
        rel.ctx = scope; rel.ctx.origin = at; rel.ctx.target = target; rel.ctx.hint = 0;
        if (tr.token == r.tokOnHit) { if (!hit) continue; rel.tick = tick; }
        else rel.tick = tick + (long long)tr.param * kSpellTenthTicks;
        r.Push(in, rel);
    }
}

// A bolt's end (arrival, timeout, or a launch that found no room): effects that reach what it met, then its triggers.
void Land(SpellRun& r, Inst& in, int node, const SpellCtx& scope, CarrierEnd what, const SpellTarget& met, const DVec3& at, SpellWorldApi& api, long long tick) {
    const bool hit = what == CarrierEnd::Creature || what == CarrierEnd::Player;
    const SpellTarget target = hit ? met : SpellTarget{ SpellTarget::Point, 0 };   // a wall or the end of its life is a point
    r.Log("t=%lld c=%u arrive n=%d what=%d tk=%d tid=%llu", tick, in.id, node, (int)what, (int)target.kind, (unsigned long long)target.id);
    SpellCtx ctx = scope;
    ctx.origin = at; ctx.target = target;
    ApplyEffects(r, in, node, ctx, target, at, api, tick);
    if (what == CarrierEnd::Creature) Chain(r, in, node, ctx, target, at, api, tick);
    ScheduleTriggers(r, in, node, scope, at, target, hit, tick);
}

void Fire(SpellRun& r, Inst& in, const Event& e, SpellWorldApi& api, long long tick) {
    const SpellPlan& p = *in.plan;
    const PlanNode& n = p.nodes[e.node];
    if (!api.Alive(in.caster)) { in.kill = true; return; }
    in.fired[e.node] = 1;

    SpellCtx ctx = e.ctx;
    ctx.dir = Fan(ctx.dir, ctx.origin, n.yawTenths);   // (#2899) a split's carrier: its own direction, and its payload's
    const SpellCtx scope = ctx;                        // what a trigger of this node starts from (before a touch sets its hint)
    const SpellToken& tok = Tok(n.carrier);
    const CarrierShape shape = tok.Shape();

    if (shape == CarrierShape::Bolt) {
        // Nothing applies and no trigger is scheduled at launch: the bolt's end does both (Arrive).
        ctx.pierce = n.pierce; ctx.flat = n.flat; ctx.bounces = n.bounces;
        ctx.speedPermille = n.speedPermille;   // (#2899) after `scope` was copied: a payload's own node sets its own
        const uint32_t cid = r.CarriersOf(in.caster) >= kSpellCarriersPerCaster ? 0 : api.Launch(ctx, n.carrier, KindOf(n), FindsOf(n), in.id);
        if (cid == 0) {   // too many in the air, or the world has no room: it ends where it stands
            r.Log("t=%lld c=%u nocarrier n=%d", tick, in.id, e.node);
            Land(r, in, e.node, ctx, CarrierEnd::Expire, SpellTarget{ SpellTarget::Point, 0 }, ctx.origin, api, tick);
            return;
        }
        Event to; to.tick = tick + n.lifeTicks; to.kind = Event::Timeout; to.node = e.node; to.carrier = cid;
        const uint64_t toSeq = r.seq;   // Push hands out the next number
        r.Push(in, to);
        in.carriers[cid] = Carrier{ e.node, ctx, to.tick, toSeq };
        r.carrierCast[cid] = in.id;
        r.Log("t=%lld c=%u launch n=%d cid=%u life=%d", tick, in.id, e.node, cid, n.lifeTicks);
        for (int t = 0; t < (int)n.triggers.size(); ++t) {   // (#2898) its pulses, while it flies
            if (n.triggers[t].pulseTick <= 0) continue;
            Event pe; pe.tick = tick + n.triggers[t].pulseTick; pe.kind = Event::Pulse; pe.node = e.node; pe.trig = t; pe.carrier = cid;
            r.Push(in, pe);
        }
        if (n.seekM > 0) {   // (#2900) it looks for a target every few ticks while it flies
            Event se; se.tick = tick + kSpellSeekTicks; se.kind = Event::Steer; se.node = e.node; se.carrier = cid;
            r.Push(in, se);
        }
        return;
    }

    SpellTarget target;
    DVec3 at = ctx.origin;
    bool hit = false;
    if (shape == CarrierShape::Burst) {
        std::vector<SpellTarget> hits;
        std::vector<DVec3> ats;
        api.Burst(ctx, (float)n.reachDm / 10.0f, tok.area + n.areaAdd, hits, ats);
        hit = !hits.empty();
        target = hit ? hits[0] : SpellTarget{ SpellTarget::Point, 0 };
        r.Log("t=%lld c=%u burst n=%d hits=%d", tick, in.id, e.node, (int)hits.size());
        if (!hit) ApplyEffects(r, in, e.node, ctx, target, at, api, tick);   // the touch-miss rule: the point at the centre
        for (size_t i = 0; i < hits.size(); ++i) ApplyEffects(r, in, e.node, ctx, hits[i], i < ats.size() ? ats[i] : at, api, tick);
    } else {
        if (shape == CarrierShape::Touch) {   // look for something at its end
            if (ctx.target.kind == SpellTarget::Creature) ctx.hint = ctx.target.id;   // a payload goes for what its trigger hit
            hit = api.Touch(ctx, (float)n.reachDm / 10.0f, target, at);
            if (!hit) { target = SpellTarget{ SpellTarget::Point, 0 }; }
        } else {                            // self
            target = SpellTarget{ SpellTarget::Player, in.caster };
        }
        r.Log("t=%lld c=%u fire n=%d hit=%d tk=%d tid=%llu", tick, in.id, e.node, hit ? 1 : 0, (int)target.kind, (unsigned long long)target.id);
        ApplyEffects(r, in, e.node, ctx, target, at, api, tick);
    }
    ScheduleTriggers(r, in, e.node, scope, at, target, hit, tick);
}

// A Timeout or an Arrive event of a flying carrier. Whichever comes first ends it; the other finds it gone and does nothing.
void Settle(SpellRun& r, Inst& in, const Event& e, SpellWorldApi& api, long long tick) {
    const auto it = in.carriers.find(e.carrier);
    if (it == in.carriers.end()) return;
    const Carrier c = it->second;
    CarrierEnd what = e.what;
    SpellTarget met = e.ctx.target;
    DVec3 at = e.ctx.origin;
    if (e.kind == Event::Arrive && what == CarrierEnd::Bounce) {   // (#2899) it bounced: this bounce's payload is released from here; it flies on
        Carrier& live = it->second;
        ++live.bounced;
        r.Log("t=%lld c=%u bounce n=%d k=%d", tick, in.id, c.node, live.bounced);
        const PlanNode& bn = in.plan->nodes[c.node];
        for (int t = 0; t < (int)bn.triggers.size(); ++t) {
            if (bn.triggers[t].bounceIdx != live.bounced) continue;
            Event rel; rel.kind = Event::Release; rel.node = c.node; rel.trig = t; rel.tick = tick;
            rel.ctx = c.ctx; rel.ctx.origin = at; rel.ctx.target = SpellTarget{ SpellTarget::Point, 0 }; rel.ctx.hint = 0;
            r.Push(in, rel);
        }
        return;
    }
    if (e.kind == Event::Arrive && what == CarrierEnd::Pass) {   // (#2899) `pierce`: the effects strike what it met; it flies on, and its triggers wait for its end
        SpellCtx ctx = c.ctx;
        ctx.origin = at; ctx.target = met;
        r.Log("t=%lld c=%u pass n=%d tk=%d tid=%llu", tick, in.id, c.node, (int)met.kind, (unsigned long long)met.id);
        ApplyEffects(r, in, c.node, ctx, met, at, api, tick);
        Chain(r, in, c.node, ctx, met, at, api, tick);
        return;
    }
    if (e.kind == Event::Timeout) {
        at = api.EndCarrier(e.carrier);
        what = CarrierEnd::Expire;
    } else {   // the bolt arrived: its Timeout must not keep the instance, and its refund, waiting out the bolt's life
        Event key; key.tick = c.timeoutTick; key.cast = in.id; key.seq = c.timeoutSeq;
        if (r.queue.erase(key) > 0) --in.pending;
    }
    in.carriers.erase(it);
    r.carrierCast.erase(e.carrier);
    for (auto q = r.queue.begin(); q != r.queue.end();) {   // (#2898) pulses it can no longer give: the instance does not wait for them
        if (q->cast == in.id && (q->kind == Event::Pulse || q->kind == Event::Steer) && q->carrier == e.carrier) { q = r.queue.erase(q); --in.pending; } else ++q;
    }
    Land(r, in, c.node, c.ctx, what, met, at, api, tick);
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

// (#2898) A pulse of a flying carrier: its payload is released from where the carrier is now, at a point. A carrier that is
// gone releases nothing (End gives the payload back).
void Pulse(SpellRun& r, Inst& in, const Event& e, SpellWorldApi& api, long long tick) {
    const auto it = in.carriers.find(e.carrier);
    if (it == in.carriers.end()) return;
    DVec3 at;
    if (!api.Where(e.carrier, at)) return;
    r.Log("t=%lld c=%u pulse n=%d trig=%d cid=%u", tick, in.id, e.node, e.trig, e.carrier);
    Event rel; rel.kind = Event::Release; rel.node = e.node; rel.trig = e.trig; rel.tick = tick;
    rel.ctx = it->second.ctx; rel.ctx.origin = at; rel.ctx.target = SpellTarget{ SpellTarget::Point, 0 }; rel.ctx.hint = 0;
    Release(r, in, rel, api, tick);
}

// (#2900) A look of a seeking bolt: it turns toward its target (the world picks it), and looks again a few ticks on while it flies.
void Steer(SpellRun& r, Inst& in, const Event& e, SpellWorldApi& api, long long tick) {
    const auto it = in.carriers.find(e.carrier);
    if (it == in.carriers.end()) return;
    const bool turned = api.Steer(e.carrier, it->second.ctx.hint, (float)in.plan->nodes[e.node].seekM);
    r.Log("t=%lld c=%u steer n=%d cid=%u turned=%d", tick, in.id, e.node, e.carrier, turned ? 1 : 0);
    Event next = e; next.tick = tick + kSpellSeekTicks;
    r.Push(in, next);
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
        else if (e.kind == Event::Release) Release(r, in, e, api, tick);
        else if (e.kind == Event::Pulse) Pulse(r, in, e, api, tick);
        else if (e.kind == Event::Steer) Steer(r, in, e, api, tick);
        else Settle(r, in, e, api, tick);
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

void SpellRun_OnCarrier(SpellRun& r, uint32_t carrier, CarrierEnd what, const SpellTarget& target, const DVec3& at, long long tick) {
    const auto c = r.carrierCast.find(carrier);
    if (c == r.carrierCast.end()) return;
    const auto it = r.inst.find(c->second);
    if (it == r.inst.end()) return;
    Event e; e.tick = tick; e.kind = Event::Arrive; e.carrier = carrier; e.what = what;
    e.ctx.target = target; e.ctx.origin = at;
    r.Push(it->second, e);
}

bool SpellRun_IsBig(const SpellRun& r, uint32_t castId) {
    const auto it = r.inst.find(castId);
    return it != r.inst.end() && it->second.plan->steps[it->second.step].big;
}

float SpellRun_Roll(const SpellRun& r, uint64_t caster, long long tick, uint32_t castCounter) {
    const uint64_t state = Mix(r.seed ^ Mix(caster ^ Mix((uint64_t)tick ^ Mix(castCounter))));
    return (float)(Mix(state) >> 40) / 16777216.0f;   // 24 bits: exact in a float, in [0, 1)
}

void SpellRun_SetTrace(SpellRun& r, bool on) { r.trace = on; if (on) r.log.clear(); }
const std::string& SpellRun_Trace(const SpellRun& r) { return r.log; }
