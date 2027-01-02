#include "spellcompile.h"

#include "mana.h"
#include "spellcast.h"
#include "spelltokens.h"

#include <algorithm>
#include <cstdarg>
#include <cstdio>
#include <functional>
#include <map>
#include <set>
#include <tuple>

namespace {
enum class PinType : int8_t { None = -1, Flow, Deliver, Event };

#if defined(__GNUC__)
__attribute__((format(printf, 1, 2)))
#endif
std::string Fmt(const char* f, ...) {
    char buf[256];
    va_list ap; va_start(ap, f);
    vsnprintf(buf, sizeof(buf), f, ap);
    va_end(ap);
    return buf;
}

constexpr int kRootPins = 8;
constexpr int kMaxIssues = 64;    // a graph full of mistakes does not need a thousand lines

const SpellToken& Tok(int t) { return SpellTokens_All()[t]; }

// What kind of wire an output pin takes; None: the pin does not exist.
PinType OutType(const SpellToken& t, int pin, int tokEcho) {
    switch (t.cls) {
        case TokenClass::Root: return pin >= 0 && pin < kRootPins ? PinType::Flow : PinType::None;
        case TokenClass::Modifier: return pin == 0 ? PinType::Flow : PinType::None;
        case TokenClass::Multi: return pin >= 0 && pin < t.outs ? PinType::Flow : PinType::None;
        case TokenClass::Control:
            if (t.cond != SpellCond::None) return pin == 0 || pin == 1 ? PinType::Flow : PinType::None;
            if (&t == &Tok(tokEcho)) return PinType::None;
            return pin == 0 ? PinType::Flow : PinType::None;
        case TokenClass::Carrier: return pin == 0 ? PinType::Deliver : pin == 1 ? PinType::Event : PinType::None;
        case TokenClass::Trigger: return pin == 0 ? PinType::Flow : PinType::None;
        case TokenClass::Effect: return PinType::None;
    }
    return PinType::None;
}
PinType InType(const SpellToken& t) {
    switch (t.cls) {
        case TokenClass::Root: return PinType::None;
        case TokenClass::Effect: return PinType::Deliver;
        case TokenClass::Trigger: return PinType::Event;
        default: return PinType::Flow;
    }
}

// What an expansion carries down the graph (spec 3.1 step 2).
struct Ctx {
    std::vector<int> mods;                       // modifier tokens met so far
    std::vector<PlanCond> conds;                 // ifs decided on the way, innermost last
    int delay = 0, depth = 0, level = 0;
    int scope = -1;                              // the plan node whose trigger releases what is being expanded; -1: the cast press
    int frameNode = -1, frame = -1;              // the carrier (graph node, and its saved ctx) owning the innermost trigger
    std::vector<std::pair<int, int>> echoUse;    // echo graph node -> times used on this path
    int yaw = 0;                                 // (#2899) the splits above, summed: tenths of a degree off the scope's direction
};

struct Compiler {
    const CompileInput& in;
    const SpellGraph& g;
    const FocusType& f;
    std::vector<SpellIssue>& issues;
    SpellPlan& plan;
    std::vector<std::vector<std::vector<int>>> out;   // node -> pin -> wire indices, valid wires only
    int tokEcho = -1, tokRepeat = -1, tokAfter = -1;
    bool abort = false;
    int step = 0;
    std::map<std::tuple<int, int, int, int, int>, int> ifIds;   // (step, node, scope, parent if, parent want)
    std::vector<Ctx> frames;
    std::set<std::pair<int, int>> noUseSeen;
    std::set<int> tooDeepSeen;

    Compiler(const CompileInput& i, SpellPlan& p, std::vector<SpellIssue>& is)
        : in(i), g(*i.graph), f(*i.focus), issues(is), plan(p) {}

    int Errors() const { int n = 0; for (const SpellIssue& s : issues) n += !s.warning; return n; }
    void Issue(SpellError c, int node, int wire, std::string text, bool warning = false) {
        if ((int)issues.size() >= kMaxIssues) { abort = true; return; }
        SpellIssue s; s.code = c; s.node = node; s.wire = wire; s.warning = warning; s.text = std::move(text);
        issues.push_back(std::move(s));
    }
    const char* NodeName(int node) const { return Tok(g.nodes[node].token).name.c_str(); }

    // ---- 1. Structure ----
    bool Structure() {
        const int n = (int)g.nodes.size();
        if (n == 0) { Issue(SpellError::BadFormat, -1, -1, "This spell can't be read."); return false; }
        std::vector<bool> valid(n, false);
        for (int i = 0; i < n; ++i) {
            const GraphNode& nd = g.nodes[i];
            if (nd.token < 0 || nd.token >= (int)SpellTokens_All().size()) { Issue(SpellError::UnknownToken, i, -1, "Unknown part."); continue; }
            valid[i] = true;
            const SpellToken& t = Tok(nd.token);
            if ((i == 0) != (t.cls == TokenClass::Root)) { Issue(SpellError::BadFormat, i, -1, "This spell can't be read."); continue; }
            if (t.cls != TokenClass::Root && in.unlocked && nd.token < (int)in.unlocked->size() && !(*in.unlocked)[nd.token])
                Issue(SpellError::Locked, i, -1, Fmt("%s is not in your tome yet.", t.name.c_str()));
            if (nd.param != 0 && (!t.hasParam || nd.param < t.paramMin || nd.param > t.paramMax))
                Issue(SpellError::BadParam, i, -1, Fmt("%s: the number must be between %d and %d.", t.name.c_str(), t.hasParam ? t.paramMin : 0, t.hasParam ? t.paramMax : 0));
        }
        if (n - 1 > f.maxNodes) Issue(SpellError::TooManyNodes, -1, -1, Fmt("Too many parts for this focus (%d of %d).", n - 1, f.maxNodes));

        out.assign(n, std::vector<std::vector<int>>(kRootPins));
        std::set<std::tuple<int, int, int>> seen;
        for (int w = 0; w < (int)g.wires.size(); ++w) {
            const GraphWire& wr = g.wires[w];
            if (wr.from < 0 || wr.from >= n || wr.to < 0 || wr.to >= n || wr.pin < 0 || wr.pin >= kRootPins) { Issue(SpellError::BadWire, -1, w, "A wire leads nowhere."); continue; }
            if (!valid[wr.from] || !valid[wr.to]) continue;   // the unknown part is already reported
            const SpellToken& a = Tok(g.nodes[wr.from].token);
            const SpellToken& b = Tok(g.nodes[wr.to].token);
            const PinType src = OutType(a, wr.pin, tokEcho);
            if (src == PinType::None) { Issue(SpellError::BadWire, wr.from, w, "A wire leads nowhere."); continue; }
            if (InType(b) != src) { Issue(SpellError::WireType, wr.to, w, Fmt("%s can't be wired to %s.", a.name.c_str(), b.name.c_str())); continue; }
            if (!seen.insert({ wr.from, wr.pin, wr.to }).second) { Issue(SpellError::BadWire, wr.from, w, "A wire leads nowhere."); continue; }
            if (src == PinType::Flow && !out[wr.from][wr.pin].empty()) { Issue(SpellError::PinFull, wr.from, w, "That pin holds one wire."); continue; }
            out[wr.from][wr.pin].push_back(w);
        }
        if (Errors()) return false;   // a cycle search on a graph with bad wires would only repeat them

        // A loop: a three-colour depth-first search over every wire.
        std::vector<int> colour(n, 0), path;
        int cycleNode = -1;
        std::function<void(int)> dfs = [&](int u) {
            colour[u] = 1; path.push_back(u);
            for (int pin = 0; pin < kRootPins && cycleNode < 0; ++pin)
                for (int w : out[u][pin]) {
                    const int v = g.wires[w].to;
                    if (colour[v] == 1) {
                        int lowest = v;
                        for (size_t k = std::find(path.begin(), path.end(), v) - path.begin(); k < path.size(); ++k) lowest = std::min(lowest, path[k]);
                        cycleNode = lowest; return;
                    }
                    if (colour[v] == 0) dfs(v);
                    if (cycleNode >= 0) return;
                }
            colour[u] = 2; path.pop_back();
        };
        for (int i = 0; i < n && cycleNode < 0; ++i) if (colour[i] == 0) dfs(i);
        if (cycleNode >= 0) { Issue(SpellError::Cycle, cycleNode, -1, "These parts form a loop. Use Repeat or Echo to loop."); return false; }

        // Parts nothing leads to still count against the caps, but they are worth a word.
        std::vector<bool> reached(n, false);
        std::vector<int> stack = { 0 };
        reached[0] = true;
        while (!stack.empty()) {
            const int u = stack.back(); stack.pop_back();
            for (int pin = 0; pin < kRootPins; ++pin) for (int w : out[u][pin]) if (!reached[g.wires[w].to]) { reached[g.wires[w].to] = true; stack.push_back(g.wires[w].to); }
        }
        for (int i = 1; i < n; ++i) if (!reached[i]) Issue(SpellError::Unreachable, i, -1, "Not connected to Cast.", true);
        return Errors() == 0;
    }

    // ---- 2. Expansion ----
    int WiredTo(int node, int pin) const { return out[node][pin].empty() ? -1 : g.wires[out[node][pin][0]].to; }
    int ParamOf(int node) const {
        const GraphNode& nd = g.nodes[node];
        return nd.param > 0 ? nd.param : Tok(nd.token).paramDefault;
    }

    int IfId(int node, const Ctx& c) {
        const int parentIf = c.conds.empty() ? -1 : c.conds.back().ifId;
        const int parentWant = c.conds.empty() ? 0 : (c.conds.back().want ? 1 : 0);
        // (#2816) The step is part of the key: an if wired from two root pins is one PlanIf a step (the cast scope is -1 in
        // every step, and an if that belonged to another step was not priced: the second step cost nothing).
        const auto key = std::make_tuple(step, node, c.scope, parentIf, parentWant);
        auto it = ifIds.find(key);
        if (it != ifIds.end()) return it->second;
        PlanIf pi; pi.cond = Tok(g.nodes[node].token).cond; pi.step = step; pi.scope = c.scope; pi.parentIf = parentIf; pi.parentWant = parentWant;
        plan.ifs.push_back(pi);
        return ifIds[key] = (int)plan.ifs.size() - 1;
    }

    void Expand(int node, const Ctx& ctx) {
        if (abort) return;
        const SpellToken& t = Tok(g.nodes[node].token);
        switch (t.cls) {
            case TokenClass::Modifier: {
                Ctx c = ctx; c.mods.push_back(g.nodes[node].token);
                const int to = WiredTo(node, 0);
                if (to < 0) Issue(SpellError::DanglingModifier, node, -1, Fmt("%s changes nothing: wire a carrier after it.", t.name.c_str()));
                else if (t.split > 1) {   // (#2899) a fan: the carrier after it once a direction, each a plan node of its own
                    for (int k = 0; k < t.split && !abort; ++k) { Ctx s = c; s.yaw += (2 * k - (t.split - 1)) * t.fanTenths / 2; Expand(to, s); }
                } else Expand(to, c);
                return;
            }
            case TokenClass::Multi: {
                int wired = 0;
                for (int pin = 0; pin < t.outs; ++pin) { const int to = WiredTo(node, pin); if (to >= 0) { ++wired; Expand(to, ctx); } }
                if (!wired) Issue(SpellError::EmptyMulti, node, -1, Fmt("%s has nothing to cast.", t.name.c_str()));
                return;
            }
            case TokenClass::Control: ExpandControl(node, t, ctx); return;
            case TokenClass::Carrier: ExpandCarrier(node, t, ctx); return;
            default: return;   // the structure check keeps roots, effects and triggers out of a Flow path
        }
    }

    void ExpandControl(int node, const SpellToken& t, const Ctx& ctx) {
        if (g.nodes[node].token == tokRepeat) {
            const int to = WiredTo(node, 0);
            if (to < 0) { Issue(SpellError::EmptyMulti, node, -1, Fmt("%s has nothing to cast.", t.name.c_str())); return; }
            for (int k = 0, n = ParamOf(node); k < n && !abort; ++k) { Ctx c = ctx; c.delay += kSpellRepeatTicks * k; Expand(to, c); }
        } else if (g.nodes[node].token == tokEcho) {
            if (ctx.frame < 0) { Issue(SpellError::EchoOutside, node, -1, "Echo only works inside a trigger."); return; }
            int used = 0;
            for (const auto& u : ctx.echoUse) if (u.first == node) used = u.second;
            if (used >= ParamOf(node)) return;   // the last echo: nothing more
            // Cast the carrier that owns this trigger again: the same modifiers, one level dearer, no more depth.
            Ctx e = frames[ctx.frame];
            e.conds.clear();
            e.delay = ctx.delay;
            e.level = frames[ctx.frame].level + 1;
            e.scope = ctx.scope;
            e.echoUse = ctx.echoUse;
            bool found = false;
            for (auto& u : e.echoUse) if (u.first == node) { u.second = used + 1; found = true; }
            if (!found) e.echoUse.push_back({ node, used + 1 });
            Expand(ctx.frameNode, e);
        } else {   // an if
            const int then = WiredTo(node, 0), other = WiredTo(node, 1);
            if (then < 0) { Issue(SpellError::EmptyBranch, node, -1, Fmt("%s needs a part on its first pin.", t.name.c_str())); return; }
            const int id = IfId(node, ctx);
            Ctx a = ctx; a.conds.push_back({ id, true });
            Expand(then, a);
            if (other >= 0) { Ctx b = ctx; b.conds.push_back({ id, false }); Expand(other, b); }
        }
    }

    void ExpandCarrier(int node, const SpellToken& t, const Ctx& ctx) {
        const int stepFirst = plan.steps.back().first;
        if ((int)plan.nodes.size() - stepFirst >= f.maxExpanded) { Issue(SpellError::TooManyCasts, node, -1, Fmt("This casts more than this focus can hold (%d).", f.maxExpanded)); abort = true; return; }

        PlanNode pn;
        pn.carrier = g.nodes[node].token; pn.mods = ctx.mods; pn.delayTicks = ctx.delay; pn.conds = ctx.conds;
        pn.parent = ctx.scope; pn.depth = ctx.depth; pn.level = ctx.level; pn.graphNode = node;
        pn.reachDm = t.reachDm; pn.yawTenths = ctx.yaw;
        for (int m : ctx.mods) { pn.powerPermille = pn.powerPermille * Tok(m).powerMul / 1000; pn.reachDm = pn.reachDm * Tok(m).reachMul / 1000; pn.speedPermille = pn.speedPermille * Tok(m).speedMul / 1000; pn.areaAdd += Tok(m).areaAdd; pn.durationPermille = pn.durationPermille * Tok(m).durationMul / 1000; pn.bounces += Tok(m).bounceAdd; pn.seekM = std::max(pn.seekM, Tok(m).seekM); pn.chain += Tok(m).chainAdd;pn.pierce += Tok(m).pierceAdd; pn.flat = pn.flat || Tok(m).flat; }
        // A bolt lives for its range over its speed (integer ticks, floored); its triggers start when it ends.
        if (t.Shape() == CarrierShape::Bolt) pn.lifeTicks = std::max(1, pn.reachDm * 60 / std::max(1, t.speedDm * pn.speedPermille / 1000));

        // The effects, in wire order.
        for (int w : out[node][0]) pn.effects.push_back(g.nodes[g.wires[w].to].token);
        if (pn.effects.empty()) Issue(SpellError::NoEffect, node, -1, Fmt("%s carries no effect.", t.name.c_str()));
        if ((int)pn.effects.size() > f.maxEffects) Issue(SpellError::TooManyEffects, node, -1, Fmt("%s carries more effects than this focus allows (%d).", t.name.c_str(), f.maxEffects));
        for (size_t a = 0; a < pn.effects.size(); ++a) {
            const SpellToken& ea = Tok(pn.effects[a]);
            if (!(ea.finds & t.finds)) Issue(SpellError::NoTarget, node, -1, Fmt("%s does nothing through %s.", ea.name.c_str(), t.name.c_str()));
            for (size_t b = a + 1; b < pn.effects.size(); ++b)
                if (Mana_Cancels(ea.kind, Tok(pn.effects[b]).kind)) Issue(SpellError::InverseOnCarrier, node, -1, Fmt("%s and %s cancel each other on one carrier.", ea.name.c_str(), Tok(pn.effects[b]).name.c_str()));
        }
        for (int m : ctx.mods) {
            const SpellToken& mt = Tok(m);
            bool useless = false;
            if (mt.reachMul > 1000 && pn.reachDm == 0) useless = true;
            if (mt.split > 1 && (t.Shape() == CarrierShape::Self || t.Shape() == CarrierShape::Burst)) useless = true;   // no direction to fan
            if (mt.powerMul > 1000) { bool any = false; for (int e : pn.effects) any = any || Tok(e).damage > 0 || Tok(e).heal > 0; useless = useless || !any; }
            if (useless && noUseSeen.insert({ node, m }).second) Issue(SpellError::NoUse, node, -1, Fmt("%s has no effect on %s.", mt.name.c_str(), t.name.c_str()), true);
        }
        if (pn.depth > f.maxDepth && tooDeepSeen.insert(node).second) Issue(SpellError::TooDeep, node, -1, Fmt("Triggers nest deeper than this focus allows (%d).", f.maxDepth));

        const int idx = (int)plan.nodes.size();
        plan.nodes.push_back(pn);
        if (ctx.scope < 0) plan.steps.back().fire.push_back(idx);

        // Its triggers: each payload is expanded fresh and held by this node.
        frames.push_back(ctx);
        const int frame = (int)frames.size() - 1;
        for (int w : out[node][1]) {
            const int trig = g.wires[w].to;
            const SpellToken& tt = Tok(g.nodes[trig].token);
            if ((!tt.carriers.empty() && std::find(tt.carriers.begin(), tt.carriers.end(), pn.carrier) == tt.carriers.end())
                || (tt.pulses > 0 && t.Shape() != CarrierShape::Bolt)   // a pulse needs a flight, whatever the table lists
                || (tt.eachBounce && pn.bounces <= 0)) {                // (#2899) and each bounce needs a Bounce on the carrier
                Issue(SpellError::TriggerCarrier, trig, w, Fmt("%s never happens on %s.", tt.name.c_str(), t.name.c_str())); continue;
            }
            const int payload = WiredTo(trig, 0);
            if (payload < 0) { Issue(SpellError::EmptyTrigger, trig, -1, Fmt("%s has nothing to release.", tt.name.c_str())); continue; }
            // (#2898) A pulse holds its payload once a pulse, each expanded fresh: a static multiplier, counted by the focus.
            // (#2899) An each-bounce trigger the same, once per bounce the carrier may make.
            for (int k = 0, rounds = tt.eachBounce ? pn.bounces : std::max(1, tt.pulses); k < rounds && !abort; ++k) {
                Ctx c;
                c.depth = ctx.depth + 1; c.level = ctx.level + 1; c.scope = idx; c.frameNode = node; c.frame = frame; c.echoUse = ctx.echoUse;
                const int before = (int)plan.nodes.size();
                Expand(payload, c);
                PlanTrigger pt; pt.token = g.nodes[trig].token; pt.param = tt.hasParam ? ParamOf(trig) : 0;
                if (tt.pulses > 0) pt.pulseTick = tt.pulseTicks * (k + 1);
                if (tt.eachBounce) pt.bounceIdx = k + 1;
                for (int i = before; i < (int)plan.nodes.size(); ++i) if (plan.nodes[i].parent == idx) pt.children.push_back(i);
                if (!pt.children.empty()) plan.nodes[idx].triggers.push_back(pt);   // a payload that came to nothing drops its trigger
            }
        }
    }

    // ---- 3 and 4. Cost and the numbers of a step ----
    int CostOf(const PlanNode& pn) const {
        int c = Tok(pn.carrier).cost;
        for (int e : pn.effects) c += Tok(e).cost;
        for (int m : pn.mods) c = c * Tok(m).factor / 1000;
        for (int l = 0; l < pn.level; ++l) c = c * 1100 / 1000;
        return c * 1500 / 1000;   // the pool is Aether
    }

    void Finish(PlanStep& st, int stepIdx) {
        for (int i = st.first; i < st.first + st.count; ++i) plan.nodes[i].costTenths = CostOf(plan.nodes[i]);
        const std::vector<int8_t> none(plan.ifs.size(), -1);
        for (int j = 0; j < (int)plan.ifs.size(); ++j) {
            if (plan.ifs[j].step != stepIdx) continue;
            plan.ifs[j].thenTenths = Pricer(plan, stepIdx, none, nullptr).Side(j, true);
            plan.ifs[j].elseTenths = Pricer(plan, stepIdx, none, nullptr).Side(j, false);
        }
        st.costTenths = SpellPlan_Price(plan, stepIdx, -1, none);
        const std::vector<int> ones(plan.nodes.size(), 1);
        st.casts = Pricer(plan, stepIdx, none, &ones).Scope(-1);
        st.big = st.casts >= kBigSpellParts;

        const int voidKind = Mana_Find("void"), rotKind = Mana_Find("rot");
        std::set<int> kinds;
        for (int i = st.first; i < st.first + st.count; ++i)
            for (int e : plan.nodes[i].effects) {
                const int k = Tok(e).kind;
                kinds.insert(k);
                if (k >= 0 && (k == voidKind || k == rotKind)) ++st.burdenNodes;
            }
        for (auto a = kinds.begin(); a != kinds.end(); ++a) for (auto b = std::next(a); b != kinds.end(); ++b) if (Mana_Cancels(*a, *b)) ++st.dissonancePairs;
        st.windupMs = std::min(2000, (350 + 80 * (st.casts - 1)) * f.windupPermille / 1000);
        int afterMs = 0;   // (#3695) the longest payload-delay chain of this step, in ms
        std::vector<int> afterChain(plan.nodes.size(), 0);

        std::vector<int> tick(plan.nodes.size(), 0);
        for (int i = st.first; i < st.first + st.count; ++i) {
            const PlanNode& pn = plan.nodes[i];
            int base = 0;
            if (pn.parent >= 0) {
                const int life = plan.nodes[pn.parent].lifeTicks;
                base = tick[pn.parent] + life;
                int chain = 0;
                for (const PlanTrigger& tr : plan.nodes[pn.parent].triggers) {
                    if (std::find(tr.children.begin(), tr.children.end(), i) == tr.children.end()) continue;
                    if (tr.pulseTick > 0) base = tick[pn.parent] + std::min(tr.pulseTick, life);   // (#2898) in flight, from the launch
                    else if (tr.token == tokAfter) { base += tr.param * kSpellTenthTicks; chain = std::max(chain, afterChain[pn.parent] + tr.param * 100); }
                    else chain = std::max(chain, afterChain[pn.parent]);
                }
                afterChain[i] = chain;
                afterMs = std::max(afterMs, chain);
            }
            tick[i] = base + pn.delayTicks;
            st.lastTick = std::max(st.lastTick, tick[i] + pn.lifeTicks);
        }
        st.windupMs = std::min(2000, st.windupMs + afterMs);   // (#3695) the payload delay is part of the wind-up, cap as before
    }

    bool Run() {
        tokEcho = SpellTokens_Find("echo"); tokRepeat = SpellTokens_Find("repeat"); tokAfter = SpellTokens_Find("after");
        if (!Structure()) return false;
        for (int pin = 0; pin < kRootPins && !abort; ++pin) {
            const int to = WiredTo(0, pin);
            if (to < 0) continue;
            PlanStep st; st.first = (int)plan.nodes.size();
            plan.steps.push_back(st);
            step = (int)plan.steps.size() - 1;
            Expand(to, Ctx());
            PlanStep& cur = plan.steps.back();
            cur.count = (int)plan.nodes.size() - cur.first;
        }
        if (plan.steps.empty() && !abort) { Issue(SpellError::Empty, -1, -1, "Nothing is wired to Cast."); return false; }
        if (Errors()) return false;
        for (int s = 0; s < (int)plan.steps.size(); ++s) {
            Finish(plan.steps[s], s);
            const PlanStep& st = plan.steps[s];
            if (st.lastTick > kSpellMaxTicks) Issue(SpellError::TooSlow, -1, -1, "This spell runs longer than 14 s.");
            if (st.costTenths > in.poolMaxTenths) Issue(SpellError::TooCostly, -1, -1, Fmt("This costs more than a full pool (%.1f of %.0f).", st.costTenths / 10.0, in.poolMaxTenths / 10.0));
        }
        return Errors() == 0;
    }

    // The price of a scope with its ifs decided (or at the dearer side); `weights` replaces the node costs when given.
    struct Pricer {
        const SpellPlan& p; int step; const std::vector<int8_t>& decided; const std::vector<int>* weights;
        Pricer(const SpellPlan& pl, int s, const std::vector<int8_t>& d, const std::vector<int>* w) : p(pl), step(s), decided(d), weights(w) {}
        int W(int i) const { return weights ? (*weights)[i] : p.nodes[i].costTenths; }
        int Scope(int scope) const {
            const PlanStep& st = p.steps[step];
            int sum = 0;
            for (int i = st.first; i < st.first + st.count; ++i) if (p.nodes[i].parent == scope && p.nodes[i].conds.empty()) sum += W(i) + Scope(i);
            for (int j = 0; j < (int)p.ifs.size(); ++j) if (p.ifs[j].step == step && p.ifs[j].scope == scope && p.ifs[j].parentIf < 0) sum += Choice(j);
            return sum;
        }
        int Side(int j, bool want) const {
            const PlanStep& st = p.steps[step];
            const int scope = p.ifs[j].scope;
            int sum = 0;
            for (int i = st.first; i < st.first + st.count; ++i) {
                const PlanNode& n = p.nodes[i];
                if (n.parent == scope && !n.conds.empty() && n.conds.back().ifId == j && n.conds.back().want == want) sum += W(i) + Scope(i);
            }
            for (int k = 0; k < (int)p.ifs.size(); ++k) if (p.ifs[k].step == step && p.ifs[k].scope == scope && p.ifs[k].parentIf == j && p.ifs[k].parentWant == (want ? 1 : 0)) sum += Choice(k);
            return sum;
        }
        int Choice(int j) const {
            if (j < (int)decided.size() && decided[j] >= 0) return Side(j, decided[j] != 0);
            return std::max(Side(j, true), Side(j, false));
        }
    };
};
}

const char* SpellError_Name(SpellError e) {
    static const char* const names[] = { "None", "BadFormat", "TooLong", "UnknownToken", "Locked", "BadParam", "BadWire", "WireType", "PinFull", "Cycle",
        "TooManyNodes", "Empty", "DanglingModifier", "EmptyMulti", "EmptyBranch", "EchoOutside", "NoEffect", "TooManyEffects", "InverseOnCarrier", "NoTarget",
        "TriggerCarrier", "EmptyTrigger", "TooDeep", "TooManyCasts", "TooSlow", "TooCostly", "Unreachable", "NoUse" };
    static_assert(sizeof(names) / sizeof(names[0]) == (size_t)SpellError::NoUse + 1, "SpellError and its names are out of step");
    return names[(int)e];
}

namespace {
// (#3698) reason per SpellError code, enum order.
const char* const kErrorReasons[] = {
    "", "This spell can't be read.", "This spell is too large to inscribe.", "Unknown part.",
    "A part is not in your tome yet.", "A part's number is out of range.", "A wire leads nowhere.",
    "Parts that cannot be wired are joined.", "That pin holds one wire.", "These parts form a loop.",
    "Too many parts for this focus.", "Nothing is wired to Cast.", "A modifier changes nothing.",
    "A part has nothing to cast.", "A branch has no part on its first pin.", "Echo only works inside a trigger.",
    "A carrier carries no effect.", "A carrier carries too many effects.",
    "Two effects cancel each other on one carrier.", "An effect does nothing through this carrier.",
    "A trigger never happens on this carrier.", "A trigger has nothing to release.",
    "Triggers nest too deep.", "This casts more than this focus can hold.",
    "This spell runs longer than 14 s.", "This costs more than a full pool.", "Not connected to Cast.",
    "A modifier has no effect on this part."
};
static_assert(sizeof(kErrorReasons) / sizeof(kErrorReasons[0]) == (size_t)SpellError::NoUse + 1, "reasons out of step");
}

std::string SpellError_Text(SpellError e) {
    if (e == SpellError::None) return std::string();
    return std::string(SpellError_Name(e)) + ": " + kErrorReasons[(int)e];
}

std::string Spell_ErrorLine(const std::vector<SpellIssue>& issues) {
    for (const SpellIssue& i : issues)
        if (!i.warning) return i.text.empty() ? SpellError_Text(i.code) : std::string(SpellError_Name(i.code)) + ": " + i.text;
    return std::string();
}

SpellIssue Spell_ParseIssue(const std::string& parseError) {
    for (int e = (int)SpellError::BadFormat; e <= (int)SpellError::NoUse; ++e)
        if (parseError == SpellError_Name((SpellError)e)) return { (SpellError)e, -1, -1, false, "" };
    return { SpellError::BadFormat, -1, -1, false, "This spell is from another version of the game." };   // UnknownVersion
}

bool Spell_Compile(const CompileInput& in, SpellPlan& out, std::vector<SpellIssue>& issues) {
    issues.clear();
    if (!in.graph || !in.focus) return false;
    SpellPlan plan;
    Compiler c(in, plan, issues);
    const bool ok = c.Run();
    if (ok) out = std::move(plan);
    return ok;
}

int SpellPlan_Price(const SpellPlan& p, int step, int scope, const std::vector<int8_t>& decided) {
    if (step < 0 || step >= (int)p.steps.size()) return 0;
    return Compiler::Pricer(p, step, decided, nullptr).Scope(scope);
}

std::string SpellPlan_Dump(const SpellPlan& p) {
    std::string s;
    for (size_t k = 0; k < p.steps.size(); ++k) {
        const PlanStep& st = p.steps[k];
        s += Fmt("step %d nodes=%d cost=%d casts=%d burden=%d dissonance=%d windup=%d last=%d\n", (int)k, st.count, st.costTenths, st.casts, st.burdenNodes, st.dissonancePairs, st.windupMs, st.lastTick);
        for (int i = st.first; i < st.first + st.count; ++i) {
            const PlanNode& n = p.nodes[i];
            s += Fmt("  %d %s parent=%d depth=%d level=%d delay=%d cost=%d fx=", i, SpellTokens_All()[n.carrier].id.c_str(), n.parent, n.depth, n.level, n.delayTicks, n.costTenths);
            for (size_t e = 0; e < n.effects.size(); ++e) s += (e ? "," : "") + SpellTokens_All()[n.effects[e]].id;
            s += " mods=";
            for (size_t m = 0; m < n.mods.size(); ++m) s += (m ? "," : "") + SpellTokens_All()[n.mods[m]].id;
            for (const PlanCond& c : n.conds) s += Fmt(" if%d%s", c.ifId, c.want ? "+" : "-");
            if (n.lifeTicks > 0) s += Fmt(" life=%d", n.lifeTicks);
            if (n.yawTenths != 0) s += Fmt(" yaw=%d", n.yawTenths);
            if (n.speedPermille != 1000) s += Fmt(" speed=%d", n.speedPermille);
            if (n.areaAdd != 0) s += Fmt(" area=%d", n.areaAdd);
            if (n.durationPermille != 1000) s += Fmt(" duration=%d", n.durationPermille);
            if (n.bounces != 0) s += Fmt(" bounce=%d", n.bounces);
            if (n.seekM != 0) s += Fmt(" seek=%d", n.seekM);
            if (n.chain != 0) s += Fmt(" chain=%d", n.chain);
            if (n.pierce != 0) s += Fmt(" pierce=%d", n.pierce);
            if (n.flat) s += " flat";
            s += "\n";
        }
    }
    return s;
}

// (#3694) The words SpellPlan_Describe uses, shared with the editor's cast tree:
std::string SpellPlan_NodeText(const SpellPlan& p, int i) {
    const PlanNode& n = p.nodes[i];
    const auto& toks = SpellTokens_All();
    std::string s;
    if (!n.conds.empty()) s += std::string(n.conds.back().want ? "If " : "Otherwise, if not ") + SpellCond_Word(p.ifs[n.conds.back().ifId].cond) + ": ";
    for (int m : n.mods) s += toks[m].name + " ";
    s += toks[n.carrier].name;
    switch (toks[n.carrier].Shape()) {   // the carrier's reach, by shape (dm -> m)
        case CarrierShape::Touch: s += Fmt(" %.1f m", n.reachDm / 10.0); break;
        case CarrierShape::Bolt:  s += Fmt(" %d m", n.reachDm / 10); break;
        case CarrierShape::Burst: s += Fmt(" %.1f m", n.reachDm / 10.0); break;
        case CarrierShape::Self:  break;
    }
    s += ": ";
    for (size_t e = 0; e < n.effects.size(); ++e) s += (e ? " + " : "") + toks[n.effects[e]].name;
    if (n.delayTicks > 0) s += Fmt(" (+%.2f s)", n.delayTicks / 60.0);
    return s;
}

std::string SpellPlan_TriggerText(const SpellPlan& p, int node, const PlanTrigger& t) {
    const auto& toks = SpellTokens_All();
    std::string s = toks[t.token].name;
    if (t.pulseTick > 0) s += Fmt(" x%d", toks[t.token].pulses);
    if (t.bounceIdx > 0) s += Fmt(" x%d", p.nodes[node].bounces);
    if (t.param > 0) s += Fmt(" %.1f s", t.param / 10.0);
    return s;
}

namespace {
std::string DescribeNode(const SpellPlan& p, int i) {
    std::string s = SpellPlan_NodeText(p, i);
    for (const PlanTrigger& t : p.nodes[i].triggers) {
        if (t.pulseTick > SpellTokens_All()[t.token].pulseTicks || t.bounceIdx > 1) continue;   // (#2898) the later pulses and bounces repeat the first: said once
        s += ". " + SpellPlan_TriggerText(p, i, t) + ": ";
        for (size_t c = 0; c < t.children.size(); ++c) s += (c ? "; " : "") + DescribeNode(p, t.children[c]);
    }
    return s;
}
}

std::string SpellPlan_Describe(const SpellPlan& p, int step) {
    if (step < 0 || step >= (int)p.steps.size()) return "";
    std::string s;
    const PlanStep& st = p.steps[step];
    for (size_t k = 0; k < st.fire.size(); ++k) s += (k ? "; " : "") + DescribeNode(p, st.fire[k]);
    return s + ".";
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#2593): the worked numbers of spec 3.2, one case per error code, and a fuzz that no graph breaks the plan ----
#include <gtest/gtest.h>

#include <fstream>
#include <sstream>

namespace {
void LoadAll() {
    ASSERT_TRUE(Mana_Load());
    ASSERT_TRUE(SpellTokens_Load());
    ASSERT_TRUE(Foci_Load());
}
FocusType Focus(const char* id) { return Foci_Types()[Foci_Find(id)]; }
SpellGraph Graph(const char* text) { SpellGraph g; std::string e; EXPECT_TRUE(SpellGraph_Parse(text, g, &e)) << text << ": " << e; return g; }

struct Result { bool ok = false; SpellPlan plan; std::vector<SpellIssue> issues; };
Result Compile(const SpellGraph& g, const FocusType& f, int pool = 1000, const std::vector<bool>* unlocked = nullptr) {
    Result r;
    CompileInput in; in.graph = &g; in.focus = &f; in.poolMaxTenths = pool; in.unlocked = unlocked;
    r.ok = Spell_Compile(in, r.plan, r.issues);
    return r;
}
Result Compile(const char* text, const char* focus = "staff", int pool = 1000) { return Compile(Graph(text), Focus(focus), pool); }
bool Has(const Result& r, SpellError e) { for (const SpellIssue& i : r.issues) if (i.code == e) return true; return false; }
const SpellIssue* Find(const Result& r, SpellError e) { for (const SpellIssue& i : r.issues) if (i.code == e) return &i; return nullptr; }
std::string Codes(const Result& r) { std::string s; for (const SpellIssue& i : r.issues) s += std::string(SpellError_Name(i.code)) + " "; return s; }

// Row 2 of 3.2, row 4, row 5 and the echo wand, as graph text.
const char* kRow2 = "g1/rt,pw,to,bu,oh,se,he/0.0-1,1.0-2,2.0-3,2.1-4,4.0-5,5.0-6";
const char* kRow4 = "g1/rt,ih,se,he,to,bu/0.0-1,1.0-2,1.1-4,2.0-3,4.0-5";
const char* kRow5 = "g1/rt,to,bu,oh,ih,se,he,se,li/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5,4.1-7,5.0-6,7.0-8";
const char* kEcho3 = "g1/rt,to,bu,oh,ec:3/0.0-1,1.0-2,1.1-3,3.0-4";
}

TEST(SpellCompile, OneNodeMatchesV1CostOnAether) {
    LoadAll();
    const Result r = Compile(SpellGraph_Starter(), Focus("wand"));
    ASSERT_TRUE(r.ok) << Codes(r);
    ASSERT_EQ(r.plan.steps.size(), 1u);
    EXPECT_EQ(r.plan.steps[0].costTenths, 120) << "(20 + 60) x 1.5";
    EXPECT_EQ(r.plan.steps[0].casts, 1);
    EXPECT_FALSE(r.plan.steps[0].big);
}

TEST(SpellCompile, ModifierOrderFloorsEachStep) {
    LoadAll();
    const Result a = Compile("g1/rt,pw,rg,to,bu/0.0-1,1.0-2,2.0-3,3.0-4");
    ASSERT_TRUE(a.ok) << Codes(a);
    EXPECT_EQ(a.plan.steps[0].costTenths, 217) << "80 x 1.4 = 112, x 1.3 = 145 (145.6 floored), x 1.5 = 217 (217.5 floored)";
    EXPECT_EQ(a.plan.nodes[0].powerPermille, 1500);
    EXPECT_EQ(a.plan.nodes[0].reachDm, 45) << "touch 3 m x 1.5";
}

TEST(SpellCompile, PayloadCostsTenPercentMore) {
    LoadAll();
    const Result r = Compile(kRow2);
    ASSERT_TRUE(r.ok) << Codes(r);
    ASSERT_EQ(r.plan.nodes.size(), 2u);
    EXPECT_EQ(r.plan.nodes[0].costTenths, 168);
    EXPECT_EQ(r.plan.nodes[1].costTenths, 148) << "(10 + 80) x 1.1 = 99, x 1.5 = 148";
    EXPECT_EQ(r.plan.nodes[1].parent, 0);
    EXPECT_EQ(r.plan.nodes[1].depth, 1);
    EXPECT_EQ(r.plan.steps[0].costTenths, 316);
    EXPECT_EQ(r.plan.steps[0].casts, 2);
    EXPECT_EQ(r.plan.steps[0].windupMs, 494) << "(350 + 80) x 1.15";
    EXPECT_EQ(SpellPlan_Price(r.plan, 0, 0, {}), 148) << "the price of the scope the first node releases";
}

TEST(SpellCompile, RepeatExpandsWithDelays) {
    LoadAll();
    const Result r = Compile("g1/rt,rp:3,to,ch/0.0-1,1.0-2,2.0-3");
    ASSERT_TRUE(r.ok) << Codes(r);
    ASSERT_EQ(r.plan.nodes.size(), 3u);
    EXPECT_EQ(r.plan.nodes[0].delayTicks, 0);
    EXPECT_EQ(r.plan.nodes[1].delayTicks, 9);
    EXPECT_EQ(r.plan.nodes[2].delayTicks, 18);
    EXPECT_EQ(r.plan.steps[0].costTenths, 360);
    EXPECT_EQ(r.plan.steps[0].lastTick, 18);
}

TEST(SpellCompile, IfPricesTheDearerBranchAndADecisionPricesExactly) {
    LoadAll();
    const Result r = Compile(kRow4);
    ASSERT_TRUE(r.ok) << Codes(r);
    ASSERT_EQ(r.plan.ifs.size(), 1u);
    EXPECT_EQ(r.plan.steps[0].costTenths, 135);
    EXPECT_EQ(r.plan.steps[0].casts, 1) << "only the larger side counts";
    EXPECT_EQ(r.plan.ifs[0].thenTenths, 135);
    EXPECT_EQ(r.plan.ifs[0].elseTenths, 120);
    EXPECT_EQ(SpellPlan_Price(r.plan, 0, -1, { 1 }), 135);
    EXPECT_EQ(SpellPlan_Price(r.plan, 0, -1, { 0 }), 120);
    EXPECT_EQ(SpellPlan_Price(r.plan, 0, -1, { -1 }), 135);
}

TEST(SpellCompile, AfflictionCosts) {
    LoadAll();
    const Result sk = Compile("g1/rt,to,sk/0.0-1,1.0-2");
    const Result bl = Compile("g1/rt,to,bl/0.0-1,1.0-2");
    const Result po = Compile("g1/rt,to,po/0.0-1,1.0-2");
    ASSERT_TRUE(sk.ok && bl.ok && po.ok) << Codes(sk) << Codes(bl) << Codes(po);
    EXPECT_EQ(sk.plan.steps[0].costTenths, 135) << "(20 + 70) x 1.5";
    EXPECT_EQ(bl.plan.steps[0].costTenths, 120) << "(20 + 60) x 1.5";
    EXPECT_EQ(po.plan.steps[0].costTenths, 105) << "(20 + 50) x 1.5";
    EXPECT_EQ(po.plan.steps[0].burdenNodes, 1) << "poison is Rot";
    EXPECT_EQ(sk.plan.steps[0].burdenNodes, 0);
    EXPECT_EQ(bl.plan.steps[0].burdenNodes, 0);
}

TEST(SpellCompile, TripleAndTheStateConditions) {   // (#2902)
    LoadAll();
    const Result t = Compile("g1/rt,tp,to,bu,to,bu,to,bu/0.0-1,1.0-2,1.1-4,1.2-6,2.0-3,4.0-5,6.0-7", "scepter");
    ASSERT_TRUE(t.ok) << Codes(t);
    EXPECT_EQ(t.plan.nodes.size(), 3u) << "three outputs, three touches";
    const char* ids[] = { "ig", "iw", "id", "il" };
    const SpellCond conds[] = { SpellCond::Ground, SpellCond::Wet, SpellCond::Dark, SpellCond::Ley };
    for (int i = 0; i < 4; ++i) {
        const std::string g = std::string("g1/rt,") + ids[i] + ",to,bu,se,he/0.0-1,1.0-2,2.0-3,1.1-4,4.0-5";
        const Result r = Compile(g.c_str());
        ASSERT_TRUE(r.ok) << ids[i] << ": " << Codes(r);
        ASSERT_EQ(r.plan.ifs.size(), 1u) << ids[i];
        EXPECT_EQ(r.plan.ifs[0].cond, conds[i]) << ids[i];
    }
}

TEST(SpellCompile, IfCreaturePrices) {
    LoadAll();
    const Result r = Compile("g1/rt,ic,to,bu,se,he/0.0-1,1.0-2,2.0-3,1.1-4,4.0-5");
    ASSERT_TRUE(r.ok) << Codes(r);
    ASSERT_EQ(r.plan.ifs.size(), 1u);
    EXPECT_EQ(r.plan.ifs[0].cond, SpellCond::Creature);
    EXPECT_EQ(r.plan.steps[0].costTenths, 135) << "the dearer side: touch burn";
    EXPECT_EQ(r.plan.ifs[0].thenTenths, 120) << "spec 3: then 120, else 135";
    EXPECT_EQ(r.plan.ifs[0].elseTenths, 135);
    EXPECT_EQ(SpellPlan_Price(r.plan, 0, -1, { 1 }), 120) << "decided creature";
    EXPECT_EQ(SpellPlan_Price(r.plan, 0, -1, { 0 }), 135);
    EXPECT_EQ(SpellPlan_Price(r.plan, 0, -1, { -1 }), 135);
}

TEST(SpellCompile, PayloadIfPricesTheDearerSideAtTheRelease) {
    LoadAll();
    const Result r = Compile(kRow5);
    ASSERT_TRUE(r.ok) << Codes(r);
    ASSERT_EQ(r.plan.ifs.size(), 1u);
    EXPECT_EQ(r.plan.ifs[0].scope, 0) << "sampled when the first node's trigger releases it";
    EXPECT_EQ(r.plan.ifs[0].thenTenths, 148);
    EXPECT_EQ(r.plan.ifs[0].elseTenths, 66);
    EXPECT_EQ(r.plan.steps[0].costTenths, 268) << "120 + 148";
    EXPECT_EQ(SpellPlan_Price(r.plan, 0, 0, { 0 }), 66);
    EXPECT_EQ(SpellPlan_Price(r.plan, 0, -1, { 0 }), 120 + 66) << "deeper scopes are included";
    EXPECT_EQ(r.plan.steps[0].casts, 2);
}

TEST(SpellCompile, RepeatOverAnIfMakesOneIf) {
    LoadAll();
    const Result r = Compile("g1/rt,rp:3,ih,se,he,to,bu/0.0-1,1.0-2,2.0-3,2.1-5,3.0-4,5.0-6");
    ASSERT_TRUE(r.ok) << Codes(r);
    EXPECT_EQ(r.plan.ifs.size(), 1u);
    EXPECT_EQ(r.plan.nodes.size(), 6u) << "three repeats of both sides";
}

TEST(SpellCompile, TwinMakesTwoGroupsAndAModifierBeforeItReachesBoth) {
    LoadAll();
    const Result r = Compile("g1/rt,pw,tw,to,bu,to,bu/0.0-1,1.0-2,2.0-3,2.1-5,3.0-4,5.0-6", "scepter");
    ASSERT_TRUE(r.ok) << Codes(r);
    ASSERT_EQ(r.plan.nodes.size(), 2u);
    EXPECT_EQ(r.plan.nodes[0].powerPermille, 1500);
    EXPECT_EQ(r.plan.nodes[1].powerPermille, 1500);
    EXPECT_EQ(r.plan.steps[0].fire.size(), 2u);
}

TEST(SpellCompile, ASharedSubtreePaysTwice) {
    LoadAll();
    const Result r = Compile("g1/rt,tw,to,bu/0.0-1,1.0-2,1.1-2,2.0-3");
    ASSERT_TRUE(r.ok) << Codes(r);
    EXPECT_EQ(r.plan.nodes.size(), 2u);
    EXPECT_EQ(r.plan.steps[0].costTenths, 240);
}

TEST(SpellCompile, EchoThreeFitsAWandAndUnrollsToFourNodes) {
    LoadAll();
    const Result r = Compile(kEcho3, "wand");
    ASSERT_TRUE(r.ok) << Codes(r);
    ASSERT_EQ(r.plan.nodes.size(), 4u);
    EXPECT_EQ(r.plan.nodes[0].costTenths, 120);
    EXPECT_EQ(r.plan.nodes[1].costTenths, 132);
    EXPECT_EQ(r.plan.nodes[2].costTenths, 144);
    EXPECT_EQ(r.plan.nodes[3].costTenths, 157);
    EXPECT_EQ(r.plan.steps[0].costTenths, 553);
    for (int i = 0; i < 4; ++i) EXPECT_EQ(r.plan.nodes[i].level, i);
    for (int i = 1; i < 4; ++i) EXPECT_EQ(r.plan.nodes[i].parent, i - 1) << "each echo hangs on the one before";
    for (const PlanNode& n : r.plan.nodes) EXPECT_LE(n.depth, 1) << "unrolling adds no depth";
}

TEST(SpellCompile, EmptyPayloadDropsTheTrigger) {
    LoadAll();
    const Result r = Compile(kEcho3, "wand");
    ASSERT_TRUE(r.ok) << Codes(r);
    EXPECT_EQ(r.plan.nodes[0].triggers.size(), 1u);
    EXPECT_EQ(r.plan.nodes[2].triggers.size(), 1u);
    EXPECT_TRUE(r.plan.nodes[3].triggers.empty()) << "the last echo has nothing left to release";
}

TEST(SpellCompile, EchoFourCastsTooManyOnAWand) {
    LoadAll();
    FocusType f = Focus("wand"); f.maxExpanded = 3;   // echo 3 is the most the token takes: it needs 4 casts
    const Result r = Compile(Graph(kEcho3), f);
    EXPECT_FALSE(r.ok);
    EXPECT_TRUE(Has(r, SpellError::TooManyCasts)) << Codes(r);
}

TEST(SpellCompile, DissonanceCountsEachPairOnce) {
    LoadAll();
    const Result r = Compile("g1/rt,tw,to,bu,to,ch/0.0-1,1.0-2,1.1-4,2.0-3,4.0-5", "scepter");
    ASSERT_TRUE(r.ok) << Codes(r);
    EXPECT_EQ(r.plan.steps[0].dissonancePairs, 1);
    EXPECT_EQ(r.plan.steps[0].costTenths, 240);
    const Result three = Compile("g1/rt,rp:3,tw,to,bu,to,ch/0.0-1,1.0-2,2.0-3,2.1-5,3.0-4,5.0-6", "scepter");
    ASSERT_TRUE(three.ok) << Codes(three);
    EXPECT_EQ(three.plan.steps[0].dissonancePairs, 1) << "fire and frost again and again are still one pair";
}

TEST(SpellCompile, BigSpellsAndWindupUseTheLargerBranch) {
    LoadAll();
    const Result r = Compile("g1/rt,rp:3,tw,to,bu,se,he/0.0-1,1.0-2,2.0-3,2.1-5,3.0-4,5.0-6", "scepter");
    ASSERT_TRUE(r.ok) << Codes(r);
    EXPECT_EQ(r.plan.steps[0].casts, 6);
    EXPECT_TRUE(r.plan.steps[0].big);
    EXPECT_EQ(r.plan.steps[0].costTenths, 765) << "3 x (120 + 135)";
    EXPECT_EQ(r.plan.steps[0].windupMs, (350 + 80 * 5) * 1300 / 1000);
    const Result four = Compile(kRow4);
    ASSERT_TRUE(four.ok);
    EXPECT_EQ(four.plan.steps[0].windupMs, 402) << "350 x 1.15: one cast, whichever side";
}

TEST(SpellCompile, LastTickOfANestedAfter) {
    LoadAll();
    FocusType f = Focus("scepter");
    const Result r = Compile(Graph("g1/rt,to,bu,af:10,to,bu/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5"), f);
    ASSERT_TRUE(r.ok) << Codes(r);
    EXPECT_EQ(r.plan.steps[0].lastTick, 60) << "one second of after, 6 ticks a tenth";
    EXPECT_EQ(r.plan.nodes[0].triggers[0].param, 10);
}

TEST(SpellCompile, PayloadDelayCountsIntoWindup) {
    LoadAll();
    const Result r = Compile(Graph("g1/rt,to,bu,af:10,to,bu/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5"), Focus("scepter"));
    ASSERT_TRUE(r.ok) << Codes(r);
    ASSERT_EQ(r.plan.steps[0].casts, 2);
    EXPECT_EQ(r.plan.steps[0].windupMs, 1559) << "(350 + 80) x 1.3 = 559 plus the after 1 s payload delay (#3695)";
}

TEST(SpellCompile, ChainedAfterDelaysSum) {
    LoadAll();
    const Result r = Compile(Graph("g1/rt,to,bu,af:5,to,bu,af:5,to,bu/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5,4.1-6,6.0-7,7.0-8"), Focus("scepter"));
    ASSERT_TRUE(r.ok) << Codes(r);
    ASSERT_EQ(r.plan.steps[0].casts, 3);
    EXPECT_EQ(r.plan.steps[0].windupMs, 1663) << "(350 + 80 x 2) x 1.3 = 663 plus the chained 0.5 s + 0.5 s payload delays (#3695)";
}

TEST(SpellCompile, ParallelAfterDelaysTakeTheLarger) {
    LoadAll();
    const Result r = Compile(Graph("g1/rt,tw,to,bu,af:10,to,bu,to,bu,af:6,to,bu/0.0-1,1.0-2,1.1-7,2.0-3,2.1-4,4.0-5,5.0-6,7.0-8,7.1-9,9.0-10,10.0-11"), Focus("scepter"));
    ASSERT_TRUE(r.ok) << Codes(r);
    ASSERT_EQ(r.plan.steps[0].casts, 4);
    EXPECT_EQ(r.plan.steps[0].windupMs, 1767) << "(350 + 80 x 3) x 1.3 = 767 plus the larger of the parallel 1 s and 0.6 s payload delays (#3695)";
}

TEST(SpellCompile, DumpIsStable) {
    LoadAll();
    const Result r = Compile(SpellGraph_Starter(), Focus("wand"));
    ASSERT_TRUE(r.ok);
    EXPECT_EQ(SpellPlan_Dump(r.plan), "step 0 nodes=1 cost=120 casts=1 burden=0 dissonance=0 windup=350 last=0\n"
                                       "  0 touch parent=-1 depth=0 level=0 delay=0 cost=120 fx=burn mods=\n");
    EXPECT_EQ(SpellPlan_Describe(r.plan, 0), "Touch 3.0 m: Burn.");   // the reach by shape (P1b)
    const Result two = Compile(kRow2);
    EXPECT_EQ(SpellPlan_Describe(two.plan, 0), "Power Touch 3.0 m: Burn. On hit: Self: Heal.");
}

TEST(SpellCompile, EachErrorCodeIsReported) {
    LoadAll();
    EXPECT_TRUE(Has(Compile("g1/rt/"), SpellError::Empty));
    EXPECT_TRUE(Has(Compile("g1/rt,bu/0.0-1"), SpellError::WireType));
    EXPECT_TRUE(Has(Compile("g1/rt,to,se/0.0-1,0.0-2"), SpellError::PinFull));
    EXPECT_TRUE(Has(Compile("g1/rt,pw,pw/0.0-1,1.0-2,2.0-1"), SpellError::Cycle));
    EXPECT_TRUE(Has(Compile("g1/rt,to,bu,bu,bu,bu,bu,bu/0.0-1,1.0-2,1.0-3,1.0-4,1.0-5,1.0-6,1.0-7", "wand"), SpellError::TooManyNodes));
    EXPECT_TRUE(Has(Compile("g1/rt,pw/0.0-1"), SpellError::DanglingModifier));
    EXPECT_TRUE(Has(Compile("g1/rt,tw/0.0-1"), SpellError::EmptyMulti));
    EXPECT_TRUE(Has(Compile("g1/rt,ih/0.0-1"), SpellError::EmptyBranch));
    EXPECT_TRUE(Has(Compile("g1/rt,ec/0.0-1"), SpellError::EchoOutside));
    EXPECT_TRUE(Has(Compile("g1/rt,to/0.0-1"), SpellError::NoEffect));
    EXPECT_TRUE(Has(Compile("g1/rt,to,bu,li/0.0-1,1.0-2,1.0-3", "wand"), SpellError::TooManyEffects));
    EXPECT_TRUE(Has(Compile("g1/rt,to,bu,ch/0.0-1,1.0-2,1.0-3", "scepter"), SpellError::InverseOnCarrier));
    EXPECT_TRUE(Has(Compile("g1/rt,se,bu/0.0-1,1.0-2"), SpellError::NoTarget));
    EXPECT_TRUE(Has(Compile("g1/rt,se,he,oh,se,he/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5"), SpellError::TriggerCarrier));
    EXPECT_TRUE(Has(Compile("g1/rt,to,bu,oh/0.0-1,1.0-2,1.1-3"), SpellError::EmptyTrigger));
    const Result costly = Compile("g1/rt,to,bu/0.0-1,1.0-2", "staff", 100);
    EXPECT_TRUE(Has(costly, SpellError::TooCostly));
    EXPECT_EQ(Find(costly, SpellError::TooCostly)->text, "This costs more than a full pool (12.0 of 10).");
}

TEST(SpellCompile, ErrorsThatNeedAnEditedFocusOrGraph) {
    LoadAll();
    FocusType deep = Focus("scepter"); deep.maxDepth = 1;
    EXPECT_TRUE(Has(Compile(Graph("g1/rt,to,bu,oh,to,bu,oh,to,bu/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5,4.1-6,6.0-7,7.0-8"), deep), SpellError::TooDeep));
    FocusType small = Focus("scepter"); small.maxExpanded = 2;
    EXPECT_TRUE(Has(Compile(Graph("g1/rt,rp:3,to,bu/0.0-1,1.0-2,2.0-3"), small), SpellError::TooManyCasts));
    const Result slow = Compile(Graph("g1/rt,to,bu,af:50,to,bu,af:50,to,bu,af:50,to,bu/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5,4.1-6,6.0-7,7.0-8,7.1-9,9.0-10,10.0-11"), Focus("scepter"), 5000);
    EXPECT_TRUE(Has(slow, SpellError::TooSlow)) << Codes(slow);

    SpellGraph g = Graph("g1/rt,to,bu/0.0-1,1.0-2");
    EXPECT_TRUE(Has(Compile(g, Focus("staff"), 1000, new std::vector<bool>(SpellTokens_All().size(), false)), SpellError::Locked));
    SpellGraph bad = g; bad.nodes[1].param = 99;
    EXPECT_TRUE(Has(Compile(bad, Focus("staff")), SpellError::BadParam));
    bad = g; bad.nodes[1].token = 999;
    EXPECT_TRUE(Has(Compile(bad, Focus("staff")), SpellError::UnknownToken));
    bad = g; bad.nodes[0].token = bad.nodes[1].token;
    EXPECT_TRUE(Has(Compile(bad, Focus("staff")), SpellError::BadFormat));
    bad = g; bad.wires.push_back({ 1, 0, 9 });
    EXPECT_TRUE(Has(Compile(bad, Focus("staff")), SpellError::BadWire));
    bad = g; bad.wires.push_back({ 1, 5, 2 });
    EXPECT_TRUE(Has(Compile(bad, Focus("staff")), SpellError::BadWire));
}

TEST(SpellCompile, WarningsDoNotFailAndNameTheNode) {
    LoadAll();
    const Result a = Compile("g1/rt,to,bu,se/0.0-1,1.0-2");
    EXPECT_TRUE(a.ok);
    const SpellIssue* u = Find(a, SpellError::Unreachable);
    ASSERT_NE(u, nullptr);
    EXPECT_TRUE(u->warning);
    EXPECT_EQ(u->node, 3);
    const Result b = Compile("g1/rt,rg,se,he/0.0-1,1.0-2,2.0-3");
    EXPECT_TRUE(b.ok) << Codes(b);
    EXPECT_TRUE(Has(b, SpellError::NoUse)) << "Range on a Self";
    EXPECT_EQ(Find(b, SpellError::NoUse)->text, "Range has no effect on Self.");
}

TEST(SpellCompile, AnErrorNamesItsNode) {
    LoadAll();
    const Result r = Compile("g1/rt,to/0.0-1");
    const SpellIssue* i = Find(r, SpellError::NoEffect);
    ASSERT_NE(i, nullptr);
    EXPECT_EQ(i->node, 1);
    EXPECT_EQ(i->text, "Touch carries no effect.");
}

TEST(SpellCompile, KnownBadGraphYieldsNamedText) {
    LoadAll();
    const Result r = Compile("g1/rt,to/0.0-1");
    ASSERT_NE(Find(r, SpellError::NoEffect), nullptr);
    EXPECT_EQ(SpellError_Text(SpellError::NoEffect), "NoEffect: A carrier carries no effect.");
}

TEST(SpellCompile, EveryCodeHasNamedText) {
    EXPECT_EQ(SpellError_Text(SpellError::None), "");
    for (int c = 1; c <= (int)SpellError::NoUse; ++c) {
        const std::string p = std::string(SpellError_Name((SpellError)c)) + ": ", t = SpellError_Text((SpellError)c);
        EXPECT_EQ(t.compare(0, p.size(), p), 0);
        EXPECT_GT(t.size(), p.size());
    }
}

TEST(SpellCompile, ErrorLineNamesTheFirstErrorAndSkipsWarnings) {
    std::vector<SpellIssue> issues = { { SpellError::Unreachable, 1, -1, true, "Not connected to Cast." } };
    EXPECT_EQ(Spell_ErrorLine(issues), "");
    issues.push_back({ SpellError::NoEffect, 1, -1, false, "Touch carries no effect." });
    EXPECT_EQ(Spell_ErrorLine(issues), "NoEffect: Touch carries no effect.");
    issues[1].text.clear();
    EXPECT_EQ(Spell_ErrorLine(issues), "NoEffect: A carrier carries no effect.");
}

TEST(SpellCompile, ParseErrorsAreNamedOnce) {
    EXPECT_EQ(Spell_ErrorLine({ Spell_ParseIssue("BadFormat") }), "BadFormat: This spell can't be read.");
    EXPECT_EQ(Spell_ErrorLine({ Spell_ParseIssue("UnknownToken") }), "UnknownToken: Unknown part.");
    EXPECT_EQ(Spell_ErrorLine({ Spell_ParseIssue("UnknownVersion") }), "BadFormat: This spell is from another version of the game.");
}

TEST(SpellCompile, VoidAndRotEffectsCountAsBurden) {
    LoadAll();
    std::ifstream f("resources/data/spelltokens.txt");
    std::stringstream ss; ss << f.rdbuf();
    std::string err;
    ASSERT_TRUE(SpellTokens_LoadText(ss.str() + "\ntoken wither | wi | effect | Wither | kind void | cost 50 | damage cold 5 | targets creature\n"
                                                "token decay  | dc | effect | Decay  | kind rot  | cost 50 | damage cold 5 | targets creature\n", err)) << err;
    const Result r = Compile("g1/rt,to,wi,dc/0.0-1,1.0-2,1.0-3", "scepter");
    EXPECT_TRUE(r.ok) << Codes(r);
    if (r.ok) EXPECT_EQ(r.plan.steps[0].burdenNodes, 2);
    ASSERT_TRUE(SpellTokens_Load());
}

namespace {
// P1b: the two carrier rows of spec 2.1 and On hit open to a bolt. All shipped now (the bolt #2767, the burst #2808), so this
// only loads the shipped table and checks both are in it. Reloads the shipped tokens when it goes out of scope.
struct BoltAndBurstRows {
    BoltAndBurstRows() {
        std::ifstream f("resources/data/spelltokens.txt");
        std::stringstream ss; ss << f.rdbuf();
        std::string text = ss.str(), err;
        EXPECT_NE(text.find("token bolt"), std::string::npos) << "the bolt ships (#2767)";
        EXPECT_NE(text.find("token burst"), std::string::npos) << "the burst ships (#2808)";
        EXPECT_TRUE(SpellTokens_LoadText(text, err)) << err;
    }
    ~BoltAndBurstRows() { SpellTokens_Load(); }
};
}

TEST(SpellCompile, BoltLivesRangeOverSpeed) {
    LoadAll();
    BoltAndBurstRows rows;
    const Result a = Compile("g1/rt,bo,bu/0.0-1,1.0-2");
    ASSERT_TRUE(a.ok) << Codes(a);
    EXPECT_EQ(a.plan.steps[0].costTenths, 150) << "(40 + 60) x 1.5";
    EXPECT_EQ(a.plan.nodes[0].lifeTicks, 180) << "900 dm at 300 dm/s = 3 s";
    EXPECT_EQ(a.plan.steps[0].lastTick, 180);
    const Result b = Compile("g1/rt,rg,bo,bu/0.0-1,1.0-2,2.0-3");
    ASSERT_TRUE(b.ok) << Codes(b);
    EXPECT_EQ(b.plan.nodes[0].reachDm, 1350);
    EXPECT_EQ(b.plan.nodes[0].lifeTicks, 270);
    EXPECT_EQ(b.plan.steps[0].costTenths, 195) << "100 x 1.3 = 130, x 1.5";
}

TEST(SpellCompile, SpeedShortensTheBoltsLifeAndAreaAddsBurstTargets) {   // (#2899)
    LoadAll();
    BoltAndBurstRows rows;
    const Result a = Compile("g1/rt,sd,bo,bu/0.0-1,1.0-2,2.0-3");
    ASSERT_TRUE(a.ok) << Codes(a);
    EXPECT_EQ(a.plan.nodes[0].speedPermille, 1500);
    EXPECT_EQ(a.plan.nodes[0].lifeTicks, 120) << "900 dm at 450 dm/s = 2 s";
    EXPECT_EQ(a.plan.steps[0].costTenths, 195) << "100 x 1.3 = 130, x 1.5";
    EXPECT_EQ(Compile("g1/rt,bo,bu/0.0-1,1.0-2").plan.nodes[0].speedPermille, 1000);
    const Result b = Compile("g1/rt,ar,br,bu/0.0-1,1.0-2,2.0-3");
    ASSERT_TRUE(b.ok) << Codes(b);
    EXPECT_EQ(b.plan.nodes[0].areaAdd, 4);
    EXPECT_EQ(b.plan.steps[0].costTenths, 214) << "110 x 1.3 = 143, x 1.5";
    EXPECT_NE(SpellPlan_Dump(b.plan).find("area=4"), std::string::npos);
    const Result c = Compile("g1/rt,pi,fl,bo,bu/0.0-1,1.0-2,2.0-3,3.0-4");   // (#2899) pierce and flat
    ASSERT_TRUE(c.ok) << Codes(c);
    EXPECT_EQ(c.plan.nodes[0].pierce, 1);
    EXPECT_TRUE(c.plan.nodes[0].flat);
    EXPECT_EQ(c.plan.steps[0].costTenths, 231) << "100 x 1.4 x 1.1 = 154, x 1.5";
    EXPECT_FALSE(Compile("g1/rt,bo,bu/0.0-1,1.0-2").plan.nodes[0].flat);
    const Result e = Compile("g1/rt,bn,bo,bu,eb,se,he/0.0-1,1.0-2,2.0-3,2.1-4,4.0-5,5.0-6");   // (#2786, #2899) bounce and each_bounce
    ASSERT_TRUE(e.ok) << Codes(e);
    EXPECT_EQ(e.plan.nodes[0].bounces, 2);
    ASSERT_EQ(e.plan.nodes[0].triggers.size(), 2u);
    EXPECT_EQ(e.plan.nodes[0].triggers[0].bounceIdx, 1);
    EXPECT_EQ(e.plan.nodes[0].triggers[1].bounceIdx, 2);
    EXPECT_EQ(e.plan.nodes.size(), 3u) << "the bolt and one payload a bounce";
    const Result sc = Compile("g1/rt,sg,cn,bo,bu/0.0-1,1.0-2,2.0-3,3.0-4");   // (#2900) seek and chain
    ASSERT_TRUE(sc.ok) << Codes(sc);
    EXPECT_EQ(sc.plan.nodes[0].seekM, 12);
    EXPECT_EQ(sc.plan.nodes[0].chain, 2);
    EXPECT_EQ(Compile("g1/rt,bo,bu/0.0-1,1.0-2").plan.nodes[0].seekM, 0);
    EXPECT_FALSE(Compile("g1/rt,bo,bu,eb,se,he/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5").ok) << "each bounce needs a Bounce on the bolt";
    const Result d = Compile("g1/rt,du,to,li/0.0-1,1.0-2,2.0-3");   // (#2899) duration
    ASSERT_TRUE(d.ok) << Codes(d);
    EXPECT_EQ(d.plan.nodes[0].durationPermille, 1500);
    EXPECT_EQ(d.plan.steps[0].costTenths, 90) << "(20 + 30) x 1.2 = 60, x 1.5";
    EXPECT_EQ(Compile("g1/rt,to,li/0.0-1,1.0-2").plan.nodes[0].durationPermille, 1000);
}

TEST(SpellCompile, BurstAndTouchHaveNoLife) {
    LoadAll();
    BoltAndBurstRows rows;
    const Result a = Compile("g1/rt,br,bu/0.0-1,1.0-2");
    ASSERT_TRUE(a.ok) << Codes(a);
    EXPECT_EQ(a.plan.steps[0].costTenths, 165) << "(50 + 60) x 1.5";
    EXPECT_EQ(a.plan.nodes[0].lifeTicks, 0);
    const Result b = Compile("g1/rt,rg,br,bu/0.0-1,1.0-2,2.0-3");
    ASSERT_TRUE(b.ok) << Codes(b);
    EXPECT_EQ(b.plan.steps[0].costTenths, 214) << "110 x 1.3 = 143, x 1.5";
    EXPECT_EQ(b.plan.nodes[0].reachDm, 60);
    EXPECT_EQ(Compile("g1/rt,to,bu/0.0-1,1.0-2").plan.nodes[0].lifeTicks, 0);
}

TEST(SpellCompile, BoltPayloadStartsWhenTheBoltEnds) {
    LoadAll();
    BoltAndBurstRows rows;
    const Result hit = Compile("g1/rt,bo,bu,oh,se,he/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5");
    ASSERT_TRUE(hit.ok) << Codes(hit);
    EXPECT_EQ(hit.plan.steps[0].costTenths, 298) << "150 + (10 + 80) x 1.1 x 1.5 = 148";
    EXPECT_EQ(hit.plan.steps[0].lastTick, 180);
    const Result later = Compile("g1/rt,bo,bu,af:50,bo,bu/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5");
    ASSERT_TRUE(later.ok) << Codes(later);
    EXPECT_EQ(later.plan.steps[0].costTenths, 315);
    EXPECT_EQ(later.plan.steps[0].lastTick, 660) << "180 flight + 300 (After 5 s) + 180 for the second bolt";
}

TEST(SpellCompile, TwoRangedBoltsAreTooSlow) {
    LoadAll();
    BoltAndBurstRows rows;
    const Result r = Compile("g1/rt,rg,rg,bo,bu,af:50,bo,bu/0.0-1,1.0-2,2.0-3,3.0-4,3.1-5,5.0-6,6.0-7");
    EXPECT_FALSE(r.ok);
    EXPECT_TRUE(Has(r, SpellError::TooSlow)) << Codes(r);
    EXPECT_EQ(Compile("g1/rt,rg,rg,bo,bu/0.0-1,1.0-2,2.0-3,3.0-4").plan.nodes[0].lifeTicks, 405) << "2025 dm";
}

TEST(SpellCompile, BurstTakesNoOnHitAndABoltMayHeal) {
    LoadAll();
    BoltAndBurstRows rows;
    EXPECT_TRUE(Has(Compile("g1/rt,br,bu,oh,se,he/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5"), SpellError::TriggerCarrier));
    const Result r = Compile("g1/rt,bo,he/0.0-1,1.0-2");
    ASSERT_TRUE(r.ok) << Codes(r);
    EXPECT_EQ(r.plan.steps[0].costTenths, 180);
}

TEST(SpellCompile, ModifiersDoNotCrossATrigger) {   // (#3695, user 2026-12-11) each trigger starts a fresh shot state
    LoadAll();
    BoltAndBurstRows rows;
    const Result r = Compile("g1/rt,pw,rg,bo,bu,oh,br,bu/0.0-1,1.0-2,2.0-3,3.0-4,3.1-5,5.0-6,6.0-7");
    ASSERT_TRUE(r.ok) << Codes(r);
    ASSERT_EQ(r.plan.nodes.size(), 2u);
    EXPECT_EQ(std::string(SpellTokens_All()[r.plan.nodes[0].carrier].code), "bo");
    EXPECT_EQ(r.plan.nodes[0].mods.size(), 2u) << "the bolt wears the modifiers";
    EXPECT_EQ(r.plan.nodes[0].powerPermille, 1500);
    EXPECT_EQ(r.plan.nodes[1].parent, 0);
    EXPECT_EQ(std::string(SpellTokens_All()[r.plan.nodes[1].carrier].code), "br");
    EXPECT_TRUE(r.plan.nodes[1].mods.empty()) << "the on_hit payload starts a fresh shot state";
    EXPECT_EQ(r.plan.nodes[1].powerPermille, 1000);
    EXPECT_EQ(r.plan.nodes[1].reachDm, 40) << "the burst keeps its own reach, unmodified";
}

// (#2820; decisions.md 2026-11-30, question 6) The shipped touch finds players, so Touch -> Heal on a friend is legal.
TEST(SpellCompile, ATouchMayHeal) {
    LoadAll();
    const Result r = Compile("g1/rt,to,he/0.0-1,1.0-2");
    ASSERT_TRUE(r.ok) << Codes(r);
    EXPECT_FALSE(Has(r, SpellError::NoTarget));
    EXPECT_EQ(r.plan.steps[0].costTenths, 150) << "(20 + 80) x 1.5";
    EXPECT_TRUE(Has(Compile("g1/rt,se,bu/0.0-1,1.0-2"), SpellError::NoTarget)) << "Self -> Burn is still the example of no target";
}

TEST(SpellCompile, DumpShowsLifeAndDescribeNamesTheShape) {
    LoadAll();
    BoltAndBurstRows rows;
    const Result a = Compile("g1/rt,bo,bu/0.0-1,1.0-2");
    ASSERT_TRUE(a.ok) << Codes(a);
    EXPECT_NE(SpellPlan_Dump(a.plan).find(" life=180"), std::string::npos);
    EXPECT_EQ(SpellPlan_Describe(a.plan, 0).find("Bolt 90 m: Burn"), 0u) << SpellPlan_Describe(a.plan, 0);
    const Result t = Compile("g1/rt,to,bu/0.0-1,1.0-2");
    EXPECT_EQ(SpellPlan_Dump(t.plan).find("life="), std::string::npos) << "the phase 1 golden strings stay";
    EXPECT_EQ(SpellPlan_Describe(t.plan, 0).find("Touch 3.0 m: Burn"), 0u) << SpellPlan_Describe(t.plan, 0);
}

TEST(SpellCompile, AnIfSharedByTwoStepsIsPricedInEach) {   // (#2816; found by the fuzz below)
    LoadAll();
    const Result r = Compile("g1/rt,ic,to,ch/0.0-1,0.4-1,1.0-2,2.0-3");   // root pins 0 and 4 -> If creature -> Touch Chill
    ASSERT_TRUE(r.ok) << Codes(r);
    ASSERT_EQ(r.plan.steps.size(), 2u);
    EXPECT_EQ(r.plan.ifs.size(), 2u) << "one if a step";
    for (const PlanStep& st : r.plan.steps) {
        EXPECT_EQ(st.costTenths, 120) << "(20 + 60) x 1.5 in each step";
        EXPECT_EQ(st.casts, 1);
    }
}

// ---- (#2898, #2899, #2901; phase 3, PR 3A) pulse, on_end, split and the orb ----
TEST(SpellCompile, PulseExpandsItsPayloadFourTimesFifteenTicksApart) {
    LoadAll();
    const Result r = Compile("g1/rt,bo,bu,pu,br,ch/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5");   // Bolt Burn; pulse: Burst Chill
    ASSERT_TRUE(r.ok) << Codes(r);
    ASSERT_EQ(r.plan.nodes.size(), 5u) << "the bolt and four bursts";
    ASSERT_EQ(r.plan.nodes[0].triggers.size(), 4u);
    for (int k = 0; k < 4; ++k) {
        const PlanTrigger& t = r.plan.nodes[0].triggers[k];
        EXPECT_EQ(t.pulseTick, 15 * (k + 1));
        ASSERT_EQ(t.children.size(), 1u);
        EXPECT_EQ(t.children[0], k + 1);
        EXPECT_EQ(r.plan.nodes[k + 1].parent, 0);
        EXPECT_EQ(r.plan.nodes[k + 1].costTenths, 181) << "(50 + 60) x 1.1 = 121, x 1.5 = 181 (181.5 floored)";
    }
    EXPECT_EQ(r.plan.steps[0].costTenths, 874) << "150 + 4 x 181";
    EXPECT_EQ(r.plan.steps[0].casts, 5);
    EXPECT_EQ(r.plan.steps[0].lastTick, 180) << "the bursts are over before the bolt is";
    EXPECT_EQ(SpellPlan_Price(r.plan, 0, 0, {}), 724);
    const std::string d = SpellPlan_Describe(r.plan, 0);
    EXPECT_NE(d.find("Pulse x4: Burst 4.0 m: Chill"), std::string::npos) << d;
    EXPECT_EQ(d.find("Burst"), d.rfind("Burst")) << "said once, not four times: " << d;
}

TEST(SpellCompile, APulsedPayloadIsTimedFromTheLaunch) {
    LoadAll();
    const Result r = Compile("g1/rt,bo,bu,pu,bo,ch/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5");   // Bolt Burn; pulse: Bolt Chill
    ASSERT_TRUE(r.ok) << Codes(r);
    EXPECT_EQ(r.plan.steps[0].costTenths, 810) << "150 + 4 x 165";
    EXPECT_EQ(r.plan.steps[0].lastTick, 240) << "the last pulse at 60, and its bolt flies 180";
}

TEST(SpellCompile, PulseCountsAgainstTheFocusAndNeedsAFlight) {
    LoadAll();
    const Result wand = Compile("g1/rt,bo,bu,pu,br,ch/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5", "wand");
    EXPECT_FALSE(wand.ok);
    EXPECT_TRUE(Has(wand, SpellError::TooManyCasts)) << "five on a wand that holds four: " << Codes(wand);
    EXPECT_TRUE(Has(Compile("g1/rt,to,bu,pu,br,ch/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5"), SpellError::TriggerCarrier)) << "a touch does not fly";
    EXPECT_TRUE(Has(Compile("g1/rt,bo,bu,pu/0.0-1,1.0-2,1.1-3"), SpellError::EmptyTrigger));
}

TEST(SpellCompile, OnEndHoldsOnePayloadOnAFlight) {
    LoadAll();
    const Result r = Compile("g1/rt,bo,bu,oe,br,ch/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5");   // Bolt Burn; on end: Burst Chill
    ASSERT_TRUE(r.ok) << Codes(r);
    ASSERT_EQ(r.plan.nodes.size(), 2u);
    ASSERT_EQ(r.plan.nodes[0].triggers.size(), 1u);
    EXPECT_EQ(r.plan.nodes[0].triggers[0].token, SpellTokens_Find("on_end"));
    EXPECT_EQ(r.plan.nodes[0].triggers[0].pulseTick, 0);
    EXPECT_EQ(r.plan.steps[0].costTenths, 331) << "150 + 181";
    EXPECT_EQ(r.plan.steps[0].lastTick, 180);
    EXPECT_TRUE(Has(Compile("g1/rt,br,bu,oe,se,he/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5"), SpellError::TriggerCarrier)) << "a burst has no flight to end";
    EXPECT_TRUE(Has(Compile("g1/rt,to,bu,oe,se,he/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5"), SpellError::TriggerCarrier));
}

TEST(SpellCompile, SplitCastsThreeInAFan) {
    LoadAll();
    const Result r = Compile("g1/rt,sp,bo,bu/0.0-1,1.0-2,2.0-3");
    ASSERT_TRUE(r.ok) << Codes(r);
    ASSERT_EQ(r.plan.nodes.size(), 3u);
    EXPECT_EQ(r.plan.nodes[0].yawTenths, -100);
    EXPECT_EQ(r.plan.nodes[1].yawTenths, 0);
    EXPECT_EQ(r.plan.nodes[2].yawTenths, 100);
    EXPECT_EQ(r.plan.steps[0].fire.size(), 3u);
    EXPECT_EQ(r.plan.steps[0].costTenths, 450) << "three bolts at 150";
    EXPECT_EQ(r.plan.steps[0].casts, 3);
    EXPECT_NE(SpellPlan_Dump(r.plan).find(" yaw=-100"), std::string::npos) << SpellPlan_Dump(r.plan);
    EXPECT_EQ(SpellPlan_Dump(Compile("g1/rt,bo,bu/0.0-1,1.0-2").plan).find("yaw="), std::string::npos) << "the older golden strings stay";

    const Result nine = Compile("g1/rt,sp,sp,bo,bu/0.0-1,1.0-2,2.0-3,3.0-4", "staff", 5000);   // (a pool that holds 9 x 150)
    ASSERT_TRUE(nine.ok) << Codes(nine);
    ASSERT_EQ(nine.plan.nodes.size(), 9u) << "a split of a split";
    EXPECT_EQ(nine.plan.nodes[0].yawTenths, -200);
    EXPECT_EQ(nine.plan.nodes[8].yawTenths, 200);
    const Result wand = Compile("g1/rt,sp,sp,bo,bu/0.0-1,1.0-2,2.0-3,3.0-4", "wand");
    EXPECT_TRUE(Has(wand, SpellError::TooManyCasts)) << "nine on a wand: " << Codes(wand);
    EXPECT_TRUE(Has(Compile("g1/rt,sp/0.0-1"), SpellError::DanglingModifier));
    const Result self = Compile("g1/rt,sp,se,he/0.0-1,1.0-2,2.0-3");
    ASSERT_TRUE(self.ok) << Codes(self);
    const SpellIssue* w = Find(self, SpellError::NoUse);
    ASSERT_NE(w, nullptr) << "a fan of selves is one self three times";
    EXPECT_TRUE(w->warning);
}

TEST(SpellCompile, ASplitInAPayloadFansFromItsOwnScope) {
    LoadAll();
    const Result r = Compile("g1/rt,sp,bo,bu,oe,sp,bo,ch/0.0-1,1.0-2,2.0-3,2.1-4,4.0-5,5.0-6,6.0-7", "scepter", 5000);
    ASSERT_TRUE(r.ok) << Codes(r);
    ASSERT_EQ(r.plan.nodes.size(), 12u) << "three bolts, each ending in three";
    EXPECT_EQ(r.plan.nodes[0].yawTenths, -100);
    EXPECT_EQ(r.plan.nodes[1].yawTenths, -100) << "the payload's fan does not inherit its carrier's turn";
    EXPECT_EQ(r.plan.nodes[3].yawTenths, 100);
}

TEST(SpellCompile, OrbIsSlowAndLivesSixSeconds) {
    LoadAll();
    const Result r = Compile("g1/rt,ob,bu/0.0-1,1.0-2");
    ASSERT_TRUE(r.ok) << Codes(r);
    EXPECT_EQ(r.plan.steps[0].costTenths, 180) << "(60 + 60) x 1.5";
    EXPECT_EQ(r.plan.nodes[0].reachDm, 120);
    EXPECT_EQ(r.plan.nodes[0].lifeTicks, 360) << "12 m at 2 m/s";
    EXPECT_EQ(SpellPlan_Describe(r.plan, 0).find("Orb 12 m: Burn"), 0u) << SpellPlan_Describe(r.plan, 0);
    const Result p = Compile("g1/rt,ob,bu,pu,br,ch,oh,se,he/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5,1.1-6,6.0-7,7.0-8", "scepter", 5000);
    ASSERT_TRUE(p.ok) << "an orb takes a pulse and an on hit: " << Codes(p);
    EXPECT_EQ(p.plan.nodes[0].triggers.size(), 5u);
}

// Random graphs: the compiler never crashes, and a plan it accepts keeps every promise the caps make.
TEST(SpellCompileFuzz, RandomGraphsNeverCrashAndAcceptedPlansHoldTheirCaps) {
    LoadAll();
    uint32_t seed = 0xC0FFEEu;
    auto rnd = [&](int n) { seed = seed * 1664525u + 1013904223u; return (int)((seed >> 8) % (uint32_t)n); };
    const int tokens = (int)SpellTokens_All().size();
    const int iterations = getenv("RAYLIBGAME_FUZZ_LONG") ? 100000 : 20000;
    int accepted = 0;
    for (int it = 0; it < iterations; ++it) {
        SpellGraph g;
        GraphNode root; root.token = SpellTokens_Root(); g.nodes.push_back(root);
        const int n = 1 + rnd(it % 2 ? 6 : 17);   // small graphs are valid more often, big ones hit the caps
        for (int i = 1; i <= n; ++i) {
            // Mostly well-typed: pick the parent and one of its pins, then a part that pin takes; one in eight is pure noise.
            const int parent = rnd(i);
            const SpellToken& pt = SpellTokens_All()[g.nodes[parent].token];
            int pin = 0, want = 0;   // want: 0 Flow, 1 Deliver, 2 Event
            if (pt.cls == TokenClass::Root) pin = rnd(8);
            else if (pt.cls == TokenClass::Multi) pin = rnd(pt.outs);
            else if (pt.cls == TokenClass::Carrier) { pin = rnd(2); want = pin ? 2 : 1; }
            else if (pt.cls == TokenClass::Control && pt.cond != SpellCond::None) pin = rnd(2);
            GraphNode nd; nd.token = rnd(tokens);
            for (int tries = 0; tries < 40 && rnd(8) != 0; ++tries) {
                const TokenClass c = SpellTokens_All()[nd.token].cls;
                const int have = c == TokenClass::Effect ? 1 : c == TokenClass::Trigger ? 2 : c == TokenClass::Root ? 3 : 0;
                if (have == want) break;
                nd.token = rnd(tokens);
            }
            if (SpellTokens_All()[nd.token].cls == TokenClass::Root) nd.token = SpellTokens_Find("touch");
            if (SpellTokens_All()[nd.token].hasParam && rnd(2)) nd.param = SpellTokens_All()[nd.token].paramMin + rnd(SpellTokens_All()[nd.token].paramMax - SpellTokens_All()[nd.token].paramMin + 1);
            g.nodes.push_back(nd);
            g.wires.push_back({ parent, pin, i });
            if (rnd(16) == 0) g.wires.push_back({ rnd(i), rnd(8), 1 + rnd(n) });   // sometimes a stray wire, even a loop
        }
        const FocusType& f = Foci_Types()[rnd((int)Foci_Types().size())];
        const Result r = Compile(g, f);
        if (!r.ok) continue;
        ++accepted;
        for (const PlanStep& st : r.plan.steps) {
            ASSERT_LE(st.count, f.maxExpanded);
            ASSERT_LE(st.lastTick, kSpellMaxTicks);
            ASSERT_GE(st.costTenths, 1) << SpellGraph_Text(g) << " on " << f.id << "\n" << SpellPlan_Dump(r.plan);
            ASSERT_LE(st.costTenths, 1000);
            std::vector<int8_t> d(r.plan.ifs.size());
            for (auto& v : d) v = (int8_t)(rnd(3) - 1);
            ASSERT_LE(SpellPlan_Price(r.plan, (int)(&st - &r.plan.steps[0]), -1, d), st.costTenths);
        }
        for (int i = 0; i < (int)r.plan.nodes.size(); ++i) {
            ASSERT_LT(r.plan.nodes[i].parent, i) << "a parent is expanded before what it holds";
            ASSERT_LE(r.plan.nodes[i].depth, f.maxDepth);
            ASSERT_GE(r.plan.nodes[i].costTenths, 1);
        }
        const SpellGraph again = Graph(SpellGraph_Text(g).c_str());
        const Result r2 = Compile(again, f);
        ASSERT_TRUE(r2.ok);
        ASSERT_EQ(SpellPlan_Dump(r.plan), SpellPlan_Dump(r2.plan)) << "compiling the canonical text gives the same plan";
    }
    EXPECT_GT(accepted, iterations / 500) << "the generator should reach valid spells often enough to mean something";
}
#endif
