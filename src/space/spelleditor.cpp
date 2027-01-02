#include "spelleditor.h"

#include "spellcast.h"
#include "spellstyle.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <tuple>

namespace {
const SpellToken* TokOf(const SpellGraph& g, int node) {
    if (node < 0 || node >= (int)g.nodes.size()) return nullptr;
    const int t = g.nodes[node].token;
    const auto& all = SpellTokens_All();
    return t >= 0 && t < (int)all.size() ? &all[t] : nullptr;
}
float HeightOf(const SpellGraph& g, int node) { const SpellToken* t = TokOf(g, node); return t ? SpellEditor_NodeHeight(*t) : kEditorNodeH; }

bool Overlap(const SpellGraph& g, int a, int b) {
    const GraphNode& p = g.nodes[a]; const GraphNode& q = g.nodes[b];
    return p.x < q.x + kEditorNodeW && q.x < p.x + kEditorNodeW && p.y < q.y + HeightOf(g, b) && q.y < p.y + HeightOf(g, a);
}

float SegDist(float px, float py, float ax, float ay, float bx, float by) {
    const float dx = bx - ax, dy = by - ay, len2 = dx * dx + dy * dy;
    float t = len2 > 0.0f ? ((px - ax) * dx + (py - ay) * dy) / len2 : 0.0f;
    t = std::clamp(t, 0.0f, 1.0f);
    const float cx = ax + dx * t - px, cy = ay + dy * t - py;
    return std::sqrt(cx * cx + cy * cy);
}

std::string F(const char* f, double a) { char b[64]; snprintf(b, sizeof(b), f, a); return b; }
// A tenth-rounded amount: "31.6".
std::string Tenth(double v) { return F("%.1f", std::floor(v * 10.0 + 0.5) / 10.0); }
// Whole numbers without a fraction ("0", "5"), others to a tenth ("7.9").
std::string Short(double v) { return std::fabs(v - std::round(v)) < 0.05 ? F("%.0f", v) : F("%.1f", v); }

std::map<std::tuple<std::string, uint32_t, int>, SpellDraft>& Drafts() { static std::map<std::tuple<std::string, uint32_t, int>, SpellDraft> d; return d; }
}

// ---- Pins ----

PinKind SpellEditor_OutKind(const SpellToken& t, int pin) {
    if (pin < 0 || pin >= SpellEditor_OutPins(t)) return PinKind::None;
    if (t.cls == TokenClass::Carrier) return pin == 0 ? PinKind::Deliver : PinKind::Event;
    return PinKind::Flow;
}

PinKind SpellEditor_InKind(const SpellToken& t) {
    switch (t.cls) {
        case TokenClass::Root: return PinKind::None;
        case TokenClass::Effect: return PinKind::Deliver;
        case TokenClass::Trigger: return PinKind::Event;
        default: return PinKind::Flow;
    }
}

int SpellEditor_OutPins(const SpellToken& t) {
    switch (t.cls) {
        case TokenClass::Root: return kGraphMaxPins;
        case TokenClass::Modifier: return 1;
        case TokenClass::Multi: return std::clamp(t.outs, 1, kGraphMaxPins);
        case TokenClass::Control: return t.cond != SpellCond::None ? 2 : t.id == "echo" ? 0 : 1;   // (the compiler's rule: echo ends a path)
        case TokenClass::Carrier: return 2;
        case TokenClass::Trigger: return 1;
        case TokenClass::Effect: return 0;
    }
    return 0;
}

// ---- Geometry ----

float SpellEditor_NodeHeight(const SpellToken& t) { return std::max(kEditorNodeH, std::ceil(SpellEditor_OutPins(t) * kEditorPinStep)); }

void SpellEditor_InPin(const SpellGraph& g, int node, float& x, float& y) {
    x = y = 0.0f;
    if (node < 0 || node >= (int)g.nodes.size()) return;
    x = (float)g.nodes[node].x;
    y = (float)g.nodes[node].y + HeightOf(g, node) * 0.5f;
}

void SpellEditor_OutPin(const SpellGraph& g, int node, int pin, float& x, float& y) {
    x = y = 0.0f;
    const SpellToken* t = TokOf(g, node);
    if (!t) return;
    const int n = std::max(1, SpellEditor_OutPins(*t));
    x = (float)g.nodes[node].x + kEditorNodeW;
    y = (float)g.nodes[node].y + SpellEditor_NodeHeight(*t) * 0.5f + ((float)pin - (float)(n - 1) * 0.5f) * kEditorPinStep;
}

void SpellEditor_Curve(float x0, float y0, float x1, float y1, float pts[8]) {
    const float h = std::max(SpellStyle::kWireTangentMin, SpellStyle::kWireTangent * std::fabs(x1 - x0));
    pts[0] = x0; pts[1] = y0; pts[2] = x0 + h; pts[3] = y0; pts[4] = x1 - h; pts[5] = y1; pts[6] = x1; pts[7] = y1;
}

void SpellEditor_WireCurve(const SpellGraph& g, int wire, float pts[8]) {
    for (int i = 0; i < 8; ++i) pts[i] = 0.0f;
    if (wire < 0 || wire >= (int)g.wires.size()) return;
    float x0, y0, x1, y1;
    SpellEditor_OutPin(g, g.wires[wire].from, g.wires[wire].pin, x0, y0);
    SpellEditor_InPin(g, g.wires[wire].to, x1, y1);
    SpellEditor_Curve(x0, y0, x1, y1, pts);
}

void SpellEditor_CurvePoint(const float p[8], float t, float& x, float& y) {
    const float u = 1.0f - t, a = u * u * u, b = 3 * u * u * t, c = 3 * u * t * t, d = t * t * t;
    x = a * p[0] + b * p[2] + c * p[4] + d * p[6];
    y = a * p[1] + b * p[3] + c * p[5] + d * p[7];
}

EditorHit SpellEditor_HitTest(const SpellGraph& g, float x, float y) {
    EditorHit h;
    const int n = (int)g.nodes.size();
    for (int i = n - 1; i >= 0; --i) {
        const SpellToken* t = TokOf(g, i);
        if (!t) continue;
        float px, py;
        for (int p = 0; p < SpellEditor_OutPins(*t); ++p) {
            SpellEditor_OutPin(g, i, p, px, py);
            if (std::hypot(px - x, py - y) <= kEditorPinHit) { h.kind = EditorHit::OutPin; h.node = i; h.pin = p; return h; }
        }
        if (SpellEditor_InKind(*t) != PinKind::None) {
            SpellEditor_InPin(g, i, px, py);
            if (std::hypot(px - x, py - y) <= kEditorPinHit) { h.kind = EditorHit::InPin; h.node = i; return h; }
        }
    }
    for (int i = n - 1; i >= 0; --i) {
        const GraphNode& nd = g.nodes[i];
        if (x >= nd.x && x <= nd.x + kEditorNodeW && y >= nd.y && y <= nd.y + HeightOf(g, i)) { h.kind = EditorHit::Node; h.node = i; return h; }
    }
    for (int w = (int)g.wires.size() - 1; w >= 0; --w) {
        float pts[8];
        SpellEditor_WireCurve(g, w, pts);
        float ax = pts[0], ay = pts[1];
        for (int s = 1; s <= kEditorWireSamples; ++s) {
            float bx, by;
            SpellEditor_CurvePoint(pts, (float)s / kEditorWireSamples, bx, by);
            if (SegDist(x, y, ax, ay, bx, by) <= kEditorWireHit) { h.kind = EditorHit::Wire; h.wire = w; return h; }
            ax = bx; ay = by;
        }
    }
    return h;
}

// ---- Edits ----

int SpellEditor_Snap(float cells) {
    if (!(cells == cells)) return 0;   // NaN
    return (int)std::clamp(std::floor(cells + 0.5f), 0.0f, (float)kGraphMaxCell);
}

bool SpellEditor_MoveNode(SpellGraph& g, int node, float x, float y) {
    if (node < 0 || node >= (int)g.nodes.size()) return false;
    const int nx = SpellEditor_Snap(x), ny = SpellEditor_Snap(y);
    if (g.nodes[node].x == nx && g.nodes[node].y == ny) return false;
    g.nodes[node].x = nx; g.nodes[node].y = ny;
    return true;
}

int SpellEditor_AddNode(SpellGraph& g, int token, float x, float y) {
    const auto& all = SpellTokens_All();
    if (token < 0 || token >= (int)all.size() || all[token].cls == TokenClass::Root || (int)g.nodes.size() >= kGraphMaxNodes) return -1;
    GraphNode n;
    n.token = token;
    n.param = all[token].hasParam ? all[token].paramDefault : 0;
    n.x = SpellEditor_Snap(x - kEditorNodeW * 0.5f);
    n.y = SpellEditor_Snap(y - SpellEditor_NodeHeight(all[token]) * 0.5f);
    g.nodes.push_back(n);
    return (int)g.nodes.size() - 1;
}

bool SpellEditor_DeleteNode(SpellGraph& g, int node) {
    if (node <= 0 || node >= (int)g.nodes.size()) return false;   // node 0 is the root
    g.wires.erase(std::remove_if(g.wires.begin(), g.wires.end(), [&](const GraphWire& w) { return w.from == node || w.to == node; }), g.wires.end());
    for (GraphWire& w : g.wires) { if (w.from > node) --w.from; if (w.to > node) --w.to; }
    g.nodes.erase(g.nodes.begin() + node);
    return true;
}

bool SpellEditor_DeleteWire(SpellGraph& g, int wire) {
    if (wire < 0 || wire >= (int)g.wires.size()) return false;
    g.wires.erase(g.wires.begin() + wire);
    return true;
}

WireCheck SpellEditor_CanWire(const SpellGraph& g, int from, int pin, int to) {
    const SpellToken* a = TokOf(g, from);
    const SpellToken* b = TokOf(g, to);
    if (!a || !b) return WireCheck::NoPin;
    const PinKind out = SpellEditor_OutKind(*a, pin);
    if (out == PinKind::None) return WireCheck::NoPin;
    if (from == to) return WireCheck::SameNode;
    if (SpellEditor_InKind(*b) != out) return WireCheck::WrongType;
    bool replaces = false;
    for (const GraphWire& w : g.wires) {
        if (w.from != from || w.pin != pin) continue;
        if (w.to == to) return WireCheck::Duplicate;
        replaces = true;
    }
    if ((int)g.wires.size() >= kGraphMaxWires && !(replaces && SpellEditor_OneWire(out))) return WireCheck::Full;
    return WireCheck::Ok;
}

bool SpellEditor_Connect(SpellGraph& g, int from, int pin, int to) {
    if (SpellEditor_CanWire(g, from, pin, to) != WireCheck::Ok) return false;
    if (SpellEditor_OneWire(SpellEditor_OutKind(*TokOf(g, from), pin)))
        g.wires.erase(std::remove_if(g.wires.begin(), g.wires.end(), [&](const GraphWire& w) { return w.from == from && w.pin == pin; }), g.wires.end());
    GraphWire w; w.from = from; w.pin = pin; w.to = to;
    g.wires.push_back(w);
    return true;
}

bool SpellEditor_SetParam(SpellGraph& g, int node, int value) {
    const SpellToken* t = TokOf(g, node);
    if (!t || !t->hasParam) return false;
    const int v = std::clamp(value, t->paramMin, t->paramMax);
    if (g.nodes[node].param == v) return false;
    g.nodes[node].param = v;
    return true;
}

// (#2917) Box select: every node whose rectangle overlaps the box (corners in any order, cells), in index order; the root too.
std::vector<int> SpellEditor_NodesInRect(const SpellGraph& g, float x0, float y0, float x1, float y1) {
    std::vector<int> out;
    if (x0 == x1 || y0 == y1) return out;   // a zero-area box selects nothing
    const float lo = std::min(x0, x1), hi = std::max(x0, x1);
    const float top = std::min(y0, y1), bot = std::max(y0, y1);
    for (int i = 0; i < (int)g.nodes.size(); ++i) {
        const float l = (float)g.nodes[i].x, r = l + kEditorNodeW;
        const float t = (float)g.nodes[i].y, b = t + HeightOf(g, i);
        if (l < hi && lo < r && t < bot && top < b) out.push_back(i);   // strict overlap on both axes
    }
    return out;
}

int SpellEditor_NeighbourNode(const SpellGraph& g, int from, int dx, int dy) {
    if (from < 0 || from >= (int)g.nodes.size()) return g.nodes.empty() ? -1 : 0;
    if (g.nodes[from].x < 0) return -1;
    int best = -1, bestScore = 0;
    for (int i = 0; i < (int)g.nodes.size(); ++i) {
        if (i == from || g.nodes[i].x < 0) continue;
        const int ex = g.nodes[i].x - g.nodes[from].x, ey = g.nodes[i].y - g.nodes[from].y;   // cells, top-left corners
        const int along = ex * dx + ey * dy, side = std::abs(ex * dy + ey * dx);               // cells: forward, and across it
        if (along <= 0 || side > along) continue;                                              // ahead only, and within 45 degrees
        const int score = along + 2 * side;                                                    // cells: a side cell costs twice
        if (best < 0 || score < bestScore) { best = i; bestScore = score; }
    }
    return best;
}

bool SpellEditor_MoveNodes(SpellGraph& g, const std::vector<int>& nodes, float dx, float dy) {
    int ix = (int)std::lround(dx), iy = (int)std::lround(dy);
    std::vector<int> idx;   // valid, unique indices
    for (int n : nodes) {
        if (n < 0 || n >= (int)g.nodes.size()) continue;   // skip out-of-range
        bool seen = false;
        for (int m : idx) if (m == n) seen = true;
        if (!seen) idx.push_back(n);
    }
    if (idx.empty()) return false;
    int minX = g.nodes[idx[0]].x, maxX = minX, minY = g.nodes[idx[0]].y, maxY = minY;
    for (int n : idx) {
        minX = std::min(minX, g.nodes[n].x); maxX = std::max(maxX, g.nodes[n].x);
        minY = std::min(minY, g.nodes[n].y); maxY = std::max(maxY, g.nodes[n].y);
    }
    ix = std::clamp(ix, -minX, kGraphMaxCell - maxX);   // cut so none leaves 0..255
    iy = std::clamp(iy, -minY, kGraphMaxCell - maxY);
    if (ix == 0 && iy == 0) return false;
    for (int n : idx) { g.nodes[n].x += ix; g.nodes[n].y += iy; }
    return true;
}

// (#2917) Deletes the nodes with their wires (the root stays); returns how many were deleted.
int SpellEditor_DeleteNodes(SpellGraph& g, const std::vector<int>& nodes) {
    std::vector<int> idx = nodes;
    std::sort(idx.begin(), idx.end(), [](int a, int b) { return a > b; });   // descending: later indices go first
    idx.erase(std::unique(idx.begin(), idx.end()), idx.end());
    int n = 0;
    for (int i : idx) if (SpellEditor_DeleteNode(g, i)) ++n;   // DeleteNode refuses node 0, so the root stays
    return n;
}

void SpellEditor_Layout(SpellGraph& g) {
    const int n = (int)g.nodes.size();
    if (n == 0) return;
    // Columns: the distance from the root along the wires; parts nothing leads to go one column past the root.
    std::vector<int> depth(n, -1);
    std::vector<int> queue = { 0 };
    depth[0] = 0;
    for (size_t q = 0; q < queue.size(); ++q)
        for (const GraphWire& w : g.wires)
            if (w.from == queue[q] && w.to >= 0 && w.to < n && depth[w.to] < 0) { depth[w.to] = depth[queue[q]] + 1; queue.push_back(w.to); }
    for (int i = 0; i < n; ++i) {
        if (g.nodes[i].x >= 0) continue;
        if (i == 0) { g.nodes[0].x = 1; g.nodes[0].y = 4; continue; }
        const int col = depth[i] < 0 ? 1 : depth[i];
        g.nodes[i].x = std::min(kGraphMaxCell, 1 + col * ((int)kEditorNodeW + 2));
        g.nodes[i].y = 4;
        // down the column until it is clear of every node placed so far
        for (bool clear = false; !clear && g.nodes[i].y < kGraphMaxCell;) {
            clear = true;
            for (int j = 0; j < n && clear; ++j)
                if (j != i && g.nodes[j].x >= 0 && Overlap(g, i, j)) { g.nodes[i].y = std::min(kGraphMaxCell, g.nodes[j].y + (int)HeightOf(g, j) + 1); clear = false; }
        }
    }
}

const std::vector<SpellTemplate>& SpellEditor_Templates() {
    static const std::vector<SpellTemplate> templates = {
        { "Burning touch", "g1/rt@1_4,to@11_4,bu@21_4/0.0-1,1.0-2" },
        { "Self heal", "g1/rt@1_4,se@11_4,he@21_4/0.0-1,1.0-2" },
        { "Frost bolt", "g1/rt@1_4,bo@11_4,ch@21_4/0.0-1,1.0-2" },
    };
    return templates;
}

SpellGraph SpellEditor_FromProgram(const std::string& program) {
    SpellGraph g;
    if (program.empty() || !SpellGraph_Parse(program, g) || g.nodes.empty()) {
        g = SpellGraph();
        GraphNode root; root.token = SpellTokens_Root(); root.x = 1; root.y = 4;
        g.nodes.push_back(root);
        return g;
    }
    // GUESS (#2598): positions written before the node was 9 cells wide overlap (the starter's parts are 7 apart). A program
    // whose nodes overlap is laid out afresh when opened; it counts as unchanged until the user edits it.
    bool overlap = false;
    for (int i = 0; i < (int)g.nodes.size() && !overlap; ++i)
        for (int j = i + 1; j < (int)g.nodes.size() && !overlap; ++j)
            overlap = g.nodes[i].x >= 0 && g.nodes[j].x >= 0 && Overlap(g, i, j);
    if (overlap) for (GraphNode& nd : g.nodes) nd.x = nd.y = -1;
    SpellEditor_Layout(g);
    return g;
}

std::string SpellEditor_ProgramText(const SpellGraph& g) { return g.nodes.size() <= 1 && g.wires.empty() ? std::string() : SpellGraph_Text(g); }

bool SpellEditor_InsertGraph(SpellGraph& dest, const SpellGraph& source, std::string* why) {
    auto refuse = [&](const char* msg) { if (why) *why = msg; return false; };
    const auto& all = SpellTokens_All();
    auto isRoot = [&](const SpellGraph& g) { return !g.nodes.empty() && g.nodes[0].token >= 0 && g.nodes[0].token < (int)all.size() && all[g.nodes[0].token].cls == TokenClass::Root; };
    if (!isRoot(dest) || source.nodes.size() < 2 || !isRoot(source)) return refuse("This spell can't be read.");
    // Distinct source root pins, ascending, take dest's free root pins (0..7, no wire from 0) in ascending order.
    std::vector<int> srcPins;
    for (const GraphWire& w : source.wires) if (w.from == 0 && std::find(srcPins.begin(), srcPins.end(), w.pin) == srcPins.end()) srcPins.push_back(w.pin);
    std::sort(srcPins.begin(), srcPins.end());
    std::vector<int> freePins;
    for (int p = 0; p < kGraphMaxPins; ++p) { bool used = false; for (const GraphWire& w : dest.wires) if (w.from == 0 && w.pin == p) used = true; if (!used) freePins.push_back(p); }
    if (srcPins.size() > freePins.size()) return refuse("no free Cast pin for the inserted spell's steps.");
    std::map<int, int> pinMap;
    for (size_t i = 0; i < srcPins.size(); ++i) pinMap[srcPins[i]] = freePins[i];
    SpellGraph cand = dest;
    const int offset = (int)dest.nodes.size();
    for (size_t i = 1; i < source.nodes.size(); ++i) { GraphNode nd; nd.token = source.nodes[i].token; nd.param = source.nodes[i].param; nd.x = -1; nd.y = -1; cand.nodes.push_back(nd); }
    const int shift = offset - 1;   // source node i (i >= 1) lands at dest index i + shift: the source root is not copied
    for (const GraphWire& w : source.wires) {
        GraphWire nw;
        nw.from = w.from == 0 ? 0 : w.from + shift;
        nw.pin = w.from == 0 ? pinMap[w.pin] : w.pin;
        nw.to = w.to + shift;
        cand.wires.push_back(nw);
    }
    SpellEditor_Layout(cand);   // only the x<0 inserted nodes move; layout must precede the character check so "@x_y" counts
    if ((int)cand.nodes.size() > kGraphMaxNodes) return refuse("The inserted spell is too large for this spell: 32 parts at most.");
    if ((int)cand.wires.size() > kGraphMaxWires) return refuse("The inserted spell is too large for this spell: 64 wires at most.");
    if (SpellEditor_ProgramText(cand).size() > kGraphMaxChars) return refuse("The inserted spell is too large for this spell: 400 characters at most.");
    dest = cand;
    return true;
}

bool SpellEditor_Insert(SpellDraft& d, const std::string& program, std::string* why) {
    SpellGraph source = SpellEditor_FromProgram(program);
    if (source.nodes.size() <= 1) { if (why) *why = "This spell can't be read."; return false; }
    SpellGraph cand = d.graph;
    if (!SpellEditor_InsertGraph(cand, source, why)) return false;
    SpellEditor_Snapshot(d);
    d.graph = cand;
    return true;
}

std::vector<bool> SpellEditor_CycleWires(const SpellGraph& g) {
    const int n = (int)g.nodes.size();
    std::vector<bool> out(g.wires.size(), false);
    // reach[a][b]: b can be reached from a (n is at most 32)
    std::vector<std::vector<bool>> reach(n, std::vector<bool>(n, false));
    for (int s = 0; s < n; ++s) {
        std::vector<int> stack = { s };
        while (!stack.empty()) {
            const int u = stack.back(); stack.pop_back();
            for (const GraphWire& w : g.wires)
                if (w.from == u && w.to >= 0 && w.to < n && !reach[s][w.to]) { reach[s][w.to] = true; stack.push_back(w.to); }
        }
    }
    for (size_t w = 0; w < g.wires.size(); ++w) {
        const GraphWire& wr = g.wires[w];
        if (wr.from < 0 || wr.from >= n || wr.to < 0 || wr.to >= n) continue;
        out[w] = wr.from == wr.to || reach[wr.to][wr.from];
    }
    return out;
}

// ---- The check ----

EditorCheck SpellEditor_Check(const SpellGraph& g, const FocusType& focus, const std::vector<bool>* unlocked, int poolMaxTenths) {
    EditorCheck c;
    CompileInput in;
    in.graph = &g; in.focus = &focus; in.unlocked = unlocked; in.poolMaxTenths = poolMaxTenths;
    c.ok = Spell_Compile(in, c.plan, c.issues);
    if ((int)SpellGraph_Text(g).size() > kGraphMaxChars) {   // the host's parse would refuse it
        SpellIssue i; i.code = SpellError::TooLong; i.text = "This spell is too large to inscribe.";
        c.issues.insert(c.issues.begin(), i);
        c.ok = false;
    }
    std::stable_sort(c.issues.begin(), c.issues.end(), [](const SpellIssue& a, const SpellIssue& b) { return !a.warning && b.warning; });
    const int n = (int)g.nodes.size();
    c.nodeIssue.assign(n, -1);
    c.wireIssue.assign(g.wires.size(), -1);
    for (int i = 0; i < (int)c.issues.size(); ++i) {
        const SpellIssue& s = c.issues[i];
        if (s.warning) continue;
        if (s.wire >= 0 && s.wire < (int)c.wireIssue.size()) { if (c.wireIssue[s.wire] < 0) c.wireIssue[s.wire] = i; }
        else if (s.node >= 0 && s.node < n && c.nodeIssue[s.node] < 0) c.nodeIssue[s.node] = i;
    }
    c.cycleWire = SpellEditor_CycleWires(g);
    c.unreachable.assign(n, true);
    std::vector<int> stack;
    if (n > 0) { c.unreachable[0] = false; stack.push_back(0); }
    while (!stack.empty()) {
        const int u = stack.back(); stack.pop_back();
        for (const GraphWire& w : g.wires)
            if (w.from == u && w.to >= 0 && w.to < n && c.unreachable[w.to]) { c.unreachable[w.to] = false; stack.push_back(w.to); }
    }
    return c;
}

// ---- Texts ----

bool SpellEditor_StepTokens(const SpellPlan& p, int step, int& carrier, int& effect) {
    carrier = effect = -1;
    if (step < 0 || step >= (int)p.steps.size() || p.steps[step].fire.empty()) return false;
    const int i = p.steps[step].fire[0];
    if (i < 0 || i >= (int)p.nodes.size()) return false;
    carrier = p.nodes[i].carrier;
    if (!p.nodes[i].effects.empty()) effect = p.nodes[i].effects[0];
    return carrier >= 0;
}

std::string SpellEditor_AutoName(const SpellPlan& p, int step) {
    int carrier, effect;
    if (!SpellEditor_StepTokens(p, step, carrier, effect)) return "";
    const auto& all = SpellTokens_All();
    std::string s = carrier < (int)all.size() ? all[carrier].name : std::string();
    if (effect >= 0 && effect < (int)all.size()) s += " " + all[effect].name;
    return s;
}

int SpellEditor_MissRefundTenths(const SpellPlan& p, int step) {
    if (step < 0 || step >= (int)p.steps.size()) return 0;
    const PlanStep& st = p.steps[step];
    int sum = 0;
    for (int i = st.first; i < st.first + st.count; ++i)
        if (p.nodes[i].parent < 0) sum += SpellPlan_Price(p, step, i, std::vector<int8_t>());
    return sum;
}

std::string SpellEditor_StepLine(const SpellPlan& p, int step, float costFactor) {
    if (step < 0 || step >= (int)p.steps.size()) return "";
    const PlanStep& st = p.steps[step];
    const double cost = std::floor(st.costTenths / 10.0 * costFactor * 10.0 + 0.5) / 10.0;
    const double back = SpellEditor_MissRefundTenths(p, step) / 10.0 * costFactor;
    const double strain = (st.big ? cost * kCastStrainPerUnit : 0.0) + 5.0 * st.dissonancePairs;
    std::string s = "Step " + std::to_string(step + 1) + ": " + Tenth(cost) + " mana";
    if (back >= 0.05) s += " (" + Tenth(back) + " back on a miss)";
    s += ", " + std::to_string(st.casts) + (st.casts == 1 ? " cast" : " casts");
    s += ", wind-up " + F("%.2f", st.windupMs / 1000.0) + " s";
    s += ", strain " + Short(strain) + ", burden " + std::to_string(std::min(5, 2 * st.burdenNodes));
    return s;
}

namespace {
void CastTreeRows(const SpellPlan& p, int i, int depth, std::vector<CastRow>& rows) {
    rows.push_back(CastRow{ depth, SpellPlan_NodeText(p, i), p.nodes[i].graphNode });
    const auto& toks = SpellTokens_All();
    for (const PlanTrigger& t : p.nodes[i].triggers) {
        if (t.pulseTick > toks[t.token].pulseTicks || t.bounceIdx > 1) continue;   // (#2898) the later pulses and bounces repeat the first: said once
        rows.push_back(CastRow{ depth + 1, SpellPlan_TriggerText(p, i, t), -1 });
        for (int c : t.children) CastTreeRows(p, c, depth + 2, rows);
    }
}
}

std::vector<CastRow> SpellEditor_CastTree(const SpellPlan& p, int step) {
    std::vector<CastRow> rows;
    if (step < 0 || step >= (int)p.steps.size()) return rows;
    const PlanStep& st = p.steps[step];
    for (size_t k = 0; k < st.fire.size(); ++k) CastTreeRows(p, st.fire[k], 0, rows);
    return rows;
}

std::string SpellEditor_BudgetLine(const SpellGraph& g, const SpellPlan* plan, const FocusType& focus, float delayScale, float rechargeScale) {
    const int delayMs = (int)std::lround(focus.delayMs * delayScale), rechargeMs = (int)std::lround(focus.rechargeMs * rechargeScale);
    std::string casts = "-", depth = "-";
    if (plan) {
        int c = 0, d = 0;
        for (const PlanStep& st : plan->steps) c = std::max(c, st.count);
        for (const PlanNode& n : plan->nodes) d = std::max(d, n.depth);
        casts = std::to_string(c); depth = std::to_string(d);
    }
    return "Parts " + std::to_string(std::max(0, (int)g.nodes.size() - 1)) + "/" + std::to_string(focus.maxNodes) + ", casts " + casts + "/" +
           std::to_string(focus.maxExpanded) + ", depth " + depth + "/" + std::to_string(focus.maxDepth) + ", delay " + F("%g", delayMs / 1000.0) +
           " s, wait " + F("%g", std::max(delayMs, rechargeMs) / 1000.0) + " s";
}

SpellHudLine SpellEditor_HudLine(int slot, const SpellPlan* plan, int deckPos) {
    SpellHudLine h;
    h.text = std::to_string(slot + 1);
    if (!plan || plan->steps.empty()) { h.text += " (empty)"; return h; }
    h.steps = (int)plan->steps.size();
    h.next = deckPos >= 0 && deckPos < h.steps ? deckPos : 0;
    SpellEditor_StepTokens(*plan, h.next, h.carrier, h.effect);
    const std::string name = SpellEditor_AutoName(*plan, h.next);
    if (!name.empty()) h.text += " " + name;
    return h;
}

// ---- Drafts ----

SpellDraft& SpellEditor_Draft(const std::string& item, uint32_t book, int slot, const std::string& inscribed) {
    auto& all = Drafts();
    const auto key = std::make_tuple(item, book, slot);
    auto it = all.find(key);
    if (it == all.end()) {
        SpellDraft d;
        d.graph = SpellEditor_FromProgram(inscribed);
        d.inscribed = inscribed;
        d.baseText = SpellEditor_ProgramText(d.graph);
        return all.emplace(key, std::move(d)).first->second;
    }
    SpellDraft& d = it->second;
    if (d.inscribed != inscribed) {
        const bool dirty = SpellEditor_Dirty(d);
        SpellGraph base = SpellEditor_FromProgram(inscribed);
        d.inscribed = inscribed;
        d.baseText = SpellEditor_ProgramText(base);
        if (!dirty) d.graph = std::move(base);
    }
    return d;
}

bool SpellEditor_HasDraft(const std::string& item, uint32_t book, int slot) { return Drafts().count(std::make_tuple(item, book, slot)) > 0; }

bool SpellEditor_Dirty(const SpellDraft& d) {
    const std::string now = SpellEditor_ProgramText(d.graph);
    return now != d.baseText && now != d.inscribed;   // (the second: just inscribed, with a layout the editor would have redone)
}

void SpellEditor_Revert(SpellDraft& d) { d.graph = SpellEditor_FromProgram(d.inscribed); d.baseText = SpellEditor_ProgramText(d.graph); d.undo.clear(); d.redo.clear(); }

void SpellEditor_Snapshot(SpellDraft& d) {
    const std::string text = SpellEditor_ProgramText(d.graph);
    if (!d.undo.empty() && d.undo.back() == text) return;
    d.undo.push_back(text);
    while (d.undo.size() > kEditorUndoMax) d.undo.erase(d.undo.begin());
    d.redo.clear();
}

bool SpellEditor_Undo(SpellDraft& d) {
    if (d.undo.empty()) return false;
    d.redo.push_back(SpellEditor_ProgramText(d.graph));
    d.graph = SpellEditor_FromProgram(d.undo.back());
    d.undo.pop_back();
    return true;
}

bool SpellEditor_Redo(SpellDraft& d) {
    if (d.redo.empty()) return false;
    d.undo.push_back(SpellEditor_ProgramText(d.graph));
    d.graph = SpellEditor_FromProgram(d.redo.back());
    d.redo.pop_back();
    return true;
}

int SpellEditor_DropMissing(const std::vector<std::pair<std::string, uint32_t>>& held) {
    int dropped = 0;
    auto& all = Drafts();
    for (auto it = all.begin(); it != all.end();) {
        const std::pair<std::string, uint32_t> copy(std::get<0>(it->first), std::get<1>(it->first));
        if (std::find(held.begin(), held.end(), copy) != held.end()) { ++it; continue; }
        dropped += SpellEditor_Dirty(it->second) ? 1 : 0;
        it = all.erase(it);
    }
    return dropped;
}

void SpellEditor_Rekey(const std::string& item, uint32_t fromBook, uint32_t toBook) {
    if (fromBook == toBook) return;
    auto& all = Drafts();
    std::vector<std::pair<int, SpellDraft>> moved;
    for (auto it = all.begin(); it != all.end();) {
        if (std::get<0>(it->first) == item && std::get<1>(it->first) == fromBook) { moved.emplace_back(std::get<2>(it->first), std::move(it->second)); it = all.erase(it); }
        else ++it;
    }
    for (auto& m : moved) all[std::make_tuple(item, toBook, m.first)] = std::move(m.second);
}

void SpellEditor_ClearDrafts() { Drafts().clear(); }
int SpellEditor_DraftCount() { return (int)Drafts().size(); }

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#2598): the editor's rules, with the shipped tables ----
#include <gtest/gtest.h>

#include "foci.h"
#include "mana.h"
#include "spellplans.h"  // SpellTokens_UnlockedMask

namespace {
// The playtest spell (spec 2.3): Cast -> Power -> Touch -> Burn, and on hit: Self -> Heal.
const char* kPlaytest = "g1/rt@1_4,pw@6_4,to@11_4,bu@16_2,oh@16_6,se@21_6,he@26_6/0.0-1,1.0-2,2.0-3,2.1-4,4.0-5,5.0-6";

void Tables() {
    ASSERT_TRUE(Mana_Load());
    ASSERT_TRUE(SpellTokens_Load());
    ASSERT_TRUE(Foci_Load());
    SpellEditor_ClearDrafts();
}
int T(const char* id) { return SpellTokens_Find(id); }
const FocusType& Focus(const char* id) { return Foci_Types()[Foci_Find(id)]; }
SpellGraph RootOnly() { return SpellEditor_FromProgram(""); }
}

TEST(SpellEditor, PinTypeCompatibility) {
    Tables();
    SpellGraph g = RootOnly();
    const int touch = SpellEditor_AddNode(g, T("touch"), 20, 5), burn = SpellEditor_AddNode(g, T("burn"), 40, 5);
    const int hit = SpellEditor_AddNode(g, T("on_hit"), 40, 12), power = SpellEditor_AddNode(g, T("power"), 20, 12);
    ASSERT_GT(touch, 0); ASSERT_GT(burn, 0); ASSERT_GT(hit, 0); ASSERT_GT(power, 0);
    EXPECT_EQ(SpellEditor_CanWire(g, 0, 0, touch), WireCheck::Ok) << "Flow into a carrier";
    EXPECT_EQ(SpellEditor_CanWire(g, 0, 7, power), WireCheck::Ok) << "the root's eighth pin";
    EXPECT_EQ(SpellEditor_CanWire(g, 0, 8, power), WireCheck::NoPin);
    EXPECT_EQ(SpellEditor_CanWire(g, 0, 0, burn), WireCheck::WrongType) << "Flow into an effect";
    EXPECT_EQ(SpellEditor_CanWire(g, 0, 0, hit), WireCheck::WrongType) << "Flow into a trigger";
    EXPECT_EQ(SpellEditor_CanWire(g, touch, 0, burn), WireCheck::Ok) << "Deliver into an effect";
    EXPECT_EQ(SpellEditor_CanWire(g, touch, 1, hit), WireCheck::Ok) << "Event into a trigger";
    EXPECT_EQ(SpellEditor_CanWire(g, touch, 1, burn), WireCheck::WrongType);
    EXPECT_EQ(SpellEditor_CanWire(g, touch, 0, hit), WireCheck::WrongType);
    EXPECT_EQ(SpellEditor_CanWire(g, touch, 0, power), WireCheck::WrongType);
    EXPECT_EQ(SpellEditor_CanWire(g, hit, 0, touch), WireCheck::Ok) << "a trigger's payload is Flow";
    EXPECT_EQ(SpellEditor_CanWire(g, burn, 0, touch), WireCheck::NoPin) << "an effect has no output";
    EXPECT_EQ(SpellEditor_CanWire(g, power, 0, 0), WireCheck::WrongType) << "the root has no input";
    EXPECT_EQ(SpellEditor_CanWire(g, power, 0, power), WireCheck::SameNode);
    ASSERT_TRUE(SpellEditor_Connect(g, touch, 0, burn));
    EXPECT_EQ(SpellEditor_CanWire(g, touch, 0, burn), WireCheck::Duplicate);
    EXPECT_FALSE(SpellEditor_Connect(g, touch, 0, burn));
    EXPECT_FALSE(SpellEditor_Connect(g, touch, 1, burn)) << "a wrong type makes no wire";
    EXPECT_EQ(g.wires.size(), 1u);
    // Every token: its pin count and kinds agree with the compiler (a wire the editor allows never reports BadWire or WireType).
    for (const SpellToken& t : SpellTokens_All()) {
        EXPECT_EQ(SpellEditor_OutKind(t, SpellEditor_OutPins(t)), PinKind::None) << t.id;
        if (SpellEditor_OutPins(t) > 0) { EXPECT_NE(SpellEditor_OutKind(t, 0), PinKind::None) << t.id; }
    }
    EXPECT_EQ(SpellEditor_OutPins(SpellTokens_All()[T("echo")]), 0);
    EXPECT_EQ(SpellEditor_OutPins(SpellTokens_All()[T("repeat")]), 1);
    EXPECT_EQ(SpellEditor_OutPins(SpellTokens_All()[T("if_hurt")]), 2);
    EXPECT_EQ(SpellEditor_OutPins(SpellTokens_All()[T("twin")]), 2);
}

TEST(SpellEditor, WireReplacesOnAOneWirePin) {
    Tables();
    SpellGraph g = RootOnly();
    const int touch = SpellEditor_AddNode(g, T("touch"), 20, 5), self = SpellEditor_AddNode(g, T("self"), 20, 12);
    const int burn = SpellEditor_AddNode(g, T("burn"), 40, 5), heal = SpellEditor_AddNode(g, T("heal"), 40, 12);
    ASSERT_TRUE(SpellEditor_Connect(g, 0, 0, touch));
    ASSERT_TRUE(SpellEditor_Connect(g, 0, 0, self)) << "a Flow pin holds one wire: the new one replaces the old";
    ASSERT_EQ(g.wires.size(), 1u);
    EXPECT_EQ(g.wires[0].to, self);
    ASSERT_TRUE(SpellEditor_Connect(g, 0, 1, touch)) << "another pin is another wire";
    EXPECT_EQ(g.wires.size(), 2u);
    ASSERT_TRUE(SpellEditor_Connect(g, touch, 0, burn));
    ASSERT_TRUE(SpellEditor_Connect(g, touch, 0, heal)) << "a Deliver pin holds any number";
    EXPECT_EQ(g.wires.size(), 4u);
    // 64 wires: a full graph still takes a replacement on a one-wire pin, and no new wire
    while ((int)g.wires.size() < kGraphMaxWires) g.wires.push_back(GraphWire{ touch, 0, burn });
    EXPECT_EQ(SpellEditor_CanWire(g, 0, 2, touch), WireCheck::Full);
    EXPECT_EQ(SpellEditor_CanWire(g, 0, 0, touch), WireCheck::Ok);
}

TEST(SpellEditor, DeleteRules) {
    Tables();
    SpellGraph g;
    ASSERT_TRUE(SpellGraph_Parse(kPlaytest, g));
    EXPECT_FALSE(SpellEditor_DeleteNode(g, 0)) << "the root cannot be deleted";
    EXPECT_FALSE(SpellEditor_DeleteNode(g, 7));
    EXPECT_EQ(g.nodes.size(), 7u);
    ASSERT_TRUE(SpellEditor_DeleteNode(g, 2)) << "Touch";
    // Touch took its three wires (1.0-2, 2.0-3, 2.1-4); the others are renumbered
    EXPECT_EQ(SpellGraph_Text(g), "g1/rt@1_4,pw@6_4,bu@16_2,oh@16_6,se@21_6,he@26_6/0.0-1,3.0-4,4.0-5");
    ASSERT_TRUE(SpellEditor_DeleteWire(g, 0));
    EXPECT_FALSE(SpellEditor_DeleteWire(g, 2));
    EXPECT_EQ(g.wires.size(), 2u);
}

TEST(SpellEditor, SnapsToCells0To255) {
    Tables();
    EXPECT_EQ(SpellEditor_Snap(-3.0f), 0);
    EXPECT_EQ(SpellEditor_Snap(0.49f), 0);
    EXPECT_EQ(SpellEditor_Snap(0.5f), 1);
    EXPECT_EQ(SpellEditor_Snap(254.6f), 255);
    EXPECT_EQ(SpellEditor_Snap(4000.0f), 255);
    SpellGraph g = RootOnly();
    const int n = SpellEditor_AddNode(g, T("touch"), -50.0f, 9000.0f);
    ASSERT_EQ(n, 1);
    EXPECT_EQ(g.nodes[n].x, 0); EXPECT_EQ(g.nodes[n].y, 255);
    EXPECT_TRUE(SpellEditor_MoveNode(g, n, 12.4f, 7.6f));
    EXPECT_EQ(g.nodes[n].x, 12); EXPECT_EQ(g.nodes[n].y, 8);
    EXPECT_FALSE(SpellEditor_MoveNode(g, n, 12.2f, 8.1f)) << "the same cell: no change";
    EXPECT_TRUE(SpellEditor_MoveNode(g, n, -9.0f, 300.0f));
    EXPECT_EQ(g.nodes[n].x, 0); EXPECT_EQ(g.nodes[n].y, 255);
    SpellGraph back;
    EXPECT_TRUE(SpellGraph_Parse(SpellGraph_Text(g), back)) << "what the editor makes always parses";
    // the node limit
    while ((int)g.nodes.size() < kGraphMaxNodes) ASSERT_GT(SpellEditor_AddNode(g, T("burn"), 30, 30), 0);
    EXPECT_EQ(SpellEditor_AddNode(g, T("burn"), 30, 30), -1);
    EXPECT_EQ(SpellEditor_AddNode(g, SpellTokens_Root(), 30, 30), -1) << "one root";
}

TEST(SpellEditor, CycleMarksItsWiresAndBlocksInscribe) {
    Tables();
    SpellGraph g = RootOnly();
    const int a = SpellEditor_AddNode(g, T("power"), 20, 5), b = SpellEditor_AddNode(g, T("range"), 40, 5);
    ASSERT_TRUE(SpellEditor_Connect(g, 0, 0, a));
    ASSERT_TRUE(SpellEditor_Connect(g, a, 0, b));
    ASSERT_TRUE(SpellEditor_Connect(g, b, 0, a)) << "a loop can be drawn";
    const std::vector<bool> red = SpellEditor_CycleWires(g);
    ASSERT_EQ(red.size(), 3u);
    EXPECT_FALSE(red[0]) << "Cast -> Power is not in the loop";
    EXPECT_TRUE(red[1]);
    EXPECT_TRUE(red[2]);
    const EditorCheck c = SpellEditor_Check(g, Focus("staff"), nullptr);
    EXPECT_FALSE(c.ok) << "Inscribe is disabled";
    bool cycle = false;
    for (const SpellIssue& i : c.issues) cycle = cycle || i.code == SpellError::Cycle;
    EXPECT_TRUE(cycle);
    EXPECT_EQ(c.cycleWire, red);
    ASSERT_TRUE(SpellEditor_DeleteWire(g, 2));
    EXPECT_EQ(SpellEditor_CycleWires(g), std::vector<bool>(2, false));
}

TEST(SpellEditor, TemplatesCompileOnAWandAndTheFirstNeedsNoPage) {
    Tables();
    ASSERT_TRUE(Tome_Load());
    const std::vector<SpellTemplate>& all = SpellEditor_Templates();
    ASSERT_FALSE(all.empty());
    const TomeState none;
    const std::vector<bool> fresh = SpellTokens_UnlockedMask(none, false);
    for (const SpellTemplate& t : all) {
        const SpellGraph g = SpellEditor_FromProgram(t.program);
        EXPECT_GT(g.nodes.size(), 1u) << t.name;
        EXPECT_TRUE(SpellEditor_Check(g, Focus("wand"), nullptr).ok) << t.name;
    }
    EXPECT_TRUE(SpellEditor_Check(SpellEditor_FromProgram(all[0].program), Focus("wand"), &fresh).ok);
}

TEST(SpellEditor, PlaytestSpellBuiltByEdits) {
    Tables();
    SpellGraph g = RootOnly();
    struct N { const char* id; int x, y; };
    const N parts[] = { { "power", 6, 4 }, { "touch", 11, 4 }, { "burn", 16, 2 }, { "on_hit", 16, 6 }, { "self", 21, 6 }, { "heal", 26, 6 } };
    for (const N& p : parts) {
        const int n = SpellEditor_AddNode(g, T(p.id), 40, 40);
        ASSERT_GT(n, 0) << p.id;
        SpellEditor_MoveNode(g, n, (float)p.x, (float)p.y);
    }
    ASSERT_TRUE(SpellEditor_Connect(g, 0, 0, 1));
    ASSERT_TRUE(SpellEditor_Connect(g, 2, 1, 4)) << "wires in any order: the text sorts them";
    ASSERT_TRUE(SpellEditor_Connect(g, 1, 0, 2));
    ASSERT_TRUE(SpellEditor_Connect(g, 2, 0, 3));
    ASSERT_TRUE(SpellEditor_Connect(g, 4, 0, 5));
    ASSERT_TRUE(SpellEditor_Connect(g, 5, 0, 6));
    EXPECT_EQ(SpellEditor_ProgramText(g), kPlaytest);
    const EditorCheck c = SpellEditor_Check(g, Focus("staff"), nullptr);
    ASSERT_TRUE(c.ok) << (c.issues.empty() ? "" : c.issues[0].text);
    ASSERT_EQ(c.plan.steps.size(), 1u);
    EXPECT_EQ(SpellEditor_AutoName(c.plan, 0), "Touch Burn");
    EXPECT_EQ(SpellEditor_MissRefundTenths(c.plan, 0), 148);
    EXPECT_EQ(SpellEditor_StepLine(c.plan, 0), "Step 1: 31.6 mana (14.8 back on a miss), 2 casts, wind-up 0.49 s, strain 0, burden 0");
    EXPECT_EQ(SpellEditor_BudgetLine(g, &c.plan, Focus("staff")), "Parts 6/10, casts 2/12, depth 1/2, delay 0.35 s, wait 1.2 s");
    EXPECT_EQ(SpellEditor_BudgetLine(g, nullptr, Focus("wand")), "Parts 6/6, casts -/4, depth -/1, delay 0.25 s, wait 0.8 s");
    for (size_t i = 0; i < c.unreachable.size(); ++i) EXPECT_FALSE(c.unreachable[i]) << i;
    const SpellHudLine h = SpellEditor_HudLine(1, &c.plan, 0);
    EXPECT_EQ(h.text, "2 Touch Burn");
    EXPECT_EQ(h.carrier, T("touch")); EXPECT_EQ(h.effect, T("burn"));
    EXPECT_EQ(h.steps, 1); EXPECT_EQ(h.next, 0);
    EXPECT_EQ(SpellEditor_HudLine(0, nullptr, 0).text, "1 (empty)");
    // the starter: no miss refund, one cast
    const SpellGraph starter = SpellGraph_Starter();
    const EditorCheck s = SpellEditor_Check(starter, Focus("wand"), nullptr);
    ASSERT_TRUE(s.ok);
    EXPECT_EQ(SpellEditor_StepLine(s.plan, 0).rfind("Step 1: 12.0 mana, 1 cast, wind-up ", 0), 0u) << SpellEditor_StepLine(s.plan, 0);
}

TEST(SpellEditor, BudgetLineShowsTheRealWait) {
    Tables();
    SpellGraph g = RootOnly();
    EXPECT_EQ(SpellEditor_BudgetLine(g, nullptr, Focus("wand")), "Parts 0/6, casts -/4, depth -/1, delay 0.25 s, wait 0.8 s");
    EXPECT_EQ(SpellEditor_BudgetLine(g, nullptr, Focus("staff")), "Parts 0/10, casts -/12, depth -/2, delay 0.35 s, wait 1.2 s");
    // (#3675) the copy's affixes shorten both
    EXPECT_EQ(SpellEditor_BudgetLine(g, nullptr, Focus("wand"), 0.92f, 0.75f), "Parts 0/6, casts -/4, depth -/1, delay 0.23 s, wait 0.6 s");
    // delay over recharge: the wait is the delay, not the recharge
    FocusType fast = Focus("wand");
    fast.delayMs = 900; fast.rechargeMs = 400;
    EXPECT_EQ(SpellEditor_BudgetLine(g, nullptr, fast), "Parts 0/6, casts -/4, depth -/1, delay 0.9 s, wait 0.9 s");
}

TEST(SpellEditor, CastTreeListsNodesTriggersAndChildren) {
    Tables();
    const SpellGraph g = SpellEditor_FromProgram("g1/rt,bo,bu,oh,tw,to,bu,se,he/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5,4.1-7,5.0-6,7.0-8");
    const EditorCheck c = SpellEditor_Check(g, Focus("staff"), nullptr);
    ASSERT_TRUE(c.ok) << (c.issues.empty() ? "" : c.issues[0].text);
    ASSERT_EQ(c.plan.nodes.size(), 3u);
    const std::vector<CastRow> rows = SpellEditor_CastTree(c.plan, 0);
    ASSERT_EQ(rows.size(), 4u);
    EXPECT_EQ(rows[0].depth, 0); EXPECT_EQ(rows[0].text, "Bolt 90 m: Burn"); EXPECT_EQ(rows[0].graphNode, 1);
    EXPECT_EQ(rows[1].depth, 1); EXPECT_EQ(rows[1].text, "On hit"); EXPECT_EQ(rows[1].graphNode, -1);
    EXPECT_EQ(rows[2].depth, 2); EXPECT_EQ(rows[2].text, "Touch 3.0 m: Burn"); EXPECT_EQ(rows[2].graphNode, 5);
    EXPECT_EQ(rows[3].depth, 2); EXPECT_EQ(rows[3].text, "Self: Heal"); EXPECT_EQ(rows[3].graphNode, 7);
    EXPECT_EQ(SpellPlan_Describe(c.plan, 0), "Bolt 90 m: Burn. On hit: Touch 3.0 m: Burn; Self: Heal.");
}

TEST(SpellEditor, CastTreeSaysARepeatingPulseOnce) {
    Tables();
    const SpellGraph g = SpellEditor_FromProgram("g1/rt,bo,bu,pu,br,ch/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5");
    const EditorCheck c = SpellEditor_Check(g, Focus("staff"), nullptr);
    ASSERT_TRUE(c.ok) << (c.issues.empty() ? "" : c.issues[0].text);
    ASSERT_EQ(c.plan.nodes.size(), 5u);
    ASSERT_EQ(c.plan.nodes[0].triggers.size(), 4u);
    const std::vector<CastRow> rows = SpellEditor_CastTree(c.plan, 0);
    ASSERT_EQ(rows.size(), 3u);
    EXPECT_EQ(rows[0].depth, 0); EXPECT_EQ(rows[0].text, "Bolt 90 m: Burn"); EXPECT_EQ(rows[0].graphNode, 1);
    EXPECT_EQ(rows[1].depth, 1); EXPECT_EQ(rows[1].text, "Pulse x4"); EXPECT_EQ(rows[1].graphNode, -1);
    EXPECT_EQ(rows[2].depth, 2); EXPECT_EQ(rows[2].text, "Burst 4.0 m: Chill"); EXPECT_EQ(rows[2].graphNode, 4);
}

TEST(SpellEditor, CastTreeOfAnEmptyStepIsEmpty) {
    Tables();
    SpellPlan p;
    p.steps.push_back(PlanStep());
    EXPECT_TRUE(SpellEditor_CastTree(p, 0).empty());
    EXPECT_TRUE(SpellEditor_CastTree(p, -1).empty());
    EXPECT_TRUE(SpellEditor_CastTree(p, 1).empty());
}

TEST(SpellEditor, DescribeTextUnchangedByTheSharedHelpers) {
    Tables();
    const EditorCheck c = SpellEditor_Check(SpellEditor_FromProgram(kPlaytest), Focus("staff"), nullptr);
    ASSERT_TRUE(c.ok);
    EXPECT_EQ(SpellPlan_Describe(c.plan, 0), "Power Touch 3.0 m: Burn. On hit: Self: Heal.");
    const EditorCheck s = SpellEditor_Check(SpellGraph_Starter(), Focus("wand"), nullptr);
    ASSERT_TRUE(s.ok);
    EXPECT_EQ(SpellPlan_Describe(s.plan, 0), "Touch 3.0 m: Burn.");
    EXPECT_EQ(SpellPlan_Describe(c.plan, -1), "");
    EXPECT_EQ(SpellPlan_Describe(c.plan, 1), "");
}

TEST(SpellEditor, ErrorsNameTheirNodeAndUnreachableIsDimmed) {
    Tables();
    SpellGraph g = RootOnly();
    const int touch = SpellEditor_AddNode(g, T("touch"), 20, 5);
    const int stray = SpellEditor_AddNode(g, T("heal"), 40, 20);
    ASSERT_TRUE(SpellEditor_Connect(g, 0, 0, touch));
    const EditorCheck c = SpellEditor_Check(g, Focus("staff"), nullptr);
    EXPECT_FALSE(c.ok) << "Touch carries no effect";
    ASSERT_GE(c.nodeIssue[touch], 0);
    EXPECT_EQ(c.issues[c.nodeIssue[touch]].code, SpellError::NoEffect);
    EXPECT_FALSE(c.unreachable[0]); EXPECT_FALSE(c.unreachable[touch]);
    EXPECT_TRUE(c.unreachable[stray]) << "nothing leads to it";
    for (size_t i = 1; i < c.issues.size(); ++i) EXPECT_FALSE(c.issues[i - 1].warning && !c.issues[i].warning) << "errors first";
    // a locked token
    std::vector<bool> unlocked(SpellTokens_All().size(), true);
    unlocked[T("burn")] = false;
    const SpellGraph starter = SpellGraph_Starter();
    const EditorCheck l = SpellEditor_Check(starter, Focus("wand"), &unlocked);
    EXPECT_FALSE(l.ok);
    ASSERT_GE(l.nodeIssue[2], 0);
    EXPECT_EQ(l.issues[l.nodeIssue[2]].code, SpellError::Locked);
    // the empty draft: an error, and no text to inscribe
    const EditorCheck e = SpellEditor_Check(RootOnly(), Focus("wand"), nullptr);
    EXPECT_FALSE(e.ok);
    EXPECT_EQ(SpellEditor_ProgramText(RootOnly()), "");
}

TEST(SpellEditor, RootIsTallEnoughForEightPinsAndHitTestFindsThem) {
    Tables();
    const SpellToken& root = SpellTokens_All()[SpellTokens_Root()];
    EXPECT_FLOAT_EQ(SpellEditor_NodeHeight(root), 10.0f);
    EXPECT_FLOAT_EQ(SpellEditor_NodeHeight(SpellTokens_All()[T("touch")]), 3.0f);
    EXPECT_GE(kEditorPinStep, 2.0f * kEditorPinHit) << "hit circles never overlap";
    SpellGraph g;
    ASSERT_TRUE(SpellGraph_Parse("g1/rt@1_4,to@20_4,bu@40_4/0.0-1,1.0-2", g));
    for (int p = 0; p < 8; ++p) {
        float x, y;
        SpellEditor_OutPin(g, 0, p, x, y);
        EXPECT_FLOAT_EQ(x, 10.0f);
        EXPECT_GE(y, 4.0f); EXPECT_LE(y, 14.0f);
        const EditorHit h = SpellEditor_HitTest(g, x + 0.3f, y - 0.3f);
        EXPECT_EQ(h.kind, EditorHit::OutPin); EXPECT_EQ(h.node, 0); EXPECT_EQ(h.pin, p);
    }
    float x, y;
    SpellEditor_InPin(g, 1, x, y);
    EXPECT_FLOAT_EQ(x, 20.0f); EXPECT_FLOAT_EQ(y, 5.5f);
    EditorHit h = SpellEditor_HitTest(g, x - 0.4f, y);
    EXPECT_EQ(h.kind, EditorHit::InPin); EXPECT_EQ(h.node, 1);
    h = SpellEditor_HitTest(g, 24.0f, 5.0f);
    EXPECT_EQ(h.kind, EditorHit::Node); EXPECT_EQ(h.node, 1);
    SpellEditor_OutPin(g, 1, 1, x, y);   // Touch's Event pin, the lower one
    h = SpellEditor_HitTest(g, x, y);
    EXPECT_EQ(h.kind, EditorHit::OutPin); EXPECT_EQ(h.pin, 1);
    // the middle of the wire Touch -> Burn, and a point 0.3 cells off it; 1 cell off is nothing
    float pts[8], mx, my;
    SpellEditor_WireCurve(g, 1, pts);
    SpellEditor_CurvePoint(pts, 0.5f, mx, my);
    h = SpellEditor_HitTest(g, mx, my + 0.3f);
    EXPECT_EQ(h.kind, EditorHit::Wire); EXPECT_EQ(h.wire, 1);
    EXPECT_EQ(SpellEditor_HitTest(g, mx, my + 1.0f).kind, EditorHit::None);
    EXPECT_EQ(SpellEditor_HitTest(g, 100.0f, 100.0f).kind, EditorHit::None);
}

TEST(SpellEditor, OpeningLaysOutWhatHasNoPlaceOrOverlaps) {
    Tables();
    auto clear = [](const SpellGraph& g) {
        for (int i = 0; i < (int)g.nodes.size(); ++i) {
            if (g.nodes[i].x < 0 || g.nodes[i].x > kGraphMaxCell || g.nodes[i].y < 0 || g.nodes[i].y > kGraphMaxCell) return false;
            for (int j = i + 1; j < (int)g.nodes.size(); ++j) if (Overlap(g, i, j)) return false;
        }
        return true;
    };
    const SpellGraph bare = SpellEditor_FromProgram("g1/rt,to,bu,oh,se,he/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5");
    ASSERT_EQ(bare.nodes.size(), 6u);
    EXPECT_TRUE(clear(bare)) << SpellGraph_Text(bare);
    EXPECT_EQ(bare.nodes[0].x, 1); EXPECT_EQ(bare.nodes[0].y, 4);
    EXPECT_LT(bare.nodes[1].x, bare.nodes[2].x) << "columns follow the wires";
    // the starter's stored places are 7 apart, a node is 9 wide
    const SpellGraph starter = SpellEditor_FromProgram(SpellGraph_Text(SpellGraph_Starter()));
    EXPECT_TRUE(clear(starter)) << SpellGraph_Text(starter);
    EXPECT_EQ(starter.wires, SpellGraph_Starter().wires);
    // a program with room keeps its places
    const std::string roomy = "g1/rt@1_4,to@20_4,bu@40_4/0.0-1,1.0-2";
    EXPECT_EQ(SpellGraph_Text(SpellEditor_FromProgram(roomy)), roomy);
    // unreadable text: the root alone
    EXPECT_EQ(SpellEditor_FromProgram("g9/what").nodes.size(), 1u);
}

TEST(SpellEditor, DraftKeptPerSlotAndDroppedWhenTheCopyLeaves) {
    Tables();
    const std::string starter = SpellGraph_Text(SpellGraph_Starter());
    SpellDraft& a = SpellEditor_Draft("wand", 0, 0, starter);
    EXPECT_FALSE(SpellEditor_Dirty(a)) << "opened, laid out, not changed";
    SpellDraft& b = SpellEditor_Draft("wand", 0, 1, "");
    SpellDraft& c = SpellEditor_Draft("staff", 7, 1, "");
    EXPECT_EQ(SpellEditor_DraftCount(), 3);
    EXPECT_FALSE(SpellEditor_Dirty(b));
    ASSERT_GT(SpellEditor_AddNode(b.graph, T("self"), 20, 5), 0);
    ASSERT_GT(SpellEditor_AddNode(c.graph, T("touch"), 20, 5), 0);
    EXPECT_TRUE(SpellEditor_Dirty(b));
    EXPECT_EQ(&SpellEditor_Draft("wand", 0, 1, ""), &b) << "the same draft the next frame";
    EXPECT_EQ(SpellEditor_Draft("wand", 0, 1, "").graph.nodes.size(), 2u) << "its changes are kept";
    EXPECT_EQ(SpellEditor_Draft("wand", 0, 0, starter).graph.nodes.size(), 3u) << "each slot has its own";
    // both copies held: nothing dropped
    EXPECT_EQ(SpellEditor_DropMissing({ { "wand", 0 }, { "staff", 7 } }), 0);
    EXPECT_EQ(SpellEditor_DraftCount(), 3);
    // the staff leaves: its changed draft is dropped and counted; a staff with another book is another copy
    EXPECT_EQ(SpellEditor_DropMissing({ { "wand", 0 }, { "staff", 8 } }), 1);
    EXPECT_EQ(SpellEditor_DraftCount(), 2);
    EXPECT_FALSE(SpellEditor_HasDraft("staff", 7, 1));
    // the wand leaves: one of its two drafts had changes
    EXPECT_EQ(SpellEditor_DropMissing({}), 1);
    EXPECT_EQ(SpellEditor_DraftCount(), 0);
}

TEST(SpellEditor, DraftFollowsTheBookUnlessChanged) {
    Tables();
    const std::string burn = "g1/rt@1_4,to@20_4,bu@40_4/0.0-1,1.0-2", heal = "g1/rt@1_4,se@20_4,he@40_4/0.0-1,1.0-2";
    SpellDraft& d = SpellEditor_Draft("staff", 3, 0, burn);
    EXPECT_EQ(SpellEditor_ProgramText(d.graph), burn);
    // the server's slot changed and the draft had no changes: it follows
    EXPECT_EQ(SpellEditor_ProgramText(SpellEditor_Draft("staff", 3, 0, heal).graph), heal);
    // a changed draft is kept when the book changes under it
    ASSERT_TRUE(SpellEditor_MoveNode(d.graph, 2, 50, 9));
    EXPECT_TRUE(SpellEditor_Dirty(d));
    const std::string mine = SpellEditor_ProgramText(d.graph);
    EXPECT_EQ(SpellEditor_ProgramText(SpellEditor_Draft("staff", 3, 0, burn).graph), mine);
    EXPECT_TRUE(SpellEditor_Dirty(d));
    // inscribed: the book now holds the draft's text, the draft is clean (even with overlapping nodes the editor would lay out)
    ASSERT_TRUE(SpellEditor_MoveNode(d.graph, 2, 21, 4));
    const std::string overlapping = SpellEditor_ProgramText(d.graph);
    EXPECT_FALSE(SpellEditor_Dirty(SpellEditor_Draft("staff", 3, 0, overlapping)));
    EXPECT_EQ(SpellEditor_ProgramText(d.graph), overlapping) << "the user's layout is kept";
    // revert
    ASSERT_TRUE(SpellEditor_DeleteNode(d.graph, 2));
    EXPECT_TRUE(SpellEditor_Dirty(d));
    SpellEditor_Revert(d);
    EXPECT_FALSE(SpellEditor_Dirty(d));
    EXPECT_EQ(d.graph.nodes.size(), 3u);
    // a plain copy's first inscription: its drafts move to the new book
    SpellDraft& p = SpellEditor_Draft("wand", 0, 1, "");
    ASSERT_GT(SpellEditor_AddNode(p.graph, T("self"), 20, 5), 0);
    SpellEditor_Rekey("wand", 0, 12);
    EXPECT_FALSE(SpellEditor_HasDraft("wand", 0, 1));
    ASSERT_TRUE(SpellEditor_HasDraft("wand", 12, 1));
    EXPECT_EQ(SpellEditor_Draft("wand", 12, 1, "").graph.nodes.size(), 2u);
    EXPECT_EQ(SpellEditor_DropMissing({ { "wand", 12 }, { "staff", 3 } }), 0);
    SpellEditor_ClearDrafts();
}

TEST(SpellEditor, ParamClampsToTheTokensRange) {
    Tables();
    SpellGraph g = RootOnly();
    const int rep = SpellEditor_AddNode(g, T("repeat"), 20, 5), touch = SpellEditor_AddNode(g, T("touch"), 40, 5);
    const SpellToken& t = SpellTokens_All()[T("repeat")];
    EXPECT_EQ(g.nodes[rep].param, t.paramDefault) << "a new node starts at the default";
    EXPECT_TRUE(SpellEditor_SetParam(g, rep, 999));
    EXPECT_EQ(g.nodes[rep].param, t.paramMax);
    EXPECT_TRUE(SpellEditor_SetParam(g, rep, -4));
    EXPECT_EQ(g.nodes[rep].param, t.paramMin);
    EXPECT_FALSE(SpellEditor_SetParam(g, rep, t.paramMin));
    EXPECT_FALSE(SpellEditor_SetParam(g, touch, 3)) << "Touch has no number";
    EXPECT_EQ(g.nodes[touch].param, 0);
}

TEST(SpellEditor, UndoRedoWalkTheHistory) {
    Tables(); auto RootOnly = [] { SpellGraph g; g.nodes.push_back({}); g.nodes[0].token = SpellTokens_Root(); g.nodes[0].x = 1; g.nodes[0].y = 4; return g; };
    SpellDraft d; d.graph = RootOnly(); const std::string t0 = SpellEditor_ProgramText(d.graph);
    SpellEditor_Snapshot(d);                                  // undo=[t0]
    ASSERT_GT(SpellEditor_AddNode(d.graph, T("touch"), 20, 5), 0); const std::string t1 = SpellEditor_ProgramText(d.graph);
    SpellEditor_Snapshot(d);                                  // undo=[t0,t1]
    ASSERT_GT(SpellEditor_AddNode(d.graph, T("touch"), 40, 5), 0); const std::string t2 = SpellEditor_ProgramText(d.graph); // NOT snapshotted: the current state
    EXPECT_NE(t1, t2); EXPECT_EQ(d.undo.size(), 2u);
    EXPECT_TRUE(SpellEditor_Undo(d)); EXPECT_EQ(SpellEditor_ProgramText(d.graph), t1); EXPECT_EQ(d.undo.size(), 1u); EXPECT_EQ(d.redo.size(), 1u);
    EXPECT_TRUE(SpellEditor_Undo(d)); EXPECT_EQ(SpellEditor_ProgramText(d.graph), t0); EXPECT_EQ(d.undo.size(), 0u); EXPECT_EQ(d.redo.size(), 2u);
    EXPECT_FALSE(SpellEditor_Undo(d));
    EXPECT_TRUE(SpellEditor_Redo(d)); EXPECT_EQ(SpellEditor_ProgramText(d.graph), t1); EXPECT_EQ(d.redo.size(), 1u);
    EXPECT_TRUE(SpellEditor_Redo(d)); EXPECT_EQ(SpellEditor_ProgramText(d.graph), t2); EXPECT_EQ(d.redo.size(), 0u);
    EXPECT_FALSE(SpellEditor_Redo(d));
    EXPECT_TRUE(SpellEditor_Undo(d));                          // back to t1, redo=[t2]
    ASSERT_GT(SpellEditor_AddNode(d.graph, T("touch"), 60, 5), 0);
    SpellEditor_Snapshot(d); EXPECT_EQ(d.redo.size(), 0u); EXPECT_FALSE(SpellEditor_Redo(d));
    SpellDraft e;
    for (int i = 0; i < 60; ++i) e.undo.push_back("s" + std::to_string(i));
    e.graph = RootOnly();
    SpellEditor_Snapshot(e);
    EXPECT_EQ(e.undo.size(), kEditorUndoMax);
    EXPECT_EQ(e.undo.front(), "s11");
    SpellDraft f; f.undo.push_back("a"); f.redo.push_back("b");
    SpellEditor_Revert(f);
    EXPECT_EQ(f.undo.size(), 0u);
    EXPECT_EQ(f.redo.size(), 0u);
}
TEST(SpellEditor, BoxSelectTakesTheNodesItOverlaps) {
    Tables();
    SpellGraph g;
    ASSERT_TRUE(SpellGraph_Parse("g1/rt@1_4,to@8_4,bu@15_4/0.0-1,1.0-2", g));
    ASSERT_EQ(g.nodes.size(), 3u);
    ASSERT_EQ(g.nodes[0].x, 1); ASSERT_EQ(g.nodes[1].x, 8); ASSERT_EQ(g.nodes[2].x, 15);   // parse keeps the cells
    const std::vector<int> a = SpellEditor_NodesInRect(g, 10.5f, 3.0f, 12.0f, 5.0f);
    ASSERT_EQ(a.size(), 1u); EXPECT_EQ(a[0], 1);   // the root spans x 1..10: outside
    const std::vector<int> b = SpellEditor_NodesInRect(g, 20.0f, 10.0f, 0.0f, 0.0f);   // corners reversed
    ASSERT_EQ(b.size(), 3u); EXPECT_EQ(b[0], 0); EXPECT_EQ(b[1], 1); EXPECT_EQ(b[2], 2);
    EXPECT_TRUE(SpellEditor_NodesInRect(g, 30.0f, 30.0f, 40.0f, 40.0f).empty());
    EXPECT_TRUE(SpellEditor_NodesInRect(g, 8.0f, 4.0f, 8.0f, 9.0f).empty());   // zero width
}
TEST(SpellEditor, AGroupMovesTogetherAndStaysOnTheGrid) {
    Tables();
    SpellGraph g;
    ASSERT_TRUE(SpellGraph_Parse("g1/rt@1_4,to@8_4,bu@15_4/0.0-1,1.0-2", g));
    ASSERT_TRUE(SpellEditor_MoveNodes(g, {1, 2}, 2.4f, -1.0f));
    EXPECT_EQ(g.nodes[1].x, 10); EXPECT_EQ(g.nodes[1].y, 3);
    EXPECT_EQ(g.nodes[2].x, 17); EXPECT_EQ(g.nodes[2].y, 3);
    EXPECT_EQ(g.nodes[0].x, 1); EXPECT_EQ(g.nodes[0].y, 4);   // root not in the group
    ASSERT_TRUE(SpellEditor_MoveNodes(g, {1, 2}, -100.0f, 0.0f));   // step cut at the 0 edge
    EXPECT_EQ(g.nodes[1].x, 0); EXPECT_EQ(g.nodes[2].x, 7);
    EXPECT_FALSE(SpellEditor_MoveNodes(g, {1}, 0.2f, 0.3f));   // rounds to (0,0): no move
    EXPECT_EQ(g.nodes[1].x, 0); EXPECT_EQ(g.nodes[1].y, 3);
}
TEST(SpellEditor, AGroupDeleteKeepsTheRoot) {
    Tables();
    SpellGraph g;
    ASSERT_TRUE(SpellGraph_Parse("g1/rt@1_4,to@8_4,bu@15_4/0.0-1,1.0-2", g));
    ASSERT_EQ(g.nodes.size(), 3u); ASSERT_EQ(g.wires.size(), 2u);
    EXPECT_EQ(SpellEditor_DeleteNodes(g, {2, 0, 1, 1}), 2);   // the root (0) is refused, the duplicate counts once
    ASSERT_EQ(g.nodes.size(), 1u);
    EXPECT_TRUE(g.wires.empty());
}
TEST(SpellEditor, NeighbourNodeFollowsTheArrow) {
    SpellGraph g;
    g.nodes = { {0, 0, 10, 10}, {0, 0, 20, 10}, {0, 0, 20, 14}, {0, 0, 30, 30}, {0, 0, -1, -1} };
    EXPECT_EQ(SpellEditor_NeighbourNode(g, 0, 1, 0), 1);   // 1: along 10 side 0 beats 2: along 10 side 4
    EXPECT_EQ(SpellEditor_NeighbourNode(g, 0, 0, 1), 3);   // 2 (along 4, side 10) is outside 45 degrees; 3 is on the edge (20, 20)
    EXPECT_EQ(SpellEditor_NeighbourNode(g, 1, 0, 1), 2);
    EXPECT_EQ(SpellEditor_NeighbourNode(g, 2, 0, -1), 1);
    EXPECT_EQ(SpellEditor_NeighbourNode(g, 1, -1, 0), 0);
    EXPECT_EQ(SpellEditor_NeighbourNode(g, 2, 1, 0), -1);  // 3: along 10, side 16
    EXPECT_EQ(SpellEditor_NeighbourNode(g, 0, -1, 0), -1); // node 4 has no position
    EXPECT_EQ(SpellEditor_NeighbourNode(g, -1, 1, 0), 0);  // nothing selected: the root
    EXPECT_EQ(SpellEditor_NeighbourNode(SpellGraph{}, -1, 1, 0), -1);
}

TEST(SpellEditor, InsertAppendsStepsOntoFreeRootPins) {
    Tables();
    const std::string starter = SpellGraph_Text(SpellEditor_FromProgram(SpellGraph_Text(SpellGraph_Starter())));
    SpellDraft& d = SpellEditor_Draft("wand", 0, 0, starter);
    EXPECT_EQ(d.graph.nodes.size(), 3u);
    std::string why;
    ASSERT_TRUE(SpellEditor_Insert(d, "g1/rt@1_4,se@11_4,he@21_4/0.0-1,1.0-2", &why)) << why;
    EXPECT_EQ(d.graph.nodes.size(), 5u);   // the starter's 3 + the 2 inserted steps (the source root is not copied)
    EXPECT_EQ(d.graph.wires.size(), 4u);
    bool onPin1 = false;
    for (const GraphWire& w : d.graph.wires) if (w.from == 0 && w.pin == 1) onPin1 = true;
    EXPECT_TRUE(onPin1) << "the inserted step lands on the first free root pin, 1";
    EXPECT_TRUE(SpellEditor_Check(d.graph, Focus("wand"), nullptr).ok);
    EXPECT_TRUE(SpellEditor_Undo(d));
    EXPECT_EQ(SpellEditor_ProgramText(d.graph), starter);
}

TEST(SpellEditor, InsertOverTheLimitRefusesUnchanged) {
    Tables();
    SpellDraft& d = SpellEditor_Draft("wand", 0, 0, "");
    while ((int)d.graph.nodes.size() < 31) ASSERT_GT(SpellEditor_AddNode(d.graph, T("burn"), 30, 30), 0);
    const std::string before = SpellEditor_ProgramText(d.graph);
    const size_t undoSize = d.undo.size();
    std::string why;
    EXPECT_FALSE(SpellEditor_Insert(d, "g1/rt@1_4,se@11_4,he@21_4/0.0-1,1.0-2", &why));
    EXPECT_NE(why.find("32 parts at most"), std::string::npos) << why;
    EXPECT_EQ(SpellEditor_ProgramText(d.graph), before);
    EXPECT_EQ(d.undo.size(), undoSize);
}

namespace {
// Root at (255,255) plus `burns` burn nodes on a non-overlapping grid (x step 9, y step 4,
// all coordinates 3 digits so text lengths match the (255,255) stack), then the caller's wires.
SpellGraph BurnGraph(int burns, const std::vector<GraphWire>& wires) {
    SpellGraph g = SpellEditor_FromProgram("g1/rt@255_255/");
    for (int i = 0; i < burns; ++i) g.nodes.push_back({T("burn"), 0, 100 + (i % 17) * 9, 100 + (i / 17) * 4});
    g.wires = wires;
    return g;
}
}

TEST(SpellEditor, InsertJustUnderCharLimitUndoRedoRoundTrips) {
    Tables();
    SpellDraft& d = SpellEditor_Draft("wand", 0, 7, "");
    d.graph = BurnGraph(30, std::vector<GraphWire>(5, {10, 0, 11}));
    d.undo.clear(); d.redo.clear();
    ASSERT_EQ(SpellGraph_Text(d.graph).size(), 383u);
    const std::string before = SpellEditor_ProgramText(d.graph);
    std::string why;
    ASSERT_TRUE(SpellEditor_Insert(d, "g1/rt@1_4,bu@11_4/0.0-1", &why)) << why;
    EXPECT_EQ(SpellGraph_Text(d.graph).size(), 398u);
    ASSERT_TRUE(SpellEditor_Undo(d));
    EXPECT_EQ(SpellEditor_ProgramText(d.graph), before);
    ASSERT_TRUE(SpellEditor_Redo(d));
    EXPECT_EQ(SpellEditor_ProgramText(d.graph).size(), 398u);
    EXPECT_EQ(d.graph.nodes.size(), 32u);
}

TEST(SpellEditor, InsertOverCharLimitRefusesUnchanged) {
    Tables();
    SpellDraft& d = SpellEditor_Draft("wand", 0, 7, "");
    std::vector<GraphWire> wires(5, {10, 0, 11});
    wires.push_back({1, 0, 2});
    d.graph = BurnGraph(30, wires);
    d.undo.clear(); d.redo.clear();
    ASSERT_EQ(SpellGraph_Text(d.graph).size(), 389u);
    const std::string before = SpellEditor_ProgramText(d.graph);
    const size_t undoSize = d.undo.size();
    std::string why;
    EXPECT_FALSE(SpellEditor_Insert(d, "g1/rt@1_4,bu@11_4/0.0-1", &why));
    EXPECT_NE(why.find("400 characters"), std::string::npos) << why;
    EXPECT_EQ(SpellEditor_ProgramText(d.graph), before);
    EXPECT_EQ(d.undo.size(), undoSize);
}

TEST(SpellEditor, InsertOverWireLimitRefusesUnchanged) {
    Tables();
    SpellDraft& d = SpellEditor_Draft("wand", 0, 7, "");
    d.graph = BurnGraph(1, std::vector<GraphWire>(64, {0, 0, 1}));
    d.undo.clear(); d.redo.clear();
    const std::string before = SpellEditor_ProgramText(d.graph);
    const size_t undoSize = d.undo.size();
    std::string why;
    EXPECT_FALSE(SpellEditor_Insert(d, "g1/rt@1_4,bu@11_4/0.0-1", &why));
    EXPECT_NE(why.find("64 wires"), std::string::npos) << why;
    EXPECT_EQ(SpellEditor_ProgramText(d.graph), before);
    EXPECT_EQ(d.undo.size(), undoSize);
}

TEST(SpellEditor, InsertNoFreeCastPinRefusesUnchanged) {
    Tables();
    SpellDraft& d = SpellEditor_Draft("wand", 0, 7, "");
    std::vector<GraphWire> wires;
    for (int p = 0; p < 8; ++p) wires.push_back({0, p, 1});
    d.graph = BurnGraph(1, wires);
    d.undo.clear(); d.redo.clear();
    const std::string before = SpellEditor_ProgramText(d.graph);
    const size_t undoSize = d.undo.size();
    std::string why;
    EXPECT_FALSE(SpellEditor_Insert(d, "g1/rt@1_4,bu@11_4/0.0-1", &why));
    EXPECT_NE(why.find("no free Cast pin"), std::string::npos) << why;
    EXPECT_EQ(SpellEditor_ProgramText(d.graph), before);
    EXPECT_EQ(d.undo.size(), undoSize);
}

TEST(SpellEditor, InsertOwnTextDuplicatesSteps) {
    Tables();
    const std::string starter = SpellGraph_Text(SpellEditor_FromProgram(SpellGraph_Text(SpellGraph_Starter())));
    SpellDraft& d = SpellEditor_Draft("wand", 0, 0, starter);
    ASSERT_EQ(d.graph.nodes.size(), 3u);
    std::string why;
    ASSERT_TRUE(SpellEditor_Insert(d, starter, &why)) << why;
    EXPECT_EQ(d.graph.nodes.size(), 5u) << "3 + (3 - 1): the steps double, the root does not";
    EXPECT_EQ(d.graph.wires.size(), 4u);
    EXPECT_TRUE(SpellEditor_Undo(d));
    EXPECT_EQ(SpellEditor_ProgramText(d.graph), starter);
}

#endif
