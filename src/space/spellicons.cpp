#include "spellicons.h"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <sstream>
#include <unordered_map>
#include <vector>
#include "gpumem.h"

// Each icon is a list of shapes on a 16-unit grid: strokes (round caps and joins: the distance to the path's segments) and
// fills (non-zero winding, edges anti-aliased by the distance to them). Paths are flattened to segments first; a cell is
// 128 px (8 px a unit), so an icon stays sharp at 2 em on the doubled interface (#891) and mipmaps down to 1 em.

namespace {

constexpr int kGrid = 16;               // design units across an icon
constexpr int kPx = 128;                // pixels per cell
constexpr float kScale = (float)kPx / kGrid;
constexpr int kCols = 8;                // cells per atlas row

struct V2 { float x, y; };
struct Sub { std::vector<V2> pts; bool closed = false; };
struct Shape {
    bool fill = false;
    float w = 1.8f;                     // stroke width (units)
    float dashOn = 0, dashOff = 0;      // stroke dash lengths (units); 0: solid
    std::vector<Sub> subs;
};
struct Icon { std::string key; std::vector<Shape> shapes; };

// ---- path parsing (an SVG subset: M L H V C S A Z, upper case absolute, lower case relative) ----
struct PathReader {
    const char* s;
    bool more() { while (*s == ' ' || *s == ',' || *s == '\t') ++s; return *s != 0; }
    bool number(float& out) {
        more();
        if (!(*s == '-' || *s == '+' || *s == '.' || (*s >= '0' && *s <= '9'))) return false;
        char* end = nullptr;
        out = strtof(s, &end);
        if (end == s) return false;
        s = end;
        return true;
    }
    bool numberNext() { more(); return *s == '-' || *s == '+' || *s == '.' || (*s >= '0' && *s <= '9'); }
};

void Cubic(Sub& sub, V2 p0, V2 c1, V2 c2, V2 p3) {
    for (int i = 1; i <= 16; ++i) {
        const float t = i / 16.0f, u = 1 - t;
        sub.pts.push_back({ u * u * u * p0.x + 3 * u * u * t * c1.x + 3 * u * t * t * c2.x + t * t * t * p3.x,
                            u * u * u * p0.y + 3 * u * u * t * c1.y + 3 * u * t * t * c2.y + t * t * t * p3.y });
    }
}

// An SVG elliptical arc from p0 to p1 (the endpoint form, SVG 1.1 appendix F.6.5), flattened.
void Arc(Sub& sub, V2 p0, float rx, float ry, float rotDeg, bool large, bool sweep, V2 p1) {
    if (rx == 0 || ry == 0) { sub.pts.push_back(p1); return; }
    rx = fabsf(rx); ry = fabsf(ry);
    const float phi = rotDeg * 3.14159265f / 180.0f, cs = cosf(phi), sn = sinf(phi);
    const float dx = (p0.x - p1.x) / 2, dy = (p0.y - p1.y) / 2;
    const float x1 = cs * dx + sn * dy, y1 = -sn * dx + cs * dy;
    const float lam = x1 * x1 / (rx * rx) + y1 * y1 / (ry * ry);
    if (lam > 1) { rx *= sqrtf(lam); ry *= sqrtf(lam); }
    float num = rx * rx * ry * ry - rx * rx * y1 * y1 - ry * ry * x1 * x1;
    const float den = rx * rx * y1 * y1 + ry * ry * x1 * x1;
    float k = den > 0 ? sqrtf(std::max(0.0f, num) / den) : 0;
    if (large == sweep) k = -k;
    const float cx1 = k * rx * y1 / ry, cy1 = -k * ry * x1 / rx;
    const float cx = cs * cx1 - sn * cy1 + (p0.x + p1.x) / 2, cy = sn * cx1 + cs * cy1 + (p0.y + p1.y) / 2;
    const auto ang = [](float ux, float uy, float vx, float vy) {
        const float a = atan2f(ux * vy - uy * vx, ux * vx + uy * vy);
        return a;
    };
    const float t1 = ang(1, 0, (x1 - cx1) / rx, (y1 - cy1) / ry);
    float dt = ang((x1 - cx1) / rx, (y1 - cy1) / ry, (-x1 - cx1) / rx, (-y1 - cy1) / ry);
    if (!sweep && dt > 0) dt -= 6.2831853f;
    if (sweep && dt < 0) dt += 6.2831853f;
    const int n = std::max(4, (int)ceilf(fabsf(dt) / 6.2831853f * 48));
    for (int i = 1; i <= n; ++i) {
        const float t = t1 + dt * i / n, ex = rx * cosf(t), ey = ry * sinf(t);
        sub.pts.push_back(i == n ? p1 : V2{ cs * ex - sn * ey + cx, sn * ex + cs * ey + cy });
    }
}

bool ParsePath(const char* text, std::vector<Sub>& out, std::string& err) {
    PathReader r{ text };
    V2 cur{ 0, 0 }, start{ 0, 0 }, lastCtrl{ 0, 0 };
    char cmd = 0, prev = 0;
    Sub* sub = nullptr;
    const auto begin = [&](V2 p) { out.push_back({}); sub = &out.back(); sub->pts.push_back(p); start = p; };
    while (r.more()) {
        if (!r.numberNext()) cmd = *r.s++;
        else if (!cmd) { err = "a path must start with a command"; return false; }
        const bool rel = cmd >= 'a' && cmd <= 'z';
        const char up = (char)(rel ? cmd - 32 : cmd);
        const V2 o = rel ? cur : V2{ 0, 0 };
        float a[7];
        const auto read = [&](int n) {
            for (int i = 0; i < n; ++i)
                if (!r.number(a[i])) { err = std::string("bad number after '") + cmd + "'"; return false; }
            return true;
        };
        if (up != 'M' && up != 'Z' && !sub) begin(cur);
        switch (up) {
        case 'M':
            if (!read(2)) return false;
            cur = { o.x + a[0], o.y + a[1] };
            begin(cur);
            cmd = rel ? 'l' : 'L'; // further pairs are lines
            break;
        case 'L': if (!read(2)) return false; cur = { o.x + a[0], o.y + a[1] }; sub->pts.push_back(cur); break;
        case 'H': if (!read(1)) return false; cur.x = (rel ? cur.x : 0) + a[0]; sub->pts.push_back(cur); break;
        case 'V': if (!read(1)) return false; cur.y = (rel ? cur.y : 0) + a[0]; sub->pts.push_back(cur); break;
        case 'C': {
            if (!read(6)) return false;
            const V2 c1{ o.x + a[0], o.y + a[1] }, c2{ o.x + a[2], o.y + a[3] }, p{ o.x + a[4], o.y + a[5] };
            Cubic(*sub, cur, c1, c2, p);
            lastCtrl = c2; cur = p;
            break;
        }
        case 'S': {
            if (!read(4)) return false;
            const char pu = (char)(prev >= 'a' ? prev - 32 : prev);
            const V2 c1 = (pu == 'C' || pu == 'S') ? V2{ 2 * cur.x - lastCtrl.x, 2 * cur.y - lastCtrl.y } : cur;
            const V2 c2{ o.x + a[0], o.y + a[1] }, p{ o.x + a[2], o.y + a[3] };
            Cubic(*sub, cur, c1, c2, p);
            lastCtrl = c2; cur = p;
            break;
        }
        case 'A': {
            if (!read(7)) return false;
            const V2 p{ o.x + a[5], o.y + a[6] };
            Arc(*sub, cur, a[0], a[1], a[2], a[3] != 0, a[4] != 0, p);
            cur = p;
            break;
        }
        case 'Z':
            if (sub) { sub->closed = true; cur = start; sub = nullptr; }
            break;
        default: err = std::string("unknown path command '") + cmd + "'"; return false;
        }
        prev = cmd;
        if (up == 'Z') cmd = 0;
    }
    return true;
}

Sub CirclePoly(float cx, float cy, float r) {
    Sub s;
    s.closed = true;
    for (int i = 0; i < 48; ++i) s.pts.push_back({ cx + r * cosf(i * 6.2831853f / 48), cy + r * sinf(i * 6.2831853f / 48) });
    return s;
}

// A stroke's subpaths cut into dashes (on/off lengths along the path). SVG dashes have butt ends, but strokes here paint
// round ends of radius half: each dash is trimmed by half at both ends so its caps stop where the SVG dash does (or the
// gaps of a thick stroke close up).
std::vector<Sub> Dashed(const std::vector<Sub>& subs, float svgOn, float svgOff, float half) {
    const float on = std::max(svgOn - 2 * half, 0.02f), off = svgOn + svgOff - on, lead = (svgOn - on) * 0.5f;
    std::vector<Sub> out;
    for (const Sub& s : subs) {
        std::vector<V2> pts = s.pts;
        if (s.closed && !pts.empty()) pts.push_back(pts.front());
        float phase = off - lead; bool drawing = false; // the path starts in the lead-in gap
        Sub cur; cur.pts.push_back(pts[0]);
        for (size_t i = 1; i < pts.size(); ++i) {
            V2 a = pts[i - 1];
            const V2 b = pts[i];
            float len = hypotf(b.x - a.x, b.y - a.y);
            while (len > 0) {
                const float left = (drawing ? on : off) - phase;
                if (left >= len) { phase += len; if (drawing) cur.pts.push_back(b); break; }
                const float t = left / len;
                const V2 m{ a.x + (b.x - a.x) * t, a.y + (b.y - a.y) * t };
                if (drawing) { cur.pts.push_back(m); out.push_back(cur); cur = Sub{}; }
                else cur.pts = { m };
                drawing = !drawing; phase = 0; len -= left; a = m;
            }
        }
        if (drawing && cur.pts.size() > 1) out.push_back(cur);
    }
    return out;
}

bool ParseIcons(const std::string& text, std::vector<Icon>& icons, std::string& error) {
    std::istringstream in(text);
    std::string line;
    int lineNo = 0;
    std::unordered_map<std::string, int> seen;
    while (std::getline(in, line)) {
        ++lineNo;
        if (!line.empty() && line.back() == '\r') line.pop_back();
        const size_t first = line.find_first_not_of(" \t");
        if (first == std::string::npos || line[first] == '#') continue;
        const auto fail = [&](const std::string& why) { error = "spellicons.txt:" + std::to_string(lineNo) + ": " + why; return false; };
        if (line.compare(first, 5, "icon ") != 0) return fail("expected 'icon <key> | <shapes>'");
        const size_t bar = line.find('|');
        if (bar == std::string::npos) return fail("no '|' after the key");
        std::istringstream ks(line.substr(first + 5, bar - first - 5));
        Icon icon;
        ks >> icon.key;
        if (icon.key.empty()) return fail("no key");
        if (seen.count(icon.key)) return fail("duplicate key " + icon.key);
        std::string rest = line.substr(bar + 1);
        size_t pos = 0;
        while (pos <= rest.size()) {
            const size_t semi = rest.find(';', pos);
            std::string part = rest.substr(pos, semi == std::string::npos ? std::string::npos : semi - pos);
            pos = semi == std::string::npos ? rest.size() + 1 : semi + 1;
            std::istringstream ps(part);
            std::string kind;
            if (!(ps >> kind)) continue;
            Shape sh;
            std::string err;
            if (kind == "fill" || kind == "stroke") {
                sh.fill = kind == "fill";
                if (!sh.fill && !(ps >> sh.w)) return fail("stroke needs a width");
                std::streampos at = ps.tellg();
                std::string word;
                if (!sh.fill && (ps >> word) && word == "dash") { if (!(ps >> sh.dashOn >> sh.dashOff)) return fail("dash needs two lengths"); }
                else { ps.clear(); ps.seekg(at); }
                std::string path;
                std::getline(ps, path);
                if (!ParsePath(path.c_str(), sh.subs, err)) return fail(err);
                if (sh.subs.empty()) return fail("an empty path");
                if (sh.dashOn > 0) sh.subs = Dashed(sh.subs, sh.dashOn, sh.dashOff, sh.w * 0.5f);
            } else if (kind == "circle") {
                float cx, cy, r;
                if (!(ps >> cx >> cy >> r)) return fail("circle needs cx cy r");
                sh.fill = true;
                sh.subs.push_back(CirclePoly(cx, cy, r));
            } else if (kind == "ring") {
                float cx, cy, r;
                if (!(ps >> cx >> cy >> r >> sh.w)) return fail("ring needs cx cy r width");
                sh.subs.push_back(CirclePoly(cx, cy, r));
            } else return fail("unknown shape '" + kind + "'");
            icon.shapes.push_back(std::move(sh));
        }
        if (icon.shapes.empty()) return fail("no shapes");
        seen[icon.key] = (int)icons.size();
        icons.push_back(std::move(icon));
    }
    if (!seen.count("fallback")) { error = "spellicons.txt: no 'fallback' icon"; return false; }
    return true;
}

float SegDist(V2 p, V2 a, V2 b) {
    const float ex = b.x - a.x, ey = b.y - a.y, wx = p.x - a.x, wy = p.y - a.y;
    const float l2 = ex * ex + ey * ey;
    const float t = l2 > 1e-9f ? std::min(1.0f, std::max(0.0f, (wx * ex + wy * ey) / l2)) : 0.0f;
    return hypotf(wx - ex * t, wy - ey * t);
}

// One icon into a kPx x kPx alpha mask (white, coverage in alpha): the union of its shapes.
void PaintIcon(const Icon& icon, std::vector<float>& alpha) {
    alpha.assign(kPx * kPx, 0.0f);
    for (const Shape& sh : icon.shapes) {
        float x0 = 1e9f, y0 = 1e9f, x1 = -1e9f, y1 = -1e9f;
        for (const Sub& s : sh.subs)
            for (const V2& p : s.pts) { x0 = std::min(x0, p.x); y0 = std::min(y0, p.y); x1 = std::max(x1, p.x); y1 = std::max(y1, p.y); }
        const float pad = (sh.fill ? 0.0f : sh.w * 0.5f) + 1.0f / kScale;
        const int px0 = std::max(0, (int)floorf((x0 - pad) * kScale)), px1 = std::min(kPx - 1, (int)ceilf((x1 + pad) * kScale));
        const int py0 = std::max(0, (int)floorf((y0 - pad) * kScale)), py1 = std::min(kPx - 1, (int)ceilf((y1 + pad) * kScale));
        for (int y = py0; y <= py1; ++y)
            for (int x = px0; x <= px1; ++x) {
                const V2 p{ (x + 0.5f) / kScale, (y + 0.5f) / kScale };
                float d = 1e9f;
                int wind = 0;
                for (const Sub& s : sh.subs) {
                    const size_t n = s.pts.size();
                    const bool closed = s.closed || sh.fill; // a fill closes every subpath
                    for (size_t i = 0; i + 1 < n + (closed ? 1 : 0); ++i) {
                        const V2 a = s.pts[i], b = s.pts[(i + 1) % n];
                        d = std::min(d, SegDist(p, a, b));
                        if (sh.fill) {
                            const float c = (b.x - a.x) * (p.y - a.y) - (p.x - a.x) * (b.y - a.y);
                            if (a.y <= p.y) { if (b.y > p.y && c > 0) ++wind; }
                            else if (b.y <= p.y && c < 0) --wind;
                        }
                    }
                    if (n == 1) d = std::min(d, hypotf(p.x - s.pts[0].x, p.y - s.pts[0].y));
                }
                const float cov = sh.fill ? std::min(1.0f, std::max(0.0f, 0.5f + (wind != 0 ? d : -d) * kScale))
                                          : std::min(1.0f, std::max(0.0f, 0.5f + (sh.w * 0.5f - d) * kScale));
                float& a = alpha[y * kPx + x];
                a = std::max(a, cov);
            }
    }
}

Texture2D atlas{};
Image atlasImage{};
std::unordered_map<std::string, int> cellOf;
int fallbackCell = 0;

} // namespace

bool SpellIcons_LoadText(const std::string& text, std::string& error) {
    std::vector<Icon> icons;
    if (!ParseIcons(text, icons, error)) return false;
    const int n = (int)icons.size(), rows = (n + kCols - 1) / kCols;
    Image img = GenImageColor(kCols * kPx, rows * kPx, BLANK);
    Color* out = (Color*)img.data;
    std::vector<float> alpha;
    for (int i = 0; i < n; ++i) {
        PaintIcon(icons[i], alpha);
        const int ox = (i % kCols) * kPx, oy = (i / kCols) * kPx;
        for (int y = 0; y < kPx; ++y)
            for (int x = 0; x < kPx; ++x)
                out[(oy + y) * img.width + ox + x] = { 255, 255, 255, (unsigned char)(alpha[y * kPx + x] * 255.0f + 0.5f) };
    }
    SpellIcons_Unload();
    atlasImage = img;
    for (int i = 0; i < n; ++i) cellOf[icons[i].key] = i;
    fallbackCell = cellOf["fallback"];
    if (IsWindowReady()) {
        GpuMemTag gm_("spell icons"); // VRAM accounting (#302, #1603)
        atlas = LoadTextureFromImage(atlasImage);
        GenTextureMipmaps(&atlas);
        SetTextureFilter(atlas, TEXTURE_FILTER_TRILINEAR);
    }
    return true;
}

bool SpellIcons_Init(const char* path) {
    char* text = LoadFileText(path);
    if (!text) { TraceLog(LOG_WARNING, "spell icons: %s not found", path); return false; }
    std::string error;
    const bool ok = SpellIcons_LoadText(text, error);
    UnloadFileText(text);
    if (!ok) TraceLog(LOG_WARNING, "spell icons: %s", error.c_str());
    return ok;
}

void SpellIcons_Unload() {
    if (atlas.id > 0) UnloadTexture(atlas);
    if (atlasImage.data) UnloadImage(atlasImage);
    atlas = Texture2D{};
    atlasImage = Image{};
    cellOf.clear();
}

bool SpellIcons_Has(const std::string& key) { return cellOf.count(key) > 0; }
Texture2D SpellIcons_Texture() { return atlas; }

Rectangle SpellIcons_Source(const std::string& key) {
    if (!atlasImage.data) return { 0, 0, 0, 0 };
    auto it = cellOf.find(key);
    const int c = it == cellOf.end() ? fallbackCell : it->second;
    return { (float)((c % kCols) * kPx), (float)((c / kCols) * kPx), (float)kPx, (float)kPx };
}

void SpellIcons_UV(const std::string& key, float uv0[2], float uv1[2]) {
    const Rectangle r = SpellIcons_Source(key);
    const float w = (float)std::max(atlasImage.width, 1), h = (float)std::max(atlasImage.height, 1);
    uv0[0] = r.x / w; uv0[1] = r.y / h;
    uv1[0] = (r.x + r.width) / w; uv1[1] = (r.y + r.height) / h;
}

void SpellIcons_Draw(const std::string& key, Rectangle dst, Color tint) {
    if (atlas.id == 0) return;
    DrawTexturePro(atlas, SpellIcons_Source(key), dst, { 0, 0 }, 0.0f, tint);
}

bool SpellIcons_SaveSheet(const char* path, Color ground, Color ink) {
    if (!atlasImage.data) return false;
    Image sheet = GenImageColor(atlasImage.width, atlasImage.height, ground);
    ImageDraw(&sheet, atlasImage, { 0, 0, (float)atlasImage.width, (float)atlasImage.height },
              { 0, 0, (float)atlasImage.width, (float)atlasImage.height }, ink);
    const bool ok = ExportImage(sheet, path);
    UnloadImage(sheet);
    return ok;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {
float CellAlpha(const char* key, float ux, float uy) { // the painted coverage at a design point (no window: CPU image only)
    const Rectangle r = SpellIcons_Source(key);
    const int x = (int)r.x + (int)(ux * kScale), y = (int)r.y + (int)(uy * kScale);
    return ((Color*)atlasImage.data)[y * atlasImage.width + x].a / 255.0f;
}
}

TEST(SpellIcons, PaintsFillsStrokesArcsAndFallsBack) {
    std::string err;
    ASSERT_TRUE(SpellIcons_LoadText("icon fallback | fill M0 0H16V16H0z\n"
                                    "icon line | stroke 2 M2 8h12\n"
                                    "icon dot | circle 8 8 3\n"
                                    "icon arc | stroke 2 M2 8a6 6 0 0 1 12 0\n"
                                    "icon dash | stroke 2 dash 2 2 M0 8h16\n", err)) << err;
    EXPECT_GT(CellAlpha("line", 8, 8), 0.95f);       // on the line
    EXPECT_LT(CellAlpha("line", 8, 11), 0.05f);      // 3 units off it (half width 1)
    EXPECT_GT(CellAlpha("dot", 8, 8), 0.95f);
    EXPECT_LT(CellAlpha("dot", 8, 12), 0.05f);
    EXPECT_GT(CellAlpha("arc", 8, 2), 0.95f);        // the arc's top: y down, so a sweep-1 arc from the left passes over
    EXPECT_LT(CellAlpha("arc", 8, 14), 0.05f);
    EXPECT_GT(CellAlpha("dash", 1, 8), 0.95f);       // the first dash, 0-2
    EXPECT_LT(CellAlpha("dash", 3, 8), 0.05f);       // the first gap, 2-4: SVG's butt ends (the caps must not close it)
    EXPECT_GT(CellAlpha("dash", 5, 8), 0.95f);       // the second dash, 4-6
    EXPECT_GT(CellAlpha("nothing", 8, 8), 0.95f);    // an unknown key: the fallback (a full square)
    EXPECT_FALSE(SpellIcons_Has("nothing"));
    EXPECT_FALSE(SpellIcons_LoadText("icon a | fill M0 0H4V4z\n", err)); // no fallback
    EXPECT_FALSE(SpellIcons_LoadText("icon fallback | fill M0 0Q4 4z\n", err)); // Q is not supported
    EXPECT_NE(err.find(":1:"), std::string::npos);
    EXPECT_TRUE(SpellIcons_Has("line"));             // a failed load keeps the last atlas
    SpellIcons_Unload();
}

TEST(SpellIcons, TheGameFileLoads) {
    std::string err;
    char* text = LoadFileText("resources/data/spellicons.txt");
    ASSERT_NE(text, nullptr);
    const bool ok = SpellIcons_LoadText(text, err);
    UnloadFileText(text);
    ASSERT_TRUE(ok) << err;
    for (const char* k : { "class:R", "class:C", "class:E", "class:M", "class:T", "class:X", "class:K", "pin:flow", "pin:deliver",
                           "pin:event", "root", "touch", "self", "burn", "chill", "heal", "light", "power", "range", "on_hit",
                           "after", "twin", "repeat", "echo", "if_hurt", "shock", "bleed", "poison", "if_creature", "lock" })
        EXPECT_TRUE(SpellIcons_Has(k)) << k;
    SpellIcons_Unload();
}
#endif
