#include "shadercheck.h"
#include "external/glad.h"
#include "gpucompute.h"

#include <cstdio>
#include <filesystem>
#include <algorithm>
#include <set>
#include <string>
#include <vector>

namespace {
namespace fs = std::filesystem;

std::string GetInfoLog(GLuint obj, bool shader) {
    GLint len = 0;
    if (shader) glGetShaderiv(obj, GL_INFO_LOG_LENGTH, &len); else glGetProgramiv(obj, GL_INFO_LOG_LENGTH, &len);
    if (len <= 0) return "";
    std::vector<char> buf(static_cast<size_t>(len));
    if (shader) glGetShaderInfoLog(obj, len, nullptr, buf.data()); else glGetProgramInfoLog(obj, len, nullptr, buf.data());
    return std::string(buf.data());
}

bool CompileShader(GLenum type, const std::string& src, GLuint& out, std::string& log) {
    out = glCreateShader(type);
    if (!out) { log = "glCreateShader failed"; return false; }
    const char* p = src.c_str();
    glShaderSource(out, 1, &p, nullptr);
    glCompileShader(out);
    GLint ok = GL_FALSE;
    glGetShaderiv(out, GL_COMPILE_STATUS, &ok);
    if (!ok) { log = GetInfoLog(out, true); return false; }
    return true;
}

const char* kMismatchVs = "#version 330\nout vec2 uv; void main() { uv = vec2(0.0); }\n";
const char* kMismatchFs = "#version 330\nin vec3 uv; out vec4 finalColor; void main() { finalColor = vec4(uv.x, uv.y, 0.0, 1.0); }\n";

bool CheckUnit(const std::string& name, const std::string& vs, const std::string& fs, bool compute, bool probe = false) {
    std::string log;
    GLuint vsObj = 0, fsObj = 0;
    bool ok = true;
    if (compute) {
        ok = CompileShader(GL_COMPUTE_SHADER, fs, fsObj, log);
        if (ok) { // link a compute-only program too, so the link status is exercised
            GLuint prog = glCreateProgram();
            glAttachShader(prog, fsObj);
            glLinkProgram(prog);
            GLint linked = GL_FALSE;
            glGetProgramiv(prog, GL_LINK_STATUS, &linked);
            if (!linked) { log = GetInfoLog(prog, false); ok = false; }
            glDeleteProgram(prog);
        }
        if (fsObj) glDeleteShader(fsObj);
    } else if (vs.empty()) {
        ok = CompileShader(GL_FRAGMENT_SHADER, fs, fsObj, log);
        if (fsObj) glDeleteShader(fsObj);
    } else {
        ok = CompileShader(GL_VERTEX_SHADER, vs, vsObj, log);
        if (ok) ok = CompileShader(GL_FRAGMENT_SHADER, fs, fsObj, log);
        if (ok) {
            GLuint prog = glCreateProgram();
            glAttachShader(prog, vsObj);
            glAttachShader(prog, fsObj);
            if (probe) {
                glBindAttribLocation(prog, 0, "vertexPosition");
                static const char* kVaryings[] = { "fragChunkPos", "fragNormal", "fragDepth" };
                glTransformFeedbackVaryings(prog, 3, kVaryings, GL_INTERLEAVED_ATTRIBS);
            }
            glLinkProgram(prog);
            GLint linked = GL_FALSE;
            glGetProgramiv(prog, GL_LINK_STATUS, &linked);
            if (!linked) { log = GetInfoLog(prog, false); ok = false; }
            glDeleteProgram(prog);
        }
        if (vsObj) glDeleteShader(vsObj);
        if (fsObj) glDeleteShader(fsObj);
    }
    std::printf("%s %s\n", ok ? "ok" : "FAIL", name.c_str());
    if (!ok && !log.empty()) std::printf("%s\n", log.c_str());
    return ok;
}

std::string StemOf(const std::string& path) {
    const size_t slash = path.find_last_of("/\\");
    const size_t dot = path.find_last_of('.');
    return path.substr(slash == std::string::npos ? 0 : slash + 1, dot == std::string::npos ? std::string::npos : dot - (slash == std::string::npos ? 0 : slash + 1));
}

std::string DirOf(const std::string& path) {
    const size_t slash = path.find_last_of("/\\");
    return slash == std::string::npos ? std::string() : path.substr(0, slash + 1);
}

std::string Join(const std::string& dir, const std::string& file) { return dir + file; }
}

ShaderCheck_Discovery ShaderCheck_Discover(const std::string& root) {
    ShaderCheck_Discovery d;
    std::error_code ec;
    if (!fs::exists(root, ec)) return d;
    for (const auto& e : fs::recursive_directory_iterator(root, ec)) {
        if (!e.is_regular_file(ec)) continue;
        const std::string rel = fs::relative(e.path(), root, ec).generic_string();
        auto ends = [&](const char* ext) { const size_t n = std::string(ext).size(); return rel.size() >= n && rel.compare(rel.size() - n, n, ext) == 0; };
        if (ends(".vs")) d.vs.push_back(rel);
        else if (ends(".fs")) d.fs.push_back(rel);
        else if (ends(".comp")) d.comp.push_back(rel);
    }
    std::sort(d.vs.begin(), d.vs.end());
    std::sort(d.fs.begin(), d.fs.end());
    std::sort(d.comp.begin(), d.comp.end());
    return d;
}

std::vector<std::string> ShaderCheck_PairsForFs(const std::string& fsPath) {
    const std::string file = StemOf(fsPath) + ".fs";
    const std::string dir = DirOf(fsPath);
    if (file == "art_depth.fs") return {Join(dir, "art.vs")};
    if (file == "tree_depth.fs") return {Join(dir, "trees.vs")};
    if (file == "atmosphere.fs" || file == "skyhalf.fs" || file == "skybox.fs") return {Join(dir, "skybox.vs")};
    if (file == "water.fs") return {Join(dir, "water.vs"), Join(dir, "water_surface.vs")};
    if (file == "splat.fs") return {Join(dir, "splat.vs"), Join(dir, "splat_fx.vs")};
    return {Join(dir, StemOf(fsPath) + ".vs")};
}

int ShaderCheck_Run() {
    bool allOk = true;
    const ShaderCheck_Discovery d = ShaderCheck_Discover("resources");
    std::set<std::string> usedVs, checkedFs, checkedComp;
    for (const std::string& f : d.fs) {
        std::vector<std::string> inc;
        const std::string fsSrc = LoadShaderSource("resources/" + f, inc);
        for (const std::string& v : ShaderCheck_PairsForFs(f)) {
            std::vector<std::string> vinc;
            const std::string vsSrc = LoadShaderSource("resources/" + v, vinc);
            usedVs.insert(v);
            checkedFs.insert(f);
            if (fsSrc.empty() || vsSrc.empty()) { std::printf("FAIL %s + %s (missing source)\n", v.c_str(), f.c_str()); allOk = false; continue; }
            if (!CheckUnit(v + " + " + f, vsSrc, fsSrc, false)) allOk = false;
        }
    }
    for (const std::string& c : d.comp) {
        std::vector<std::string> inc;
        const std::string src = LoadShaderSource("resources/" + c, inc);
        checkedComp.insert(c);
        if (src.empty()) { std::printf("FAIL %s (missing source)\n", c.c_str()); allOk = false; continue; }
        if (!CheckUnit(c, "", src, true)) allOk = false;
    }
    // Embedded providers, one per shader owner.
    auto checkEmbedded = [&](const std::vector<ShaderCheck_Unit>& units) {
        for (const auto& u : units) {
            if (u.compute) { if (!CheckUnit(u.name, "", u.fs, true)) allOk = false; }
            else if (!CheckUnit(u.name, u.vs, u.fs, false, u.probe)) allOk = false;
        }
    };
    checkEmbedded(SceneTarget_EmbeddedShaders());
    checkEmbedded(SkyPhys_EmbeddedShaders());
    checkEmbedded(NewWorld_EmbeddedShaders());
    checkEmbedded(Navigation_EmbeddedShaders());
    checkEmbedded(WaterHF_EmbeddedShaders());

    for (const std::string& v : d.vs) if (!usedVs.count(v)) { std::printf("FAIL unreached %s\n", v.c_str()); allOk = false; }
    for (const std::string& f : d.fs) if (!checkedFs.count(f)) { std::printf("FAIL unreached %s\n", f.c_str()); allOk = false; }
    for (const std::string& c : d.comp) if (!checkedComp.count(c)) { std::printf("FAIL unreached %s\n", c.c_str()); allOk = false; }

    // Self-tests: each broken shader must fail; a pass means the checker itself is broken.
    if (CheckUnit("selftest-broken-fragment", "", "#version 330\nvoid main( {", false)) allOk = false;
    if (CheckUnit("selftest-undefined", "", "#version 330\nvoid main() { vec4 color = vec4(undefined_xyz, 1.0); }", false)) allOk = false;
    if (CheckUnit("selftest-mismatch", kMismatchVs, kMismatchFs, false)) allOk = false;
    return allOk ? 0 : 1;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(ShaderCheck, PairTable) {
    EXPECT_EQ(ShaderCheck_PairsForFs("resources/art_depth.fs"), (std::vector<std::string>{"resources/art.vs"}));
    EXPECT_EQ(ShaderCheck_PairsForFs("resources/tree_depth.fs"), (std::vector<std::string>{"resources/trees.vs"}));
    EXPECT_EQ(ShaderCheck_PairsForFs("resources/atmosphere.fs"), (std::vector<std::string>{"resources/skybox.vs"}));
    EXPECT_EQ(ShaderCheck_PairsForFs("resources/skyhalf.fs"), (std::vector<std::string>{"resources/skybox.vs"}));
    EXPECT_EQ(ShaderCheck_PairsForFs("resources/skybox.fs"), (std::vector<std::string>{"resources/skybox.vs"}));
    EXPECT_EQ(ShaderCheck_PairsForFs("resources/water.fs"), (std::vector<std::string>{"resources/water.vs", "resources/water_surface.vs"}));
    EXPECT_EQ(ShaderCheck_PairsForFs("resources/splat.fs"), (std::vector<std::string>{"resources/splat.vs", "resources/splat_fx.vs"}));
    EXPECT_EQ(ShaderCheck_PairsForFs("resources/lighting.fs"), (std::vector<std::string>{"resources/lighting.vs"}));
}

TEST(ShaderCheck, DiscoversAll) {
    const ShaderCheck_Discovery d = ShaderCheck_Discover("resources");
    EXPECT_EQ(d.vs.size(), 21u);
    EXPECT_EQ(d.fs.size(), 23u);
    EXPECT_EQ(d.comp.size(), 10u);
}

TEST(ShaderCheck, MismatchSelfTestUsesUv) {
    EXPECT_NE(std::string(kMismatchVs).find("out vec2 uv"), std::string::npos);
    EXPECT_NE(std::string(kMismatchFs).find("in vec3 uv"), std::string::npos);
    EXPECT_NE(std::string(kMismatchFs).find("finalColor = vec4(uv.x, uv.y"), std::string::npos);
}
TEST(ShaderCheck, ProbeProvider) {
    const std::vector<ShaderCheck_Unit> units = WaterHF_EmbeddedShaders();
    ASSERT_EQ(units.size(), 1u);
    EXPECT_EQ(units[0].name, "water_surface probe");
    EXPECT_TRUE(units[0].probe);
    EXPECT_FALSE(units[0].compute);
    EXPECT_NE(units[0].vs.find("#version"), std::string::npos);
    EXPECT_NE(units[0].fs.find("finalColor"), std::string::npos);
}
TEST(ShaderCheck, WaterFsHasNoLookOrRule1) {
    std::vector<std::string> inc;
    const std::string src = LoadShaderSource("resources/water.fs", inc);
    ASSERT_FALSE(src.empty());
    EXPECT_EQ(src.find("uniform int look;"), std::string::npos);
    EXPECT_EQ(src.find("foamMask"), std::string::npos);
    EXPECT_EQ(src.find("tiltByHeight"), std::string::npos); // (#6036) look C has no torn foam
    EXPECT_EQ(src.find("foamRule == 1"), std::string::npos);
    EXPECT_NE(src.find("uniform int foamRule;"), std::string::npos);
}
TEST(ShaderCheck, WaterFsPatternSpeedUngated) {
    std::vector<std::string> inc;
    const std::string src = LoadShaderSource("resources/water.fs", inc);
    ASSERT_FALSE(src.empty());
    EXPECT_NE(src.find("float patSpeed"), std::string::npos);
    // (#6638) steep faces blend the fixed-direction crests back to the dot(p, fd) crests by `face`.
    EXPECT_NE(src.find("float face = fragS0 > 0.5 ? smoothstep(0.08, 0.2, 1.0 - ny) : 0.0;"), std::string::npos);
    EXPECT_NE(src.find("crest = mix(crest, mix(cos(c0), cos(c1), abs(q0 * 2.0 - 1.0)), face);"), std::string::npos);
    EXPECT_NE(src.find("float foamSpeed"), std::string::npos);
    EXPECT_NE(src.find("waveHeight(p, nb, time, 1.0,"), std::string::npos);
    EXPECT_NE(src.find("float h1 ="), std::string::npos);
    EXPECT_NE(src.find("float ampEff = lookC ? amp : 1.0;"), std::string::npos);
    EXPECT_EQ(src.find("dFdx(hw)"), std::string::npos);
    EXPECT_EQ(src.find("dFdy(hw)"), std::string::npos);
    EXPECT_EQ(src.find("s0Diag"), std::string::npos);
    // Edge blend on the pattern speed is faded in on the ungated speed, never a hard > 0.01 step.
    EXPECT_NE(src.find("mix(patSpeed, s0EdgeSpeed(fragPosition, patSpeed), smoothstep(0.01, 0.05, patSpeed))"), std::string::npos);
    EXPECT_EQ(src.find("patSpeed > 0.01"), std::string::npos);
    // S0 crests cross-fade two neighbouring fixed directions by the current's angle.
    EXPECT_NE(src.find("int di = j == 0 ? i : (i + 1) % 8;"), std::string::npos);
    EXPECT_NE(src.find("float ph = dot(cl, dir) * 4.0 + float(di) * 2.4;"), std::string::npos);
    const size_t flowAmtPos = src.find("float flowAmt");
    const size_t foamPos = src.find("if (foamSpeed > 0.01)");
    ASSERT_NE(flowAmtPos, std::string::npos);
    ASSERT_NE(foamPos, std::string::npos);
    EXPECT_LT(flowAmtPos, foamPos);
    EXPECT_NE(src.substr(flowAmtPos, foamPos - flowAmtPos).find("patSpeed"), std::string::npos);
}
// (#6036) look C is on all water or on S0's surface only; narrowing it to S0's surface is the one constant.
TEST(ShaderCheck, WaterFsLookCHasOneSwitch) {
    std::vector<std::string> inc;
    const std::string src = LoadShaderSource("resources/water.fs", inc);
    ASSERT_FALSE(src.empty());
    EXPECT_TRUE(src.find("const bool kLookOldWater = true;") != std::string::npos ||
                src.find("const bool kLookOldWater = false;") != std::string::npos);
    EXPECT_NE(src.find("lookC = fragKind == 0 && lookRule != 0 && (kLookOldWater || fragS0 > 0.5);"), std::string::npos);
    EXPECT_NE(src.find("uniform int lookRule;"), std::string::npos);
    size_t count = 0, pos = 0;
    while ((pos = src.find("fragS0 > 0.5", pos)) != std::string::npos) { ++count; ++pos; }
    EXPECT_EQ(count, 7u); // the switch, foam v6, S0's fade-in, a cellar's unlit water (#6427: not look C), fixed-direction crests, steep-face ny and face (#6638)
    EXPECT_NE(src.find("float open = fragS0 > 0.5 && fragShut > 0.5 ? 0.0 : 1.0;"), std::string::npos);
}
TEST(ShaderCheck, WaterFsFoamEarlyExit) {
    std::vector<std::string> inc;
    const std::string src = LoadShaderSource("resources/water.fs", inc);
    ASSERT_FALSE(src.empty());
    // no noise where no foam can show: none at all there, and the strand noise only where strands are drawn
    EXPECT_NE(src.find("bool none = face == 0.0 && (1.8 * most < 0.002 || (1.8 * most <= 0.02 && far == 0.0));"), std::string::npos);
    EXPECT_NE(src.find("if (thin < 1.0 && far < 1.0) {"), std::string::npos);
}
TEST(ShaderCheck, WaterFsFallFetchedOnce) {
    std::vector<std::string> inc;
    const std::string src = LoadShaderSource("resources/water.fs", inc);
    ASSERT_FALSE(src.empty());
    size_t count = 0, pos = 0;
    while ((pos = src.find("texture(s0Fall", pos)) != std::string::npos) { ++count; ++pos; }
    EXPECT_EQ(count, 1u);
    EXPECT_NE(src.find("f = fallAt;"), std::string::npos);
}
#endif // RAYLIBGAME_UNIT_TESTS
