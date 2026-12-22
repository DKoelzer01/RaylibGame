// Source check for the splat prototype shaders (#3834 step 2, resources/splat.vs and .fs): both stages must keep the
// contract Splat (src/engine/splat.h) and the renderer rely on - GLSL 4.30, the Splats buffer on binding 21, the
// billboard built from gl_VertexID/gl_InstanceID, and the additive Gaussian in the fragment stage. The C++ side loads
// these files through HotShader , so nothing here touches GL: gtest runs from the repo root.
#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <fstream>
#include <string>

static std::string ReadFile(const char* p) {
    std::ifstream f(p);
    if (!f) return std::string();
    std::string s((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
    return s;
}

TEST(SplatShaders, BothStagesFollowTheSplatContract) {
    const std::string vs = ReadFile("resources/splat.vs");
    const std::string fs = ReadFile("resources/splat.fs");
    EXPECT_FALSE(vs.empty()) << "resources/splat.vs not readable from the repo root";
    EXPECT_FALSE(fs.empty()) << "resources/splat.fs not readable from the repo root";
    EXPECT_NE(vs.find("#version 430"), std::string::npos);
    EXPECT_NE(fs.find("#version 430"), std::string::npos);
    EXPECT_NE(vs.find("binding = 21"), std::string::npos) << "the Splats buffer must stay on binding 21";
    EXPECT_NE(vs.find("Splats"), std::string::npos);
    EXPECT_NE(vs.find("uint words[]"), std::string::npos) << "32 bytes = 8 uints per splat; no 8-bit storage types in GL 4.3";
    EXPECT_EQ(vs.find("int8_t"), std::string::npos) << "GL_EXT_shader_8bit_storage is not core";
    EXPECT_NE(vs.find("uView"), std::string::npos);
    EXPECT_NE(vs.find("uProj"), std::string::npos);
    EXPECT_NE(vs.find("uRenderOrigin"), std::string::npos);
    EXPECT_NE(vs.find("gl_VertexID"), std::string::npos) << "the quad comes from the vertex id, no attributes";
    EXPECT_NE(vs.find("gl_InstanceID"), std::string::npos) << "splat i = gl_InstanceID";
    EXPECT_NE(fs.find("exp("), std::string::npos) << "the Gaussian falloff";
    EXPECT_NE(fs.find("discard"), std::string::npos) << "outside the unit disc";
    EXPECT_NE(fs.find("fragColor"), std::string::npos);
}

TEST(SplatShaders, VertexShaderReadsTheSortedIndex) {
    const std::string vs = ReadFile("resources/splat.vs");
    EXPECT_FALSE(vs.empty()) << "resources/splat.vs not readable from the repo root";
    EXPECT_NE(vs.find("binding = 23"), std::string::npos) << "the sorted index buffer must stay on binding 23";
    EXPECT_NE(vs.find("Sorted"), std::string::npos);
    EXPECT_NE(vs.find("idx[gl_InstanceID]"), std::string::npos) << "the draw order comes from the sorted index";
    EXPECT_NE(vs.find("binding = 21"), std::string::npos) << "the Splats buffer must stay on binding 21";
    EXPECT_NE(vs.find("Splats"), std::string::npos);
    EXPECT_NE(vs.find("gl_InstanceID"), std::string::npos);
    EXPECT_NE(vs.find("gl_VertexID"), std::string::npos) << "the quad comes from the vertex id, no attributes";
}

TEST(SplatShaders, SortShadersFollowTheContract) {
    const std::string keys = ReadFile("resources/compute/splat_keys.comp");
    const std::string sort = ReadFile("resources/compute/splat_sort.comp");
    EXPECT_FALSE(keys.empty()) << "resources/compute/splat_keys.comp not readable from the repo root";
    EXPECT_FALSE(sort.empty()) << "resources/compute/splat_sort.comp not readable from the repo root";
    EXPECT_NE(keys.find("#version 430"), std::string::npos);
    EXPECT_NE(sort.find("#version 430"), std::string::npos);
    EXPECT_NE(keys.find("local_size_x = 256"), std::string::npos);
    EXPECT_NE(sort.find("local_size_x = 256"), std::string::npos);
    EXPECT_NE(keys.find("binding = 21"), std::string::npos) << "the Splats buffer must stay on binding 21";
    EXPECT_NE(keys.find("binding = 22"), std::string::npos);
    EXPECT_NE(keys.find("binding = 23"), std::string::npos);
    EXPECT_NE(keys.find("floatBitsToUint"), std::string::npos) << "the depth key is the float's bits";
    EXPECT_NE(keys.find("0x80000000u"), std::string::npos) << "the sign-flip that makes those bits sortable as uint";
    EXPECT_NE(sort.find("binding = 22"), std::string::npos);
    EXPECT_NE(sort.find("binding = 23"), std::string::npos);
    EXPECT_NE(sort.find("binding = 24"), std::string::npos) << "the 256-bin histogram + scan offsets";
    EXPECT_NE(sort.find("uPass"), std::string::npos);
    EXPECT_NE(sort.find("uDigit"), std::string::npos);
    EXPECT_EQ(sort.find("atomicAdd"), std::string::npos) << "the scatter must be stable: no atomic slot order";
    EXPECT_NE(sort.find("uCount"), std::string::npos);
    EXPECT_NE(sort.find("uSrcBase"), std::string::npos) << "ping-pong between the index buffer's two regions";
    EXPECT_NE(sort.find("shared uint sdata[256]"), std::string::npos) << "the scan's workgroup-local digit totals";
    EXPECT_NE(sort.find("memoryBarrierShared"), std::string::npos) << "sdata must be visible before the sum reads it";
}
#endif // RAYLIBGAME_UNIT_TESTS
