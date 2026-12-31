#ifndef SHADERCHECK_H
#define SHADERCHECK_H

#include <string>
#include <vector>

// --check-shaders: compile every shader with glad GL entry points only (never raylib logs),
// print ok/FAIL plus the info log per check, and fail on incomplete coverage or a self-test that passes.
struct ShaderCheck_Unit { std::string name, vs, fs; bool compute = false; bool probe = false; };

std::vector<ShaderCheck_Unit> SceneTarget_EmbeddedShaders();
std::vector<ShaderCheck_Unit> SkyPhys_EmbeddedShaders();
std::vector<ShaderCheck_Unit> NewWorld_EmbeddedShaders();
std::vector<ShaderCheck_Unit> Navigation_EmbeddedShaders();
std::vector<ShaderCheck_Unit> WaterHF_EmbeddedShaders();

struct ShaderCheck_Discovery { std::vector<std::string> vs, fs, comp; };

ShaderCheck_Discovery ShaderCheck_Discover(const std::string& root);
std::vector<std::string> ShaderCheck_PairsForFs(const std::string& fsPath);
int ShaderCheck_Run();

#endif // SHADERCHECK_H
