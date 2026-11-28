#ifndef GPUCOMPUTE_H
#define GPUCOMPUTE_H

// GPU compute (OpenGL 4.3 compute shaders + SSBOs through rlgl). The game is built for a 4.3 context;
// The game requires a 4.3 context (#185: no window without it), so Compute_Available() is normally true; callers keep their CPU
// paths for the off switches and for a compute shader that fails to compile.
//
// Shaders live in resources/compute/*.comp and may `#include "file"` (relative to the shader), the same
// expansion HotShader does. Buffers are SSBOs bound by index (layout(std430, binding = N)).

#include <string>
#include <vector>

bool Compute_Available();

// Expands `#include "file"` lines (relative to the including file); the included paths are appended.
std::string LoadShaderSource(const std::string& path, std::vector<std::string>& includes);

// (#1769) Linked GL programs on disk (cache/shaders, RAYLIBGAME_SHADER_CACHE): a cold driver cache made every process compile
// its shaders again (~16 s of each scenario's start). The file is keyed by the source and the driver; a binary the driver
// refuses is deleted (Load returns 0 and the caller compiles, then saves).
bool ProgramCache_Usable();
std::string ProgramCache_Path(const std::string& name, const std::string& src);
unsigned ProgramCache_Load(const std::string& file); // a linked program, or 0
void ProgramCache_Save(const std::string& file, unsigned program);

struct ComputeBuffer;
struct ComputeProgram {
    unsigned int id = 0;
    std::string path;
    bool load(const std::string& path);      // compiles; false (and logged) on error
    void unload();
    void use() const;                       // rlEnableShader
    int uniform(const char* name) const;    // location
    void setInt(const char* name, int v) const;
    void setUint(const char* name, unsigned v) const;
    void setFloat(const char* name, float v) const;
    void setVec3(const char* name, float x, float y, float z) const;
    void setVec4(const char* name, float x, float y, float z, float w) const;
    void dispatch(unsigned gx, unsigned gy = 1, unsigned gz = 1) const; // then a storage barrier
    void dispatchIndirect(const ComputeBuffer& args, unsigned offset = 0) const; // group counts (3 uints) from a buffer; then a barrier
};

struct ComputeBuffer {
    unsigned int id = 0;
    unsigned int bytes = 0;
    void create(unsigned int size, const void* data = nullptr, bool dynamic = true);
    void resize(unsigned int size);         // contents lost
    void upload(const void* data, unsigned int size, unsigned int offset = 0);
    void download(void* dest, unsigned int size, unsigned int offset = 0) const; // stalls: use sparingly
    void bind(unsigned int index) const;
    void destroy();
};

// (#1047) Start compiling these compute shaders in the background (parallel shader compile, shaderasync.h), so a later
// ComputeProgram::load of the same path takes the finished program instead of compiling cold in one frame. Returns how many
// were started (0 without the extension: load compiles as before). Compute_PrewarmPending: those not finished yet.
int Compute_Prewarm(const std::vector<std::string>& paths);
int Compute_PrewarmPending();
int Compute_PrewarmStarted(); // (#2240) every background compile started this run (the progress bar's total)
// (#2245) Once a frame: debug lines for the background compiles that finished, and once a second the ones still running.
void Compute_PrewarmLog();

// glMemoryBarrier(GL_SHADER_STORAGE_BARRIER_BIT | GL_BUFFER_UPDATE_BARRIER_BIT) and friends.
void Compute_Barrier();

#endif
