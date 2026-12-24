#ifndef GPUMEM_H
#define GPUMEM_H

// VRAM accounting (#302): with --vram, the GL allocation calls (buffer/texture/renderbuffer storage and their deletes)
// are wrapped through glad's function pointers and every object is counted with its size and the subsystem tag that
// was current when it was allocated (GpuMemTag scopes at the main call sites; "other" otherwise). GpuMem_Report prints
// the totals per tag and what the driver says is in use (NVX/ATI memory info, when available). Off (no wrappers, no
// cost) unless GpuMem_Install is called.

#include <cstddef>
#include <map>
#include <string>
#include <vector>

void GpuMem_Install();          // after the GL context exists
bool GpuMem_Active();
void GpuMem_Report(const char* label); // "bench: vram: ..." lines
size_t GpuMem_Total();

// (#3336) Test-readable counters: the live objects and bytes GpuMem_Total counts, plus how many storage-specifying
// calls the wrappers saw (re-specifying one object counts again), split by kind.
struct GpuMemStats {
    size_t liveBuffers = 0, liveTextures = 0, liveRenderbuffers = 0; // GL objects alive now (counted since install)
    size_t liveBytes = 0;                                            // the same number as GpuMem_Total()
    size_t allocCalls = 0;                                           // storage-specifying calls since install; re-specifying one object counts again
    size_t bufferCalls = 0, textureCalls = 0, renderbufferCalls = 0; // allocCalls split by kind
    size_t liveObjects() const { return liveBuffers + liveTextures + liveRenderbuffers; }
};
GpuMemStats GpuMem_Stats();
std::map<std::string, size_t> GpuMem_BytesByTag(); // live bytes per GpuMemTag
std::map<std::string, size_t> GpuMem_CallsByTag(); // allocation calls since install, per current GpuMemTag (a re-specifying call counts again)
// "" when a and b are equal; else "tag A->B; tag A->B" (bytes), one entry per tag whose bytes differ (a missing tag is 0), tags sorted.
std::string GpuMem_DiffTags(const std::map<std::string, size_t>& a, const std::map<std::string, size_t>& b);

// (#3439) One line per live object of a tag ("<bytes> B <what> @ <caller return addresses>"), biggest first, so a test can
// name the object that differs between two points (the addresses map with `nm game.exe` as GpuMem_Report's do).
std::vector<std::string> GpuMem_ListTag(const char* tag);

struct GpuMemTag {             // the subsystem allocations in this scope are counted under
    const char* prev;
    explicit GpuMemTag(const char* tag);
    ~GpuMemTag();
};

#endif
