#pragma once
#include <cstddef>
#include <cstdint>

// Memory-interference probe (#3115 step 0b): with RAYLIBGAME_LLM_PROBE on, two low-priority threads stream a large
// int8 buffer through LlmProbe_Dot for the whole run. Default off: Start allocates nothing, starts no threads.
int LlmProbe_Dot(const int8_t* w, const int8_t* x, size_t n, bool nta); // sum of w[i]*x[i] as int32; nta prefetches w+i+512 every 64 bytes; same sum either way
void LlmProbe_Start(); // reads the env switches, starts the threads if RAYLIBGAME_LLM_PROBE is on
void LlmProbe_Stop();  // joins the threads, prints one stats line (only if they were started)
// Thread t's [lo, hi) slice of a `bytes`-long buffer split between 2 threads (t = 0 or 1).
void LlmProbe_Range(long long bytes, int t, long long& lo, long long& hi);
