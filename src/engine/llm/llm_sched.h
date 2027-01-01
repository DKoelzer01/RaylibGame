#pragma once
// LLM scheduler (#3122): one worker thread owns the model, adapters and KV caches; the main thread submits and drains.
#include <cstdint>
#include <functional>
#include <memory>
#include <string>
#include <vector>
#include "llm/llm_model.h"
#include "llm/llm_sampler.h"

struct LlmAdapter;  // llm/llm_lora.h

// Outcome of a finished request; kSchedOk means tokens holds the generation.
enum LlmSchedStatus : int { kSchedOk = 0, kSchedCancelled, kSchedTimedOut, kSchedUnavailable, kSchedFailed };

// One submitted request; prompt tokens are fed after the optional prefix.
struct LlmSchedRequest {
    int priority = 0;                 // 0 dialogue, 1 orders, 2 decisions, 3 lore; lower runs first, ties by arrival
    std::vector<int32_t> prompt;      // tokens fed after the optional prefix
    uint32_t maxNew = 64;
    int32_t stopId = -1;              // without a grammar: stops (id not appended) when the picked id equals it; -1 = none
    LlmSampler sampler;               // copied per request; the default is greedy (argmax), Samp_Seed + temperature to sample
    // Grammar mask: set all three or none. With a grammar the output equals Llm_GenerateMasked's and stopId is ignored.
    std::shared_ptr<const LlmGrammar> grammar;
    // (tok alone is also allowed with onPartial.)
    // tok is not owned: Stop() can detach a stalled worker, so tok, like the model and adapter, must outlive the
    // process's last detached worker.
    const LlmTokenizer* tok = nullptr;
    std::shared_ptr<const GTrie> trie;      // GMask_TrieCached(*tok)
    double deadlineSec = 0.0;         // seconds from Submit; 0 = none
    const LlmAdapter* adapter = nullptr;
    std::shared_ptr<const LlmKvPrefix> prefix;
    // Optional streaming: the whole reply text so far (not a delta), unfiltered model text; needs tok. Runs only inside
    // Drain(), on the thread calling it, and at most once per Drain (tokens in between are coalesced). The text is valid
    // UTF-8 (an incomplete character is held back; invalid bytes become U+FFFD) and holds only normal and byte tokens:
    // no special, stop or eos text. A request that had finished, was cancelled or had passed its deadline as of the start
    // of the Drain gets no call, so the last tokens may arrive only in the result. One that finishes or expires while the
    // callbacks run may still get this Drain's call. Cancel is re-checked before each call, so one made by an earlier
    // callback holds (unless the worker had already finished that request: Cancel then ignores it); a Cancel from another
    // thread does not stop a call already running. The callback may Submit and Cancel, but must not Drain or destroy the
    // scheduler. The scheduler destroys it unlocked, so a capture's destructor may Cancel or Submit too.
    // A caller showing partials must filter them (TextSafe_FilterModelOutput) and hold back the trailing partial word,
    // as src/space/llm.cpp does for LlmRequest::onPartial.
    std::function<void(const std::string&)> onPartial;
};

// One finished request: its id, how it ended and the generated tokens. finished: it ended at the grammar's eos or at stopId,
// not at maxNew or the context cap.
struct LlmSchedResult { uint64_t id = 0; LlmSchedStatus status = kSchedOk; std::vector<int32_t> tokens; bool finished = false; };

// Scheduler tuning: prompt chunk size, concurrent request cap, worker heartbeat period.
struct LlmSchedOptions {
    uint32_t promptChunk = 64;
    uint32_t maxActive = 4;
    double heartbeatSec = 10.0;
    size_t kvBudgetBytes = 512u << 20;  // total own-KV bytes of all active requests; 512 MiB default
    double frameTargetMs = 0.0;  // 0 = off; over this frame time, priority >= 2 waits
    // Optional thread pool for the forward passes (kLlmPathTwin only, same tokens as serial); null = serial. Not owned:
    // it must outlive even a detached worker, and no other thread may run jobs on it while the scheduler steps.
    LlmPool* pool = nullptr;
};

// Counters of the most recent scheduler step.
struct LlmSchedStats { uint32_t lastPromptTokens = 0; uint32_t lastDecodeTokens = 0; uint64_t steps = 0; uint32_t held = 0; };

// Scheduler front end: the main thread Submits/Cancels/Drains; one worker thread runs the model.
class LlmSched {
public:
    // Binds the scheduler to model m on path path with the given options.
    LlmSched(const LlmModel& m, LlmPath path, const LlmSchedOptions& opt = LlmSchedOptions());
    ~LlmSched();                       // Stop()s
    LlmSched(const LlmSched&) = delete;
    LlmSched& operator=(const LlmSched&) = delete;
    void Start();                      // spawn the worker thread
    void Stop();                       // join it; detach a worker that missed its heartbeat (idempotent)
    uint64_t Submit(const LlmSchedRequest& r);  // ids start at 1; thread-safe
    void Cancel(uint64_t id);          // thread-safe; unknown ids ignored
    // Appends finished results (true if any), then runs the onPartial callbacks that have new text.
    bool Drain(std::vector<LlmSchedResult>* out);
    bool StepOnce();                   // one scheduler step on the calling thread; true if it did work. Never call while Started.
    bool PollHeartbeat();              // main thread: false (and Failed() from then on) when Started and no beat for heartbeatSec
    bool Failed() const;
    LlmSchedStats Stats() const;       // of the most recent step
    void SetStallMsForTest(int ms);    // the worker sleeps ms once at its next loop iteration
    void SetFrameMs(double ms);  // last frame time in ms; thread-safe, wakes worker
private:
    struct Impl;
    std::shared_ptr<Impl> impl_;
};

// One serve-bench row: one priority class's result (#3122).
struct LlmServeBenchRow {
    int priority = 0;       // 0..3
    uint32_t submitted = 0;
    uint32_t done = 0;      // kSchedOk count
    uint32_t tokens = 0;    // tokens across the class
};

// serve-bench (#3122): requestsPerClass requests per priority class 0..3 through one scheduler,
// deterministic StepOnce loop; prompt tokens 10+t, maxNew new tokens, no deadline.
std::vector<LlmServeBenchRow> Llm_ServeBench(const LlmModel& m, LlmPath path,
                                             uint32_t requestsPerClass, uint32_t maxNew, uint32_t promptLen);
