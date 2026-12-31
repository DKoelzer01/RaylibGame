#include "llm/llm_sched.h"
#include "llm/llm_gmask.h"
#include "llm/llm_lora.h"
#include "llm/llm_prefix_cache.h"
#include "llm/llm_tokenizer.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <map>
#include <mutex>
#include <set>
#include <thread>

// Steady-clock seconds since the epoch: the scheduler's only clock, so deadlines and heartbeats never move with the
// wall clock.
static double NowSec() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

// One in-flight request. `pending` holds it until the worker promotes it; `active` then holds it alone (the worker
// thread, or the StepOnce caller), so the forward state needs no lock.
struct Seq {
    uint64_t id = 0;
    LlmSchedRequest req;
    double absDeadline = 0.0;  // 0 = none
    std::shared_ptr<std::atomic<bool>> cancel;
    LlmKv kv;
    std::vector<float> logits;
    size_t fed = 0;
    bool inited = false;
    std::vector<int32_t> out;
    std::vector<int> gramSet;  // grammar match state; req.sampler holds the sampler state
    bool finished = false;
    bool streaming = false;  // the request has an onPartial
    TokStream stream;        // holds back an incomplete UTF-8 tail
};

// One request's streamed text on its way to Drain.
struct Partial {
    // Shared, so copying a Partial never copies the callback. The last reference must drop with mu unlocked: a capture's
    // destructor may Cancel or Submit.
    std::shared_ptr<const std::function<void(const std::string&)>> cb;
    std::shared_ptr<std::atomic<bool>> cancel;
    double absDeadline = 0.0;  // 0 = none
    std::string text;          // the whole reply so far
    bool fresh = false;        // text grew since the last delivery
};

// The context cap both direct generate paths stop at.
static uint32_t CtxCap(const LlmModel& m) { return std::min<uint32_t>(m.ctx, 4096u); }

// Llm_GenerateMasked's argument rejects, applied to a grammar request at Submit; also a half-set grammar triple.
static bool GrammarRequestOk(const LlmModel& m, const LlmSchedRequest& r) {
    if (!r.grammar) return (r.tok == nullptr || r.onPartial) && !r.trie;
    if (r.tok == nullptr || !r.trie || r.prompt.empty() || r.trie->vocab > static_cast<int>(m.vocab)) return false;
    const size_t need = r.prefix ? static_cast<size_t>(r.prefix->len) + r.prompt.size() + r.maxNew : r.prompt.size();
    return need <= CtxCap(m);
}

// Bytes one request's own KV slab: prompt+maxNew positions x nLayers*kvDim floats x k and v.
static size_t KvReqBytes(const LlmModel& m, const LlmSchedRequest& r) {
    const size_t kvDim = static_cast<size_t>(m.nKvHeads) * m.headDim;
    const size_t pos = static_cast<size_t>(r.prompt.size()) + r.maxNew;
    return pos * kvDim * static_cast<size_t>(m.nLayers) * 2 * sizeof(float);
}

struct LlmSched::Impl {
    const LlmModel& m;
    LlmPath path;
    LlmSchedOptions opt;

    std::mutex mu;
    std::condition_variable cv;
    std::vector<std::unique_ptr<Seq>> pending;  // queued, guarded by mu
    std::vector<std::unique_ptr<Seq>> active;   // worker (or StepOnce caller) only
    std::vector<uint8_t> allowed;               // mask scratch, worker (or StepOnce caller) only
    std::set<uint64_t> live;                    // ids not yet reported, guarded by mu
    std::map<uint64_t, std::shared_ptr<std::atomic<bool>>> flags;  // guarded by mu
    std::vector<LlmSchedResult> done;           // guarded by mu
    std::map<uint64_t, Partial> partials;       // streaming requests, guarded by mu
    uint64_t nextId = 1;
    std::thread th;
    std::atomic<bool> stop{false}, started{false}, failed{false};
    std::atomic<int64_t> beatNs{0};
    std::atomic<double> frameMs{0.0};
    std::atomic<int> stallMs{0};
    mutable std::mutex statsMu;
    LlmSchedStats stats;

    Impl(const LlmModel& mm, LlmPath p, const LlmSchedOptions& o);
    void Finish(Seq& s, LlmSchedStatus st);  // locks mu; if live.erase(s.id)==0 return; flags.erase(id); done.push_back({id, st, s.out, s.finished})
    void BeatNow();  // beatNs = steady_clock now in ns
    void Run();      // worker loop
    bool StepOnce();  // one scheduler step; worker thread or the StepOnce caller
    void Stream(Seq& s, int32_t id);  // adds one generated token's text to s's partial
};

void LlmSched::Impl::Stream(Seq& s, int32_t id) {
    const LlmTokenizer& t = *s.req.tok;
    // The token types the grammar mask treats as text (normal and byte); control and user-defined markers are not.
    if (id < 0 || static_cast<size_t>(id) >= t.types.size() || (t.types[id] != 1 && t.types[id] != 6)) return;
    const std::string piece = Tok_SanitizeUtf8(Tok_StreamPush(t, &s.stream, id));
    if (piece.empty()) return;
    std::lock_guard<std::mutex> lk(mu);
    auto it = partials.find(s.id);
    if (it == partials.end()) return;
    it->second.text += piece;
    it->second.fresh = true;
}

// The worker loop: one step per beat, and when a step does no work it waits on cv (Submit wakes it at once) for at
// most 20 ms, so a quiet scheduler still notices Stop() and a new request without spinning.
void LlmSched::Impl::Run() {
    while (!stop.load()) {
        BeatNow();
        const int s = stallMs.exchange(0);
        if (s > 0) std::this_thread::sleep_for(std::chrono::milliseconds(s));
        if (!StepOnce()) {
            std::unique_lock<std::mutex> lk(mu);
            cv.wait_for(lk, std::chrono::milliseconds(20));
        }
    }
}

LlmSched::Impl::Impl(const LlmModel& mm, LlmPath p, const LlmSchedOptions& o) : m(mm), path(p), opt(o) {
    // A zero chunk or cap would stall the loop forever (no token fed, no request promoted), so both stay at 1.
    if (opt.promptChunk == 0) opt.promptChunk = 1;
    if (opt.maxActive == 0) opt.maxActive = 1;
}

// Hands the result to the main thread. The live set is the single owner of an id: whoever erases it reports it, so a
// request cancelled and finished at the same time is only ever reported once.
void LlmSched::Impl::Finish(Seq& s, LlmSchedStatus st) {
    std::lock_guard<std::mutex> lk(mu);
    if (live.erase(s.id) == 0) return;
    flags.erase(s.id);
    done.push_back(LlmSchedResult{s.id, st, s.out, s.finished});
}

void LlmSched::Impl::BeatNow() {
    beatNs.store(std::chrono::duration_cast<std::chrono::nanoseconds>(
                     std::chrono::steady_clock::now().time_since_epoch()).count());
}

LlmSched::LlmSched(const LlmModel& m, LlmPath path, const LlmSchedOptions& opt)
    : impl_(std::make_shared<Impl>(m, path, opt)) {}

LlmSched::~LlmSched() {
    Stop();
    std::map<uint64_t, Partial> dead;  // a never-started scheduler still holds callbacks: drop them while impl_ is whole
    std::lock_guard<std::mutex> lk(impl_->mu);
    dead.swap(impl_->partials);
}

void LlmSched::Start() {
    std::lock_guard<std::mutex> lk(impl_->mu);
    if (impl_->started.load()) return;
    impl_->stop.store(false);
    impl_->started.store(true);
    impl_->BeatNow();
    impl_->th = std::thread([self = impl_] { self->Run(); });
}

void LlmSched::Stop() {
    bool detach = false;
    std::map<uint64_t, Partial> dead;  // destroyed on return, unlocked
    {
        std::lock_guard<std::mutex> lk(impl_->mu);
        if (!impl_->started.load()) return;
        impl_->stop.store(true);
        for (auto& [id, flag] : impl_->flags) *flag = true;  // the abandoned worker bails between layers
        dead.swap(impl_->partials);  // the callbacks die on this thread, not on a detached worker
        const int64_t nowNs = std::chrono::duration_cast<std::chrono::nanoseconds>(
                                  std::chrono::steady_clock::now().time_since_epoch()).count();
        const double beatAgeSec = static_cast<double>(nowNs - impl_->beatNs.load()) / 1e9;
        detach = impl_->failed.load() || beatAgeSec > impl_->opt.heartbeatSec;
        if (detach) impl_->started.store(false);
    }
    impl_->cv.notify_all();
    if (detach) {
        impl_->th.detach();  // the thread's shared_ptr copy keeps Impl alive until it exits
        return;
    }
    impl_->th.join();
    std::lock_guard<std::mutex> lk(impl_->mu);
    impl_->started.store(false);
}

uint64_t LlmSched::Submit(const LlmSchedRequest& r) {
    // Copied before locking and declared before the lock, so no callback is copied or destroyed under mu.
    auto s = std::make_unique<Seq>();
    s->req = r;
    std::shared_ptr<const std::function<void(const std::string&)>> cb;
    if (r.onPartial) {  // the callback stays out of the worker's Seq
        cb = std::make_shared<const std::function<void(const std::string&)>>(std::move(s->req.onPartial));
        s->req.onPartial = nullptr;
    }
    std::lock_guard<std::mutex> lk(impl_->mu);
    const uint64_t id = impl_->nextId++;
    if (impl_->failed.load()) {  // a dead worker never runs it: report it back instead of leaking the id
        impl_->done.push_back(LlmSchedResult{id, kSchedUnavailable, {}});
        return id;
    }
    const size_t own = KvReqBytes(impl_->m, r);
    const size_t preBytes = r.prefix ? LlmPrefixCache::PrefixBytes(*r.prefix) : 0;
    if (own + preBytes > impl_->opt.kvBudgetBytes || !GrammarRequestOk(impl_->m, r) ||
        (r.onPartial && r.tok == nullptr)) {  // can never run: fail at once
        impl_->done.push_back(LlmSchedResult{id, kSchedFailed, {}});
        return id;
    }
    s->id = id;
    s->absDeadline = r.deadlineSec > 0.0 ? NowSec() + r.deadlineSec : 0.0;  // 0 = none
    s->cancel = std::make_shared<std::atomic<bool>>(false);
    if (cb) {
        s->streaming = true;
        impl_->partials[id] = Partial{std::move(cb), s->cancel, s->absDeadline, {}, false};
    }
    impl_->flags[id] = s->cancel;
    impl_->live.insert(id);
    impl_->pending.push_back(std::move(s));
    impl_->cv.notify_one();
    return id;
}

void LlmSched::Cancel(uint64_t id) {
    std::lock_guard<std::mutex> lk(impl_->mu);
    auto it = impl_->flags.find(id);
    if (it == impl_->flags.end()) return;  // unknown id, or already reported
    it->second->store(true);
}

bool LlmSched::Drain(std::vector<LlmSchedResult>* out) {
    std::vector<Partial> ready, dead;  // destroyed on return, unlocked
    bool any = false;
    {
        std::lock_guard<std::mutex> lk(impl_->mu);
        const double now = NowSec();
        for (auto it = impl_->partials.begin(); it != impl_->partials.end();) {
            Partial& p = it->second;
            if (impl_->live.count(it->first) == 0) {  // finished: the result carries the tokens
                dead.push_back(std::move(p));
                it = impl_->partials.erase(it);
                continue;
            }
            if (p.fresh && (p.absDeadline == 0.0 || now < p.absDeadline)) {
                ready.push_back(p);
                p.fresh = false;
            }
            ++it;
        }
        any = !impl_->done.empty();
        out->insert(out->end(), impl_->done.begin(), impl_->done.end());
        impl_->done.clear();
    }
    // Outside the lock, so a callback may Submit or Cancel; the flag is read per call, so a Cancel made by an earlier
    // callback holds for the later ones.
    for (const Partial& p : ready) {
        if (!p.cancel->load()) (*p.cb)(p.text);
    }
    return any;
}

bool LlmSched::Impl::StepOnce() {
    // 1. Promote: swap pending into local, check cancel/deadline, sort, move into active.
    const double now = NowSec();
    std::vector<std::unique_ptr<Seq>> waiting;
    {
        std::lock_guard<std::mutex> lk(mu);
        waiting.swap(pending);
    }

    // Filter out cancelled/expired, collect survivors (by index into waiting).
    std::vector<std::unique_ptr<Seq>> survivors;
    for (auto& s : waiting) {
        if (s->cancel && s->cancel->load()) {
            Finish(*s, kSchedCancelled);
        } else if (s->absDeadline > 0.0 && now >= s->absDeadline) {
            Finish(*s, kSchedTimedOut);
        } else {
            survivors.push_back(std::move(s));
        }
    }

    // Stable-sort survivors by (priority, id) ascending.
    std::stable_sort(survivors.begin(), survivors.end(), [](const std::unique_ptr<Seq>& a, const std::unique_ptr<Seq>& b) {
        if (a->req.priority != b->req.priority) return a->req.priority < b->req.priority;
        return a->id < b->id;
    });

    uint32_t heldThisStep = 0;
    {
        std::lock_guard<std::mutex> lk(mu);
        // Move from front into active while room and the KV budget allow. Shared prefix bytes are charged once, per
        // distinct key, however many active requests reuse the same prefix.
        size_t used = 0;
        std::set<uint64_t> charged;
        for (const auto& s : active) {
            used += KvReqBytes(m, s->req);
            if (s->req.prefix && charged.insert(s->req.prefix->key).second)
                used += LlmPrefixCache::PrefixBytes(*s->req.prefix);
        }
        const bool overTarget = opt.frameTargetMs > 0.0 && frameMs.load() > opt.frameTargetMs;
        std::vector<std::unique_ptr<Seq>> heldBack;
        size_t i = 0;
        for (; i < survivors.size() && active.size() < opt.maxActive; ++i) {
            if (overTarget && survivors[i]->req.priority >= 2) { heldBack.push_back(std::move(survivors[i])); ++heldThisStep; continue; }
            size_t bytes = KvReqBytes(m, survivors[i]->req);
            const std::shared_ptr<const LlmKvPrefix>& pre = survivors[i]->req.prefix;
            if (pre && charged.find(pre->key) == charged.end()) bytes += LlmPrefixCache::PrefixBytes(*pre);
            if (used + bytes > opt.kvBudgetBytes) break;  // waits in pending until active finishes
            if (pre) charged.insert(pre->key);
            used += bytes;
            active.push_back(std::move(survivors[i]));
        }
        for (auto& h : heldBack) pending.insert(pending.begin(), std::move(h));
        for (; i < survivors.size(); ++i) pending.insert(pending.begin(), std::move(survivors[i]));
    }

    // 2. Process active sequences in order.
    uint32_t promptTok = 0, decodeTok = 0;
    bool worked = false;

    // Sort active by (priority, id) ascending.
    std::sort(active.begin(), active.end(), [](const std::unique_ptr<Seq>& a, const std::unique_ptr<Seq>& b) {
        if (a->req.priority != b->req.priority) return a->req.priority < b->req.priority;
        return a->id < b->id;
    });

    std::vector<std::unique_ptr<Seq>> keep;
    // 7c (#3125): every decode row of this step goes into ONE Llm_ForwardRowsRef call; borrowed Seq* stay
    // valid (moving a unique_ptr does not move the Seq).
    std::vector<Seq*> rows;
    std::vector<int32_t> rowTok;
    std::vector<size_t> rowKeep;  // index into keep of each row's Seq
    for (auto& s : active) {
        // a. Init KV if needed.
        if (!s->inited) {
            const uint32_t need = static_cast<uint32_t>(s->req.prompt.size()) + s->req.maxNew;
            Llm_KvInitSized(m, &s->kv, need);
            s->kv.prefix = s->req.prefix;
            if (s->kv.prefix) s->kv.len = s->kv.prefix->len;
            if (s->req.grammar) Gram_Start(*s->req.grammar, &s->gramSet);
            s->inited = true;
        }

        // b. Cancel or deadline check.
        if (s->cancel && s->cancel->load()) {
            Finish(*s, kSchedCancelled);
            continue;
        }
        if (s->absDeadline > 0.0 && now >= s->absDeadline) {
            Finish(*s, kSchedTimedOut);
            continue;
        }

        // c. Prefill phase: if not all prompt tokens fed yet, keep for step 3.
        if (s->fed < s->req.prompt.size()) {
            keep.push_back(std::move(s));
            continue;
        }

        // d. Decoding phase.
        if (s->logits.empty()) {
            Finish(*s, kSchedFailed);
            continue;
        }
        if (s->out.size() >= s->req.maxNew) {  // only maxNew == 0 gets here
            Finish(*s, kSchedOk);
            continue;
        }
        const LlmSchedRequest& rq = s->req;
        const int32_t tok = rq.grammar
            ? Llm_MaskedPick(*rq.tok, *rq.trie, *rq.grammar, &s->req.sampler, s->logits, &s->gramSet, &allowed, nullptr)
            : Samp_Pick(&s->req.sampler, s->logits.data(), static_cast<int>(s->logits.size()), nullptr);
        if (tok < 0) {
            Finish(*s, kSchedFailed);
            continue;
        }
        if (tok == (rq.grammar ? rq.tok->eos : rq.stopId)) {
            s->finished = true;
            Finish(*s, kSchedOk);
            continue;
        }
        s->out.push_back(tok);
        if (s->streaming) Stream(*s, tok);
        decodeTok++;
        worked = true;
        if (s->out.size() >= s->req.maxNew || s->kv.len >= CtxCap(m)) {  // no token or position left
            Finish(*s, kSchedOk);
            continue;
        }
        keep.push_back(std::move(s));
        rowKeep.push_back(keep.size() - 1);
        rows.push_back(keep.back().get());
        rowTok.push_back(tok);
    }

    if (!rows.empty()) {
        std::vector<LlmKv*> kvs(rows.size());
        std::vector<uint32_t> ids(rows.size());
        std::vector<const LlmAdapter*> table;
        for (size_t i = 0; i < rows.size(); ++i) {
            kvs[i] = &rows[i]->kv;
            ids[i] = 0;
            if (rows[i]->req.adapter) {
                auto it = std::find(table.begin(), table.end(), rows[i]->req.adapter);
                if (it == table.end()) {
                    table.push_back(rows[i]->req.adapter);
                    it = table.end() - 1;
                }
                ids[i] = static_cast<uint32_t>(it - table.begin()) + 1;
            }
        }

        std::vector<std::vector<float>> rowsOut;
        Llm_ForwardRowsRef(m, path, kvs, rowTok, ids, table, &rowsOut, opt.pool);
        for (size_t i = 0; i < rows.size(); ++i) {
            Seq* s = rows[i];
            const bool cancelled = s->cancel && s->cancel->load();
            if (cancelled || rowsOut[i].empty()) {
                // The rows call passes no cancel flag: a cancel landing during the batch is caught here.
                Finish(*s, cancelled ? kSchedCancelled : kSchedFailed);
                keep[rowKeep[i]].reset();
                continue;
            }
            s->logits = std::move(rowsOut[i]);
        }
    }

    // 3. Prefill: take the first seq in keep with fed < prompt.size() (keep stays in order).
    for (size_t ki = 0; ki < keep.size(); ++ki) {
        if (!keep[ki]) continue;  // a decode row finished (cancelled or failed) in step 2
        auto& s = keep[ki];
        if (s->fed >= s->req.prompt.size()) continue;

        // One batched Llm_ForwardPrefill per chunk (#3598): the same cache rows and last-token logits as one
        // Llm_ForwardToken per token, with one head matvec per chunk. Cancel is checked before each layer; the
        // deadline was checked above, against this step's clock.
        const size_t n = std::min<size_t>(opt.promptChunk, s->req.prompt.size() - s->fed);
        const std::vector<int32_t> chunk(s->req.prompt.begin() + s->fed, s->req.prompt.begin() + s->fed + n);
        if (!Llm_ForwardPrefill(m, path, &s->kv, chunk, &s->logits, s->req.adapter, s->cancel.get(), opt.pool)) {
            Finish(*s, s->cancel->load() ? kSchedCancelled : kSchedFailed);
            s.reset();
        } else {
            s->fed += n;
            promptTok += static_cast<uint32_t>(n);
            worked = true;
        }
        break;  // only the first seq with fed < prompt.size() is prefilled per step
    }

    // Compact keep: remove nulls.
    keep.erase(std::remove_if(keep.begin(), keep.end(), [](const std::unique_ptr<Seq>& p) { return !p; }), keep.end());

    // 4. active = keep, update stats.
    active = std::move(keep);

    {
        std::lock_guard<std::mutex> lk(statsMu);
        stats.lastPromptTokens = promptTok;
        stats.lastDecodeTokens = decodeTok;
        stats.steps++;
        stats.held = heldThisStep;
    }

    return worked;
}

bool LlmSched::StepOnce() { return impl_->StepOnce(); }

bool LlmSched::PollHeartbeat() {
    if (impl_->failed.load()) return false;
    if (!impl_->started.load()) return true;

    const int64_t nowNs = std::chrono::duration_cast<std::chrono::nanoseconds>(
                              std::chrono::steady_clock::now().time_since_epoch()).count();
    const double elapsedSec = static_cast<double>(nowNs - impl_->beatNs.load()) / 1e9;
    if (elapsedSec <= impl_->opt.heartbeatSec) return true;

    // Worker is dead: mark failed, report all in-flight as unavailable, clear pending.
    impl_->failed.store(true);
    std::map<uint64_t, Partial> dead;  // destroyed on return, unlocked
    std::lock_guard<std::mutex> lk(impl_->mu);
    for (auto& [id, flag] : impl_->flags) {
        *flag = true;  // bail the worker if it ever wakes
        impl_->done.push_back(LlmSchedResult{id, kSchedUnavailable, {}});
    }
    impl_->live.clear();
    impl_->flags.clear();
    dead.swap(impl_->partials);
    impl_->pending.clear();  // those ids were in flags already, reported above
    return false;
}

bool LlmSched::Failed() const { return impl_->failed.load(); }

LlmSchedStats LlmSched::Stats() const {
    std::lock_guard<std::mutex> lk(impl_->statsMu);
    return impl_->stats;
}

void LlmSched::SetStallMsForTest(int ms) { impl_->stallMs.store(ms); }
void LlmSched::SetFrameMs(double ms) { { std::lock_guard<std::mutex> lk(impl_->mu); impl_->frameMs.store(ms); } impl_->cv.notify_all(); }

std::vector<LlmServeBenchRow> Llm_ServeBench(const LlmModel& m, LlmPath path,
                                             uint32_t requestsPerClass, uint32_t maxNew, uint32_t promptLen) {
    std::vector<LlmServeBenchRow> rows(4);
    LlmSched sched(m, path);
    for (uint32_t p = 0; p < 4; ++p) {
        rows[p].priority = static_cast<int>(p);
        rows[p].submitted = requestsPerClass;
        for (uint32_t i = 0; i < requestsPerClass; ++i) {
            LlmSchedRequest r;
            r.priority = static_cast<int>(p);
            r.prompt.resize(promptLen);
            for (uint32_t t = 0; t < promptLen; ++t)
                r.prompt[t] = 10 + static_cast<int32_t>(t);
            r.maxNew = maxNew;
            sched.Submit(r);
        }
    }
    size_t got = 0;
    const size_t total = 4 * static_cast<size_t>(requestsPerClass);
    while (got < total) {
        const bool worked = sched.StepOnce();
        std::vector<LlmSchedResult> tmp;
        if (!sched.Drain(&tmp)) {
            if (!worked) break;
            continue;
        }
        for (const auto& res : tmp) {
            ++got;
            LlmServeBenchRow& row = rows[(res.id - 1) / requestsPerClass];
            if (res.status == kSchedOk) {
                ++row.done;
                row.tokens += static_cast<uint32_t>(res.tokens.size());
            }
        }
    }
    return rows;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "llm/llm_convert.h"
#include "llm/llm_format.h"
#include "llm/llm_grammar.h"
#include "llm/llm_pool.h"
#include "llm/llm_tokenizer.h"
#include <thread>
#include <chrono>
#include <cstdlib>
#include <future>

namespace {

class LlmSchedTest : public ::testing::Test {
 protected:
    void SetUp() override {
        std::string err;
        ASSERT_TRUE(Synth_Rbm(1, &buf, &err)) << err;
        ASSERT_TRUE(Rbm_Parse(buf.data(), buf.size(), false, &file, &err)) << err;
        ASSERT_TRUE(Llm_ModelLoad(file, &model, &err)) << err;
    }

    std::vector<uint8_t> buf;
    RbmFile file;
    LlmModel model;
};

static void RunAll(LlmSched& s, std::vector<LlmSchedResult>* res, std::vector<uint64_t>* order) {
    for (int i = 0; i < 2000; ++i) {
        bool worked = s.StepOnce();
        std::vector<LlmSchedResult> tmp;
        s.Drain(&tmp);
        for (auto& r : tmp) {
            res->push_back(r);
            order->push_back(r.id);
        }
        if (!worked) break;
    }
}

// Mirrors MakeFixedAdapter, which lives in llm_forward.cpp's anonymous namespace and cannot be shared across files.
LlmAdapter MakeSchedAdapter(const LlmModel& m, uint64_t tag, std::vector<std::vector<float>>* bufs) {
    const uint32_t hidden = m.hidden, ffn = m.ffn;
    const uint32_t qDim = m.nHeads * m.headDim, kvDim = m.nKvHeads * m.headDim;
    const uint32_t dims[7][2] = {{hidden, qDim}, {hidden, kvDim}, {hidden, kvDim}, {qDim, hidden}, {hidden, ffn}, {hidden, ffn}, {ffn, hidden}};
    LlmAdapter ad; ad.rank = 2; ad.scale = 0.5f;
    ad.layers.resize(m.nLayers);
    for (uint32_t l = 0; l < m.nLayers; ++l) {
        for (uint32_t s = 0; s < 7; ++s) {
            const uint32_t in = dims[s][0], out = dims[s][1];
            bufs->emplace_back(2u * in);
            size_t i = 0;
            for (float& v : bufs->back()) v = 0.01f * static_cast<float>((i++ + tag) % 7 + 1);
            bufs->emplace_back(out * 2u);
            i = 0;
            for (float& v : bufs->back()) v = 0.02f * static_cast<float>((i++ + tag) % 5 + 1);
            LlmMat a, b;
            a.data = reinterpret_cast<const uint8_t*>(bufs->at(bufs->size() - 2).data());
            b.data = reinterpret_cast<const uint8_t*>(bufs->back().data());
            a.quant = b.quant = 0; a.rowLen = in; a.rows = 2; a.rowBytes = static_cast<uint64_t>(in) * 4;
            b.rowLen = 2; b.rows = out; b.rowBytes = 8;
            ad.layers[l][s].a = a; ad.layers[l][s].b = b; ad.layers[l][s].present = true;
        }
    }
    return ad;
}

}  // namespace

TEST_F(LlmSchedTest, PriorityOrder) {
    LlmSchedOptions o;
    o.maxActive = 1;
    LlmSched s(model, kLlmPathRef, o);

    LlmSchedRequest r;
    r.prompt = {259, 264};
    r.maxNew = 2;

    r.priority = 3; s.Submit(r);  // id 1
    r.priority = 1; s.Submit(r);  // id 2
    r.priority = 0; s.Submit(r);  // id 3
    r.priority = 2; s.Submit(r);  // id 4

    std::vector<LlmSchedResult> results;
    std::vector<uint64_t> order;
    RunAll(s, &results, &order);

    ASSERT_EQ(order.size(), 4u);
    EXPECT_EQ(order[0], 3u);
    EXPECT_EQ(order[1], 2u);
    EXPECT_EQ(order[2], 4u);
    EXPECT_EQ(order[3], 1u);

    for (auto& r2 : results) {
        EXPECT_EQ(r2.status, kSchedOk);
        EXPECT_EQ(r2.tokens.size(), 2u);
    }
}

TEST_F(LlmSchedTest, ServeBenchRows) {
    const std::vector<LlmServeBenchRow> rows = Llm_ServeBench(model, kLlmPathRef, 2, 2, 8);
    ASSERT_EQ(rows.size(), 4u);
    for (size_t p = 0; p < 4; ++p) {
        EXPECT_EQ(rows[p].priority, static_cast<int>(p));
        EXPECT_EQ(rows[p].submitted, 2u);
        EXPECT_EQ(rows[p].done, 2u);
        EXPECT_GT(rows[p].tokens, 0u);
    }
}

TEST_F(LlmSchedTest, ChunkedPromptInterleaves) {
    LlmSchedOptions o;
    o.promptChunk = 4;
    o.maxActive = 2;
    LlmSched s(model, kLlmPathRef, o);

    // A: prompt {259}, maxNew 40, priority 0 -> id 1
    LlmSchedRequest ra;
    ra.prompt = {259};
    ra.maxNew = 40;
    ra.priority = 0;
    s.Submit(ra);

    // B: prompt of 60 tokens (10+i for i<60), maxNew 1, priority 1 -> id 2
    LlmSchedRequest rb;
    rb.prompt.resize(60);
    for (int i = 0; i < 60; ++i) rb.prompt[i] = 10 + i;
    rb.maxNew = 1;
    rb.priority = 1;
    s.Submit(rb);

    int fullChunkSteps = 0;
    std::vector<LlmSchedResult> results;

    for (int step = 0; step < 200; ++step) {
        bool worked = s.StepOnce();
        LlmSchedStats stats = s.Stats();

        if (step >= 1 && step <= 14) {
            // A long prompt never delays a decoding sequence by more than one chunk
            EXPECT_EQ(stats.lastDecodeTokens, 1u) << "step " << step;
            EXPECT_LE(stats.lastPromptTokens, 4u) << "step " << step;
        }
        if (stats.lastPromptTokens == 4u) ++fullChunkSteps;

        std::vector<LlmSchedResult> tmp;
        if (s.Drain(&tmp)) {
            for (auto& r : tmp) results.push_back(r);
        }

        if (!worked && !tmp.empty()) break;
        if (!worked && results.size() >= 2) break;
    }

    ASSERT_GE(results.size(), 2u);

    // Find A and B results
    const LlmSchedResult* resA = nullptr;
    const LlmSchedResult* resB = nullptr;
    for (auto& r : results) {
        if (r.id == 1) resA = &r;
        if (r.id == 2) resB = &r;
    }
    ASSERT_NE(resA, nullptr);
    ASSERT_NE(resB, nullptr);
    EXPECT_EQ(resA->status, kSchedOk);
    EXPECT_EQ(resB->status, kSchedOk);

    // Verify A matches Llm_Generate
    std::vector<int32_t> ref;
    ASSERT_TRUE(Llm_Generate(model, kLlmPathRef, {259}, 40, -1, &ref));
    EXPECT_EQ(resA->tokens, ref);

    // Verify B matches Llm_Generate
    std::vector<int32_t> promptB;
    for (int i = 0; i < 60; ++i) promptB.push_back(10 + i);
    std::vector<int32_t> refB;
    ASSERT_TRUE(Llm_Generate(model, kLlmPathRef, promptB, 1, -1, &refB));
    EXPECT_EQ(resB->tokens, refB);

    EXPECT_GE(fullChunkSteps, 10);
}

TEST_F(LlmSchedTest, ThreadedMatchesGenerate) {
    LlmSched s(model, kLlmPathTwin);
    s.Start();

    LlmSchedRequest r;
    r.prompt = {259, 264, 10};
    r.maxNew = 6;
    s.Submit(r);

    std::vector<LlmSchedResult> results;
    auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(10);
    while (results.empty() && std::chrono::steady_clock::now() < deadline) {
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
        std::vector<LlmSchedResult> tmp;
        if (s.Drain(&tmp)) {
            for (auto& r2 : tmp) results.push_back(r2);
        }
    }

    s.Stop();

    ASSERT_FALSE(results.empty());
    EXPECT_EQ(results[0].status, kSchedOk);

    std::vector<int32_t> ref;
    ASSERT_TRUE(Llm_Generate(model, kLlmPathTwin, {259, 264, 10}, 6, -1, &ref));
    EXPECT_EQ(results[0].tokens, ref);
}

TEST_F(LlmSchedTest, CancelBeforeStart) {
    LlmSched s(model, kLlmPathRef);

    LlmSchedRequest r;
    r.prompt = {259, 264};
    r.maxNew = 8;
    const uint64_t id = s.Submit(r);

    s.Cancel(id);

    std::vector<LlmSchedResult> results;
    std::vector<uint64_t> order;
    RunAll(s, &results, &order);

    ASSERT_EQ(results.size(), 1u);
    EXPECT_EQ(results[0].id, id);
    EXPECT_EQ(results[0].status, kSchedCancelled);
    EXPECT_TRUE(results[0].tokens.empty());
}

TEST_F(LlmSchedTest, CancelWhileDecoding) {
    LlmSched s(model, kLlmPathRef);

    LlmSchedRequest r;
    r.prompt = {259, 264};
    r.maxNew = 50;
    const uint64_t id = s.Submit(r);

    // Default promptChunk is 64, so the first step feeds both prompt tokens; the next four decode one token each.
    for (int i = 0; i < 5; ++i) ASSERT_TRUE(s.StepOnce()) << "step " << i;
    s.Cancel(id);

    std::vector<LlmSchedResult> results;
    std::vector<uint64_t> order;
    RunAll(s, &results, &order);

    ASSERT_EQ(results.size(), 1u);
    EXPECT_EQ(results[0].id, id);
    EXPECT_EQ(results[0].status, kSchedCancelled);
    EXPECT_GT(results[0].tokens.size(), 0u);
    EXPECT_LT(results[0].tokens.size(), 50u);
}

TEST_F(LlmSchedTest, DeadlineTimesOut) {
    LlmSched s(model, kLlmPathRef);

    LlmSchedRequest r;
    r.prompt = {259};
    r.maxNew = 10;
    r.deadlineSec = 1e-9;  // already past by the time the first step looks at it
    const uint64_t dead = s.Submit(r);

    LlmSchedRequest ok;
    ok.prompt = {259};
    ok.maxNew = 10;
    ok.deadlineSec = 0.0;  // no deadline, so the same request runs to completion
    const uint64_t live = s.Submit(ok);

    std::vector<LlmSchedResult> results;
    std::vector<uint64_t> order;
    RunAll(s, &results, &order);

    ASSERT_EQ(results.size(), 2u);
    const LlmSchedResult* resDead = nullptr;
    const LlmSchedResult* resLive = nullptr;
    for (const auto& r2 : results) {
        if (r2.id == dead) resDead = &r2;
        if (r2.id == live) resLive = &r2;
    }
    ASSERT_NE(resDead, nullptr);
    ASSERT_NE(resLive, nullptr);
    EXPECT_EQ(resDead->status, kSchedTimedOut);
    EXPECT_TRUE(resDead->tokens.empty());
    EXPECT_EQ(resLive->status, kSchedOk);
    EXPECT_EQ(resLive->tokens.size(), 10u);
}

TEST_F(LlmSchedTest, HeldBackgroundWaitsForFrame) {
    LlmSchedOptions o; o.frameTargetMs = 10.0; LlmSched s(model, kLlmPathRef, o); s.SetFrameMs(20.0);
    LlmSchedRequest r; r.prompt = {259, 264}; r.maxNew = 2;
    r.priority = 2; const uint64_t bg = s.Submit(r); r.priority = 0; const uint64_t dlg = s.Submit(r);
    std::vector<LlmSchedResult> got;
    for (int i = 0; i < 200 && got.empty(); ++i) { s.StepOnce(); std::vector<LlmSchedResult> t; s.Drain(&t); got.insert(got.end(), t.begin(), t.end()); }
    ASSERT_EQ(got.size(), 1u); EXPECT_EQ(got[0].id, dlg);
    EXPECT_FALSE(s.StepOnce()); EXPECT_EQ(s.Stats().held, 1u);
    s.SetFrameMs(5.0); std::vector<LlmSchedResult> res; std::vector<uint64_t> order; RunAll(s, &res, &order);
    ASSERT_EQ(res.size(), 1u); EXPECT_EQ(res[0].id, bg); EXPECT_EQ(res[0].status, kSchedOk);
}
TEST_F(LlmSchedTest, OnlyHeldReturnsFalse) {
    LlmSchedOptions o; o.frameTargetMs = 10.0; LlmSched s(model, kLlmPathRef, o); s.SetFrameMs(20.0);
    LlmSchedRequest r; r.prompt = {259, 264}; r.maxNew = 2; r.priority = 3; s.Submit(r);
    EXPECT_FALSE(s.StepOnce()); EXPECT_EQ(s.Stats().held, 1u);
    std::vector<LlmSchedResult> t; EXPECT_FALSE(s.Drain(&t));
    s.SetFrameMs(5.0); std::vector<LlmSchedResult> res; std::vector<uint64_t> order; RunAll(s, &res, &order);
    ASSERT_EQ(res.size(), 1u); EXPECT_EQ(res[0].status, kSchedOk);
}
TEST_F(LlmSchedTest, TargetZeroChangesNothing) {
    LlmSched s(model, kLlmPathRef); s.SetFrameMs(99.0);
    LlmSchedRequest r; r.prompt = {259, 264}; r.maxNew = 2; r.priority = 3; s.Submit(r);
    std::vector<LlmSchedResult> res; std::vector<uint64_t> order; RunAll(s, &res, &order);
    ASSERT_EQ(res.size(), 1u); EXPECT_EQ(res[0].status, kSchedOk); EXPECT_EQ(res[0].tokens.size(), 2u);
}
TEST_F(LlmSchedTest, HeldRequestCancelledAndTimesOut) {
    LlmSchedOptions o; o.frameTargetMs = 10.0; LlmSchedRequest r; r.prompt = {259, 264}; r.maxNew = 2; r.priority = 2;
    LlmSched s(model, kLlmPathRef, o); s.SetFrameMs(20.0);
    const uint64_t id = s.Submit(r); s.Cancel(id); s.StepOnce();
    std::vector<LlmSchedResult> t; ASSERT_TRUE(s.Drain(&t)); ASSERT_EQ(t.size(), 1u);
    EXPECT_EQ(t[0].id, id); EXPECT_EQ(t[0].status, kSchedCancelled);
    LlmSched s2(model, kLlmPathRef, o); s2.SetFrameMs(20.0); r.deadlineSec = 1e-9;
    const uint64_t dead = s2.Submit(r); s2.StepOnce();
    std::vector<LlmSchedResult> t2; ASSERT_TRUE(s2.Drain(&t2)); ASSERT_EQ(t2.size(), 1u);
    EXPECT_EQ(t2[0].id, dead); EXPECT_EQ(t2[0].status, kSchedTimedOut);
}
TEST_F(LlmSchedTest, HeartbeatFailover) {
    {
        LlmSchedOptions o;
        o.heartbeatSec = 0.1;  // 100 ms without a beat means the worker is gone
        LlmSched s(model, kLlmPathRef, o);
        s.Start();

        std::this_thread::sleep_for(std::chrono::milliseconds(50));
        EXPECT_TRUE(s.PollHeartbeat());

        s.SetStallMsForTest(800);  // the worker sleeps 800 ms at its next loop iteration
        std::this_thread::sleep_for(std::chrono::milliseconds(60));

        LlmSchedRequest r;
        r.prompt = {259, 264};
        r.maxNew = 4;
        const uint64_t id = s.Submit(r);

        std::this_thread::sleep_for(std::chrono::milliseconds(300));
        EXPECT_FALSE(s.PollHeartbeat());
        EXPECT_TRUE(s.Failed());

        std::vector<LlmSchedResult> results;
        ASSERT_TRUE(s.Drain(&results));
        ASSERT_EQ(results.size(), 1u);
        EXPECT_EQ(results[0].id, id);
        EXPECT_EQ(results[0].status, kSchedUnavailable);

        // A dead worker never runs a request, so Submit reports it back at once.
        const uint64_t id2 = s.Submit(r);
        std::vector<LlmSchedResult> results2;
        ASSERT_TRUE(s.Drain(&results2));
        ASSERT_EQ(results2.size(), 1u);
        EXPECT_EQ(results2[0].id, id2);
        EXPECT_EQ(results2[0].status, kSchedUnavailable);
    }  // scope end joins the worker thread
}

TEST_F(LlmSchedTest, StopReturnsOnStuckWorker) {
    LlmSchedOptions o;
    o.heartbeatSec = 0.2;
    LlmSched s(model, kLlmPathRef, o);
    s.Start();
    s.SetStallMsForTest(3000);  // the worker sleeps 3 s at its next loop iteration
    auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(5);
    while (s.PollHeartbeat() && std::chrono::steady_clock::now() < deadline)
        std::this_thread::sleep_for(std::chrono::milliseconds(20));
    ASSERT_FALSE(s.PollHeartbeat());
    ASSERT_TRUE(s.Failed());
    const auto t0 = std::chrono::steady_clock::now();
    s.Stop();  // the worker is stuck: Stop must detach, not join
    const auto ms = std::chrono::duration_cast<std::chrono::milliseconds>(
                        std::chrono::steady_clock::now() - t0).count();
    EXPECT_LT(ms, 1000);
}

TEST_F(LlmSchedTest, KvBudgetHolds) {
    const size_t kvDim = static_cast<size_t>(model.nKvHeads) * model.headDim;
    const size_t perReq = (2 + 8) * kvDim * model.nLayers * 2 * sizeof(float);  // prompt 2 + maxNew 8
    LlmSchedOptions o;
    o.maxActive = 4;
    o.kvBudgetBytes = 2 * perReq;  // fits 2 requests
    LlmSched s(model, kLlmPathRef, o);
    for (int i = 0; i < 4; ++i) {
        LlmSchedRequest r;
        r.prompt = {259, 264};
        r.maxNew = 8;
        s.Submit(r);
    }
    std::vector<LlmSchedResult> results;
    size_t maxDecode = 0;
    for (int step = 0; step < 500; ++step) {
        const bool worked = s.StepOnce();
        maxDecode = std::max(maxDecode, static_cast<size_t>(s.Stats().lastDecodeTokens));
        std::vector<LlmSchedResult> tmp;
        s.Drain(&tmp);
        for (auto& r : tmp) results.push_back(r);
        if (!worked && results.size() >= 4) break;
    }
    ASSERT_EQ(results.size(), 4u);
    for (const auto& r : results) EXPECT_EQ(r.status, kSchedOk);
    EXPECT_LE(maxDecode, 2u);  // never a third request decoding beside two
}

TEST_F(LlmSchedTest, OversizeRequestFails) {
    const size_t kvDim = static_cast<size_t>(model.nKvHeads) * model.headDim;
    const size_t perPos = kvDim * model.nLayers * 2 * sizeof(float);
    LlmSchedOptions o;
    o.kvBudgetBytes = perPos;  // one position
    LlmSched s(model, kLlmPathRef, o);
    LlmSchedRequest r;
    r.prompt = {259, 264};
    r.maxNew = 8;  // 10 positions > budget
    const uint64_t id = s.Submit(r);
    std::vector<LlmSchedResult> results;
    ASSERT_TRUE(s.Drain(&results));
    ASSERT_EQ(results.size(), 1u);
    EXPECT_EQ(results[0].id, id);
    EXPECT_EQ(results[0].status, kSchedFailed);
    EXPECT_TRUE(results[0].tokens.empty());
}

TEST_F(LlmSchedTest, SharedPrefixCountedOnce) {
    // A shared prefix {259, 264, 10} costs 3 positions once, no matter how many requests reuse it: perPos is 512 B
    // (32 kv floats x 2 layers x k+v x 4 B), each request owns (2 + 8) * 512 = 5120 B and the prefix adds 3 * 512 B.
    LlmKvPrefix pre;
    ASSERT_TRUE(Llm_KvPrefixBuild(model, kLlmPathRef, nullptr, {259, 264, 10}, &pre));
    const std::shared_ptr<const LlmKvPrefix> shared = std::make_shared<const LlmKvPrefix>(pre);

    {  // 10240 B fits only one own slab: the prefix (1536 B) plus a second request (5120 B) does not fit
        LlmSchedOptions o;
        o.maxActive = 4;
        o.kvBudgetBytes = 10240;
        LlmSched s(model, kLlmPathRef, o);
        for (int i = 0; i < 2; ++i) {
            LlmSchedRequest r;
            r.prompt = {300, 7};
            r.maxNew = 8;
            r.prefix = shared;
            s.Submit(r);
        }
        std::vector<LlmSchedResult> results;
        size_t maxDecode = 0;
        for (int step = 0; step < 500; ++step) {
            const bool worked = s.StepOnce();
            maxDecode = std::max(maxDecode, static_cast<size_t>(s.Stats().lastDecodeTokens));
            std::vector<LlmSchedResult> tmp;
            s.Drain(&tmp);
            for (auto& r : tmp) results.push_back(r);
            if (!worked && results.size() >= 2) break;
        }
        ASSERT_EQ(results.size(), 2u);
        for (const auto& r : results) EXPECT_EQ(r.status, kSchedOk);
        EXPECT_EQ(maxDecode, 1u);  // prefix charged once: 2 * 5120 + 1536 = 11776 B > 10240 B
    }

    {  // the same two requests fit once the prefix bytes are counted: 2 * 5120 + 1536 = 11776 B
        LlmSchedOptions o;
        o.maxActive = 4;
        o.kvBudgetBytes = 11776;
        LlmSched s(model, kLlmPathRef, o);
        for (int i = 0; i < 2; ++i) {
            LlmSchedRequest r;
            r.prompt = {300, 7};
            r.maxNew = 8;
            r.prefix = shared;
            s.Submit(r);
        }
        std::vector<LlmSchedResult> results;
        size_t maxDecode = 0;
        for (int step = 0; step < 500; ++step) {
            const bool worked = s.StepOnce();
            maxDecode = std::max(maxDecode, static_cast<size_t>(s.Stats().lastDecodeTokens));
            std::vector<LlmSchedResult> tmp;
            s.Drain(&tmp);
            for (auto& r : tmp) results.push_back(r);
            if (!worked && results.size() >= 2) break;
        }
        ASSERT_EQ(results.size(), 2u);
        for (const auto& r : results) EXPECT_EQ(r.status, kSchedOk);
        EXPECT_EQ(maxDecode, 2u);
    }
}

TEST_F(LlmSchedTest, SharedPrefixMatchesFresh) {
    LlmKvPrefix pre;
    ASSERT_TRUE(Llm_KvPrefixBuild(model, kLlmPathRef, nullptr, {259, 264, 10}, &pre));
    const std::shared_ptr<const LlmKvPrefix> shared = std::make_shared<const LlmKvPrefix>(pre);

    LlmSched s(model, kLlmPathRef);
    LlmSchedRequest r;
    r.prompt = {300, 7, 12};
    r.maxNew = 4;
    r.prefix = shared;
    s.Submit(r);

    std::vector<LlmSchedResult> results;
    std::vector<uint64_t> order;
    RunAll(s, &results, &order);

    ASSERT_EQ(results.size(), 1u);
    EXPECT_EQ(results[0].status, kSchedOk);

    std::vector<int32_t> ref;
    ASSERT_TRUE(Llm_Generate(model, kLlmPathRef, {259, 264, 10, 300, 7, 12}, 4, -1, &ref));
    EXPECT_EQ(results[0].tokens, ref);
}

TEST_F(LlmSchedTest, MixedBatchMatchesSoloRuns) {
    // #3125 step 7c: three requests stepped together (ids 1, 2 with adapters, id 3 without) must give each
    // sequence token-for-token what the same request alone in its own scheduler gives.
    std::vector<std::vector<float>> bufsA, bufsB;
    LlmAdapter adA = MakeSchedAdapter(model, 11, &bufsA);
    LlmAdapter adB = MakeSchedAdapter(model, 22, &bufsB);
    LlmSchedRequest r[3];
    r[0].prompt = {259, 264};
    r[1].prompt = {264, 10};
    r[2].prompt = {10, 259};
    for (int i = 0; i < 3; ++i) {
        r[i].maxNew = 6;
        r[i].adapter = (i == 0) ? &adA : ((i == 1) ? &adB : nullptr);
    }
    LlmSched mixed(model, kLlmPathRef);
    for (int i = 0; i < 3; ++i) mixed.Submit(r[i]);
    std::vector<LlmSchedResult> mixedRes;
    std::vector<uint64_t> order;
    RunAll(mixed, &mixedRes, &order);
    ASSERT_EQ(order.size(), 3u);
    for (int i = 0; i < 3; ++i) {
        ASSERT_EQ(mixedRes[i].id, static_cast<uint64_t>(i + 1));
        ASSERT_EQ(mixedRes[i].status, kSchedOk);
        LlmSched solo(model, kLlmPathRef);
        solo.Submit(r[i]);
        std::vector<LlmSchedResult> soloRes;
        std::vector<uint64_t> soloOrder;
        RunAll(solo, &soloRes, &soloOrder);
        ASSERT_EQ(soloRes.size(), 1u);
        ASSERT_EQ(soloRes[0].status, kSchedOk);
        EXPECT_EQ(mixedRes[i].tokens, soloRes[0].tokens) << "sequence " << (i + 1);
    }
}

TEST_F(LlmSchedTest, BatchedPrefillMatchesTokenLoop) {
    // #3598: whatever the prompt chunk size, the generation equals one Llm_ForwardToken per prompt token.
    std::vector<std::vector<float>> bufs;
    LlmAdapter ad = MakeSchedAdapter(model, 11, &bufs);
    const std::vector<int32_t> prompt = {259, 264, 10, 300, 7, 12, 42, 99, 260, 11, 13};
    for (LlmPath path : {kLlmPathRef, kLlmPathTwin}) {
        for (const LlmAdapter* a : {static_cast<const LlmAdapter*>(nullptr), static_cast<const LlmAdapter*>(&ad)}) {
            auto prefix = std::make_shared<LlmKvPrefix>();
            ASSERT_TRUE(Llm_KvPrefixBuild(model, path, a, {259, 17, 23}, prefix.get()));
            for (const bool usePrefix : {false, true}) {
                LlmSchedRequest r;
                r.prompt = prompt;
                r.maxNew = 6;
                r.adapter = a;
                if (usePrefix) r.prefix = prefix;

                LlmKv kv;
                Llm_KvInitSized(model, &kv, static_cast<uint32_t>(prompt.size()) + r.maxNew);
                kv.prefix = r.prefix;
                if (kv.prefix) kv.len = kv.prefix->len;
                std::vector<float> logits;
                for (int32_t t : prompt) ASSERT_TRUE(Llm_ForwardToken(model, path, &kv, t, &logits, nullptr, a));
                std::vector<int32_t> ref;
                while (ref.size() < r.maxNew) {
                    ref.push_back(Llm_Argmax(logits.data(), logits.size()));
                    ASSERT_TRUE(Llm_ForwardToken(model, path, &kv, ref.back(), &logits, nullptr, a));
                }

                for (const uint32_t chunk : {0u, 1u, 3u, 11u, 64u}) {
                    SCOPED_TRACE(::testing::Message() << "path " << path << " adapter " << (a != nullptr)
                                                      << " prefix " << usePrefix << " chunk " << chunk);
                    LlmSchedOptions o;
                    o.promptChunk = chunk;  // 0 is clamped to 1
                    LlmSched s(model, path, o);
                    s.Submit(r);
                    std::vector<LlmSchedResult> res;
                    std::vector<uint64_t> order;
                    RunAll(s, &res, &order);
                    ASSERT_EQ(res.size(), 1u);
                    EXPECT_EQ(res[0].status, kSchedOk);
                    EXPECT_EQ(res[0].tokens, ref);
                }
            }
        }
    }
}

// ---- Grammar-masked and sampled decoding equals the direct path (#3122) ----

TEST_F(LlmSchedTest, MaskedAndSampledMatchDirect) {
    std::string err;
    LlmTokenizer tok;
    ASSERT_TRUE(Tok_Load(file, &tok, &err)) << err;
    const std::shared_ptr<const GTrie> trie = GMask_TrieCached(tok);
    auto gShort = std::make_shared<LlmGrammar>();
    auto gOpen = std::make_shared<LlmGrammar>();
    ASSERT_TRUE(Gram_CompileText("root ::= \"he\" [a-z]{2,3} \"!\"", "root", gShort.get(), &err)) << err;
    ASSERT_TRUE(Gram_CompileText("root ::= [a-z]+", "root", gOpen.get(), &err)) << err;
    std::vector<std::vector<float>> bufs;
    const LlmAdapter ad = MakeSchedAdapter(model, 11, &bufs);

    for (LlmPath path : {kLlmPathRef, kLlmPathTwin}) {
        auto prefix = std::make_shared<LlmKvPrefix>();
        ASSERT_TRUE(Llm_KvPrefixBuild(model, path, nullptr, {259, 17, 23}, prefix.get()));

        // Every combination of {no grammar, grammar} x {greedy, seed 1, seed 2}, plus an adapter and a prefix request.
        std::vector<LlmSchedRequest> reqs;
        for (const std::shared_ptr<LlmGrammar>& g : {std::shared_ptr<LlmGrammar>(), gShort, gOpen}) {
            for (uint64_t seed = 0; seed <= 2; ++seed) {
                LlmSchedRequest r;
                r.prompt = {259, 264, 10, static_cast<int32_t>(11 + reqs.size())};
                r.maxNew = 12;
                if (seed != 0) {
                    Samp_Seed(&r.sampler, seed);
                    r.sampler.temperature = 0.8f;
                    r.sampler.topK = 5;
                    r.sampler.topP = 0.95f;
                }
                if (g) { r.grammar = g; r.tok = &tok; r.trie = trie; }
                reqs.push_back(r);
            }
        }
        LlmSchedRequest extra = reqs[4];
        extra.adapter = &ad;
        reqs.push_back(extra);
        extra = reqs[5];
        extra.prefix = prefix;
        reqs.push_back(extra);

        LlmSchedOptions o;
        o.promptChunk = 3;
        o.maxActive = 4;
        LlmSched s(model, path, o);
        for (const LlmSchedRequest& r : reqs) s.Submit(r);
        std::vector<LlmSchedResult> res;
        std::vector<uint64_t> order;
        RunAll(s, &res, &order);
        ASSERT_EQ(res.size(), reqs.size());

        size_t finishedCount = 0;
        for (const LlmSchedResult& got : res) {
            const LlmSchedRequest& r = reqs[got.id - 1];
            SCOPED_TRACE(::testing::Message() << "path " << path << " request " << got.id);
            LlmSampler sampler = r.sampler;
            std::vector<int32_t> ref;
            bool finished = false;
            if (r.grammar) {
                ASSERT_TRUE(Llm_GenerateMasked(model, path, r.prompt, r.maxNew, tok, *trie, *r.grammar, &sampler, &ref,
                                               &finished, nullptr, nullptr, r.adapter, r.prefix));
            } else if (sampler.temperature <= 0.0f) {
                ASSERT_TRUE(Llm_Generate(model, path, r.prompt, r.maxNew, r.stopId, &ref));
            } else {  // no direct entry point samples without a grammar: the token loop with Samp_Pick is the reference
                LlmKv kv;
                Llm_KvInit(model, &kv);
                std::vector<float> logits;
                for (int32_t t : r.prompt) ASSERT_TRUE(Llm_ForwardToken(model, path, &kv, t, &logits, nullptr));
                while (ref.size() < r.maxNew) {
                    ref.push_back(Samp_Pick(&sampler, logits.data(), static_cast<int>(logits.size()), nullptr));
                    ASSERT_TRUE(Llm_ForwardToken(model, path, &kv, ref.back(), &logits, nullptr));
                }
            }
            EXPECT_EQ(got.status, kSchedOk);
            EXPECT_EQ(got.tokens, ref);
            EXPECT_EQ(got.finished, finished);
            if (got.finished) ++finishedCount;
        }
        EXPECT_GT(finishedCount, 0u);  // the grammar-complete ending is exercised
    }
}

TEST_F(LlmSchedTest, ContextCapEndsLikeDirect) {
    model.ctx = 8;
    std::string err;
    LlmTokenizer tok;
    ASSERT_TRUE(Tok_Load(file, &tok, &err)) << err;
    LlmSchedRequest r;
    r.prompt = {259, 264, 10};
    r.maxNew = 32;
    LlmSched s(model, kLlmPathRef);
    s.Submit(r);
    std::vector<LlmSchedResult> res;
    std::vector<uint64_t> order;
    RunAll(s, &res, &order);
    ASSERT_EQ(res.size(), 1u);
    std::vector<int32_t> ref;
    ASSERT_TRUE(Llm_Generate(model, kLlmPathRef, r.prompt, r.maxNew, -1, &ref));
    EXPECT_EQ(res[0].status, kSchedOk);
    EXPECT_EQ(res[0].tokens, ref);
    EXPECT_FALSE(res[0].finished);
}

TEST_F(LlmSchedTest, HalfSetGrammarFails) {
    auto g = std::make_shared<LlmGrammar>();
    std::string err;
    ASSERT_TRUE(Gram_CompileText("root ::= [a-z]+", "root", g.get(), &err)) << err;
    LlmSched s(model, kLlmPathRef);
    LlmSchedRequest r;
    r.prompt = {259};
    r.grammar = g;  // no tokenizer, no trie
    s.Submit(r);
    std::vector<LlmSchedResult> res;
    ASSERT_TRUE(s.Drain(&res));
    ASSERT_EQ(res.size(), 1u);
    EXPECT_EQ(res[0].status, kSchedFailed);
}

TEST_F(LlmSchedTest, MaxNewZeroYieldsNothing) {
    LlmSched s(model, kLlmPathRef);
    LlmSchedRequest r;
    r.prompt = {259, 264};
    r.maxNew = 0;
    s.Submit(r);
    std::vector<LlmSchedResult> res;
    std::vector<uint64_t> order;
    RunAll(s, &res, &order);
    ASSERT_EQ(res.size(), 1u);
    EXPECT_EQ(res[0].status, kSchedOk);
    EXPECT_TRUE(res[0].tokens.empty());
    EXPECT_FALSE(res[0].finished);
}

TEST_F(LlmSchedTest, StopIdEndsBeforeIt) {
    LlmSchedRequest r;
    r.prompt = {259, 264, 10};
    r.maxNew = 12;
    std::vector<int32_t> ref;
    ASSERT_TRUE(Llm_Generate(model, kLlmPathRef, r.prompt, r.maxNew, -1, &ref));
    // The first token that differs from ref[0]: its first occurrence is past the start, so some tokens precede the stop.
    const auto stop = std::find_if(ref.begin(), ref.end(), [&ref](int32_t t) { return t != ref[0]; });
    ASSERT_NE(stop, ref.end());
    r.stopId = *stop;
    LlmSched s(model, kLlmPathRef);
    s.Submit(r);
    std::vector<LlmSchedResult> res;
    std::vector<uint64_t> order;
    RunAll(s, &res, &order);
    ASSERT_EQ(res.size(), 1u);
    EXPECT_EQ(res[0].status, kSchedOk);
    EXPECT_EQ(res[0].tokens, std::vector<int32_t>(ref.begin(), stop));
    EXPECT_TRUE(res[0].finished);
}

TEST_F(LlmSchedTest, PooledMatchesSerial) {
    // #3122: the same greedy, seeded-sampler and grammar requests give the same tokens with and without a pool.
    std::string err;
    LlmTokenizer tok;
    ASSERT_TRUE(Tok_Load(file, &tok, &err)) << err;
    const std::shared_ptr<const GTrie> trie = GMask_TrieCached(tok);
    auto g = std::make_shared<LlmGrammar>();
    ASSERT_TRUE(Gram_CompileText("root ::= [a-z]+", "root", g.get(), &err)) << err;

    std::vector<LlmSchedRequest> reqs(3);
    for (LlmSchedRequest& r : reqs) {
        r.prompt = {259, 264, 10, 300, 7};
        r.maxNew = 12;
    }
    Samp_Seed(&reqs[1].sampler, 7);
    reqs[1].sampler.temperature = 0.8f;
    reqs[2].sampler = reqs[1].sampler;
    reqs[2].grammar = g;
    reqs[2].tok = &tok;
    reqs[2].trie = trie;

    LlmPool pool;  // declared before the schedulers, so it outlives them
    ASSERT_TRUE(pool.Start(4));
    std::vector<LlmSchedResult> res[2];
    for (int pooled = 0; pooled < 2; ++pooled) {
        LlmSchedOptions o;
        o.promptChunk = 3;
        o.pool = pooled ? &pool : nullptr;
        LlmSched s(model, kLlmPathTwin, o);
        for (const LlmSchedRequest& r : reqs) s.Submit(r);
        std::vector<uint64_t> order;
        RunAll(s, &res[pooled], &order);
        ASSERT_EQ(res[pooled].size(), reqs.size()) << "pooled " << pooled;
    }
    for (size_t i = 0; i < reqs.size(); ++i) {
        SCOPED_TRACE(::testing::Message() << "result " << i);
        EXPECT_EQ(res[0][i].id, res[1][i].id);
        EXPECT_EQ(res[0][i].status, kSchedOk);
        EXPECT_EQ(res[1][i].status, kSchedOk);
        EXPECT_EQ(res[0][i].tokens, res[1][i].tokens);
        EXPECT_EQ(res[0][i].finished, res[1][i].finished);
    }
}

// ---- Streaming partial text (#3122) ----

TEST_F(LlmSchedTest, PartialHoldsWholeCharacters) {
    std::string err;
    LlmTokenizer tok;
    ASSERT_TRUE(Tok_Load(file, &tok, &err)) << err;
    // a, euro sign (3 bytes), grinning face (4 bytes), z: the multi-byte characters take several byte tokens.
    const std::string want = "a\xE2\x82\xAC\xF0\x9F\x98\x80z";
    auto g = std::make_shared<LlmGrammar>();
    ASSERT_TRUE(Gram_CompileText("root ::= \"" + want + "\"", "root", g.get(), &err)) << err;

    std::vector<std::string> seen;
    std::vector<std::thread::id> threads;
    LlmSchedRequest r;
    r.prompt = {259, 264};
    r.maxNew = 24;
    r.grammar = g;
    r.tok = &tok;
    r.trie = GMask_TrieCached(tok);
    r.onPartial = [&](const std::string& s) {
        seen.push_back(s);
        threads.push_back(std::this_thread::get_id());
    };
    LlmSched s(model, kLlmPathRef);
    s.Submit(r);

    std::vector<LlmSchedResult> res;
    for (int i = 0; i < 100 && res.empty(); ++i) {
        const size_t before = seen.size();
        std::thread([&s] { s.StepOnce(); }).join();  // the model steps elsewhere; callbacks still run on this thread
        EXPECT_EQ(seen.size(), before);
        s.Drain(&res);
        if (!res.empty()) {
            EXPECT_EQ(seen.size(), before);  // nothing beside the result
        }
    }
    ASSERT_EQ(res.size(), 1u);
    EXPECT_EQ(res[0].status, kSchedOk);
    EXPECT_TRUE(res[0].finished);
    EXPECT_GT(res[0].tokens.size(), seen.size());  // bytes of one character gave one call
    const std::vector<std::string> expected = {want.substr(0, 1), want.substr(0, 4), want.substr(0, 8), want};
    EXPECT_EQ(seen, expected);
    for (const std::thread::id id : threads) EXPECT_EQ(id, std::this_thread::get_id());
}

TEST_F(LlmSchedTest, PartialSkipsSpecialAndStopTokens) {
    std::string err;
    LlmTokenizer tok;
    ASSERT_TRUE(Tok_Load(file, &tok, &err)) << err;
    LlmSchedRequest r;
    r.prompt = {259, 264, 10};
    r.maxNew = 12;
    std::vector<int32_t> ref;
    ASSERT_TRUE(Llm_Generate(model, kLlmPathRef, r.prompt, r.maxNew, -1, &ref));
    const auto other = std::find_if(ref.begin(), ref.end(), [&ref](int32_t t) { return t != ref[0]; });
    ASSERT_NE(other, ref.end());
    // The model's output does not depend on the tokenizer, so give its ids readable texts and make one a control token.
    for (int32_t id : ref) { tok.raw[id] = "w"; tok.types[id] = 1; }
    tok.raw[*other] = "<|im_end|>";
    tok.types[*other] = 3;
    r.tok = &tok;

    for (const bool stop : {false, true}) {
        SCOPED_TRACE(::testing::Message() << "stop " << stop);
        r.stopId = stop ? *other : -1;
        std::string last;
        r.onPartial = [&](const std::string& s) { last = s; };
        LlmSched s(model, kLlmPathRef);
        s.Submit(r);
        std::vector<LlmSchedResult> res;
        for (int i = 0; i < 100 && res.empty(); ++i) {
            s.StepOnce();
            s.Drain(&res);
        }
        ASSERT_EQ(res.size(), 1u);
        EXPECT_EQ(res[0].status, kSchedOk);
        // Every token but the control one is "w"; the token that ends the request arrives only in the result.
        std::vector<int32_t> streamed = res[0].tokens;
        if (!stop) streamed.pop_back();
        const size_t texts = streamed.size() - std::count(streamed.begin(), streamed.end(), *other);
        EXPECT_EQ(last, std::string(texts, 'w'));
    }
}

TEST_F(LlmSchedTest, PartialNeverAfterCancelFinishOrDeadline) {
    std::string err;
    LlmTokenizer tok;
    ASSERT_TRUE(Tok_Load(file, &tok, &err)) << err;
    for (size_t i = 0; i < tok.raw.size(); ++i) { tok.raw[i] = "w"; tok.types[i] = 1; }  // every token is visible text
    LlmSchedRequest r;
    r.prompt = {259, 264};
    r.maxNew = 40;
    r.tok = &tok;

    {  // Cancel with text waiting; a Cancel from one callback also stops the next one in the same Drain
        LlmSched s(model, kLlmPathRef);
        int first = 0, second = 0;
        uint64_t id2 = 0;
        r.onPartial = [&](const std::string&) { ++first; if (id2 != 0) s.Cancel(id2); };
        const uint64_t id1 = s.Submit(r);
        r.onPartial = [&](const std::string&) { ++second; };
        id2 = s.Submit(r);
        std::vector<LlmSchedResult> res;
        ASSERT_TRUE(s.StepOnce());
        ASSERT_TRUE(s.StepOnce());
        ASSERT_TRUE(s.StepOnce());
        s.Drain(&res);
        EXPECT_EQ(first, 1);
        EXPECT_EQ(second, 0);
        ASSERT_TRUE(s.StepOnce());
        s.Cancel(id1);
        s.Drain(&res);
        std::vector<uint64_t> order;
        RunAll(s, &res, &order);
        EXPECT_EQ(res.size(), 2u);
        EXPECT_EQ(first, 1);
        EXPECT_EQ(second, 0);
    }
    int calls = 0;
    r.onPartial = [&](const std::string&) { ++calls; };
    {  // finished before the Drain
        LlmSched s(model, kLlmPathRef);
        r.maxNew = 4;
        s.Submit(r);
        for (int i = 0; i < 100 && s.StepOnce(); ++i) {}
        std::vector<LlmSchedResult> res;
        ASSERT_TRUE(s.Drain(&res));
        s.Drain(&res);
        EXPECT_EQ(calls, 0);
    }
    {  // past its deadline, before the worker has noticed
        LlmSched s(model, kLlmPathRef);
        r.maxNew = 40;
        r.deadlineSec = 0.5;
        s.Submit(r);
        ASSERT_TRUE(s.StepOnce());
        ASSERT_TRUE(s.StepOnce());
        std::this_thread::sleep_for(std::chrono::milliseconds(600));
        std::vector<LlmSchedResult> res;
        s.Drain(&res);
        EXPECT_EQ(calls, 0);
    }
    {  // no tokenizer to decode with
        LlmSched s(model, kLlmPathRef);
        r.tok = nullptr;
        r.deadlineSec = 0.0;
        s.Submit(r);
        std::vector<LlmSchedResult> res;
        ASSERT_TRUE(s.Drain(&res));
        EXPECT_EQ(res[0].status, kSchedFailed);
    }
}

TEST_F(LlmSchedTest, PartialCallbackDiesUnlocked) {
    // A capture whose destructor calls back into the scheduler: a drop made under its mutex would deadlock, so a
    // watchdog aborts instead of hanging the suite.
    std::promise<void> finished;
    std::thread watchdog([f = finished.get_future()] {
        if (f.wait_for(std::chrono::seconds(60)) != std::future_status::ready) std::abort();
    });
    std::string err;
    LlmTokenizer tok;
    EXPECT_TRUE(Tok_Load(file, &tok, &err)) << err;
    int died = 0;
    const auto submit = [&](LlmSched& s) {
        LlmSchedRequest r;
        r.prompt = {259, 264};
        r.maxNew = 2;
        r.tok = &tok;
        const std::shared_ptr<void> handle(nullptr, [&died, &s](void*) {
            ++died;
            s.Cancel(1);
            s.Submit(LlmSchedRequest());
        });
        r.onPartial = [handle](const std::string&) {};
        s.Submit(r);
    };
    std::vector<LlmSchedResult> res;
    {  // Drain drops a finished request
        LlmSched s(model, kLlmPathRef);
        submit(s);
        for (int i = 0; i < 100 && s.StepOnce(); ++i) {}
        s.Drain(&res);
        EXPECT_EQ(died, 1);
    }
    {  // Stop
        LlmSched s(model, kLlmPathRef);
        s.Start();
        submit(s);
        s.Stop();
        EXPECT_EQ(died, 2);
    }
    {  // destroying a scheduler that was never started
        LlmSched s(model, kLlmPathRef);
        submit(s);
    }
    EXPECT_EQ(died, 3);
    {  // a missed heartbeat
        LlmSchedOptions o;
        o.heartbeatSec = 0.05;
        LlmSched s(model, kLlmPathRef, o);
        s.SetStallMsForTest(500);
        s.Start();
        submit(s);
        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        EXPECT_FALSE(s.PollHeartbeat());
        EXPECT_EQ(died, 4);
    }
    finished.set_value();
    watchdog.join();
}

#endif  // RAYLIBGAME_UNIT_TESTS
