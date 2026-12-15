#include "llm/llm_trainfit.h"
#include "llm/llm_traindata.h"
#include "llm/llm_trainexport.h"
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

// ---- helpers ----

static void TrainFitSlotDims(uint32_t slot, const LlmModel& m, uint32_t* inDim, uint32_t* outDim) {
    const uint32_t H = m.hidden;
    const uint32_t F = m.ffn;
    const uint32_t D = m.headDim;
    const uint32_t kvDim = m.nKvHeads * D;
    switch (slot) {
        case 0: *inDim = H;       *outDim = m.nHeads * D; break;   // q
        case 1: *inDim = H;       *outDim = kvDim;        break;   // k
        case 2: *inDim = H;       *outDim = kvDim;        break;   // v
        case 3: *inDim = m.nHeads * D; *outDim = H;       break;   // o
        case 4: *inDim = H;       *outDim = F;            break;   // gate
        case 5: *inDim = H;       *outDim = F;            break;   // up
        case 6: *inDim = F;       *outDim = H;            break;   // down
        default: *inDim = 0;      *outDim = 0;            break;
    }
}

// ---- Llm_TrainStep ----

bool Llm_TrainStep(const LlmModel& m, LlmTrainState& st, const std::vector<int32_t>& tokens,
                   const std::vector<uint8_t>& mask, float lr, double* lossOut) {
    // 1. Validate
    if (lossOut == nullptr) return false;
    if (m.nLayers == 0) return false;
    if (tokens.empty()) return false;
    if (mask.size() != tokens.size()) return false;
    for (int32_t tok : tokens) {
        if (tok < 0 || tok >= (int32_t)m.vocab) return false;
    }
    if (tokens.size() > m.ctx) return false;
    if (lr <= 0.0f || !std::isfinite(lr)) return false;

    // 2. Forward
    LlmKv kv{};
    LlmTrainCache cache;
    if (!Llm_TrainForward(m, st, &kv, tokens, &cache)) return false;

    // 3. Compute loss over masked positions
    const size_t T = tokens.size();
    size_t N = 0;
    for (size_t t = 0; t + 1 < T; ++t) {
        if (mask[t] != 0) ++N;
    }
    if (N == 0) {
        *lossOut = 0.0;
        return true;
    }
    double sum = 0;
    for (size_t t = 0; t + 1 < T; ++t) {
        if (mask[t] != 0) {
            sum += Llm_TrainCrossEntropy(&cache.logits[(size_t)t * m.vocab], m.vocab, tokens[t + 1]);
        }
    }
    // 4. Allocate gradients and backward
    LlmTrainGrads grads;
    grads.layers.resize(m.nLayers);
    for (uint32_t l = 0; l < m.nLayers; ++l) {
        for (uint32_t s = 0; s < 7; ++s) {
            uint32_t inDim = 0, outDim = 0;
            TrainFitSlotDims(s, m, &inDim, &outDim);
            grads.layers[l][s].ga.assign((size_t)st.rank * inDim, 0.0f);
            grads.layers[l][s].gb.assign((size_t)outDim * st.rank, 0.0f);
        }
    }
    if (!Llm_TrainBackward(m, st, tokens, cache, mask, &grads)) return false;

    // 5. Adam update
    st.t += 1;
    const uint64_t t = st.t;
    for (uint32_t l = 0; l < m.nLayers; ++l) {
        for (uint32_t s = 0; s < 7; ++s) {
            LlmTrainMat& mat = st.layers[l][s];
            Llm_TrainAdam(mat.a, grads.layers[l][s].ga, mat.ma, mat.va, t, lr);
            Llm_TrainAdam(mat.b, grads.layers[l][s].gb, mat.mb, mat.vb, t, lr);
        }
    }

    // 6. Output loss
    *lossOut = sum / (double)N;
    return true;
}

// ---- LlmTrainFit ----

bool LlmTrainFit(const LlmModel& m, const LlmTokenizer& t, const std::string& jsonlPath,
                 const LlmTrainFitOptions& opt, LlmTrainFitReport* report,
                 std::vector<uint8_t>* rbaOut, std::string* err) {
    // 1. Validate options
    if (report == nullptr) {
        if (err) *err = "report is null";
        return false;
    }
    if (opt.rank < 1 || opt.rank > 256) {
        if (err) *err = "rank must be 1..256";
        return false;
    }
    if (opt.epochs < 1) {
        if (err) *err = "epochs must be >= 1";
        return false;
    }
    if (opt.lr <= 0.0f || !std::isfinite(opt.lr)) {
        if (err) *err = "lr must be > 0 and finite";
        return false;
    }
    if (m.nLayers == 0) {
        if (err) *err = "model has no layers";
        return false;
    }

    // 2. Load data
    size_t skipped = 0;
    std::vector<LlmTrainExample> examples;
    if (!LlmTrainDataLoad(jsonlPath, t, LlmTrainDataOptions{}, &examples, &skipped, err)) return false;
    report->loaded = examples.size();
    report->skippedBad = skipped;

    // 3. Filter to trainable examples
    std::vector<LlmTrainExample> kept;
    size_t skippedLong = 0;
    const uint32_t seqLen = (opt.maxSeq > 0) ? opt.maxSeq : m.ctx;
    for (const auto& ex : examples) {
        if (ex.ids.empty()) continue;
        if (ex.ids.size() > seqLen) {
            ++skippedLong;
            continue;
        }
        if (ex.mask.size() != ex.ids.size()) continue;
        kept.push_back(ex);
    }
    if (opt.maxExamples > 0 && kept.size() > opt.maxExamples) {
        kept.resize(opt.maxExamples);
    }
    report->skippedLong = skippedLong;
    if (kept.empty()) {
        if (err) *err = "no trainable examples";
        return false;
    }
    // 4. Init trainer state
    LlmTrainState st;
    if (!Llm_TrainInit(m, opt.rank, opt.seed, &st)) {
        if (err) *err = "Llm_TrainInit failed";
        return false;
    }
    if (opt.scale > 0.0f) st.scale = opt.scale;

    // 5. Training loop with Fisher-Yates shuffle
    uint64_t x = opt.seed * 6364136223846793005ULL + 1442695040888963407ULL;
    const size_t n = kept.size();
    for (uint32_t epoch = 0; epoch < opt.epochs; ++epoch) {
        // Fisher-Yates shuffle over indices 0..n-1
        std::vector<size_t> idx(n);
        for (size_t i = 0; i < n; ++i) idx[i] = i;
        for (size_t i = n - 1; i >= 1; --i) {
            x = x * 6364136223846793005ULL + 1442695040888963407ULL;
            size_t j = x % (i + 1);
            std::swap(idx[i], idx[j]);
        }
        // Train in shuffled order
        for (size_t ii = 0; ii < n; ++ii) {
            const LlmTrainExample& ex = kept[idx[ii]];
            double loss;
            if (!Llm_TrainStep(m, st, ex.ids, ex.mask, opt.lr, &loss)) {
                if (err) *err = "Llm_TrainStep failed at example " + std::to_string(report->trained);
                return false;
            }
            if (report->trained == 0) report->firstLoss = loss;
            report->lastLoss = loss;
            report->trained++;
        }
    }

    // 6. Export adapter
    if (rbaOut != nullptr && !LlmTrainExport(st, m.id, rbaOut, err)) return false;

    // 7. Done
    return true;
}
