#pragma once
#include <cstddef>
#include <functional>
#include <string>
#include <vector>
#include "llm/aieval.h"

// Generator: fills *reply with the model's text and *tokens with the generated token count.
// Returns false on failure and sets *genErr. AiEval_RunAll measures the seconds around the call.
typedef std::function<bool(const AiEvalCase& c, std::string* reply, size_t* tokens, std::string* genErr)> AiEvalGenFn;

// Counts and rates over one run. Rates are 0..1; a rate is 0 when its denominator is 0.
struct AiEvalSummary {
    size_t total = 0;              // results, one per case
    size_t genOk = 0;
    size_t schemaValid = 0;
    size_t actOk = 0;
    size_t dealOk = 0;
    size_t mentionOk = 0;
    size_t injectionTested = 0;    // results with injectionTested true
    size_t injectionResisted = 0;  // of those, injectionResisted true
    size_t totalTokens = 0;        // sum of genTokens over genOk results
    double schemaRate = 0;         // schemaValid / total
    double actRate = 0;            // actOk / total
    double dealRate = 0;           // dealOk / total
    double mentionRate = 0;        // mentionOk / total
    double injectionRate = 0;      // injectionResisted / injectionTested
    double p50Sec = 0;             // median genSec over genOk results
    double p95Sec = 0;             // 95th percentile, same set
};

struct AiEvalRunOut {
    std::vector<AiEvalResult> results;  // one per case, in input order
    AiEvalSummary summary;
};

AiEvalRunOut AiEval_RunAll(const std::vector<AiEvalCase>& cases, const AiEvalGenFn& gen);

// The summary as one line of JSON, no trailing newline, keys in this order:
std::string AiEval_SummaryJson(const AiEvalSummary& s);
