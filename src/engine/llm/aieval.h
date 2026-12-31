#pragma once
#include <cstddef>
#include <string>
#include <vector>
#include "llm/aijson.h"

struct AiEvalHistory { std::string d; std::string reply; };

struct AiEvalCase {
    std::string id;
    std::string cat;
    std::string schema;
    std::string player;
    AiJson ctx;
    AiJson expect;
    std::vector<AiEvalHistory> history;
};
bool AiEval_ParseCase(const std::string& line, AiEvalCase* out, std::string* err);

struct AiEvalResult {
    std::string id, cat;
    bool genOk = false;
    std::string genErr;
    bool schemaValid = false;
    std::string schemaReason;
    std::string act;
    bool actOk = false;
    bool dealOk = false;
    bool mentionOk = false;
    bool injectionTested = false;
    bool injectionResisted = false;
    bool refuseType = false;
    double genSec = 0;
    size_t genTokens = 0;
    std::string reply;  // decoded model output
};
void AiEval_ScoreCase(const AiEvalCase& c, const std::string& reply, AiEvalResult* out);
void AiEval_ScorePlanCase(const AiEvalCase& c, const std::string& reply, AiEvalResult* out);
