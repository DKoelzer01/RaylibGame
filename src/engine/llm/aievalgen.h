#pragma once
// Zero-shot eval (#3216). Trader cases: prompt = the game's trader prompt (llm/trader_prompt.h) built from case.ctx and
// case.player, one turn without history; grammar = trade_reply schema over case.ctx.
// Plan-hints cases (schema layout_hints_building) pose the game's request (#5216): see AiEval_PromptIds.
#include <cstdint>
#include <cstddef>
#include <string>
#include <vector>
#include "llm/aieval.h"
#include "llm/aievalrun.h"
#include "llm/aischema.h"
#include "llm/llm_adapter.h"
#include "llm/llm_format.h"
#include "llm/llm_gmask.h"
#include "llm/llm_model.h"
#include "llm/llm_tokenizer.h"
#include "llm/trader_prompt.h"

const uint32_t kAiEvalMaxNew = 128;  // Trader_BuildRequest in the game asks for 44 (#3104)

// RbmFile's buf is not owned (llm_format.h:35): keep the engine alive while in use.
struct AiEvalEngine {
    std::vector<uint8_t> rbmBytes;
    std::vector<uint8_t> rbaBytes;
    RbmFile file;
    LlmModel model;
    LlmTokenizer tok;
    LlmAdapter adapter;
    bool hasAdapter = false;
    AiSchema schema;  // "trade_reply"
    GTrie trie;
};

bool AiEval_EngineLoad(const std::vector<uint8_t>& rbm, const std::vector<uint8_t>* adapter, AiEvalEngine* out, std::string* err);
// A trader case's ctx (resources/ai/evals/README.md) as the game's prompt context. The case's "mood" has no prompt line.
TraderPromptCtx AiEval_TraderCtx(const AiJson& ctx);
// A "trader_talk" case's ctx as the decided result of Trader_BuildTalk (#3087).
TraderTalkResult AiEval_TalkResult(const AiJson& ctx);
// True (+ *err "prompt leak: <word>") when the prompt, outside the player's sentence, holds a value of the plan-hints case:
// a size or purpose of its ctx, its maxStoreys or sizeBudget, or a value of its expect. A list naming every option of a ctx
// vocabulary with two or more ("small, medium or large") is fixed text, not a leak. AiEval_PromptIds fails such a case.
bool AiEval_PlanPromptLeak(const std::vector<LlmChatMessage>& msgs, const AiEvalCase& c, std::string* err);
// The prompt ids of one case. A trader case (schema "" or trade_reply) is the trader's ChatML system and user turn.
// A layout_hints_building case is one ChatML user turn with the assistant generation prompt,
// as the game's engine backend sends it; TEST(PlanRequest, EvalPromptIdsEqualGame) holds the two equal.
// adapter: the case is run with a LoRA adapter (a trader_talk case then gets the prompt without the example).
bool AiEval_PromptIds(const LlmTokenizer& tok, const AiEvalCase& c, std::vector<int32_t>* ids, std::string* err,
                      bool adapter = false);
bool AiEval_GenOne(const AiEvalEngine& e, const AiEvalCase& c, std::string* reply, size_t* tokens, std::string* genErr);
bool AiEval_WriteResults(const std::string& outPath, const std::vector<AiEvalResult>& results, std::string* err);
bool AiEval_RunToFile(const AiEvalEngine& e, const std::vector<AiEvalCase>& cases, const std::string& outPath, AiEvalRunOut* out, std::string* err);
