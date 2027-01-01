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

const uint32_t kAiEvalMaxNew = 128;  // the game's trader talk asks for fewer than this (#3104)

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

// Prompt check (#3216): the trainer records a hash of the probe cases rendered by ITS template (tools/llm/prompt_probe.py);
// the eval renders the same cases through AiEval_PromptIds and refuses an adapter whose record differs.
const char* const kAiEvalProbePath = "resources/ai/evals/prompt-probe.jsonl";  // cwd-relative, like the schemas
// SHA-256 of the ids as text: each prompt's ids in decimal joined by ',', every prompt ended by '\n'.
std::string AiEval_HashPromptIds(const std::vector<std::vector<int32_t>>& prompts);
// The hash of the probe cases (JSONL text) with this schema, rendered as for an adapter run. Fails when there are none.
bool AiEval_ProbeHash(const LlmTokenizer& tok, const std::string& probes, const std::string& schema, std::string* hash,
                      std::string* err);
// False = the eval must not run. `adapter`: the .rba bytes, nullptr for a base run (never refused unless the probes of
// trader_talk cases cannot be rendered). `record`: the text of <adapter>.prompt.json, nullptr when there is none.
// allowUnchecked only lets an adapter with no record run, on any case kind. A record is never overridden: it is refused
// on a mismatch and on cases of another kind (trade_reply, plan), flag or not.
// *line is always set: what was checked, or why it is refused.
bool AiEval_CheckPrompt(const LlmTokenizer& tok, const std::vector<AiEvalCase>& cases, const std::string& probes,
                        const std::vector<uint8_t>* adapter, const std::string* record, bool allowUnchecked,
                        std::string* line);
bool AiEval_GenOne(const AiEvalEngine& e, const AiEvalCase& c, std::string* reply, size_t* tokens, std::string* genErr);
bool AiEval_WriteResults(const std::string& outPath, const std::vector<AiEvalResult>& results, std::string* err);
bool AiEval_RunToFile(const AiEvalEngine& e, const std::vector<AiEvalCase>& cases, const std::string& outPath, AiEvalRunOut* out, std::string* err);
