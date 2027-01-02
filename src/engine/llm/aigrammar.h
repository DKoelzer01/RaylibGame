#pragma once
#include <string>
#include "llm/aijson.h"
#include "llm/aischema.h"
#include "llm/llm_grammar.h"

bool AiGrammar_TradeText(const AiJson& ctx, std::string* text, std::string* err);
std::string AiGrammar_TalkText();
bool AiGrammar_GoalText(const AiJson& ctx, std::string* text, std::string* err);
bool AiGrammar_Text(const AiSchema& s, const AiJson& ctx, std::string* text, std::string* err);
bool AiGrammar_Compile(const AiSchema& s, const AiJson& ctx, LlmGrammar* out, std::string* err);
