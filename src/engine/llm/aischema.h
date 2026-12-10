#pragma once
#include <string>
#include "llm/aijson.h"
// Schema registry (#3204): one schema per model output. A schema file in resources/ai/schemas/<id>.txt names its grammar
// (placeholder until the grammar compiler #3121), its validator, its scripted fallback and its eval set.
struct AiSchema { std::string id, grammar, validator, fallback, evalSet; };
bool AiSchema_Parse(const std::string& text, AiSchema* out, std::string* err);
bool AiSchema_Load(const std::string& id, AiSchema* out, std::string* err);
// Dispatch by validator id ("trade_reply_v1", "goal_lines_v1"); unknown id: false, reason "unknown validator <id>".
bool AiSchema_Validate(const std::string& validatorId, const AiJson& output, const AiJson& ctx, std::string* reason);
// The fallback (JSON text) must parse and pass the schema's validator with an empty object as ctx.
bool AiSchema_FallbackValid(const AiSchema& s, std::string* reason);
// One JSONL line {"ctx":{...},"out":<value>} ("ctx" optional = {}); out is any JSON value. For trade_reply_v1 the
// reply text must also match the compiled grammar for the line's ctx; true if it parses, validates and matches; else reason.
bool AiSchema_CheckLine(const AiSchema& s, const std::string& line, std::string* reason);
// Every non-blank line of text (CR stripped). Appends one line per input line to *report: "<n>: OK" or "<n>: <reason>"
// (n counts from 1, blank lines counted but not reported). Returns the number of failing lines.
int AiSchema_CheckText(const AiSchema& s, const std::string& text, std::string* report);
// `out` is an AiJson Str holding the reply text.
bool Ai_ValidateTradeReply(const AiJson& out, const AiJson& ctx, std::string* reason);
bool Ai_ValidateGoalLines(const AiJson& out, const AiJson& ctx, std::string* reason);
// Trader reply text (#3327): "<act> <mood>\n<clause>[|<clause>[|<clause>]]\n<deal line or ->\n". Parse into {act,mood,deal,say} (deal Null or Obj {side,item,qty,price} with Num qty/price; say Arr of Str); false + *reason (may be null) on any break.
bool Ai_ParseTradeText(const std::string& text, AiJson* out, std::string* reason);
// Inverse of parse for an object of that shape; "" when a field is missing or of the wrong kind.
std::string Ai_RenderTradeText(const AiJson& obj);
