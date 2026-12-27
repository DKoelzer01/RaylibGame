// Async LLM API: scripted backend (default), dev backend (#3116), engine backend (#3126).
#pragma once
#include <cstdint>
#include <functional>
#include <string>
#include <vector>

struct LlmTokenizer;
typedef unsigned LlmRequestId; // 0 = none
enum class LlmStatus { Ok, Timeout, Failed, Off };
struct LlmMessage { std::string role, content; }; // role "system" or "user"
struct LlmRequest {
    std::string persona;              // system/persona text
    std::string sharedPrefix;         // optional fixed text at the start of persona; the engine prefix cache keys on it, so personas differing only after it share one entry (#3104). Empty = old behaviour.
    std::string adapterPersona, adapterSharedPrefix; // when set, used instead of persona / sharedPrefix if adapterClass's adapter is loaded (Llm_AdapterVariant)
    std::vector<LlmMessage> messages; // conversation; last is the user turn
    int maxTokens = 256;
    std::string grammar;              // GBNF grammar; the engine backend (RAYLIBGAME_LLM_ENGINE_BACKEND) compiles it, the scripted backend ignores it
    double deadlineSec = 0.0;         // submit anchor: for priority 0 the pump recomputes the effective deadline from run start preserving the duration (deadlineSec - submit time); for priority > 0 it is absolute. 0 = none
    int priority = 0; // higher runs first; a higher-priority submit preempts a lower-priority engine run
    std::string adapterClass;         // class key of a models/ LoRA adapter ("trader"); empty = base model only.
    bool prefenced = false; // user messages are already in the trained wire2 format; the caller sanitized the player text (#3105)
    bool emptyThink = false;          // the prompt ends with Qwen3's empty think block (Trader_AppendEmptyThink)
    unsigned conversationId = 0; // #3123: requests with one id may reuse the KV the engine kept from the last one (RAYLIBGAME_LLM_CONV_KV=1; off by default); 0 = none
    std::function<void(const std::string&)> onPartial; // whole (filtered) reply text so far, not a delta, on the Llm_Pump thread; engine backend only; never after cancel or expiry; final text still via onDone
};
struct LlmResult { LlmStatus status = LlmStatus::Ok; std::string text; double ms = 0.0; };
using LlmCallback = std::function<void(const LlmResult&)>;

LlmRequestId Llm_Submit(const LlmRequest & req, LlmCallback onDone);
// The token ids the engine backend feeds the model for req (persona and turns in ChatML, then the assistant generation
// prompt). Expects req as Llm_Submit leaves it: user text already fenced unless req.prefenced.
bool Llm_PromptIds(const LlmTokenizer& tok, const LlmRequest& req, std::vector<int32_t>* ids, std::string* err);
// req as the engine runs it: with its adapter loaded and an adapterPersona set, that text replaces the persona.
LlmRequest Llm_AdapterVariant(const LlmRequest& req, bool adapterLoaded);
void Llm_Cancel(LlmRequestId id);
// #3123: feeds what is already known of a conversation's next prompt into its kept KV on a background thread, so the
// coming request has less to read. req is that request without the new turn (messages: the history only). Main thread;
// never blocks. The next Llm_Submit or Llm_Prepare cancels it. No-op unless Llm_PrepareWanted().
void Llm_Prepare(const LlmRequest& req);
void Llm_CancelPrepare();  // main thread; never blocks
bool Llm_PrepareWanted();  // the engine backend with weights present and RAYLIBGAME_LLM_CONV_KV=1
void Llm_Pump();           // main thread, once per frame: delivers results, expires deadlines
void Llm_ExpireIdleConvs(); // main thread, once per frame: frees conversation KVs idle over 300 s; try-locks the engine mutex, so a running generation never stalls a frame (#3123)
void Llm_WarmUp();          // #3104: starts loading the engine model on a detached thread; no-op when the engine backend is off or weights are missing; never blocks; a failed load is logged and the first request loads inline
int Llm_WarmUpState(); // 0 = never started, 1 = in progress, 2 = done (load succeeded or failed: both exits set done), 3 = started but neither in progress nor done, only observable between the in-progress clear and the done store on an exit
void LlmEngineWarmPrefix(const std::string& prefixText, const std::string& adapterClass = "", const std::string& adapterPrefixText = ""); // adapterPrefixText (when set) replaces prefixText if that adapter is loaded. // #3598: pre-builds the shared-prefix KV entry for prefixText on the loaded engine model so the first request leading with it hits the cache; adapterClass selects the adapter the entry is keyed on ("" or an unloaded class: null adapter, the base key); no-op when RAYLIBGAME_LLM_PREFIX=0, the text is empty or under the 16-token floor, or no model is loaded; serializes with requests on the engine mutex - call off the game thread
bool Llm_WeightsPresent(); // defined in a later chunk; declare only here
bool Llm_WeightsStatus(std::string* out); // #3213: one-line status of the base weights; true when the base model is usable; never loads or caches the model
const char* Llm_LastEngineError(); // the engine error behind the last scripted-reply fallback; "" if none (#3105)
void LlmEngineResetForTests(); // test-only: clears the process-wide engine-model cache; call off the game thread
void LlmEngineRunDelayForTests(double sec); // test-only: while set, LlmEngineRun sleeps that long after loading the model, checking its cancel atomic every 10 ms (cancel set: return false with err "cancelled")
bool LlmEngineSchedRunningForTests(); // test-only: true while g_schedRunningId != 0 (lock g_schedMu)
int LlmEngineAdapterStateForTests(const std::string& cls); // test-only (#5567): -1 = no engine model loaded, 0 = loaded without the class's adapter, 1 = with it
void LlmWeightsBypassForTests(int mode); // test-only (#3213): -1 = clear the override (read the env var again), 0 = force bypass off, 1 = force on
bool LlmModeOn(); // (#3123) the stored GameSettings::llmMode only: true only when it is exactly 1; 0 and any other value (2 included) are off. Env overrides stay in each gate.
void LlmModeSetForTests(int mode); // test-only (#3123): sets the global settings.llmMode
