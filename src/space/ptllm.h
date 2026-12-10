#ifndef PTLLM_H
#define PTLLM_H

#include <string>

// Transport for the AI playtester's model call (#3101): one blocking POST through the system curl.
struct PtLlmReply { bool ok = false; std::string body, error; double ms = 0; };

// POSTs the JSON file bodyFile to url (OpenAI-compatible endpoint); blocks until the reply or timeoutS seconds.
// Env RAYLIBGAME_PLAYTEST_LLM_CMD (raw getenv) replaces the whole command when set and non-empty.
PtLlmReply PtLlm_Call(const std::string& url, const std::string& bodyFile, int timeoutS);

// The key reaches curl via a header file, never the command line.
bool PtLlm_CallAuth(const std::string& url, const std::string& bodyFile, const std::string& keyFile, int timeoutS, std::string& reply, std::string& err);

// Writes text to path exactly (binary, no newline added). false if the file could not be written.
bool PtLlm_WriteFile(const std::string& path, const std::string& text);

#endif // PTLLM_H
