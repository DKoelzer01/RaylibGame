#pragma once

#include <string>
#include <vector>

std::string PtJson_Escape(const std::string& s);
std::string PtJson_ChatRequest(const std::string& model, const std::string& system, const std::string& user, int maxTokens, const std::string& imageB64 = "");
bool PtJson_Content(const std::string& body, std::string& out);
bool PtJson_Usage(const std::string& body, int& promptTokens, int& completionTokens);
std::string PtPrompt_Build(const std::string& handbook, const std::vector<std::string>& turns, const std::string& obsText);
