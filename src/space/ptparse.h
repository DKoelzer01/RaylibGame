#pragma once
#include <string>

struct PtAction { std::string verb, a, b; int n = 1; };
// Parses one model reply line "VERB arg..." into out. Returns true on success. On failure returns false and sets err to "unknown_verb", "missing_arg" or "empty".
bool PtParse_Action(const std::string& line, PtAction& out, std::string& err);
