#pragma once
#include <cstdint>
#include <map>
#include <string>
#include <vector>
struct TraderLineSet {
    std::map<std::string, std::vector<std::string>> byCase;
    int skipped = 0;
};
void TraderLines_LoadText(const std::string& text, TraderLineSet* out);
void TraderLines_LoadFile(const std::string& path, TraderLineSet* out);
int TraderLines_Pick(const TraderLineSet& set, const std::string& caseName, uint32_t random, int last);
