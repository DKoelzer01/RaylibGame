#pragma once
// Weights-pack manifest (models/manifest.txt) (#3213).
#include "llm/aievalrun.h"
#include <string>
#include <vector>
struct AiManifestEval {
    std::string entryPath;
    std::string casesFile;
    std::string casesSha256;
    double schemaRate = 0;
    double actRate = 0;
    double dealRate = 0;
    double mentionRate = 0;
    double injectionRate = 0;
    size_t total = 0;
};
struct AiManifestEntry { std::string kind; std::string path; std::string hash; };
struct AiManifest { std::vector<AiManifestEntry> entries; };
bool AiManifest_Parse(const std::string& text, AiManifest& out, std::string& err);
bool AiManifest_Verify(const std::string& dir, const AiManifest& m, std::string& err);
bool AiManifest_LicenceFilesPresent(const std::string& dir, std::vector<std::string>* missing);
const AiManifestEntry* AiManifest_Base(const AiManifest&);
std::string AiManifest_EvalLine(const AiEvalSummary& s, const std::string& entryPath, const std::string& casesFile, const std::string& casesSha256);
void AiManifest_ParseEvalLines(const std::string& text, std::vector<AiManifestEval>& out);
