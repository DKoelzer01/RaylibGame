#pragma once
// Weights-pack manifest (models/manifest.txt) (#3213).
#include <string>
#include <vector>
struct AiManifestEntry { std::string kind; std::string path; std::string hash; };
struct AiManifest { std::vector<AiManifestEntry> entries; };
bool AiManifest_Parse(const std::string& text, AiManifest& out, std::string& err);
bool AiManifest_Verify(const std::string& dir, const AiManifest& m, std::string& err);
bool AiManifest_LicenceFilesPresent(const std::string& dir, std::vector<std::string>* missing);
const AiManifestEntry* AiManifest_Base(const AiManifest&);
