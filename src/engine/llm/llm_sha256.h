#pragma once
// SHA-256 (FIPS 180-4) as lowercase hex, plain C++17, no dependencies (#3213).
#include <cstddef>
#include <string>

// The 64 lowercase hex characters of the SHA-256 of the n bytes at data.
std::string Llm_Sha256Hex(const void* data, size_t n);
