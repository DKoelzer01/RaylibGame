#pragma once
#include <string>
// Pure text helpers for the trader prompt [here] block (#3104); sanitised for the TRUSTED prompt part.
std::string TraderHere_TimeText(double daySeconds, double dayLength);
std::string TraderHere_PlaceText(const std::string& biomeName, const std::string& weatherName);
