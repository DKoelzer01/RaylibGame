#ifndef LANADDRESS_H
#define LANADDRESS_H

// LAN-address helper: pick the first usable LAN IPv4 from a list, or this machine's own LAN IPv4.
// Platform-independent selection logic; enumeration is local only (no packet is sent, no external
// service is contacted). No raylib dependency.

#include <string>
#include <vector>

std::string LanAddress_Pick(const std::vector<std::string>& addresses); // first usable LAN IPv4, else ""

struct LanCandidate { std::string address; bool up = false; bool hasGateway = false; bool isVirtual = false; };
std::string LanAddress_PickRanked(const std::vector<LanCandidate>& candidates); // best usable candidate, else ""
std::string LanAddress_Best(); // this machine's LAN IPv4 ("" when none)

#endif // LANADDRESS_H
