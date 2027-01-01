#ifndef LANADDRESS_H
#define LANADDRESS_H

// LAN-address helper: pick the first usable LAN IPv4 from a list, or this machine's own LAN IPv4.
// Platform-independent selection logic; enumeration is local only (no packet is sent, no external
// service is contacted). No raylib dependency.

#include <string>
#include <vector>

std::string LanAddress_Pick(const std::vector<std::string>& addresses); // first usable LAN IPv4, else ""
std::string LanAddress_Best(); // this machine's LAN IPv4 ("" when none)

#endif // LANADDRESS_H
