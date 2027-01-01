#include "lanaddress.h"

#include <array>
#include <algorithm>
#include <cctype>
#include <cstdio>
#include <string>

#if defined(__linux__)
#include <arpa/inet.h>
#include <ifaddrs.h>
#include <netinet/in.h>
#include <net/if.h>
#include <sys/socket.h>
#elif defined(_WIN32)
#define WIN32_LEAN_AND_MEAN
#include <winsock2.h>
#include <ws2tcpip.h>
#include <windows.h>
#include <iphlpapi.h>
#endif

namespace {

// Strict dotted-quad parse: exactly 4 decimal octets 0-255 separated by '.', nothing else.
// Rejects signs, spaces, empty octets, ports and IPv6 forms so a malformed entry never slips through.
bool ParseIPv4(const std::string& text, std::array<int, 4>& octets) {
    size_t start = 0;
    for (int i = 0; i < 4; ++i) {
        // Every octet but the last must be terminated by '.', and the last must run to the end.
        size_t dot = text.find('.', start);
        if (i < 3 && dot == std::string::npos) return false;
        if (i == 3 && dot != std::string::npos) return false;
        std::string part = (dot == std::string::npos) ? text.substr(start) : text.substr(start, dot - start);
        if (part.empty() || part.size() > 3) return false;
        int value = 0;
        for (char c : part) {
            if (c < '0' || c > '9') return false;
            value = value * 10 + (c - '0');
        }
        if (value > 255) return false;
        octets[i] = value;
        start = dot + 1;
    }
    return true;
}

} // namespace

namespace {
// Same usability filter as LanAddress_Pick: rejects malformed, 0.0.0.0, loopback and link-local.
bool IsUsableLanIPv4(const std::string& candidate) {
    std::array<int, 4> octets{};
    if (!ParseIPv4(candidate, octets)) return false;
    if (octets == std::array<int, 4>{0, 0, 0, 0}) return false; // unspecified, never usable
    if (octets[0] == 127) return false; // 127.0.0.0/8 loopback
    if (octets[0] == 169 && octets[1] == 254) return false; // 169.254.0.0/16 link-local
    return true;
}
} // namespace

std::string LanAddress_Pick(const std::vector<std::string>& addresses) {
    for (const std::string& candidate : addresses) {
        if (!IsUsableLanIPv4(candidate)) continue;
        return candidate;
    }
    return "";
}

std::string LanAddress_PickRanked(const std::vector<LanCandidate>& candidates) {
    std::string best;
    int bestScore = -1;
    for (const LanCandidate& candidate : candidates) {
        if (!IsUsableLanIPv4(candidate.address)) continue;
        // Up dominates; a gateway and a physical adapter only break near-ties.
        const int score = (candidate.up ? 100 : 0) + (candidate.hasGateway ? 10 : 0) + (!candidate.isVirtual ? 1 : 0);
        if (score > bestScore) { bestScore = score; best = candidate.address; } // first candidate wins ties
    }
    return best;
}

std::string LanAddress_Best() {
#if defined(__linux__)
    // Interfaces with a default route in /proc/net/route (destination 00000000, real gateway).
    std::vector<std::string> gatewayIfaces;
    if (FILE* route = fopen("/proc/net/route", "r")) {
        char line[512];
        bool first = true;
        while (fgets(line, sizeof(line), route) != nullptr) {
            if (first) { first = false; continue; } // header row
            // Columns are 0-based: 0=interface, 1=destination, 2=gateway.
            std::string fields[8];
            int count = 0;
            size_t start = 0;
            while (count < 8) {
                size_t sep = std::string(line).find_first_of(" \t", start);
                std::string token = (sep == std::string::npos) ? std::string(line).substr(start) : std::string(line).substr(start, sep - start);
                if (!token.empty()) fields[count++] = token;
                if (sep == std::string::npos) break;
                start = sep + 1;
                while (start < std::string(line).size() && (line[start] == ' ' || line[start] == '\t')) ++start;
            }
            if (count >= 3 && fields[1] == "00000000" && fields[2] != "00000000") gatewayIfaces.push_back(fields[0]);
        }
        fclose(route);
    }
    ifaddrs* addrs = nullptr;
    if (getifaddrs(&addrs) != 0 || addrs == nullptr) return "";
    std::vector<LanCandidate> found;
    for (ifaddrs* it = addrs; it != nullptr; it = it->ifa_next) {
        if (it->ifa_addr == nullptr || it->ifa_addr->sa_family != AF_INET) continue; // AF_INET only
        sockaddr_in* addr = reinterpret_cast<sockaddr_in*>(it->ifa_addr);
        std::array<char, INET_ADDRSTRLEN> buf{};
        if (inet_ntop(AF_INET, &addr->sin_addr, buf.data(), buf.size()) == nullptr) continue;
        LanCandidate candidate;
        candidate.address = buf.data();
        candidate.up = (it->ifa_flags & IFF_UP) != 0;
        candidate.isVirtual = it->ifa_name != nullptr &&
            (std::string(it->ifa_name).rfind("docker", 0) == 0 || std::string(it->ifa_name).rfind("veth", 0) == 0 ||
             std::string(it->ifa_name).rfind("virbr", 0) == 0 || std::string(it->ifa_name).rfind("br-", 0) == 0);
        candidate.hasGateway = it->ifa_name != nullptr &&
            std::find(gatewayIfaces.begin(), gatewayIfaces.end(), std::string(it->ifa_name)) != gatewayIfaces.end();
        found.push_back(candidate);
    }
    freeifaddrs(addrs);
    return LanAddress_PickRanked(found);
#elif defined(_WIN32)
    auto containsVirtual = [](const wchar_t* text, const wchar_t* needle) {
        if (text == nullptr) return false;
        std::wstring haystack(text), pattern(needle);
        std::transform(haystack.begin(), haystack.end(), haystack.begin(), [](wchar_t c) { return static_cast<wchar_t>(std::tolower(c)); });
        std::transform(pattern.begin(), pattern.end(), pattern.begin(), [](wchar_t c) { return static_cast<wchar_t>(std::tolower(c)); });
        return haystack.find(pattern) != std::wstring::npos;
    };
    ULONG size = 0;
    // First call only learns the buffer size required; no addresses are read yet.
    if (GetAdaptersAddresses(AF_INET, GAA_FLAG_INCLUDE_GATEWAYS, nullptr, nullptr, &size) != ERROR_BUFFER_OVERFLOW || size == 0) return "";
    std::vector<unsigned char> buffer(size);
    IP_ADAPTER_ADDRESSES* adapters = reinterpret_cast<IP_ADAPTER_ADDRESSES*>(buffer.data());
    if (GetAdaptersAddresses(AF_INET, GAA_FLAG_INCLUDE_GATEWAYS, nullptr, adapters, &size) != NO_ERROR) return "";
    std::vector<LanCandidate> found;
    for (IP_ADAPTER_ADDRESSES* adapter = adapters; adapter != nullptr; adapter = adapter->Next) {
        const bool isVirtual = containsVirtual(adapter->FriendlyName, L"VirtualBox") || containsVirtual(adapter->FriendlyName, L"Hyper-V") ||
            containsVirtual(adapter->FriendlyName, L"docker") || containsVirtual(adapter->FriendlyName, L"VMware") ||
            containsVirtual(adapter->FriendlyName, L"vEthernet") || containsVirtual(adapter->FriendlyName, L"WSL") ||
            containsVirtual(adapter->Description, L"VirtualBox") || containsVirtual(adapter->Description, L"Hyper-V") ||
            containsVirtual(adapter->Description, L"docker") || containsVirtual(adapter->Description, L"VMware") ||
            containsVirtual(adapter->Description, L"vEthernet") || containsVirtual(adapter->Description, L"WSL");
        for (IP_ADAPTER_UNICAST_ADDRESS* uni = adapter->FirstUnicastAddress; uni != nullptr; uni = uni->Next) {
            if (uni->Address.lpSockaddr == nullptr || uni->Address.lpSockaddr->sa_family != AF_INET) continue;
            sockaddr_in* addr = reinterpret_cast<sockaddr_in*>(uni->Address.lpSockaddr);
            std::array<char, INET_ADDRSTRLEN> buf{};
            if (inet_ntop(AF_INET, &addr->sin_addr, buf.data(), buf.size()) == nullptr) continue;
            LanCandidate candidate;
            candidate.address = buf.data();
            candidate.up = adapter->OperStatus == IfOperStatusUp;
            candidate.hasGateway = adapter->FirstGatewayAddress != nullptr;
            candidate.isVirtual = isVirtual;
            found.push_back(candidate);
        }
    }
    return LanAddress_PickRanked(found);
#else
    return "";
#endif
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(LanAddress, PickSkipsLoopbackAndLinkLocal) { EXPECT_EQ(LanAddress_Pick({"127.0.0.1", "169.254.1.2", "192.168.1.5", "10.0.0.9"}), "192.168.1.5"); }
TEST(LanAddress, PickRejectsMalformedAndUnusable) { EXPECT_EQ(LanAddress_Pick({}), ""); EXPECT_EQ(LanAddress_Pick({"0.0.0.0", "127.0.0.2", "169.254.0.1", "999.1.1.1", "1.2.3", "192.168.1.1:27015", "::1"}), ""); EXPECT_EQ(LanAddress_Pick({"8.8.8.8"}), "8.8.8.8"); }
TEST(LanAddress, RankedPhysicalGatewayBeatsVirtualFirst) {
    EXPECT_EQ(LanAddress_PickRanked({{"192.168.56.10", true, true, true}, {"192.168.1.5", true, true, false}}), "192.168.1.5");
    EXPECT_EQ(LanAddress_PickRanked({{"10.0.2.15", true, false, true}, {"10.0.0.9", true, false, false}}), "10.0.0.9");
}
TEST(LanAddress, RankedPrefersUpAndOnlyVirtualStillShown) {
    EXPECT_EQ(LanAddress_PickRanked({{"192.168.1.5", false, true, false}, {"192.168.1.6", true, false, false}}), "192.168.1.6");
    EXPECT_EQ(LanAddress_PickRanked({{"192.168.56.10", true, true, true}}), "192.168.56.10");
    EXPECT_EQ(LanAddress_PickRanked({{"127.0.0.1", true, true, false}}), "");
}
#endif // RAYLIBGAME_UNIT_TESTS
