#include "lanaddress.h"

#include <array>

#if defined(__linux__)
#include <arpa/inet.h>
#include <ifaddrs.h>
#include <netinet/in.h>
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

std::string LanAddress_Pick(const std::vector<std::string>& addresses) {
    for (const std::string& candidate : addresses) {
        std::array<int, 4> octets{};
        if (!ParseIPv4(candidate, octets)) continue;
        // 0.0.0.0 is the unspecified address, never a usable LAN address.
        if (octets == std::array<int, 4>{0, 0, 0, 0}) continue;
        if (octets[0] == 127) continue; // 127.0.0.0/8 loopback
        if (octets[0] == 169 && octets[1] == 254) continue; // 169.254.0.0/16 link-local
        return candidate;
    }
    return "";
}

std::string LanAddress_Best() {
#if defined(__linux__)
    ifaddrs* addrs = nullptr;
    if (getifaddrs(&addrs) != 0 || addrs == nullptr) return "";
    std::vector<std::string> found;
    for (ifaddrs* it = addrs; it != nullptr; it = it->ifa_next) {
        if (it->ifa_addr == nullptr || it->ifa_addr->sa_family != AF_INET) continue; // AF_INET only
        sockaddr_in* addr = reinterpret_cast<sockaddr_in*>(it->ifa_addr);
        std::array<char, INET_ADDRSTRLEN> buf{};
        if (inet_ntop(AF_INET, &addr->sin_addr, buf.data(), buf.size()) != nullptr) found.emplace_back(buf.data());
    }
    freeifaddrs(addrs);
    return LanAddress_Pick(found);
#elif defined(_WIN32)
    ULONG size = 0;
    // First call only learns the buffer size required; no addresses are read yet.
    if (GetAdaptersAddresses(AF_INET, 0, nullptr, nullptr, &size) != ERROR_BUFFER_OVERFLOW || size == 0) return "";
    std::vector<unsigned char> buffer(size);
    IP_ADAPTER_ADDRESSES* adapters = reinterpret_cast<IP_ADAPTER_ADDRESSES*>(buffer.data());
    if (GetAdaptersAddresses(AF_INET, 0, nullptr, adapters, &size) != NO_ERROR) return "";
    std::vector<std::string> found;
    for (IP_ADAPTER_ADDRESSES* adapter = adapters; adapter != nullptr; adapter = adapter->Next) {
        for (IP_ADAPTER_UNICAST_ADDRESS* uni = adapter->FirstUnicastAddress; uni != nullptr; uni = uni->Next) {
            if (uni->Address.lpSockaddr == nullptr || uni->Address.lpSockaddr->sa_family != AF_INET) continue;
            sockaddr_in* addr = reinterpret_cast<sockaddr_in*>(uni->Address.lpSockaddr);
            std::array<char, INET_ADDRSTRLEN> buf{};
            if (inet_ntop(AF_INET, &addr->sin_addr, buf.data(), buf.size()) != nullptr) found.emplace_back(buf.data());
        }
    }
    return LanAddress_Pick(found);
#else
    return "";
#endif
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(LanAddress, PickSkipsLoopbackAndLinkLocal) { EXPECT_EQ(LanAddress_Pick({"127.0.0.1", "169.254.1.2", "192.168.1.5", "10.0.0.9"}), "192.168.1.5"); }
TEST(LanAddress, PickRejectsMalformedAndUnusable) { EXPECT_EQ(LanAddress_Pick({}), ""); EXPECT_EQ(LanAddress_Pick({"0.0.0.0", "127.0.0.2", "169.254.0.1", "999.1.1.1", "1.2.3", "192.168.1.1:27015", "::1"}), ""); EXPECT_EQ(LanAddress_Pick({"8.8.8.8"}), "8.8.8.8"); }
#endif // RAYLIBGAME_UNIT_TESTS
