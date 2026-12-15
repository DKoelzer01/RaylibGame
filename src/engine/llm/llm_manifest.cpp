#include "llm/llm_manifest.h"
#include "llm/llm_sha256.h"
#include <cctype>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <string>
#include <system_error>
#include <vector>

#ifdef _WIN32
#include <direct.h> // _mkdir/_rmdir
#else
#include <unistd.h> // rmdir
#endif

namespace {

// A path must stay inside the pack: no leading '/' or '\', no second-char ':' drive letter, no backslash,
// no ".." component.
bool SafePath(const std::string& p) {
    if (p.empty()) return false;
    if (p[0] == '/' || p[0] == '\\') return false;
    if (p.size() >= 2 && p[1] == ':') return false;
    if (p.find('\\') != std::string::npos) return false;
    std::string comp;
    for (size_t i = 0; i <= p.size(); ++i) {
        if (i == p.size() || p[i] == '/') {
            if (comp == "..") return false;
            comp.clear();
        } else {
            comp.push_back(p[i]);
        }
    }
    return true;
}

// A file/schema hash: exactly 64 lowercase hex characters.
bool LowerHex64(const std::string& s) {
    if (s.size() != 64) return false;
    for (char c : s) {
        if (!std::isdigit(static_cast<unsigned char>(c)) && !(c >= 'a' && c <= 'f')) return false;
    }
    return true;
}

} // namespace

bool AiManifest_Parse(const std::string& text, AiManifest& out, std::string& err) {
    out.entries.clear();
    size_t pos = 0;
    int lineNo = 0;
    bool sawBase = false;
    while (pos <= text.size()) {
        size_t nl = text.find('\n', pos);
        std::string line = (nl == std::string::npos) ? text.substr(pos) : text.substr(pos, nl - pos);
        if (!line.empty() && line.back() == '\r') line.pop_back();   // CRLF: strip one trailing '\r'
        ++lineNo;
        pos = (nl == std::string::npos) ? text.size() + 1 : nl + 1;
        if (line.empty() || line[0] == '#') continue;   // blank line and '#' comment: skipped

        // Exactly three single-space-separated fields: kind path hash.
        std::vector<std::string> f;
        size_t start = 0;
        for (size_t i = 0; i <= line.size(); ++i) {
            if (i == line.size() || line[i] == ' ') {
                f.push_back(line.substr(start, i - start));
                start = i + 1;
            }
        }
        if (f.size() != 3) {
            err = "line " + std::to_string(lineNo) + ": need exactly three fields (kind path hash)";
            return false;
        }
        const std::string& kind = f[0];
        const std::string& path = f[1];
        const std::string& hash = f[2];
        if (kind != "file" && kind != "adapter" && kind != "schema" && kind != "base") {
            err = "line " + std::to_string(lineNo) + ": unknown kind '" + kind + "'";
            return false;
        }
        if (!SafePath(path)) {
            err = "line " + std::to_string(lineNo) + ": unsafe path '" + path + "'";
            return false;
        }
        if (kind != "adapter" && !LowerHex64(hash)) {
            err = "line " + std::to_string(lineNo) + ": bad hash '" + hash + "'";
            return false;
        }
        AiManifestEntry e;
        e.kind = kind;
        e.path = path;
        e.hash = hash;
        if (kind == "base") { if (sawBase) { err = "line " + std::to_string(lineNo) + ": duplicate base entry"; return false; } sawBase = true; }
        out.entries.push_back(e);
    }
    return true;
}

bool AiManifest_Verify(const std::string& dir, const AiManifest& m, std::string& err) {
    for (const AiManifestEntry& e : m.entries) {
        std::ifstream file(dir + "/" + e.path, std::ios::binary);
        if (!file) {
            err = "missing file: " + e.path;
            return false;
        }
        std::vector<uint8_t> bytes((std::istreambuf_iterator<char>(file)), std::istreambuf_iterator<char>());
        const std::string got = Llm_Sha256Hex(bytes.data(), bytes.size());
        if (got != e.hash) {
            err = "sha256 mismatch: " + e.path;
            return false;
        }
    }
    return true;
}

bool AiManifest_LicenceFilesPresent(const std::string& dir, std::vector<std::string>* missing) {
    const char* names[] = { "LICENSE", "NOTICE", "PROVENANCE.txt" };
    std::vector<std::string> miss;
    for (const char* name : names) {
        // A directory of that name is not a licence: require a regular file, without throwing.
        std::error_code ec;
        if (!std::filesystem::is_regular_file(dir + "/" + name, ec)) miss.push_back(name);
    }
    if (missing) *missing = miss;
    return miss.empty();
}

const AiManifestEntry* AiManifest_Base(const AiManifest& m) { for (const AiManifestEntry& e : m.entries) if (e.kind == "base") return &e; return nullptr; }

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

// ---- Unit tests (#3213): manifest parsing and verification ----
namespace {
// Removes the written files and dir when a test leaves it, however it ends.
struct DiskCleanup {
    std::vector<std::string> files;
    std::vector<std::string> dirs;
    std::string dir;
    ~DiskCleanup() {
        for (const std::string& f : files) std::remove(f.c_str());
        for (const std::string& d : dirs) {
#ifdef _WIN32
            _rmdir(d.c_str());
#else
            rmdir(d.c_str());
#endif
        }
        if (!dir.empty()) {
#ifdef _WIN32
            _rmdir(dir.c_str());
#else
            rmdir(dir.c_str());
#endif
        }
    }
};
} // namespace

TEST(LlmManifest, ParseGood) {
    const std::string h64 = "0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef";
    const std::string text = "# comment\n\nfile a.rbm " + h64 + "\nadapter b.rba " + h64 + "\nschema c.txt " + h64 + "\n";
    AiManifest m; std::string err;
    ASSERT_TRUE(AiManifest_Parse(text, m, err)) << err;
    ASSERT_EQ(m.entries.size(), 3u);
    EXPECT_EQ(m.entries[0].kind, "file");
    EXPECT_EQ(m.entries[0].path, "a.rbm");
    EXPECT_EQ(m.entries[0].hash, h64);
    EXPECT_EQ(m.entries[1].kind, "adapter");
    EXPECT_EQ(m.entries[1].path, "b.rba");
    EXPECT_EQ(m.entries[2].kind, "schema");
    EXPECT_EQ(m.entries[2].path, "c.txt");
}

TEST(LlmManifest, ParseCrlf) {
    const std::string h64 = "0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef";
    const std::string text = "# comment\r\n\r\nfile a.rbm " + h64 + "\r\nadapter b.rba " + h64 + "\r\nschema c.txt " + h64 + "\r\n";
    AiManifest m; std::string err;
    ASSERT_TRUE(AiManifest_Parse(text, m, err)) << err;
    ASSERT_EQ(m.entries.size(), 3u);
    EXPECT_EQ(m.entries[0].kind, "file");
    EXPECT_EQ(m.entries[0].path, "a.rbm");
    EXPECT_EQ(m.entries[1].kind, "adapter");
    EXPECT_EQ(m.entries[1].path, "b.rba");
    EXPECT_EQ(m.entries[2].kind, "schema");
    EXPECT_EQ(m.entries[2].path, "c.txt");
}

TEST(LlmManifest, ParseRejectsBadLine) {
    const std::string text = "# comment\nfile a.rbm\n";
    AiManifest m; std::string err;
    EXPECT_FALSE(AiManifest_Parse(text, m, err));
    EXPECT_NE(err.find("line 2"), std::string::npos) << err;
}

TEST(LlmManifest, ParseRejectsUnsafePath) {
    const char* bad[] = { "../x", "a/../x", "/abs", "C:/x", "a\\b" };
    for (const char* p : bad) {
        const std::string text = std::string("file ") + p + " 0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef\n";
        AiManifest m; std::string err;
        EXPECT_FALSE(AiManifest_Parse(text, m, err)) << p;
        EXPECT_NE(err.find("line 1"), std::string::npos) << err;
    }
}

TEST(LlmManifest, ParseRejectsBadHash) {
    const std::string short63 = std::string(63, 'a');
    const std::string upper = "0123456789ABCDEF0123456789abcdef0123456789abcdef0123456789abcdef";
    AiManifest m; std::string err;
    EXPECT_FALSE(AiManifest_Parse("file a.rbm " + short63 + "\n", m, err));
    EXPECT_FALSE(AiManifest_Parse("file a.rbm " + upper + "\n", m, err));
    EXPECT_TRUE(AiManifest_Parse("adapter a.rba zzz\n", m, err));
}

TEST(LlmManifest, ParseAcceptsBase) {
    const std::string h64 = "0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef";
    AiManifest m; std::string err;
    ASSERT_TRUE(AiManifest_Parse("file a.rbm " + h64 + "\nbase core.rbm " + h64 + "\n", m, err)) << err;
    ASSERT_EQ(m.entries.size(), 2u);
    const AiManifestEntry* b = AiManifest_Base(m);
    ASSERT_TRUE(b);
    EXPECT_EQ(b->kind, "base");
    EXPECT_EQ(b->path, "core.rbm");
    EXPECT_EQ(b->hash, h64);
    ASSERT_TRUE(AiManifest_Parse("file a.rbm " + h64 + "\n", m, err)) << err;
    EXPECT_EQ(AiManifest_Base(m), nullptr);
}

TEST(LlmManifest, ParseRejectsSecondBase) {
    const std::string h64 = "0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef";
    AiManifest m; std::string err;
    EXPECT_FALSE(AiManifest_Parse("base x.rbm " + h64 + "\nbase y.rbm " + h64 + "\n", m, err));
    EXPECT_EQ(err, "line 2: duplicate base entry");
}

TEST(LlmManifest, ParseRejectsBaseBadHash) {
    const std::string short63 = std::string(63, 'a');
    const std::string upper = "0123456789ABCDEF0123456789abcdef0123456789abcdef0123456789abcdef";
    AiManifest m; std::string err;
    EXPECT_FALSE(AiManifest_Parse("base core.rbm " + short63 + "\n", m, err));
    EXPECT_NE(err.find("line 1"), std::string::npos) << err;
    EXPECT_NE(err.find("hash"), std::string::npos) << err;
    EXPECT_FALSE(AiManifest_Parse("base core.rbm " + upper + "\n", m, err));
    EXPECT_NE(err.find("line 1"), std::string::npos) << err;
    EXPECT_NE(err.find("hash"), std::string::npos) << err;
}

TEST(LlmManifest, ParseRejectsBaseUnsafePath) {
    const std::string h64 = "0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef";
    const char* bad[] = { "../core.rbm", "/abs/core.rbm" };
    for (const char* p : bad) {
        const std::string text = std::string("base ") + p + " " + h64 + "\n";
        AiManifest m; std::string err;
        EXPECT_FALSE(AiManifest_Parse(text, m, err)) << p;
        EXPECT_NE(err.find("line 1"), std::string::npos) << err;
        EXPECT_NE(err.find("unsafe path"), std::string::npos) << err;
    }
}

TEST(LlmManifest, LicenceMissingDirectory) {
    std::vector<std::string> miss;
    EXPECT_FALSE(AiManifest_LicenceFilesPresent("llm_mf_lic_nodir_gone", &miss));
    ASSERT_EQ(miss.size(), 3u);
    EXPECT_EQ(miss[0], "LICENSE");
    EXPECT_EQ(miss[1], "NOTICE");
    EXPECT_EQ(miss[2], "PROVENANCE.txt");
}

TEST(LlmManifest, VerifyAcceptsGood) {
    DiskCleanup cleanup;
    cleanup.dir = "llm_mf_good";
#ifdef _WIN32
    _mkdir(cleanup.dir.c_str());
#else
    mkdir(cleanup.dir.c_str(), 0755);
#endif
    const char content[] = "hello";
    {
        std::ofstream f(cleanup.dir + "/w.txt", std::ios::binary);
        f.write(content, sizeof(content) - 1);
    }
    cleanup.files.push_back(cleanup.dir + "/w.txt");
    const std::string hash = Llm_Sha256Hex(content, sizeof(content) - 1);
    AiManifest m; std::string err;
    ASSERT_TRUE(AiManifest_Parse("file w.txt " + hash + "\n", m, err)) << err;
    EXPECT_TRUE(AiManifest_Verify(cleanup.dir, m, err)) << err;
}

TEST(LlmManifest, TamperedFileFails) {
    DiskCleanup cleanup;
    cleanup.dir = "llm_mf_tamper";
#ifdef _WIN32
    _mkdir(cleanup.dir.c_str());
#else
    mkdir(cleanup.dir.c_str(), 0755);
#endif
    {
        std::ofstream f(cleanup.dir + "/w.txt", std::ios::binary);
        f.write("tampered", 8);
    }
    cleanup.files.push_back(cleanup.dir + "/w.txt");
    AiManifest m; std::string err;
    ASSERT_TRUE(AiManifest_Parse("file w.txt " + std::string(64, '0') + "\n", m, err)) << err;
    EXPECT_FALSE(AiManifest_Verify(cleanup.dir, m, err));
    EXPECT_EQ(err, "sha256 mismatch: w.txt");
}

TEST(LlmManifest, MissingFileFails) {
    DiskCleanup cleanup;
    cleanup.dir = "llm_mf_missing";
#ifdef _WIN32
    _mkdir(cleanup.dir.c_str());
#else
    mkdir(cleanup.dir.c_str(), 0755);
#endif
    AiManifest m; std::string err;
    ASSERT_TRUE(AiManifest_Parse("file gone.txt " + std::string(64, '0') + "\n", m, err)) << err;
    EXPECT_FALSE(AiManifest_Verify(cleanup.dir, m, err));
    EXPECT_EQ(err, "missing file: gone.txt");
}

TEST(LlmManifest, VerifyAcceptsAdapterGood) {
    DiskCleanup cleanup;
    cleanup.dir = "llm_mf_adapter_good";
#ifdef _WIN32
    _mkdir(cleanup.dir.c_str());
#else
    mkdir(cleanup.dir.c_str(), 0755);
#endif
    const char content[] = "adapter-bytes";
    {
        std::ofstream f(cleanup.dir + "/a.rba", std::ios::binary);
        f.write(content, sizeof(content) - 1);
    }
    cleanup.files.push_back(cleanup.dir + "/a.rba");
    const std::string hash = Llm_Sha256Hex(content, sizeof(content) - 1);
    AiManifest m; std::string err;
    ASSERT_TRUE(AiManifest_Parse("adapter a.rba " + hash + "\n", m, err)) << err;
    EXPECT_TRUE(AiManifest_Verify(cleanup.dir, m, err)) << err;
}

TEST(LlmManifest, AdapterWrongHashFails) {
    DiskCleanup cleanup;
    cleanup.dir = "llm_mf_adapter_wrong";
#ifdef _WIN32
    _mkdir(cleanup.dir.c_str());
#else
    mkdir(cleanup.dir.c_str(), 0755);
#endif
    {
        std::ofstream f(cleanup.dir + "/a.rba", std::ios::binary);
        f.write("tampered", 8);
    }
    cleanup.files.push_back(cleanup.dir + "/a.rba");
    AiManifest m; std::string err;
    ASSERT_TRUE(AiManifest_Parse("adapter a.rba " + std::string(64, '0') + "\n", m, err)) << err;
    EXPECT_FALSE(AiManifest_Verify(cleanup.dir, m, err));
    EXPECT_EQ(err, "sha256 mismatch: a.rba");
}

TEST(LlmManifest, AdapterMissingFails) {
    DiskCleanup cleanup;
    cleanup.dir = "llm_mf_adapter_missing";
#ifdef _WIN32
    _mkdir(cleanup.dir.c_str());
#else
    mkdir(cleanup.dir.c_str(), 0755);
#endif
    AiManifest m; std::string err;
    ASSERT_TRUE(AiManifest_Parse("adapter gone.rba " + std::string(64, '0') + "\n", m, err)) << err;
    EXPECT_FALSE(AiManifest_Verify(cleanup.dir, m, err));
    EXPECT_EQ(err, "missing file: gone.rba");
}

TEST(LlmManifest, LicenceAllPresent) {
    DiskCleanup cleanup;
    cleanup.dir = "llm_mf_lic_all";
#ifdef _WIN32
    _mkdir(cleanup.dir.c_str());
#else
    mkdir(cleanup.dir.c_str(), 0755);
#endif
    { std::ofstream f(cleanup.dir + "/LICENSE", std::ios::binary); }
    cleanup.files.push_back(cleanup.dir + "/LICENSE");
    { std::ofstream f(cleanup.dir + "/NOTICE", std::ios::binary); }
    cleanup.files.push_back(cleanup.dir + "/NOTICE");
    { std::ofstream f(cleanup.dir + "/PROVENANCE.txt", std::ios::binary); }
    cleanup.files.push_back(cleanup.dir + "/PROVENANCE.txt");
    std::vector<std::string> miss;
    EXPECT_TRUE(AiManifest_LicenceFilesPresent(cleanup.dir, &miss));
    EXPECT_TRUE(miss.empty());
}

TEST(LlmManifest, LicenceMissingListed) {
    DiskCleanup cleanup;
    cleanup.dir = "llm_mf_lic_missing";
#ifdef _WIN32
    _mkdir(cleanup.dir.c_str());
#else
    mkdir(cleanup.dir.c_str(), 0755);
#endif
    { std::ofstream f(cleanup.dir + "/LICENSE", std::ios::binary); }
    cleanup.files.push_back(cleanup.dir + "/LICENSE");
    std::vector<std::string> miss;
    EXPECT_FALSE(AiManifest_LicenceFilesPresent(cleanup.dir, &miss));
    ASSERT_EQ(miss.size(), 2u);
    EXPECT_EQ(miss[0], "NOTICE");
    EXPECT_EQ(miss[1], "PROVENANCE.txt");
}

TEST(LlmManifest, LicenceDirectoryDoesNotCount) {
    DiskCleanup cleanup;
    cleanup.dir = "llm_mf_lic_dir";
#ifdef _WIN32
    _mkdir(cleanup.dir.c_str());
#else
    mkdir(cleanup.dir.c_str(), 0755);
#endif
#ifdef _WIN32
    _mkdir((cleanup.dir + "/NOTICE").c_str());
#else
    mkdir((cleanup.dir + "/NOTICE").c_str(), 0755);
#endif
    cleanup.dirs.push_back(cleanup.dir + "/NOTICE");
    { std::ofstream f(cleanup.dir + "/LICENSE", std::ios::binary); }
    cleanup.files.push_back(cleanup.dir + "/LICENSE");
    { std::ofstream f(cleanup.dir + "/PROVENANCE.txt", std::ios::binary); }
    cleanup.files.push_back(cleanup.dir + "/PROVENANCE.txt");
    std::vector<std::string> miss;
    EXPECT_FALSE(AiManifest_LicenceFilesPresent(cleanup.dir, &miss));
    ASSERT_EQ(miss.size(), 1u);
    EXPECT_EQ(miss[0], "NOTICE");
}
#endif // RAYLIBGAME_UNIT_TESTS
