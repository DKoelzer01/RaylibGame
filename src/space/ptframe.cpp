#include "ptframe.h"
#include <raylib.h>
#include <cstdio>
#include <cstring>

// No unit test: needs a live window; the reviewer checks it in a real playtest run (#3218).
std::string PtFrame_GrabBase64(int width, const std::string& savePath) {
    if (!IsWindowReady()) return "";
    Image im = LoadImageFromScreen();
    int height = im.height * width / im.width;
    if (height < 1) height = 1;
    if (im.width > width) ImageResize(&im, width, height);
    int n = 0;
    unsigned char* png = ExportImageToMemory(im, ".png", &n);
    if (!png) { UnloadImage(im); return ""; }
    if (!savePath.empty()) {
        FILE* f = fopen(savePath.c_str(), "wb");
        if (f) { fwrite(png, 1, (size_t)n, f); fclose(f); }
    }
    int outN = 0;
    char* b64 = EncodeDataBase64(png, n, &outN);
    std::string out;
    // raylib 5.5's EncodeDataBase64 does not NUL-terminate: copy at most outN bytes and stop at the first byte outside
    // the base64 alphabet (stray bytes made the server reject the request as invalid utf-8, #3218 run 1).
    if (b64) {
        for (int i = 0; i < outN; ++i) {
            const char ch = b64[i];
            if ((ch >= 'A' && ch <= 'Z') || (ch >= 'a' && ch <= 'z') || (ch >= '0' && ch <= '9') || ch == '+' || ch == '/' || ch == '=') out += ch;
            else break;
        }
    }
    MemFree(png);
    MemFree(b64);
    UnloadImage(im);
    return out;
}
