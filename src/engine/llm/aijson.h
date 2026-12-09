#pragma once
#include <string>
#include <vector>
// Minimal strict JSON value (#3204). Objects keep insertion order: keys[i] pairs with arr[i].
struct AiJson {
    enum Kind { Null, Bool, Num, Str, Arr, Obj };
    Kind kind = Null;
    bool b = false;
    double n = 0;
    std::string s;
    std::vector<std::string> keys;  // Obj only
    std::vector<AiJson> arr;        // Arr elements, or Obj values
    const AiJson* Get(const char* key) const;  // Obj: first value whose key matches, else nullptr (also nullptr if not Obj)
    bool IsInt() const;                        // Num, integral, |n| <= 9007199254740992
};
// Parses exactly one JSON value (whitespace around it ok, nothing else after it).
// false + *err (short message) on: text over 65536 bytes, nesting deeper than 16, trailing garbage, duplicate keys in one object,
// bad number grammar (leading zeros, '+', bare '.'), control chars (<0x20) inside strings, bad escapes. err may be null.
bool AiJson_Parse(const std::string& text, AiJson* out, std::string* err);
