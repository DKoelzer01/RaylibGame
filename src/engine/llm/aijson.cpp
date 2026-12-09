#include "llm/aijson.h"
#include <cmath>
#include <cstdlib>

namespace {
struct P {
    const std::string& t; size_t i = 0; int depth = 0; std::string err;
    P(const std::string& s) : t(s) {}
    void skip() { while (i < t.size() && (t[i]==' '||t[i]=='\t'||t[i]=='\n'||t[i]=='\r')) ++i; }
    bool eof() const { return i >= t.size(); }
    char pk() const { return eof() ? 0 : t[i]; }
    char gt() { return eof() ? 0 : t[i++]; }
    bool fail(const char* m) { err = m; return false; }
    bool parse(AiJson& o) { skip(); if (!val(o)) return false; skip(); return eof() ? true : fail("trailing garbage"); }
    bool val(AiJson& o) {
        char c = pk();
        if (c=='n' && t.compare(i,4,"null")==0) { i+=4; o.kind=AiJson::Null; return true; }
        if (c=='t' && t.compare(i,4,"true")==0) { i+=4; o.kind=AiJson::Bool; o.b=true; return true; }
        if (c=='f' && t.compare(i,5,"false")==0) { i+=5; o.kind=AiJson::Bool; return true; }
        if (c=='"') return str(o);
        if (c=='[') return arr(o);
        if (c=='{') return obj(o);
        if (c=='-'||(c>='0'&&c<='9')) return num(o);
        return fail("unexpected char");
    }
    int hex4() {
        if (i+4>t.size()) return -1;
        int v=0; for (int j=0;j<4;++j) { char c=t[i++]; int d;
            if (c>='0'&&c<='9') d=c-'0'; else if (c>='a'&&c<='f') d=c-'a'+10;
            else if (c>='A'&&c<='F') d=c-'A'+10; else return -1; v=(v<<4)|d; } return v;
    }
    static void utf8(std::string& s, int cp) {
        if (cp<0x80) s+=(char)cp;
        else if (cp<0x800) { s+=(char)(0xC0|(cp>>6)); s+=(char)(0x80|(cp&0x3F)); }
        else if (cp<0x10000) { s+=(char)(0xE0|(cp>>12)); s+=(char)(0x80|((cp>>6)&0x3F)); s+=(char)(0x80|(cp&0x3F)); }
        else { s+=(char)(0xF0|(cp>>18)); s+=(char)(0x80|((cp>>12)&0x3F)); s+=(char)(0x80|((cp>>6)&0x3F)); s+=(char)(0x80|(cp&0x3F)); }
    }
    bool str(AiJson& o) {
        o.kind=AiJson::Str; o.s.clear(); ++i;
        while (true) {
            if (eof()) return fail("unterminated string");
            char c=gt();
            if (c=='"') return true;
            if ((unsigned char)c<0x20) return fail("control char in string");
            if (c!='\\') { o.s+=c; continue; }
            if (eof()) return fail("bad escape");
            char e=gt();
            switch(e) {
                case '"':o.s+='"';break; case '\\':o.s+='\\';break; case '/':o.s+='/';break;
                case 'b':o.s+='\b';break; case 'f':o.s+='\f';break; case 'n':o.s+='\n';break;
                case 'r':o.s+='\r';break; case 't':o.s+='\t';break;
                case 'u': { int cp=hex4(); if(cp<0) return fail("bad unicode");
                    if ((cp&0xFC00)==0xD800) { if(eof()||gt()!='\\'||eof()||gt()!='u') return fail("lone surrogate");
                        int lo=hex4(); if(lo<0||(lo&0xFC00)!=0xDC00) return fail("bad low surrogate");
                        cp=0x10000+(((cp-0xD800)<<10)|(lo-0xDC00)); }
                    else if ((cp&0xFC00)==0xDC00) return fail("lone surrogate");
                    utf8(o.s,cp); break; }
                default: return fail("bad escape");
            }
        }
    }
    bool num(AiJson& o) {
        o.kind=AiJson::Num; size_t st=i;
        if (pk()=='-') ++i;
        if (eof()) return fail("bad number");
        if (pk()=='0') ++i;
        else if (pk()>='1'&&pk()<='9') { while(!eof()&&pk()>='0'&&pk()<='9') ++i; }
        else return fail("bad number");
        if (!eof()&&pk()=='.') { ++i; if(eof()||pk()<'0'||pk()>'9') return fail("bad number"); while(!eof()&&pk()>='0'&&pk()<='9') ++i; }
        if (!eof()&&(pk()=='e'||pk()=='E')) { ++i; if(eof()||pk()=='+'||pk()=='-') ++i;
            if(eof()||pk()<'0'||pk()>'9') return fail("bad number"); while(!eof()&&pk()>='0'&&pk()<='9') ++i; }
        o.n=strtod(t.substr(st,i-st).c_str(),nullptr); return true;
    }
    bool arr(AiJson& o) {
        if (++depth>16) return fail("nesting too deep");
        o.kind=AiJson::Arr; o.arr.clear(); ++i; skip();
        if (pk()==']') { ++i; --depth; return true; }
        while (true) { AiJson e; if(!val(e)) return false; o.arr.push_back(std::move(e)); skip();
            char c=gt(); if(c==']') { --depth; return true; } if(c!=',') return fail("expected , or ]"); skip(); }
    }
    bool obj(AiJson& o) {
        if (++depth>16) return fail("nesting too deep");
        o.kind=AiJson::Obj; o.keys.clear(); o.arr.clear(); ++i; skip();
        if (pk()=='}') { ++i; --depth; return true; }
        while (true) { skip(); if(pk()!='"') return fail("expected key");
            AiJson k; if(!str(k)) return false;
            for (auto& ek:o.keys) if(ek==k.s) return fail("duplicate key");
            skip(); if(gt()!=':') return fail("expected :"); skip();
            AiJson v; if(!val(v)) return false;
            o.keys.push_back(k.s); o.arr.push_back(std::move(v)); skip();
            char c=gt(); if(c=='}') { --depth; return true; } if(c!=',') return fail("expected , or }"); }
    }
};
}  // namespace

const AiJson* AiJson::Get(const char* key) const {
    if (kind!=Obj) return nullptr;
    for (size_t i=0;i<keys.size();++i) if (keys[i]==key) return &arr[i];
    return nullptr;
}
bool AiJson::IsInt() const {
    if (kind!=Num) return false;
    if (!(std::fabs(n)<=9007199254740992.0)) return false;
    return n==static_cast<double>(static_cast<long long>(n));
}
bool AiJson_Parse(const std::string& text, AiJson* out, std::string* err) {
    if (out) *out=AiJson{}; if (err) err->clear();
    if (text.size()>65536) { if(err) *err="text too long"; return false; }
    P p(text);
    if (!p.parse(*out)) { if(err) *err=p.err; return false; }
    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
TEST(AiJson, ParseBasic) {
    AiJson j; std::string e;
    ASSERT_TRUE(AiJson_Parse(R"({"a":1,"b":[true,null,"x\né"],"c":{"d":-2.5}})",&j,&e));
    EXPECT_TRUE(j.Get("a")->IsInt());
    EXPECT_EQ(j.Get("b")->arr[2].s, "x\n\xC3\xA9");
    EXPECT_DOUBLE_EQ(j.Get("c")->Get("d")->n, -2.5);
    EXPECT_EQ(j.Get("zz"), nullptr);
}
TEST(AiJson, IsInt) {
    AiJson a,b; AiJson_Parse("1.5",&a,nullptr); AiJson_Parse("3",&b,nullptr);
    EXPECT_FALSE(a.IsInt()); EXPECT_TRUE(b.IsInt());
}
TEST(AiJson, Errors) {
    AiJson j; std::string e;
    const char* bad[] = {R"({"a":1,"a":2})", "[1,]", "01", "\"a\\\"", "{} x",
                         R"("\ud800")", "", "\"a\nb\""};
    for (auto s : bad) { EXPECT_FALSE(AiJson_Parse(s,&j,&e)); EXPECT_FALSE(e.empty()); }
    EXPECT_FALSE(AiJson_Parse(std::string(17,'['),&j,&e)); EXPECT_FALSE(e.empty());
    EXPECT_FALSE(AiJson_Parse(std::string(65537,' '),&j,&e)); EXPECT_FALSE(e.empty());
}
TEST(AiJson, Deep16) {
    AiJson j; std::string e;
    ASSERT_TRUE(AiJson_Parse(std::string(16,'[')+"1"+std::string(16,']'),&j,&e));
}
#endif
